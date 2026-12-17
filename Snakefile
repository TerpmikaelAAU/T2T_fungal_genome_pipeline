import glob
import gzip
import os
import re
from types import SimpleNamespace
from snakemake.logging import logger
from snakemake.utils import min_version

min_version("9.0")

configfile: "config/config.yaml"

# ============================================================================
#  T2T fungal (and, as of v2, non-fungal) genome assembly pipeline
# ============================================================================
# Structure of this file, top to bottom:
#   1. Sample handling       -- validates config['samples'], entry-point
#                                helpers (pod5/bam/fastq/sra), per-sample option
#                                accessors (busco_lineage, organelle, filter
#                                grid override, ...)
#   2. Input resolvers        -- functions that pick the right upstream file
#                                for a rule given a sample's entry point and
#                                config (get_raw_fastq, get_assembly_input,
#                                hifiasm_inputs, ...)
#   3. Dorado binary          -- resolves a fetched-or-user-supplied dorado
#   4. Adaptive resources     -- scaled_mem/scaled_time size requests off
#                                actual input size and escalate on retry
#   5. Rule includes          -- one file per pipeline stage, under
#                                workflow/rules/, numbered in DAG order
#   6. Targets (`rule all`)   -- assembled per sample according to its entry
#                                point and options (see final_targets()),
#                                plus the optional all-sample phylogeny and
#                                annotation (BAGS)
#
# See README.md ("Configuring a run") for what's configurable and how to
# run this.

# ============================================================================
#  Sample handling / entry points
# ============================================================================
SAMPLES = config["samples"]
VALID_TYPES = {"pod5", "bam", "fastq", "sra"}
_RUN_ACCESSION = re.compile(r"^[SED]RR\d+$")

# Fail loudly and early on a malformed config rather than deep in the DAG.
for _name, _s in SAMPLES.items():
    if "type" not in _s:
        raise WorkflowError(f"Sample '{_name}': 'type' is required.")
    if _s["type"] not in VALID_TYPES:
        raise WorkflowError(
            f"Sample '{_name}': type '{_s['type']}' is not one of {sorted(VALID_TYPES)}."
        )
    if _s["type"] == "sra":
        # One run accession, or a list of them (one sample sequenced over
        # several runs). download_sra fetches their FASTQs from ENA into the
        # working directory, and from there on the sample is a fastq sample.
        _acc = _s.get("accession")
        _s["accession"] = [_acc] if isinstance(_acc, str) else _acc
        if not _s["accession"] or not all(
                isinstance(a, str) and _RUN_ACCESSION.match(a) for a in _s["accession"]):
            raise WorkflowError(
                f"Sample '{_name}': type sra needs 'accession', one run accession "
                f"(SRR/ERR/DRR followed by digits, e.g. SRR36829119) or a list of them.")
        _s["path"] = f"data/sra/{_name}.fastq.gz"
        continue
    if "path" not in _s:
        raise WorkflowError(f"Sample '{_name}': both 'type' and 'path' are required.")
    if not os.path.isabs(_s["path"]):
        # A relative path (e.g. "example_data/...") resolves against this
        # repo's root, so the bundled example data works after any clone.
        _s["path"] = os.path.join(workflow.basedir, _s["path"])
    if _s.get("organelle") and not _s.get("organelle_type"):
        raise WorkflowError(
            f"Sample '{_name}': organelle: true requires 'organelle_type' "
            f"(e.g. fungus_mt) -- see README.md, 'Per-sample keys'."
        )

# minq/minlen identify one cell of the read-filtering grid (see config.yaml
# `filter:`); block identifies one dorado-correct chunk; version is a dorado
# release (x.y.z). Constraining minq/minlen/block to digits keeps "{input}_q10_l5000" parsing as input="{input}", minq="10",
# minlen="5000" instead of Snakemake trying every split. `selector` picks
# which grid-winner strategy a downstream result came from (see SELECTORS
# below and 6_01_highest_busco.smk). `asm` is which hifiasm pass a grid
# cell came from: the normal one, or the telomere-aware re-run (see
# 5_1_telomere_motif.smk).
wildcard_constraints:
    minq     = r"\d+",
    minlen   = r"\d+",
    block    = r"\d+",
    version  = r"\d+\.\d+\.\d+",
    selector = r"lowest_contig|highest_busco|most_t2t",
    asm      = r"hifiasm|hifiasm_telo",

# Telomeres (config `telomere:`): find the organism's telomere motif with
# tidk, optionally re-run the grid with hifiasm --telo-m, and pick a third
# winner by most telomere-to-telomere contigs.
TELO = config.get("telomere", {})
TELOMERE_ON = bool(TELO.get("enabled", False))
TELO_RERUN = TELOMERE_ON and bool(TELO.get("rerun_hifiasm", True))
if "min_repeats" in TELO:
    raise WorkflowError("telomere.min_repeats was replaced by min_bp and "
                        "min_enrichment; see README \"Configuring a run\".")
TELO_MIN_BP = int(TELO.get("min_bp", 60))
TELO_MIN_ENRICHMENT = float(TELO.get("min_enrichment", 5))

# Contamination screen (config `contamination:`): Tiara on every final
# assembly, see 8_contamination_tiara.smk.
CONTAM = config.get("contamination", {})
CONTAMINATION_ON = bool(CONTAM.get("enabled", False))

# Per-sample HTML report (config `report:`), see 9_2_report.smk.
REPORT_ON = bool(config.get("report", {}).get("enabled", True))

# Independent ways to pick a winner across a sample's (min_q, min_len)
# grid: fewest contigs (contig_count, 6_00), highest BUSCO completeness
# (highest_busco, 6_01) and, with telomeres on, most T2T contigs (most_t2t,
# 6_02). All go through the same rest of the pipeline (polish if possible,
# BUSCO on the final assembly, stats, results/) -- see final_targets()
# below -- so every sample ends up with parallel
# results/{sample}/<selector>/ deliverables to compare.
SELECTORS = ["lowest_contig", "highest_busco"] + (["most_t2t"] if TELOMERE_ON else [])

def stype(name):
    return SAMPLES[name]["type"]

def is_fastq(name):
    """fastq samples, and sra samples once download_sra has fetched them."""
    return stype(name) in ("fastq", "sra")

# dorado polish picks its model from the basecaller model named in the
# aligned BAM's @RG header. A BAM from dorado (ours from pod5, or the
# user's) always has it. A FASTQ only has it when dorado wrote the FASTQ
# with its tags in each read's header line, e.g.
#   @<read id>  ...  RG:Z:<run id>_dna_r10.4.1_e8.2_400bps_sup@v5.0.0  ...
# -- dorado aligner turns that into the @RG header. Older MinKNOW FASTQs
# ("runid=... ch=...") and renamed reads don't have it, and polish would
# fail on them ("no basecaller models listed in the header"), so those
# samples are assembled without polishing instead. So are sra samples: SRA
# rewrites every read's header line to "@SRR....1 <read id>", dropping the
# tags, and the reads aren't downloaded yet when this runs anyway.
_RG_MODEL = re.compile(r"(?:^|\s)RG:Z:[0-9a-f-]+_\S*@v\d+\.\d+\.\d+")

def fastq_has_read_groups(path):
    """True if the FASTQ's first read carries dorado's RG:Z:<run>_<model> tag."""
    try:
        with open(path, "rb") as fh:
            gz = fh.read(2) == b"\x1f\x8b"
        with (gzip.open(path, "rt") if gz else open(path)) as fh:
            return bool(_RG_MODEL.search(fh.readline()))
    except (OSError, EOFError, UnicodeDecodeError):
        return False  # missing/unreadable: the read rules report that

_CAN_POLISH = {}
for _name, _s in SAMPLES.items():
    _CAN_POLISH[_name] = (_s["type"] in ("pod5", "bam")
                          or (_s["type"] == "fastq" and fastq_has_read_groups(_s["path"])))
    if _s["type"] == "sra":
        logger.info(f"Sample '{_name}': reads from SRA carry no dorado read-group tags "
                    "-- will not be polished. See README.md, 'Entry points'.")
    elif _s["type"] == "fastq":
        logger.info(f"Sample '{_name}': " + (
            "FASTQ has dorado read-group tags -- will be polished." if _CAN_POLISH[_name]
            else "FASTQ has no dorado read-group tags (RG:Z:<run>_<model>) "
                 "-- will not be polished. See README.md, 'Entry points'."))

def can_polish(name):
    """dorado polish needs reads that name their basecaller model: every
    pod5/bam sample, and fastq samples written by dorado with its tags."""
    return _CAN_POLISH[name]

def subsampled(name):
    return bool(SAMPLES[name].get("subsample"))

def busco_lineage(name):
    return SAMPLES[name].get("busco_lineage", "fungi_odb12")

def wants_organelle(name):
    return bool(SAMPLES[name].get("organelle", False))

def organelle_type(name):
    """GetOrganelle's -F organelle-type flag; required when organelle: true."""
    return SAMPLES[name]["organelle_type"]

def min_assembly_bp(name):
    """Smallest total assembly size a grid cell needs to be picked by any
    selector, and to be worth a BUSCO run (config `min_assembly_mb`,
    per-sample override). See workflow/scripts/assembly_size.py."""
    mb = SAMPLES[name].get("min_assembly_mb", config.get("min_assembly_mb", 0))
    return int(float(mb) * 1_000_000)

def wants_dorado_correct(name):
    """Per-sample override of the global dorado_correct.enabled default."""
    return bool(SAMPLES[name].get("dorado_correct", config["dorado_correct"]["enabled"]))

def wants_ultralong(name):
    """Per-sample override of the global ultralong.enabled default."""
    return bool(SAMPLES[name].get("ultralong", config["ultralong"]["enabled"]))

def filter_grid(name):
    """This sample's (min_q, min_len) grid: a per-sample override if given,
    else the global config['filter'] default.

    config['filter'] is shared by every sample unless overridden here, so
    widening the grid for one sample used to silently change what
    contig_count/assembly_stats required from every other sample too --
    including combinations never actually run for them.

    When dorado_correct is on for this sample, dorado correct itself always
    runs once on a single fixed (min_q, min_len) cutoff -- see
    config.yaml `dorado_correct.min_q`/`min_len` -- independent of this
    grid. AFTER correction, min_len is swept again (min_q isn't: correction
    discards real quality, so there's nothing left to filter on); min_q here
    is just dorado_correct's fixed value, kept as a folder-naming tag."""
    grid = SAMPLES[name].get("filter", config["filter"])
    if wants_dorado_correct(name):
        return {"min_q": [config["dorado_correct"]["min_q"]], "min_len": grid["min_len"]}
    return grid

# --- input resolvers used by the rules -------------------------------------
def get_bam(wildcards):
    """BAM for a sample: basecalled by us, or supplied by the user."""
    s = SAMPLES[wildcards.input]
    return (f"data/dorado_basecall/{wildcards.input}.bam"
            if s["type"] == "pod5" else s["path"])

def get_polish_reads(wildcards):
    """Reads dorado_align maps onto a winner: the BAM, or a FASTQ sample's
    original file (dorado reads .fastq.gz itself and keeps the header tags)."""
    s = SAMPLES[wildcards.input]
    return s["path"] if is_fastq(wildcards.input) else get_bam(wildcards)

def get_raw_fastq(wildcards):
    """Plain-text FASTQ entering porechop/chopper: converted from BAM, or a
    FASTQ (or sra) sample's reads copied once by prepare_fastq --
    decompressed, so the fastq.gz isn't re-zcat'd by every grid point, and
    with the simplex parents of duplex reads removed (both entry points)."""
    n = wildcards.input
    return (f"data/reads/{n}.fastq" if is_fastq(n)
            else f"data/samtools/Fastq/{n}.fastq")

def trim_adapters(name):
    """Adapter trimming is opt-out per sample (default: on)."""
    return SAMPLES[name].get("porechop", True)

def get_trimmed_fastq(wildcards):
    """Porechop output, or the raw reads when trimming is disabled."""
    n = wildcards.input
    return (f"data/porechopped/{n}.fastq" if trim_adapters(n)
            else get_raw_fastq(wildcards))

def chopper_source(wildcards, minq, minlen):
    """Reads chopper filters for a (minq, minlen) cutoff. A cutoff at least
    as strict as config `prefilter` reads the prefilter cell's output instead
    of the full read set, so the full set is read once rather than once per
    grid cell. Same result: chopper keeps or drops each read on its own mean
    quality and length, so q10/l10000 then q15/l20000 keeps exactly the reads
    q15/l20000 alone keeps. The prefilter cell itself, and any looser cutoff,
    reads the full set."""
    p = {"enabled": True, "min_q": 10, "min_len": 10000,
         **config.get("prefilter", {})}
    if p["enabled"]:
        pq, pl = p["min_q"], p["min_len"]
        q, l = float(minq), int(minlen)
        if q >= pq and l >= pl and (q, l) != (pq, pl):
            return f"data/chopper/{wildcards.input}_q{pq}_l{pl}.fastq"
    return get_trimmed_fastq(wildcards)

def get_chopper_input(wildcards):
    """Input of rule chopper; see chopper_source."""
    return chopper_source(wildcards, wildcards.minq, wildcards.minlen)

def get_correct_input(wildcards):
    """Reads for one (sample, min_q, min_len) grid cell, coverage-capped
    only if the user asked. Used directly as hifiasm's input when
    dorado_correct is off for this sample."""
    n, q, l = wildcards.input, wildcards.minq, wildcards.minlen
    return (f"data/rasusa/Coverage/{n}_q{q}_l{l}.fastq" if subsampled(n)
            else f"data/chopper/{n}_q{q}_l{l}.fastq")

def get_dorado_correct_input(wildcards):
    """Reads fed to dorado correct: this sample's full read set, filtered
    ONCE at dorado_correct's own fixed (min_q, min_len) cutoff -- see
    config.yaml -- independent of the assembly grid. Coverage-capped only
    if the user asked."""
    n = wildcards.input
    dc = config["dorado_correct"]
    q, l = dc["min_q"], dc["min_len"]
    return (f"data/rasusa/Coverage/{n}_q{q}_l{l}.fastq" if subsampled(n)
            else f"data/chopper/{n}_q{q}_l{l}.fastq")

def get_assembly_input(wildcards):
    """FASTQ fed to hifiasm for one grid cell: hifiasm --ont does its own
    ONT-specific correction, and on at least one large low-N50 dataset
    dorado correct discarded the large majority of reads and made the
    assembly worse (see README.md on `dorado_correct`), so that's off by
    default.

    When dorado_correct IS on for this sample, hifiasm instead gets the
    single dorado-corrected read set, filtered again by min_len only (see
    3_2_length_filter_corrected.smk) -- min_q plays no further part once
    correction has discarded the reads' real quality."""
    n = wildcards.input
    if wants_dorado_correct(n):
        return f"data/dorado_filtered/{n}_l{wildcards.minlen}.fastq"
    return get_correct_input(wildcards)

def get_ultralong_input(wildcards):
    """hifiasm's --ul input: a fixed cutoff independent of the filter grid,
    reusing the same chopper rule. Only built when ultralong is enabled for
    this sample."""
    u = config["ultralong"]
    return f"data/chopper/{wildcards.input}_q{u['min_q']}_l{u['min_len']}.fastq"

def grid_assemblies(name, passes=None):
    """Every grid-cell assembly the selectors choose between, in a fixed
    order: the normal hifiasm pass, then (if enabled) the telomere-aware
    re-run of the same cells. A re-run cell whose motif didn't qualify is an
    empty placeholder, which every selector already skips."""
    if passes is None:
        passes = ["hifiasm", "hifiasm_telo"] if TELO_RERUN else ["hifiasm"]
    grid = filter_grid(name)
    return [f"data/{asm}/{name}_q{q}_l{l}/{name}_q{q}_l{l}.fa"
            for asm in passes for q in grid["min_q"] for l in grid["min_len"]]

def hifiasm_inputs(wildcards):
    d = {"a": get_assembly_input(wildcards)}
    if wants_ultralong(wildcards.input):
        d["b"] = get_ultralong_input(wildcards)
    return d



# ============================================================================
#  Dorado binaries
# ============================================================================
# config may give either:
#   dorado: {version: "2.1.2"}          -> fetched by rule get_dorado
#   dorado: {path: /abs/path/dorado}    -> use an existing install, no download
# A bare string (the old format) is still accepted and treated as a path.
# dorado_correct takes the same version/path keys for its own release, which
# stays at 0.8.3 (README.md, "Why read correction uses dorado 0.8.3"). The
# global dorado.path never feeds correction.
_dorado_cfg = config["dorado"]
if isinstance(_dorado_cfg, str):
    DORADO_VERSION = None
    DORADO_BIN = _dorado_cfg
else:
    DORADO_VERSION = _dorado_cfg.get("version", "2.1.2")
    DORADO_BIN = (_dorado_cfg.get("path")
                  or f"resources/dorado-{DORADO_VERSION}-linux-x64/bin/dorado")

_dc_cfg = config["dorado_correct"]
DORADO_CORRECT_VERSION = str(_dc_cfg.get("version", "0.8.3"))
DORADO_CORRECT_BIN = (_dc_cfg.get("path")
                      or f"resources/dorado-{DORADO_CORRECT_VERSION}-linux-x64/bin/dorado")

def dorado_bin(wildcards):
    """Declared as a rule input so dorado jobs wait for the download."""
    return DORADO_BIN

def dorado_correct_bin(wildcards):
    """The dorado release used by dorado correct (see dorado_bin)."""
    return DORADO_CORRECT_BIN

# ============================================================================
#  Adaptive resources
# ============================================================================
# Two problems these solve:
#   1. Fixed budgets tuned for 40 Mb fungal genomes are wrong for a 240 Mb
#      oomycete with 100+ GB of reads.
#   2. A job killed by the OOM reaper should come back with MORE memory,
#      not the same amount again.
#
# `input.size_mb` is the on-disk size of the rule's inputs, so memory tracks
# the actual data. `attempt` starts at 1 and increments on each retry, so a
# killed job doubles its request. Set `retries:` in the profile to enable.
#
# CAVEAT: for gzipped inputs, size_mb is the COMPRESSED size. The factors
# below already account for roughly 3x expansion on .gz reads.

CPU_MEM_CAP = 1_500_000   # zen5x has 2.3 TB; stay well under
MAX_RUNTIME = 10080       # 7 days, BioCloud's ceiling

def scaled_mem(factor, floor_mb, cap_mb=CPU_MEM_CAP):
    """mem_mb = max(floor, input_size * factor), doubling on each retry."""
    def _f(wildcards, input, attempt):
        try:
            base = max(floor_mb, int(input.size_mb * factor))
        except (AttributeError, TypeError):
            base = floor_mb
        return int(min(cap_mb, base * (2 ** (attempt - 1))))
    return _f

def scaled_time(factor, floor_min, cap_min=MAX_RUNTIME):
    """runtime in minutes, growing 1.5x on each retry (walltime kills too)."""
    def _f(wildcards, input, attempt):
        try:
            base = max(floor_min, int(input.size_mb * factor))
        except (AttributeError, TypeError):
            base = floor_min
        return int(min(cap_min, base * (1.5 ** (attempt - 1))))
    return _f

# ============================================================================
#  Resources (fixed floors; see scaled_mem/scaled_time above)
#  runtime is an INTEGER NUMBER OF MINUTES (Snakemake >=8).
#  Partitions are NOT set: BioCloud assigns them from the mem-per-CPU ratio.
# ============================================================================
resources = {
    "hifiasm":          {"mem_mb": 30000,  "runtime": 440},
    "flye":             {"mem_mb": 30000,  "runtime": 440},
    "busco":            {"mem_mb": 14000,  "runtime": 880},  # was 10000; peaked at 9950 (99.5%) on a large test sample
    "rasusa":           {"mem_mb": 5000,   "runtime": 400},
    "chopper":          {"mem_mb": 5000,   "runtime": 400},
    "fga":              {"mem_mb": 2000,   "runtime": 600},  # awk/python over one assembly; peaked at ~180 MB
    "porechop_api":     {"mem_mb": 100000, "runtime": 6000},
    "dorado_basecall":  {"mem_mb": 100000, "runtime": MAX_RUNTIME},
    "seqkit":           {"mem_mb": 10000,  "runtime": 6000},
    "dorado_align":     {"mem_mb": 75000,  "runtime": MAX_RUNTIME},
    "dorado_polish":    {"mem_mb": 100000, "runtime": MAX_RUNTIME},
    "tidk":             {"mem_mb": 2000,   "runtime": 120},  # peaked at ~420 MB (explore)
    # annotation, BAGS (11_annotation_bags.smk)
    "geneml":           {"mem_mb": 48000,  "runtime": 360},
    "antismash":        {"mem_mb": 64000,  "runtime": 360},
    # phylogeny (0_4_ncbi_genus_representatives.smk, 10_phylogeny.smk)
    "ncbi_datasets":    {"mem_mb": 8000,   "runtime": 2880},  # a few thousand genomes, ~100 GB
    "ufcg_profile":     {"mem_mb": 16000,  "runtime": 240},   # per genome
    "ufcg_align":       {"mem_mb": 64000,  "runtime": 2880},
    "fasttree":         {"mem_mb": 64000,  "runtime": 2880},
}

# sbatch rejects a job asking for more than the cluster's walltime ceiling
# ("Requested time limit is invalid") before it ever runs, so fail here.
for _rule, _res in resources.items():
    if _res["runtime"] > MAX_RUNTIME:
        raise ValueError(f"resources['{_rule}']['runtime'] = {_res['runtime']} min "
                         f"exceeds MAX_RUNTIME ({MAX_RUNTIME} min)")

# GPU request for BioCloud's single A10 node (bio-node10). Only basecalling
# asks for it by default: that node is small and its queue is long.
GPU_GRES = "gpu:a10:1"

# dorado correct runs on CPU only. Older configs still name a device.
if config["dorado_correct"].get("inference_device", "cpu") != "cpu":
    logger.warning("dorado_correct.inference_device is ignored: read "
                   "correction always runs on CPU (see README.md).")

# Releases after 0.8.3 need extra flags to behave like it (README.md, "Why
# read correction uses dorado 0.8.3"):
# from 0.9.5, the overlap defaults changed (--mid-occ-frac 0.05,
# --min-chain-score 2500) and drop reads in long repeats, so they are set
# back; and inference puts batches in CUDA pinned memory, which aborts on CPU
# ("No CUDA GPUs are available", dorado issue #1481), so it runs with
# --legacy-windowing, at about 8x 0.8.3's runtime. 0.8.3 has none of these
# flags.
# With dorado_correct.path, version must still name that binary's release.
def _version_tuple(v):
    try:
        return tuple(int(x) for x in str(v).split("."))
    except ValueError:
        raise WorkflowError(f"dorado_correct.version '{v}' is not x.y.z")
_dcv = _version_tuple(DORADO_CORRECT_VERSION)
CORRECT_OVERLAP_ARGS = ("--mid-occ-frac 0.0002 --min-chain-score 4000"
                        if _dcv >= (0, 9, 5) else "")
CORRECT_INFER_ARGS = "--legacy-windowing" if _dcv >= (0, 9, 5) else ""
CORRECT_INFER_TIME = 0.2 if _dcv >= (0, 9, 5) else 0.05

# Polishing runs on CPU by default too (config `dorado_polish.device`).
# dorado's CPU path runs one torch thread per inference worker, so on CPU it
# gets a whole node's worth of workers instead of the GPU default of 2.
POLISH_DEVICE = config.get("dorado_polish", {}).get("device", "cpu")
POLISH_GRES = "" if POLISH_DEVICE == "cpu" else GPU_GRES
POLISH_THREADS = 64 if POLISH_DEVICE == "cpu" else 16

# dorado correct's inference is split into this many jobs per sample.
CORRECT_CHUNKS = int(config["dorado_correct"].get("chunks", 16))
if CORRECT_CHUNKS < 1:
    raise WorkflowError("dorado_correct.chunks must be at least 1")

# Size of each inference job (README.md, "Configuring a run"). On CPU, dorado
# 2.2.0 kept about one core busy whatever --threads said, so many small jobs
# (--batch-size 32, 2 CPUs, a fixed memory) waste fewer CPUs.
# 0 keeps the old sizing: dorado's own batch size, 64 CPUs, 14x the input.
CORRECT_BATCH = int(config["dorado_correct"].get("batch_size", 0))
CORRECT_INFER_THREADS = int(config["dorado_correct"].get("inference_threads", 64))
CORRECT_INFER_MEM_GB = float(config["dorado_correct"].get("inference_mem_gb", 0))
if CORRECT_BATCH < 0 or CORRECT_INFER_MEM_GB < 0 or CORRECT_INFER_THREADS < 1:
    raise WorkflowError("dorado_correct: batch_size and inference_mem_gb must "
                        "be >= 0, inference_threads >= 1")
if CORRECT_BATCH:
    CORRECT_INFER_ARGS = f"{CORRECT_INFER_ARGS} --batch-size {CORRECT_BATCH}".strip()
# The runtime factor above was measured with 16 jobs of 64 threads. Each job's
# walltime grows with its share of the reads per thread, in case dorado does
# use every thread it gets: 128 jobs of 2 threads get 4x. Never less than 1x.
CORRECT_INFER_TIME *= max(1.0, (16 * 64) / (CORRECT_CHUNKS * CORRECT_INFER_THREADS))

include: "workflow/rules/0_0_get_dorado.smk"
include: "workflow/rules/0_1_basecall.smk"
include: "workflow/rules/0_2_bam_to_fastq.smk"
include: "workflow/rules/0_3_decompress.smk"
include: "workflow/rules/0_4_ncbi_genus_representatives.smk"
include: "workflow/rules/0_5_download_sra.smk"
include: "workflow/rules/1_porechop_api.smk"
include: "workflow/rules/2_chopper.smk"
include: "workflow/rules/2_chopper_Flye_mitochondria.smk"
include: "workflow/rules/2_flye.smk"
include: "workflow/rules/2_rasusa.smk"
include: "workflow/rules/3_dorado_correct.smk"
include: "workflow/rules/3_seqtk_fasta_to_fastq.smk"
include: "workflow/rules/3_2_length_filter_corrected.smk"
include: "workflow/rules/5_hifiasm.smk"
include: "workflow/rules/5_1_telomere_motif.smk"
include: "workflow/rules/6_0_fga_to_fa.smk"
include: "workflow/rules/6_00_lowest_contig_count.smk"
include: "workflow/rules/6_01_highest_busco.smk"
include: "workflow/rules/6_02_most_t2t.smk"
include: "workflow/rules/6_05_polish_once.smk"
include: "workflow/rules/6_1_dorado_align.smk"
include: "workflow/rules/6_3_dorado_polish.smk"
include: "workflow/rules/7_BUSCO.smk"
include: "workflow/rules/7_getorganelle_database.smk"
include: "workflow/rules/7_getorganelle.smk"
include: "workflow/rules/8_contamination_tiara.smk"
include: "workflow/rules/9_stats.smk"
include: "workflow/rules/9_1_telomere_report.smk"
include: "workflow/rules/9_2_report.smk"
include: "workflow/rules/10_phylogeny.smk"
include: "workflow/rules/11_annotation_bags.smk"

# ============================================================================
#  Targets -- built per sample according to its entry point
# ============================================================================
EXAMPLE_DATA = os.path.join(workflow.basedir, "example_data")

def only_example_data():
    """True when every configured sample is bundled example_data/ -- fake
    reads, nothing worth placing in a tree."""
    return all(s["path"].startswith(EXAMPLE_DATA + os.sep) for s in SAMPLES.values())

def wants_phylogeny():
    """One tree over ALL samples' final assemblies + one NCBI genome per genus
    (see 10_phylogeny.smk). Global, not per sample. Skipped automatically for
    an example-data-only run, which would otherwise start the ~100 GB NCBI
    download just to place fake assemblies."""
    return (bool(config.get("phylogeny", {}).get("enabled", False))
            and not only_example_data())

def wants_report(name):
    """results/{name}/report.html is built for new runs only. Its read and
    grid-BUSCO tallies read temp() files (9_2_report.smk); on a run that
    has deleted them, asking for the report would rebuild them, and that
    can mean re-running hifiasm for every grid cell. So: keep a report that
    exists; make one for a sample that hasn't started (no results/ folder,
    no hifiasm run yet), or whose temp inputs are kept or still to come."""
    if not REPORT_ON:
        return False
    if os.path.exists(f"results/{name}/report.html"):
        return True
    if not os.path.isdir(f"results/{name}") and not glob.glob(f"data/hifiasm/{name}_q[0-9]*"):
        return True
    w = SimpleNamespace(input=name)
    reads = [(f"data/report/{name}/reads.tsv.gz", get_trimmed_fastq(w))]
    if wants_dorado_correct(name):
        reads.append((f"data/report/{name}/corrected.tsv.gz", report_corrected_reads(w)))
    reads_ok = all(os.path.exists(kept) or os.path.exists(temp_) for kept, temp_ in reads)
    # The grid's BUSCO folders are deleted once highest_busco has picked.
    busco_ok = (os.path.exists(f"data/report/{name}/busco_grid.tsv")
                or not os.path.exists(f"logs/select/{name}_highest_busco.log")
                or all(os.path.isdir(d) for d in busco_grid_candidates(w)))
    return reads_ok and busco_ok

def wants_corrected_reads(name):
    """results/{name}/corrected_reads.fasta.gz, the dorado-corrected reads
    every grid cell is cut from. Its input data/dorado/{name}.fasta is
    temp(), and asking for it once deleted re-runs dorado correct and
    everything after it. So: new runs only -- the file is kept already,
    its input is still there, or this sample's dorado correct hasn't
    finished (no corrected FASTQ, corrected-read stats or read_stats.tsv)."""
    if not wants_dorado_correct(name):
        return False
    return (os.path.exists(f"results/{name}/corrected_reads.fasta.gz")
            or os.path.exists(f"data/dorado/{name}.fasta")
            or not (os.path.exists(f"data/read_stats/{name}_dorado_out.tsv")
                    or os.path.exists(f"results/{name}/read_stats.tsv")
                    or os.path.exists(f"data/seqtk/fasta_to_fastq/{name}.fastq")))

def final_targets():
    t = []
    for n in SAMPLES:
        for sel in SELECTORS:
            # Final assembly: polished where possible, otherwise the best raw one
            if can_polish(n):
                t.append(f"data/dorado_polish/{n}_{sel}.fasta")
            else:
                t.append(f"data/contig/{n}_{sel}_file.fa")
            t.append(f"data/busco/{n}_{sel}/BUSCO")
            if can_polish(n):
                # BUSCO on the same assembly before polishing, for comparison
                t.append(f"data/busco_unpolished/{n}_{sel}/BUSCO")
            t.append(f"results/{n}/{sel}/summary.txt")
            t.append(f"results/{n}/{sel}/{n}_{sel}_final.fasta")
            if TELOMERE_ON:
                t.append(f"results/{n}/{sel}/telomeres.tsv")
            if CONTAMINATION_ON:
                t.append(f"results/{n}/{sel}/contamination/tiara.tsv")
        if wants_organelle(n):
            t.append(f"data/getorganelle/{n}/Mitochondria")
        if wants_report(n):
            t.append(f"results/{n}/report.html")
        if wants_corrected_reads(n):
            t.append(f"results/{n}/corrected_reads.fasta.gz")
    if wants_phylogeny():
        t.append("results/phylogeny/genus_tree.nwk")
    if config.get("bags", {}).get("enabled", False):
        # geneML genes, antiSMASH BGCs and protein BUSCO for every final
        # assembly, collected in one table (11_annotation_bags.smk).
        t.append("results/annotation_summary.tsv")
    return t

rule all:
    input:
        final_targets()