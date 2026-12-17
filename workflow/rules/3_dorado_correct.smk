# ============================================================================
#  dorado correct (0.8.3 by default), on CPU, with the inference split into chunks
# ============================================================================
# Correction uses its own dorado release (dorado_correct.version, 0.8.3; see
# README.md, "Why read correction uses dorado 0.8.3"). 0.8.3 has --to-paf and
# --from-paf but not --compute-num-blocks or --run-block-id, so:
#
#   correct_overlap   : one job: all-vs-all overlaps for every read, streamed
#                       into dorado_correct.chunks PAFs by the read being
#                       corrected (column 6), each sorted on column 6. 0.8.3's
#                       --from-paf starts a new pile whenever column 6
#                       changes, so a read's overlaps must be contiguous.
#                       Peak disk is about the full PAF plus one sorted chunk.
#   correct_inference : one job per chunk: --from-paf on CPU.
#   correct_merge     : concatenates the chunks; stops on a read name that
#                       two chunks both corrected.
#
# Runs ONCE per sample, on dorado_correct's own fixed (min_q, min_len)
# cutoff (see get_dorado_correct_input in Snakefile) -- not per assembly
# grid cell. The assembly grid's min_len sweep is applied AFTER this, on the
# corrected output (see 3_2_length_filter_corrected.smk).

rule correct_overlap:
    input:
        dorado = dorado_correct_bin,
        a = get_dorado_correct_input,
    output:
        a = temp(expand("data/dorado/{{input}}/chunk_{block}.paf",
                        block=range(CORRECT_CHUNKS)))
    params:
        dir = lambda w: f"data/dorado/{w.input}",
        n = CORRECT_CHUNKS,
        extra = CORRECT_OVERLAP_ARGS,
    threads:
        64
    # Peaked at ~10x the input FASTQ (12.5 GB in, 129 GB, 1.5 h at --index-size
    # 2G). Only the main process may retry: the SLURM jobstep otherwise also
    # honours `retries`, restarting the job inside its own allocation with a
    # doubled mem_mb SLURM never granted.
    retries:
        0 if workflow.remote_exec else 2
    resources:
        mem_mb = scaled_mem(14, 64000),
        runtime = scaled_time(0.08, 720),
    log:
        "logs/correct_overlap/{input}.log"
    shell:
        r"""
        raw={params.dir}/raw
        rm -rf "$raw" && mkdir -p "$raw"
        "{input.dorado}" correct {input.a} \
            -i {config[dorado_correct][index_size]} \
            --to-paf {params.extra} \
            --device cpu \
            --threads {threads} 2> {log} \
          | awk -F'\t' -v n={params.n} -v d="$raw" '
              !($6 in c) {{ c[$6] = k++ % n }}
              {{ print > (d "/" c[$6] ".paf") }}'
        if grep -q '\[error\]' {log}; then exit 1; fi
        for i in $(seq 0 $(({params.n} - 1))); do
            touch "$raw/$i.paf"
            LC_ALL=C sort -s -t$'\t' -k6,6 -T "$raw" -S 8G "$raw/$i.paf" \
                > {params.dir}/chunk_$i.paf
            rm -f "$raw/$i.paf"
        done
        rmdir "$raw"
        """


rule correct_inference:
    input:
        dorado = dorado_correct_bin,
        a   = get_dorado_correct_input,
        paf = "data/dorado/{input}/chunk_{block}.paf",
    output:
        a = temp("data/dorado/{input}/chunk_{block}.fasta")
    threads:
        CORRECT_INFER_THREADS
    # 0.8.3, 1/16 of a 12.5 GB input: 95-172 GB, 40-105 min each at 64
    # threads. Releases >= 0.9.5 run --legacy-windowing, ~8x slower.
    # inference_mem_gb > 0 fixes the memory instead (still doubled on retry).
    retries:
        0 if workflow.remote_exec else 2
    params:
        extra = CORRECT_INFER_ARGS,
    resources:
        mem_mb = (scaled_mem(0, int(CORRECT_INFER_MEM_GB * 1024))
                  if CORRECT_INFER_MEM_GB else scaled_mem(14, 64000)),
        runtime = scaled_time(CORRECT_INFER_TIME, 480),
    log:
        "logs/correct_inference/{input}_chunk{block}.log"
    shell:
        r"""
        if [ ! -s {input.paf} ]; then
            echo "chunk {wildcards.block}: no overlaps, nothing to correct" > {log}
            : > {output.a}
            exit 0
        fi
        # Each chunk reads through its own symlink, so the .fai index files
        # the jobs write next to their input don't collide.
        reads=data/dorado/{wildcards.input}/reads_{wildcards.block}.fastq
        ln -sf "$(realpath {input.a})" "$reads"
        trap 'rm -f "$reads" "$reads.fai"' EXIT
        "{input.dorado}" correct "$reads" \
            --from-paf {input.paf} {params.extra} \
            --device cpu \
            --threads {threads} > {output.a} 2> {log}
        if grep -q '\[error\]' {log}; then exit 1; fi
        """


rule correct_merge:
    input:
        expand("data/dorado/{{input}}/chunk_{block}.fasta",
               block=range(CORRECT_CHUNKS))
    output:
        a = temp("data/dorado/{input}.fasta")
    # Without this, data/dorado/<sample>/chunk_0.fasta would also match here.
    wildcard_constraints:
        input = r"[^/]+"
    # A plain cat, but writing a large FASTA under a small cgroup memory
    # limit likely stalls on page-cache writeback: ~6 GB of blocks timed out at
    # 60 min twice with 5 GB. Same 16 GB floor as rule chopper.
    threads:
        2
    resources:
        mem_mb = scaled_mem(0, 16000),
        runtime = scaled_time(0, 240),
    shell:
        r"""
        dup=$({{ grep -h '^>' {input} || true; }} | sort | uniq -d | wc -l)
        if [ "$dup" -gt 0 ]; then
            echo "$dup read names were corrected in more than one chunk" >&2
            exit 1
        fi
        cat {input} > {output.a}
        """

# Keeps the corrected reads (gzipped, unfiltered) as a result; everything
# else on this path is temp(). Asked for by final_targets() only via
# wants_corrected_reads() in the Snakefile.
rule keep_corrected_reads:
    input:
        a = "data/dorado/{input}.fasta"
    output:
        a = "results/{input}/corrected_reads.fasta.gz"
    # Streams the same ~6 GB FASTA; same sizing as correct_merge.
    threads:
        4
    resources:
        mem_mb = scaled_mem(0, 16000),
        runtime = scaled_time(0, 240),
    container:
        "docker://quay.io/biocontainers/seqkit:2.14.0--hb192632_0"
    conda:
        "../envs/seqkit.yml"
    shell:
        """
        seqkit seq -w 0 -j {threads} {input.a} -o {output.a}
        """
