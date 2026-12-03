# ============================================================================
#  Fetch the dorado binary
# ============================================================================
# Dorado is not on conda, so it used to be a manual install with an absolute
# path hardcoded in config.yaml. This rule fetches a pinned version instead,
# so a fresh clone of the pipeline is self-contained.
#
# Two releases can be fetched: dorado.version for basecalling, alignment and
# polishing, and dorado_correct.version for read correction (see README.md,
# "Why read correction uses dorado 0.8.3").
#
# To use a dorado you installed yourself, set an absolute path in config:
#     dorado:
#       path: /my/own/dorado/bin/dorado
# (or dorado_correct.path) and this rule never runs for it.

rule get_dorado:
    output:
        binary = protected("resources/dorado-{version}-linux-x64/bin/dorado")
    params:
        url = lambda w: ("https://cdn.oxfordnanoportal.com/software/analysis/"
                         f"dorado-{w.version}-linux-x64.tar.gz"),
        outdir = "resources",
        tarball = lambda w: f"resources/dorado-{w.version}-linux-x64.tar.gz",
    threads:
        2
    resources:
        # ~3.5 GB download, ~8 GB unpacked
        mem_mb = 4000,
        runtime = 120,
        disk_mb = 20000,
    log:
        "logs/get_dorado_{version}.log"
    shell:
        """
        mkdir -p {params.outdir}
        echo "Fetching {params.url}" > {log}
        curl -fsSL --retry 3 --retry-delay 10 "{params.url}" -o "{params.tarball}" 2>> {log}
        tar -xzf "{params.tarball}" -C "{params.outdir}" 2>> {log}
        rm -f "{params.tarball}"
        chmod +x "{output.binary}"
        "{output.binary}" --version >> {log} 2>&1
        """