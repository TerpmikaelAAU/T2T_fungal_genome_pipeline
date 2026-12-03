# dorado correct outputs FASTA (no quality scores); hifiasm --ont wants
# FASTQ. Only reached when dorado_correct is enabled for this sample -- see
# wants_dorado_correct()/get_assembly_input() -- padding every base with a
# fake '#' (Q2) quality score, as v1.0.0 did. hifiasm 0.24.0's ONT correction
# reads these qualities, so the padding changes the assembly. Keep '#' only
# with hifiasm 0.24.0: 0.25.0 drops every read below --sc-cut (default Q10)
# and crashes on the empty input. Runs once per sample; the min_len sweep
# happens afterward in 3_2_length_filter_corrected.smk.
rule seqtk_fasta_to_fastq:
    input:
        a = "data/dorado/{input}.fasta"
    output:
        a = temp("data/seqtk/fasta_to_fastq/{input}.fastq")
    # seqtk seq is single-threaded and streams. The 16 GB is page cache for
    # the large FASTQ it writes (see correct_merge).
    threads:
        1
    resources:
        mem_mb=scaled_mem(0, 16000),
        runtime=resources["seqkit"]["runtime"]
    container:
        "docker://quay.io/biocontainers/seqtk:1.5--h577a1d6_1"
    conda:
        "../envs/seqtk.yml"
    shell:
        """
        seqtk seq -F '#' {input.a} > {output.a}
        """