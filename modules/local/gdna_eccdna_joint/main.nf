process GDNA_ECCDNA_JOINT {
    tag "$meta.id"
    label 'process_low'

    container 'python:3.11-slim'

    input:
    tuple val(meta), path(cnv), path(sv), path(mosdepth)
    path(ecc_bed)
    tuple val(meta2), path(fasta)

    output:
    tuple val(meta), path("*.gdna_background_class.tsv") , emit: background_class
    tuple val(meta), path("*.sv_breakpoint_match.tsv")   , emit: sv_match
    tuple val(meta), path("*.microhomology.tsv")         , emit: microhomology
    tuple val(meta), path("*.fold_enrichment.tsv")       , emit: fold_enrichment
    tuple val(meta), path("*.tsv")                       , emit: tables
    path "versions.yml"                                  , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    python3 ${projectDir}/bin/integrate_gdna_eccdna.py \\
        --ecc_bed ${ecc_bed} \\
        --cnv ${cnv} \\
        --sv ${sv} \\
        --mosdepth ${mosdepth} \\
        --fasta ${fasta} \\
        --prefix ${prefix} \\
        $args

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python3: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.gdna_background_class.tsv
    touch ${prefix}.sv_breakpoint_match.tsv
    touch ${prefix}.microhomology.tsv
    touch ${prefix}.fold_enrichment.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python3: 3.11
    END_VERSIONS
    """
}
