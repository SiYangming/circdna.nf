process FLYE_REMAP_QC {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "quay.io/biocontainers/python:3.12.12"

    input:
    tuple val(meta), path(assembly_info), path(circ_ids), path(circ_fasta), path(raw_bed), path(collapsed_bed)

    output:
    tuple val(meta), path("*.remap_qc.tsv"), emit: qc
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    flye_remap_qc.py \\
        --assembly-info ${assembly_info} \\
        --circ-ids ${circ_ids} \\
        --circ-fasta ${circ_fasta} \\
        --raw-bed ${raw_bed} \\
        --collapsed-bed ${collapsed_bed} \\
        --min-mapq ${params.remap_min_mapq} \\
        --sample ${meta.id} \\
        --out ${prefix}.remap_qc.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        flye_remap_qc: 1.0.0
        python: \$(python --version 2>&1 | sed 's/^.* //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo -e "sample\\tstatus" > ${prefix}.remap_qc.tsv
    echo -e "${meta.id}\\tstub" >> ${prefix}.remap_qc.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        flye_remap_qc: 1.0.0
        python: "stub"
    END_VERSIONS
    """
}
