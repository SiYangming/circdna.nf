process ECCSPLORER_CLU_PREPARE {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/eccsplorer_slim:1.0.0--0' :
        'quay.io/bioinfortools/eccsplorer_slim:1.0.0' }"

    input:
    tuple val(meta), path(r1), path(r2)
    tuple val(meta2), path(c1), path(c2)
    val(taxon)

    output:
    tuple val(meta), path("${prefix}_REPEATEXPLORER_READY.fa"), emit: ready_fa
    path "versions.yml"                                       , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    # v4: bin/clu_prepare_fast.py — 与容器内 clu_prepare.py 语义一致（最优读长 + 可选子采样 + TR/CO 交错 FASTA），
    #     但逐行解析 gzip 而不用 Bio.SeqIO（后者在多 GB fastq 上要跑数小时）；同时规避 Biopython letter_annotations 报错
    clu_prepare_fast.py \\
        --r1 ${r1} \\
        --r2 ${r2} \\
        --c1 ${c1} \\
        --c2 ${c2} \\
        --pre_a TR \\
        --pre_b CO \\
        --out ${prefix}_REPEATEXPLORER_READY.fa \\
        $args

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        eccsplorer_slim: 1.0.0
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_REPEATEXPLORER_READY.fa

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        eccsplorer_slim: 1.0.0
    END_VERSIONS
    """
}
