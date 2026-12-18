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
    # v2: clu_prepare.py best-length integer search (150bp) — fixes empty output
    # v3: Biopython>=1.8x 截断带质量注释的 SeqRecord 前需清空 letter_annotations，复制脚本就地打补丁
    cp /opt/eccsplorer_slim/bin/clu_prepare.py ./clu_prepare_local.py
    sed -i 's/rec1.seq = rec1.seq\\[0:best_len\\]/rec1.letter_annotations.clear(); rec1.seq = rec1.seq[0:best_len]/; s/rec2.seq = rec2.seq\\[0:best_len\\]/rec2.letter_annotations.clear(); rec2.seq = rec2.seq[0:best_len]/' clu_prepare_local.py
    python3 ./clu_prepare_local.py \\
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
