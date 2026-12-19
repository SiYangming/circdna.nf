process ECCSPLORER_NORMALIZE {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/eccsplorer_slim:1.0.0--0' :
        'quay.io/bioinfortools/eccsplorer_slim:1.0.0' }"

    input:
    tuple val(meta), path(coverage_csv)
    path(stats)

    output:
    tuple val(meta), path("${prefix}_normalized.csv"), emit: normalized
    path "versions.yml"                               , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def pair = meta.pair ?: ''
    """
    # 逐碱基 coverage profile -> 每候选区域一行（9 列，对齐 normalize.R region 模式）
    eccsplorer_normalize_input.py \\
        --coverage ${coverage_csv} \\
        --stats ${stats} \\
        --sample-id ${meta.id} \\
        --pair "${pair}" \\
        --out combined_region_coverage.tsv \\
        --mapped-bases-out mapped_bases.txt
    mb=\$(cat mapped_bases.txt)

    # v2: mapped bases 来自 samtools stats（TR[,CO] 真实 mapped bases）
    normalize.R \\
        --coverage combined_region_coverage.tsv \\
        --mapped_bases "\${mb}" \\
        --output ${prefix}_normalized.csv \\
        --mode region \\
        $args

    echo "'${task.process}':" > versions.yml
    echo "    eccsplorer_slim: 1.0.0" >> versions.yml
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_normalized.csv

    echo "'${task.process}':" > versions.yml
    echo "    eccsplorer_slim: 1.0.0" >> versions.yml
    """
}
