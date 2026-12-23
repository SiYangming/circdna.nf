process FIND_CIRC_ANCHORS {
    tag "$meta.id"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/find_circ%3A1.2--hdfd78af_0':
        'quay.io/biocontainers/find_circ:1.2--hdfd78af_0' }"

    input:
    tuple val(meta), path(bam)
    path unmapped2anchors_script

    output:
    tuple val(meta), path("${prefix}_anchors.qfa.gz"), path("${prefix}.seqmap.tsv"), emit: anchors
    path "versions.yml"                                                              , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    // Container ships stock unmapped2anchors.py on PATH ahead of project bin/;
    // use the explicitly staged SAM-safe override. Full read seq → seqmap TSV
    // so QNAME stays short (prefix_A__MAP), not length-limited by SAM.
    def VERSION = '1.2-planteccdnadb'
    """
    python ${unmapped2anchors_script} \\
        --threads ${task.cpus} \\
        --seqmap ${prefix}.seqmap.tsv \\
        $args \\
        $bam \\
        | gzip > ${prefix}_anchors.qfa.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        find_circ: $VERSION
        unmapped2anchors: planteccdnadb-seqmap
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    def VERSION = '1.2'
    """
    echo '' | gzip > ${prefix}_anchors.qfa.gz
    touch ${prefix}.seqmap.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        find_circ: $VERSION
    END_VERSIONS
    """
}
