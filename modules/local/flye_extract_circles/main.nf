process FLYE_EXTRACT_CIRCLES {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/seqkit:2.9.0--h9ee0642_0' :
        'quay.io/biocontainers/seqkit:2.9.0--h9ee0642_0' }"

    input:
    tuple val(meta), path(assembly), path(assembly_info)

    output:
    tuple val(meta), path("*.flye_circ.fasta"), emit: fasta
    tuple val(meta), path("*.circ_ids.txt"), emit: ids
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    awk -F '\\t' '!/^#/ && \$4 == "Y" { print \$1 }' ${assembly_info} > ${prefix}.circ_ids.txt

    if [[ -s ${prefix}.circ_ids.txt ]]; then
        seqkit grep \\
            --threads ${task.cpus} \\
            -f ${prefix}.circ_ids.txt \\
            ${assembly} > ${prefix}.flye_circ.fasta

        seqkit seq --name --only-id ${prefix}.flye_circ.fasta | sort > ${prefix}.observed_ids.sorted.txt
        sort ${prefix}.circ_ids.txt > ${prefix}.expected_ids.sorted.txt
        if ! cmp -s ${prefix}.expected_ids.sorted.txt ${prefix}.observed_ids.sorted.txt; then
            echo "Flye circular contig extraction does not match circ.=Y IDs" >&2
            diff -u ${prefix}.expected_ids.sorted.txt ${prefix}.observed_ids.sorted.txt >&2
            exit 1
        fi
        rm -f ${prefix}.observed_ids.sorted.txt ${prefix}.expected_ids.sorted.txt
    else
        : > ${prefix}.flye_circ.fasta
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        flye_extract_circles: 1.0.0
        seqkit: \$(seqkit version | sed 's/^.*v//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    : > ${prefix}.circ_ids.txt
    : > ${prefix}.flye_circ.fasta

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        flye_extract_circles: 1.0.0
        seqkit: "stub"
    END_VERSIONS
    """
}
