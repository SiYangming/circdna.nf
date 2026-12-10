process CRESIL_ANNOTATE {
    tag "$meta.id"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/cresil:1.2.0--hdfd78af_0' :
        'quay.io/bioinfortools/cresil:1.2.1' }"

    input:
    tuple val(meta), path(identify_table)
    tuple val(meta2), path(rmsk_bed)
    tuple val(meta3), path(cpg_bed)
    tuple val(meta4), path(gene_bed)

    output:
    tuple val(meta), path("*_gene.annotate.txt"), emit: gene_annot
    tuple val(meta), path("*_CpG.annotate.txt"), emit: cpg_annot
    tuple val(meta), path("*_repeat.annotate.txt"), emit: repeat_annot
    tuple val(meta), path("*_variant.annotate.txt"), emit: variant_annot
    tuple val(meta), path("cresil_gAnnotation"), optional: true, emit: annotate_dir
    tuple val("${task.process}"), val('cresil'), eval("cresil --version | sed 's/cresil //'"), topic: versions, emit: versions_cresil

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def rmsk_arg = rmsk_bed && rmsk_bed.exists() ? "-rp ${rmsk_bed}" : ''
    def cpg_arg = cpg_bed && cpg_bed.exists() ? "-cg ${cpg_bed}" : ''
    def gene_arg = gene_bed && gene_bed.exists() ? "-gb ${gene_bed}" : ''

    """
    # Identify may emit a comment-only placeholder when CRESIL finds no
    # eccDNA; annotate expects a tabular identify table, so emit empty files.
    if [ ! -s "${identify_table}" ] || grep -q '^# no eccDNA' "${identify_table}"; then
        for suffix in gene CpG repeat variant; do
            touch "${prefix}_\${suffix}.annotate.txt"
        done
        exit 0
    fi

    # CSI / empty-abort fixes are baked into cresil:1.2.1, but the image
    # still reads 'consensus_status' when iterating the eccbed table (whose
    # column is named 'eccdna_status'). Patch a writable shadow copy of the
    # package: site-packages is root-owned and not writable when docker runs
    # as the host user.
    CRESIL_PKG=\$(python -c "import cresil, os; print(os.path.dirname(cresil.__file__))")
    mkdir -p cresil_shadow
    cp -r "\$CRESIL_PKG" cresil_shadow/
    sed -i "s|^            eccdna_status = value\\['consensus_status'\\]\$|            eccdna_status = value['eccdna_status']|" cresil_shadow/cresil/cli/annotate.py
    export PYTHONPATH="\$PWD/cresil_shadow:\${PYTHONPATH:-}"

    cresil annotate \\
        -t ${task.cpus} \\
        -identify ${identify_table} \\
        ${rmsk_arg} \\
        ${cpg_arg} \\
        ${gene_arg} \\
        $args

    for f in cresil_gAnnotation/*.txt; do
        basename="\$(basename "\$f")"
        case "\$basename" in
            *gene*) cp "\$f" "${prefix}_gene.annotate.txt" ;;
            *CpG*) cp "\$f" "${prefix}_CpG.annotate.txt" ;;
            *repeat*) cp "\$f" "${prefix}_repeat.annotate.txt" ;;
            *variant*) cp "\$f" "${prefix}_variant.annotate.txt" ;;
        esac
    done

    # Ensure all four annotation files exist: CRESIL skips categories that
    # have no hits, but downstream modules expect the files.
    for suffix in gene CpG repeat variant; do
        [ -f "${prefix}_\${suffix}.annotate.txt" ] || touch "${prefix}_\${suffix}.annotate.txt"
    done
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_gene.annotate.txt
    touch ${prefix}_CpG.annotate.txt
    touch ${prefix}_repeat.annotate.txt
    touch ${prefix}_variant.annotate.txt
    """
}
