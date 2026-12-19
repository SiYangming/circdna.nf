process AMPLICONSUITE {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'quay.io/biocontainers/ampliconsuite:1.6.2--pyh109da93_0' :
        'quay.io/biocontainers/ampliconsuite:1.6.2--pyh109da93_0' }"

    input:
    tuple val(meta), path(bam)
    path(mosek_license_dir)
    path(aa_data_repo)

    output:
    path "*.bed"                    , emit: bed
    path "*.cns"                    , emit: cns, optional: true
    path "*.cnr.gz"                 , emit: cnr, optional: true
    path "*.log"                    , emit: log
    path "*run_metadata.json"       , emit: run_metadata_json
    path "*sample_metadata.json"    , emit: sample_metadata_json
    path "*timing_log.txt"          , emit: timing_log
    path "*.input"                  , emit: ac_input, optional: true
    path "*logs.txt"                , emit: logs, optional: true
    path "*cycles.txt"              , emit: cycles, optional: true
    path "*graph.txt"               , emit: graph, optional: true
    path "*"
    path "versions.yml"             , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def _cngain = params.aa_cngain ?: ""
    def ref = params.reference_build ?: ""
    """
    export AA_DATA_REPO=\$(echo $aa_data_repo)
    export MOSEKLM_LICENSE_FILE=\$(echo $mosek_license_dir)
    export AS_NO_REPO_CHECK=1
    # Define Variables AA_SRC and AC_SRC
    export AA_SRC=\$(dirname \$(python -c "import ampliconarchitectlib; print(ampliconarchitectlib.__file__)"))
    export AC_SRC=\$(dirname \$(which amplicon_classifier.py))
    REF=${params.reference_build}
    export AA_CUSTOM_REFS=${params.reference_build}

    # 大 contig（>512Mb，如 Tragopogon）无法建 .bai；预先建 CSI（patch 脚本会让 AmpliconSuite 接受 .csi）
    if [ ! -f ${bam}.bai ] && [ ! -f ${bam}.csi ]; then
        samtools index -@ $task.cpus -c ${bam}
    fi

    # 允许自定义参考（非 hg19/GRCh37/GRCh38/mm10，例如植物基因组）：在任务目录里给 AmpliconSuite-pipeline 打补丁后运行
    python3 ${projectDir}/bin/patch_aa_custom_ref.py --ref ${params.reference_build}
    export AA_SRC=\$(cat aa_src_override.txt)
    export AC_SRC=\$(cat ac_src_override.txt)

    python3 ./AmpliconSuite-pipeline.py \\
        $args \\
        -s $prefix \\
        -t $task.cpus \\
        --bam $bam \\
        --ref $ref \\
        --run_AA --run_AC \\
        $args

    # Move Files to base work directory
    find ${prefix}_cnvkit_output/ -type f -print0 | xargs -0 mv -t ./
    find ${prefix}_AA_results/ -type f -print0 | xargs -0 mv -t ./
    find ${prefix}_classification/ -type f -print0 | xargs -0 mv -t ./

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        AmpliconSuite-pipeline.py: \$(AmpliconSuite-pipeline.py --version | sed 's/AmpliconSuite-pipeline version //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    export AA_DATA_REPO=\$(echo $aa_data_repo)
    export MOSEKLM_LICENSE_FILE=\$(echo $mosek_license_dir)
    # Define Variables AA_SRC and AC_SRC
    export AA_SRC=\$(dirname \$(python -c "import ampliconarchitectlib; print(ampliconarchitectlib.__file__)"))
    export AC_SRC=\$(dirname \$(which amplicon_classifier.py))
    REF=${params.reference_build}

    touch "${prefix}_CNV_SEEDS.bed"
    touch "${prefix}.log"
    touch "${prefix}.run_metadata.json"
    touch "${prefix}.sample_metadata.json"
    touch "${prefix}.timing_log.txt"
    touch "${prefix}_summary.txt"

    AmpliconSuite-pipeline.py --help

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        AmpliconSuite-pipeline.py: \$(AmpliconSuite-pipeline.py --version | sed 's/AmpliconSuite-pipeline version //')
    END_VERSIONS
    """
}
