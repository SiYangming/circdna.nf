process CIRCLESEEKER {
    tag "$meta.id"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/circleseeker:1.6.1--pyhdfd78af_0' :
        'quay.io/biocontainers/circleseeker:1.6.1--pyhdfd78af_0' }"

    input:
    tuple val(meta), path(reads)
    tuple val(meta2), path(fasta)

    output:
    tuple val(meta), path("${prefix}_eccDNA_summary.csv"), emit: merged
    tuple val(meta), path("${prefix}.circleseeker.bed"),   emit: bed
    tuple val(meta), path("${prefix}_summary.txt"),        emit: summary
    tuple val(meta), path("${prefix}_report.html"),        emit: report
    // v1.1.2 packager standardized output (written to the run output dir)
    tuple val(meta), path("${prefix}_eccDNA_regions.csv"), optional: true, emit: regions
    tuple val(meta), path("${prefix}_eccDNA_reads.csv"),   optional: true, emit: reads
    tuple val(meta), path("${prefix}_eccDNA_all.fasta"),   optional: true, emit: all_fasta
    tuple val(meta), path("UeccDNA"),                       optional: true, emit: uecc_dir
    tuple val(meta), path("MeccDNA"),                       optional: true, emit: mecc_dir
    tuple val(meta), path("CeccDNA"),                       optional: true, emit: cecc_dir
    // native intermediate detailed results copied out of .tmp_work (--keep-tmp)
    tuple val(meta), path("${prefix}_Confirmed_UeccDNA"),  optional: true, emit: confirmed_uecc
    tuple val(meta), path("${prefix}_Confirmed_MeccDNA"),  optional: true, emit: confirmed_mecc
    tuple val(meta), path("${prefix}_Confirmed_CeccDNA"),  optional: true, emit: confirmed_cecc
    tuple val(meta), path("${prefix}_Inferred_eccDNA"),    optional: true, emit: inferred
    tuple val(meta), path("${prefix}_merged_output.csv"),  optional: true, emit: merged_output
    path "versions.yml",                                   emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    # CircleSeeker requires FASTA input (pysam.FastaFile) and detects format
    # by file extension, so decompress gz and convert FASTQ to FASTA first.
    if [[ "${reads}" == *.gz ]]; then
        zcat "${reads}" > reads_input.fastq
        READS_IN="reads_input.fastq"
    else
        READS_IN="${reads}"
    fi
    if [[ "\${READS_IN}" == *.fastq || "\${READS_IN}" == *.fq ]]; then
        awk 'NR%4==1 {print ">" substr(\$0,2)} NR%4==2 {print}' "\${READS_IN}" > reads_input.fasta
        READS_IN="reads_input.fasta"
    fi

    # Reference genome: decompress if gz (CircleSeeker auto-creates .mmi/.fai
    # indexes next to the file, so run it in the writable workdir).
    if [[ "${fasta}" == *.gz ]]; then
        zcat "${fasta}" > reference.fa
        FASTAIN="reference.fa"
    else
        FASTAIN="${fasta}"
    fi

    # --keep-tmp retains .tmp_work so the native intermediate detailed results
    # (Confirmed U/M/C dirs, Inferred dir, unified.csv) can be published below.
    circleseeker \\
        -i \${READS_IN} \\
        -r \${FASTAIN} \\
        -o . \\
        -p ${prefix} \\
        --keep-tmp \\
        -t ${task.cpus} \\
        $args

    # Publish the native intermediate detailed results that CircleSeeker only
    # keeps under .tmp_work. Copy (do not move) so .tmp_work stays intact for
    # debugging/resume. Each class is optional: absent when that class has 0 events.
    if [ -d ".tmp_work/${prefix}_Uecc_C" ]; then
        cp -a ".tmp_work/${prefix}_Uecc_C" "${prefix}_Confirmed_UeccDNA"
    fi
    if [ -d ".tmp_work/${prefix}_Mecc_C" ]; then
        cp -a ".tmp_work/${prefix}_Mecc_C" "${prefix}_Confirmed_MeccDNA"
    fi
    if [ -d ".tmp_work/${prefix}_Cecc_C" ]; then
        cp -a ".tmp_work/${prefix}_Cecc_C" "${prefix}_Confirmed_CeccDNA"
    fi
    if [ -d ".tmp_work/${prefix}_Inferred_eccDNA" ]; then
        cp -a ".tmp_work/${prefix}_Inferred_eccDNA" "${prefix}_Inferred_eccDNA"
        if [ -f "${prefix}_Inferred_eccDNA/${prefix}_simple.csv" ] && [ ! -f "${prefix}_Inferred_eccDNA/${prefix}_UeccDNA_I.csv" ]; then
            mv "${prefix}_Inferred_eccDNA/${prefix}_simple.csv" "${prefix}_Inferred_eccDNA/${prefix}_UeccDNA_I.csv"
        fi
    fi
    if [ -f ".tmp_work/${prefix}_unified.csv" ]; then
        cp -a ".tmp_work/${prefix}_unified.csv" "${prefix}_merged_output.csv"
    fi

    # CircleSeeker may skip summary/report when there are no candidates; create
    # empty placeholders before BED conversion so downstream never breaks.
    if [ ! -f ${prefix}_eccDNA_summary.csv ]; then
        echo "eccDNA_id,type,state,chr,start,end,strand,length" > ${prefix}_eccDNA_summary.csv
    fi
    touch ${prefix}_summary.txt
    touch ${prefix}_report.html

    # Convert the eccDNA summary CSV into a BED6+read_count table so the
    # standard LONG_READ_FILTERING machinery can be reused downstream.
    circleseeker_to_bed.py \\
        ${prefix}_eccDNA_summary.csv \\
        ${prefix}.circleseeker.bed

    # External aligners spawned by CircleSeeker can outlive the main process
    # and keep the container PID namespace alive; wait for any remaining children.
    wait || true

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        circleseeker: \$(circleseeker --version 2>&1 | sed 's/CircleSeeker //')
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_eccDNA_summary.csv
    touch ${prefix}.circleseeker.bed
    touch ${prefix}_summary.txt
    touch ${prefix}_report.html

    # v1.1.2 packager standardized output placeholders
    touch ${prefix}_eccDNA_regions.csv
    touch ${prefix}_eccDNA_reads.csv
    touch ${prefix}_eccDNA_all.fasta
    mkdir -p UeccDNA && touch UeccDNA/${prefix}_uecc.bed UeccDNA/${prefix}_uecc.fasta
    mkdir -p MeccDNA && touch MeccDNA/${prefix}_mecc_sites.bed MeccDNA/${prefix}_mecc.fasta
    mkdir -p CeccDNA && touch CeccDNA/${prefix}_cecc_segments.bed CeccDNA/${prefix}_cecc_junctions.bedpe CeccDNA/${prefix}_cecc.fasta

    # native intermediate detailed results placeholders (copied from .tmp_work)
    mkdir -p ${prefix}_Confirmed_UeccDNA && touch \\
        ${prefix}_Confirmed_UeccDNA/${prefix}_UeccDNA_C.fasta \\
        ${prefix}_Confirmed_UeccDNA/${prefix}_UeccDNA.bed \\
        ${prefix}_Confirmed_UeccDNA/${prefix}_UeccDNA.core.csv
    mkdir -p ${prefix}_Confirmed_MeccDNA && touch \\
        ${prefix}_Confirmed_MeccDNA/${prefix}_MeccDNA_C.fasta \\
        ${prefix}_Confirmed_MeccDNA/${prefix}_MeccSites.bed \\
        ${prefix}_Confirmed_MeccDNA/${prefix}_MeccBestSite.bed \\
        ${prefix}_Confirmed_MeccDNA/${prefix}_MeccSites.core.csv
    mkdir -p ${prefix}_Confirmed_CeccDNA && touch \\
        ${prefix}_Confirmed_CeccDNA/${prefix}_CeccDNA_C.fasta \\
        ${prefix}_Confirmed_CeccDNA/${prefix}_CeccSegments.bed \\
        ${prefix}_Confirmed_CeccDNA/${prefix}_CeccJunctions.bedpe \\
        ${prefix}_Confirmed_CeccDNA/${prefix}_CeccSegments.core.csv
    mkdir -p ${prefix}_Inferred_eccDNA && touch \\
        ${prefix}_Inferred_eccDNA/${prefix}_UeccDNA_I.csv \\
        ${prefix}_Inferred_eccDNA/${prefix}_chimeric.csv \\
        ${prefix}_Inferred_eccDNA/${prefix}_UeccDNA_I.fasta \\
        ${prefix}_Inferred_eccDNA/${prefix}_CeccDNA_I.fasta
    touch ${prefix}_merged_output.csv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        circleseeker: "stub"
    END_VERSIONS
    """
}
