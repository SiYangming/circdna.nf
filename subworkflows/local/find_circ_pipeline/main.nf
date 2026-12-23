//
// find_circ Pipeline Subworkflow
// Extract unmapped reads → anchors → gunzip fasta → bowtie2+find_circ → filter to BED6
//
// find_circ.py cannot read bgzip/gzip FASTA; decompress with nf-core/gunzip first.
//

include { SAMTOOLS_VIEW as SAMTOOLS_VIEW_UNMAPPED_FC } from '../../../modules/nf-core/samtools/view/main'
include { GUNZIP                                      } from '../../../modules/nf-core/gunzip/main'
include { BOWTIE2_BUILD                               } from '../../../modules/nf-core/bowtie2/build/main'
include { FIND_CIRC_ANCHORS                           } from '../../../modules/local/find_circ/anchors/main'
include { FIND_CIRC                                   } from '../../../modules/local/find_circ/find_circ/main'
include { FIND_CIRC_FILTER                            } from '../../../modules/local/find_circ/filter/main'

workflow FIND_CIRC_PIPELINE {
    take:
    bam_sorted              // channel: [ val(meta), path(bam) ]
    bam_sorted_bai          // channel: [ val(meta), path(bai) ]
    fasta_fai               // channel (value): [ val(meta), path(fasta), path(fai) ]

    main:
    ch_versions = channel.empty()

    // Extract unmapped reads (SAM flag 4)
    SAMTOOLS_VIEW_UNMAPPED_FC (
        bam_sorted.join(bam_sorted_bai),
        fasta_fai,
        [[id: 'no_qname'], []],
        [[id: 'no_bed'], []],
        []
    )
    ch_versions = ch_versions.mix(SAMTOOLS_VIEW_UNMAPPED_FC.out.versions_samtools)

    FIND_CIRC_ANCHORS (
        SAMTOOLS_VIEW_UNMAPPED_FC.out.bam,
        file("${projectDir}/bin/unmapped2anchors.py", checkIfExists: true)
    )
    ch_versions = ch_versions.mix(FIND_CIRC_ANCHORS.out.versions)

    // Plain FASTA for find_circ.py (and reuse for bowtie2-build)
    ch_ref = fasta_fai.map { meta, fasta, _fai -> [meta, fasta] }
    ch_ref
        .branch { _meta, fasta ->
            // path() may be a single Path or a List when staging; normalize before .name
            gz  : ((fasta instanceof List || fasta instanceof Collection) ? fasta[0] : fasta)
                    .getName().toString().toLowerCase().endsWith('.gz')
            rest: true
        }
        .set { ch_ref_branch }

    GUNZIP (
        ch_ref_branch.gz
    )
    ch_versions = ch_versions.mix(GUNZIP.out.versions_gunzip)

    // Single reference per run; .first() so bowtie2 index is built once and broadcast
    ch_fasta_plain = GUNZIP.out.gunzip.mix(ch_ref_branch.rest).first()

    BOWTIE2_BUILD (
        ch_fasta_plain
    )
    ch_versions = ch_versions.mix(BOWTIE2_BUILD.out.versions_bowtie2)

    FIND_CIRC (
        FIND_CIRC_ANCHORS.out.anchors,
        BOWTIE2_BUILD.out.index,
        ch_fasta_plain.map { _meta, fasta -> fasta },
        file("${projectDir}/bin/find_circ.py", checkIfExists: true)
    )
    ch_versions = ch_versions.mix(FIND_CIRC.out.versions)

    FIND_CIRC_FILTER (
        FIND_CIRC.out.bed
    )
    ch_versions = ch_versions.mix(FIND_CIRC_FILTER.out.versions)

    emit:
    bed      = FIND_CIRC_FILTER.out.bed
    sites    = FIND_CIRC.out.bed
    versions = ch_versions
}
