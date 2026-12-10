include { FLYE } from '../../../modules/nf-core/flye/main'
include { FLYE_EXTRACT_CIRCLES } from '../../../modules/local/flye_extract_circles/main'

workflow FLYE_PIPELINE {
    take:
    reads   // channel: [ val(meta), fastq ]

    main:
    ch_versions = channel.empty()

    // nf-core FLYE 需要独立的 mode 输入（--pacbio-hifi / --pacbio-raw / --nano-hq）
    // mode 由 meta.read_type 决定（§8 / §6.3）
    ch_flye_mode = reads.map { meta, _reads ->
        meta.read_type == 'hifi' ? '--pacbio-hifi' :
        meta.read_type == 'clr'  ? '--pacbio-raw'  : '--nano-hq'
    }

    FLYE ( reads, ch_flye_mode )
    ch_versions = ch_versions.mix(FLYE.out.versions_flye)

    ch_circ_input = FLYE.out.fasta.join(FLYE.out.txt, by: 0)
    FLYE_EXTRACT_CIRCLES ( ch_circ_input )
    ch_versions = ch_versions.mix(FLYE_EXTRACT_CIRCLES.out.versions)

    emit:
    assembly          = FLYE.out.fasta                    // channel: [ val(meta), *.assembly.fasta.gz ]
    assembly_info     = FLYE.out.txt                      // channel: [ val(meta), *.assembly_info.txt ]
    circular_assembly = FLYE_EXTRACT_CIRCLES.out.fasta    // channel: [ val(meta), *.flye_circ.fasta ]
    circ_ids          = FLYE_EXTRACT_CIRCLES.out.ids      // channel: [ val(meta), *.circ_ids.txt ]
    versions          = ch_versions
}
