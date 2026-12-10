//
// REMAP_ASSEMBLED_CIRCLES — map assembly outputs without coordinates back to the
// reference and collapse per-query alignments into the unified eccDNA BED contract.
//
// Needed for: TideHunter consensus, ecc_finder asm FASTA, Flye contigs.
// Not needed for: CircleSeeker, CReSIL/FLED BED, CIDER-seq2 monomers, long-read WGS.
//
// MINIMAP2_ALIGN → SAMTOOLS_SORT/INDEX → BEDTOOLS_BAMTOBED → collapse_circle_alignments.py
//

include { MINIMAP2_ALIGN as MINIMAP2_REMAP } from '../../../modules/nf-core/minimap2/align/main'
include { SAMTOOLS_SORT as SAMTOOLS_SORT_REMAP } from '../../../modules/nf-core/samtools/sort/main'
include { SAMTOOLS_INDEX as SAMTOOLS_INDEX_REMAP } from '../../../modules/nf-core/samtools/index/main'
include { SAMTOOLS_FAIDX } from '../../../modules/nf-core/samtools/faidx/main'
include { BEDTOOLS_BAMTOBED } from '../../../modules/nf-core/bedtools/bamtobed/main'
include { COLLAPSE_CIRCLE_ALIGNMENTS } from '../../../modules/local/collapse_circle_alignments/main'

workflow REMAP_ASSEMBLED_CIRCLES {
    take:
    assemblies   // channel: [ val(meta), path(fasta) ] — assembled circular FASTA
    fasta        // channel: [ val(meta), path(fasta) ] — reference genome

    main:
    ch_versions = channel.empty()

    fasta
        .map { meta, fa -> [ meta, fa ] }
        .set { ch_fasta_meta }

    // fai for SAMTOOLS_SORT — 由 assemblies 触发（空输入不建索引）
    def ch_faidx_trigger = assemblies.map { meta, _fa -> meta }.first()
    SAMTOOLS_FAIDX (
        ch_faidx_trigger
            .combine(ch_fasta_meta)
            .map { _m_trigger, m_fasta, fa -> [ m_fasta, fa, [] ] },
        channel.value(false)
    )
    ch_versions = ch_versions.mix(SAMTOOLS_FAIDX.out.versions_samtools)

    // fai 需供所有样本的 SAMTOOLS_SORT 重复消费：join 结果是单元素队列通道，
    // 直接喂入只能拉起第一个样本的 sort，其余样本会被静默跳过。
    // 用 first() 固化为 value 通道（与上方 ch_faidx_trigger 同一手法）。
    ch_fasta_fai = ch_fasta_meta
        .join(SAMTOOLS_FAIDX.out.fai, by: [0])
        .map { meta, fa, fai -> [ meta, fa, fai ] }
        .first()

    MINIMAP2_REMAP (
        assemblies,
        ch_fasta_meta,
        channel.value(true),   // bam output
        channel.value(params.use_csi_index ? 'csi' : 'bai'),
        channel.value(false),
        channel.value(false)
    )
    ch_versions = ch_versions.mix(MINIMAP2_REMAP.out.versions_minimap2)

    SAMTOOLS_SORT_REMAP ( MINIMAP2_REMAP.out.bam, ch_fasta_fai, channel.value(params.use_csi_index ? 'csi' : 'bai') )
    ch_versions = ch_versions.mix(SAMTOOLS_SORT_REMAP.out.versions_samtools)

    SAMTOOLS_INDEX_REMAP ( SAMTOOLS_SORT_REMAP.out.bam )
    ch_versions = ch_versions.mix(SAMTOOLS_INDEX_REMAP.out.versions_samtools)

    BEDTOOLS_BAMTOBED ( SAMTOOLS_SORT_REMAP.out.bam )
    ch_versions = ch_versions.mix(BEDTOOLS_BAMTOBED.out.versions_bedtools)

    COLLAPSE_CIRCLE_ALIGNMENTS ( BEDTOOLS_BAMTOBED.out.bed )
    ch_versions = ch_versions.mix(COLLAPSE_CIRCLE_ALIGNMENTS.out.versions)

    emit:
    bed      = COLLAPSE_CIRCLE_ALIGNMENTS.out.bed   // channel: [ val(meta), *.collapsed.bed ] (BED6+read_count)
    raw_bed  = BEDTOOLS_BAMTOBED.out.bed            // channel: [ val(meta), *_all.bed ] (BED6 with query IDs)
    versions = ch_versions
}
