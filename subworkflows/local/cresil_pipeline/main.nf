include { CRESIL_TRIM }      from '../../../modules/local/cresil/trim/main'
include { CRESIL_IDENTIFY }  from '../../../modules/local/cresil/identify/main'
include { CRESIL_IDENTIFY_WGLS } from '../../../modules/local/cresil/identify_wgls/main'
include { CRESIL_ANNOTATE }  from '../../../modules/local/cresil/annotate/main'
include { CRESIL_VISUALIZE } from '../../../modules/local/cresil/visualize/main'
include { SAMTOOLS_FAIDX }   from '../../../modules/nf-core/samtools/faidx/main'
include { MINIMAP2_INDEX }   from '../../../modules/nf-core/minimap2/index/main'

workflow CRESIL_PIPELINE {
    take:
    reads           // channel: [ val(meta), fastq ]
    genome_fasta    // channel: reference genome file

    main:
    ch_versions = channel.empty()

    genome_fasta
        .map { fasta -> [[id: 'genome'], fasta] }
        .set { genome_fasta_meta }

    // 索引由 reads 触发（空输入不建索引；Nextflow 26 中 if(ch) 恒 true，
    // 纯短读/空调用时不能让无条件进程执行）
    def ch_idx_trigger = reads.map { meta, _fq -> meta }.first()
    def ch_faidx_input = ch_idx_trigger
        .combine(genome_fasta_meta)
        .map { _m_trigger, m_fasta, fa -> [m_fasta, fa, []] }
    def ch_mmi_input = ch_idx_trigger
        .combine(genome_fasta_meta)
        .map { _m_trigger, m_fasta, fa -> [m_fasta, fa] }

    SAMTOOLS_FAIDX ( ch_faidx_input, false )
    ch_versions = ch_versions.mix(SAMTOOLS_FAIDX.out.versions_samtools)
    // .first() 必须：fai/mmi 是单元素队列通道，与多样本 reads/trimmed_reads 多队列输入
    // 会 one-to-one 配对只匹配 1 个样本；转 value 后广播给所有样本
    ch_fai = SAMTOOLS_FAIDX.out.fai
        .map { meta, fai -> [ meta, fai ] }
        .first()

    // Build minimap2 .mmi index (cresil identify_wgls needs it; trim uses it too).
    MINIMAP2_INDEX ( ch_mmi_input )
    ch_versions = ch_versions.mix(MINIMAP2_INDEX.out.versions_minimap2)
    ch_mmi = MINIMAP2_INDEX.out.index
        .map { meta, mmi -> [ meta, mmi ] }
        .first()

    // Pass the reference genome (gz is fine: mappy and pysam handle it) to
    // cresil trim; the module decompresses gzipped reads to .fastq itself.
    CRESIL_TRIM ( reads, genome_fasta_meta )
        .trim
        .set { trimmed_reads }
    ch_versions = ch_versions.mix(CRESIL_TRIM.out.versions_cresil)

    // CRESIL trim outputs can finish out of sample order. Join by sample id
    // instead of relying on channel order, which can pair reads from one
    // sample with trim from another and cause pysam KeyError in identify.
    reads
        .map { meta, fastq -> [ meta.id, meta, fastq ] }
        .join( trimmed_reads.map { meta, trim -> [ meta.id, meta, trim ] } )
        .map { _id, meta, fastq, _trim_meta, trim -> [ meta, fastq, trim ] }
        .set { reads_trimmed }

    CRESIL_IDENTIFY ( genome_fasta_meta, ch_fai, reads_trimmed )
        .identify
        .set { eccdna_candidates }
    ch_versions = ch_versions.mix(CRESIL_IDENTIFY.out.versions_cresil)

    // Whole-genome long-read (WGLS) identification: takes the .mmi index.
    CRESIL_IDENTIFY_WGLS ( ch_mmi, genome_fasta_meta, ch_fai, reads_trimmed )
        .identify_wgls
        .set { eccdna_candidates_wgls }
    ch_versions = ch_versions.mix(CRESIL_IDENTIFY_WGLS.out.versions_cresil)

    // Annotate the standard identify output (gene/CpG/repeat/variant).
    // Optional annotation beds default to an empty tuple so the process
    // still runs even when no annotation files are provided. The empty beds
    // must be replicated per sample: a single-element queue channel would
    // zip-truncate CRESIL_ANNOTATE to one sample.
    def ch_empty_bed = eccdna_candidates.map { _meta, _table -> [[:], []] }
    CRESIL_ANNOTATE ( eccdna_candidates, ch_empty_bed, ch_empty_bed, ch_empty_bed )
    ch_versions = ch_versions.mix(CRESIL_ANNOTATE.out.versions_cresil)

    // Visualize the first eccDNA in the identify table (Circos config files).
    // Join all inputs by sample id so annotations cannot be paired with the
    // wrong sample when tasks finish out of order.
    eccdna_candidates
        .map { meta, table -> [ meta.id, meta, table ] }
        .join( CRESIL_ANNOTATE.out.gene_annot.map { meta, f -> [ meta.id, meta, f ] } )
        .join( CRESIL_ANNOTATE.out.cpg_annot.map { meta, f -> [ meta.id, meta, f ] } )
        .join( CRESIL_ANNOTATE.out.repeat_annot.map { meta, f -> [ meta.id, meta, f ] } )
        .join( CRESIL_ANNOTATE.out.variant_annot.map { meta, f -> [ meta.id, meta, f ] } )
        .map { _id, meta, table, _m1, gene, _m2, cpg, _m3, repeat_annot, _m4, variant ->
            [ meta, table, gene, cpg, repeat_annot, variant ]
        }
        .multiMap { meta, table, gene, cpg, repeat_annot, variant ->
            identify:  [ meta, table ]
            gene:      [ meta, gene ]
            cpg:       [ meta, cpg ]
            repeat:    [ meta, repeat_annot ]
            variant:   [ meta, variant ]
            eccdna_id: 'ec1'
        }
        .set { ch_visualize_in }

    CRESIL_VISUALIZE (
        ch_visualize_in.identify,
        ch_visualize_in.gene,
        ch_visualize_in.cpg,
        ch_visualize_in.repeat,
        ch_visualize_in.variant,
        ch_visualize_in.eccdna_id
    )
    ch_versions = ch_versions.mix(CRESIL_VISUALIZE.out.versions_cresil)

    emit:
    eccdna_candidates      = eccdna_candidates         // channel: [ val(meta), eccdna_final.txt ]
    eccdna_candidates_wgls = eccdna_candidates_wgls    // channel: [ val(meta), eccdna_final.txt ] (WGLS)
    circos_config          = CRESIL_VISUALIZE.out.circos_config
    versions               = ch_versions
}
