//
// GDNA_ANALYSIS — gDNA 独立分析（SV / CNV / SNV），不运行任何 eccDNA 检出引擎
//
// 短读（illumina gDNA）：
//   MANTA_GERMLINE (SV) → BCFTOOLS_MPILEUP + BCFTOOLS_CALL (SNV/Indel)
//   CNVKIT_BATCH (flat reference) → CNVKIT_SEGMENT (CNV)
// 长读（pacbio / ont gDNA）：
//   SNIFFLES (SV) → CLAIR3 (SNV/Indel)
//   CNVPYTOR_IMPORTREADDEPTH → CNVPYTOR_HISTOGRAM → CNVPYTOR_PARTITION → CNVPYTOR_CALLCNVS → CNVPYTOR_VIEW (CNV)
//
// 覆盖度基线 mosdepth 由上游 REFERENCE_MODE（短读）/ LONG_READ_REFERENCE（长读）提供，
// 这里只把 mosdepth 结果透传给联合分析。
//
// 注意：Nextflow 队列通道只能被一个消费者取用，所以入口通道与 fasta_fai 都先用 .into 复制。
//

include { MANTA_GERMLINE             } from '../../../modules/nf-core/manta/germline/main'
include { CNVKIT_BATCH               } from '../../../modules/nf-core/cnvkit/batch/main'
include { CNVKIT_SEGMENT             } from '../../../modules/nf-core/cnvkit/segment/main'
include { BCFTOOLS_MPILEUP           } from '../../../modules/nf-core/bcftools/mpileup/main'
include { BCFTOOLS_CALL              } from '../../../modules/nf-core/bcftools/call/main'
include { SNIFFLES                   } from '../../../modules/nf-core/sniffles/main'
include { CLAIR3                     } from '../../../modules/nf-core/clair3/main'
include { CNVPYTOR_IMPORTREADDEPTH   } from '../../../modules/nf-core/cnvpytor/importreaddepth/main'
include { CNVPYTOR_HISTOGRAM         } from '../../../modules/nf-core/cnvpytor/histogram/main'
include { CNVPYTOR_PARTITION         } from '../../../modules/nf-core/cnvpytor/partition/main'
include { CNVPYTOR_CALLCNVS          } from '../../../modules/nf-core/cnvpytor/callcnvs/main'
include { CNVPYTOR_VIEW              } from '../../../modules/nf-core/cnvpytor/view/main'
include { GDNA_ECCDNA_JOINT          } from '../../../modules/local/gdna_eccdna_joint/main'

workflow GDNA_ANALYSIS {
    take:
    sr_bam_bai      // channel: [ val(meta), path(bam), path(bai) ] — 短读 gDNA
    lr_bam_bai      // channel: [ val(meta), path(bam), path(bai) ] — 长读 gDNA
    fasta_fai       // channel: [ val(meta), path(fasta), path(fai) ]
    mosdepth_bed    // channel: [ val(meta), path(regions_bed) ]
    ch_versions_in  // channel: versions

    main:
    ch_versions = ch_versions_in

    def ch_manta_vcf  = channel.empty()
    def ch_cnvkit_cns = channel.empty()
    def ch_bcftools   = channel.empty()
    def ch_sniffles   = channel.empty()
    def ch_cnvpytor   = channel.empty()
    def ch_clair3     = channel.empty()

    // 队列通道 fan-out：multiMap 把每个值复制到各消费者（branch 只投给第一个命中的分支）
    def sr_ch = sr_bam_bai.multiMap { meta, bam, bai ->
        manta: [ meta, bam, bai ]
        cnv:   [ meta, bam, bai ]
        bcf:   [ meta, bam, bai ]
    }
    def lr_ch = lr_bam_bai.multiMap { meta, bam, bai ->
        sniffles: [ meta, bam, bai ]
        cnvpytor: [ meta, bam, bai ]
        clair:    [ meta, bam, bai ]
    }
    def ff_ch = fasta_fai.multiMap { meta, fasta, fai ->
        manta:    [ meta, fasta, fai ]
        cnv:      [ meta, fasta, fai ]
        bcf:      [ meta, fasta, fai ]
        sniffles: [ meta, fasta, fai ]
        cnvpytor: [ meta, fasta, fai ]
        clair:    [ meta, fasta, fai ]
        joint:    [ meta, fasta, fai ]
    }

    // ---------------------------------------------------------------- 短读 gDNA
    if ( sr_bam_bai ) {
        // 1) SV — Manta germline
        MANTA_GERMLINE (
            sr_ch.manta.map { meta, bam, bai -> [ meta, bam, bai, [], [] ] },
            ff_ch.manta.map { _meta, fasta, _fai -> [ _meta, fasta ] },
            ff_ch.manta.map { _meta, _fasta, fai -> [ _meta, fai ] },
            channel.value([])
        )
        ch_versions = ch_versions.mix(MANTA_GERMLINE.out.versions_manta)
        ch_manta_vcf = MANTA_GERMLINE.out.diploid_sv_vcf

        // 2) CNV — CNVkit batch（无 normal、无 reference → flat reference）+ segment
        CNVKIT_BATCH (
            sr_ch.cnv.map { meta, bam, bai -> [ meta, bam, bai, [], []] },
            ff_ch.cnv,
            channel.value([[id: 'no_targets'], []]),
            channel.value([[id: 'no_reference'], []]),
            []
        )
        CNVKIT_SEGMENT ( CNVKIT_BATCH.out.cnr )
        ch_versions = ch_versions.mix(CNVKIT_BATCH.out.versions_cnvkit)
        ch_versions = ch_versions.mix(CNVKIT_SEGMENT.out.versions_cnvkit)
        ch_cnvkit_cns = CNVKIT_SEGMENT.out.segments

        // 3) SNV/Indel — bcftools mpileup + call
        BCFTOOLS_MPILEUP (
            sr_ch.bcf.map { meta, bam, _bai -> [ meta, bam, [], []] },
            ff_ch.bcf,
            false
        )
        ch_versions = ch_versions.mix(BCFTOOLS_MPILEUP.out.versions_bcftools)

        BCFTOOLS_CALL (
            BCFTOOLS_MPILEUP.out.vcf.join(BCFTOOLS_MPILEUP.out.index, by: 0),
            [],
            [],
            []
        )
        ch_versions = ch_versions.mix(BCFTOOLS_CALL.out.versions_bcftools)
        ch_bcftools = BCFTOOLS_CALL.out.vcf
    }

    // ---------------------------------------------------------------- 长读 gDNA
    if ( lr_bam_bai ) {
        // 1) SV — Sniffles
        SNIFFLES (
            lr_ch.sniffles,
            ff_ch.sniffles.map { _meta, fasta, _fai -> [ _meta, fasta ] },
            channel.value([[id: 'no_tandem'], []]),
            true,
            false
        )
        ch_versions = ch_versions.mix(SNIFFLES.out.versions_sniffles)
        ch_sniffles = SNIFFLES.out.vcf

        // 2) CNV — CNVpytor 五步
        CNVPYTOR_IMPORTREADDEPTH (
            lr_ch.cnvpytor,
            ff_ch.cnvpytor
        )
        CNVPYTOR_HISTOGRAM (
            CNVPYTOR_IMPORTREADDEPTH.out.pytor,
            params.gdna_cnvpytor_bins
        )
        CNVPYTOR_PARTITION (
            CNVPYTOR_HISTOGRAM.out.pytor,
            params.gdna_cnvpytor_bins
        )
        CNVPYTOR_CALLCNVS (
            CNVPYTOR_PARTITION.out.pytor,
            params.gdna_cnvpytor_bins
        )
        CNVPYTOR_VIEW (
            CNVPYTOR_CALLCNVS.out.pytor,
            params.gdna_cnvpytor_bins,
            'vcf'
        )
        ch_versions = ch_versions.mix(CNVPYTOR_PARTITION.out.versions_cnvpytor)
        ch_versions = ch_versions.mix(CNVPYTOR_CALLCNVS.out.versions_cnvpytor)
        ch_versions = ch_versions.mix(CNVPYTOR_VIEW.out.versions_cnvpytor)
        ch_cnvpytor = CNVPYTOR_VIEW.out.vcf

        // 3) SNV/Indel — Clair3
        CLAIR3 (
            lr_ch.clair.map { meta, bam, bai ->
                [ meta, bam, bai, params.clair3_model, [], meta.platform ?: 'ont' ]
            },
            ff_ch.clair.map { _meta, fasta, _fai -> [ _meta, fasta ] },
            ff_ch.clair.map { _meta, _fasta, fai -> [ _meta, fai ] }
        )
        ch_versions = ch_versions.mix(CLAIR3.out.versions_clair3)
        ch_clair3 = CLAIR3.out.vcf
    }

    // ---------------------------------------------------------------- 联合分析（可选）
    def ch_joint = channel.empty()
    if ( params.run_gdna_joint && params.gdna_joint_ecc_bed ) {
        def ch_joint_ecc = channel.value( file(params.gdna_joint_ecc_bed, checkIfExists: true) )
        def ch_cnv = ch_cnvkit_cns.mix(ch_cnvpytor)
        def ch_sv  = ch_manta_vcf.mix(ch_sniffles)
        def ch_joint_in = ch_cnv
            .join(ch_sv, by: 0)
            .join(mosdepth_bed, by: 0)
            .map { meta, cnv, sv, bed -> [ meta, cnv, sv, bed ] }
        GDNA_ECCDNA_JOINT (
            ch_joint_in,
            ch_joint_ecc,
            ff_ch.joint.map { _meta, fasta, _fai -> [ _meta, fasta ] }
        )
        ch_versions = ch_versions.mix(GDNA_ECCDNA_JOINT.out.versions)
        ch_joint = GDNA_ECCDNA_JOINT.out.tables
    }

    emit:
    manta_vcf    = ch_manta_vcf
    cnvkit_cns   = ch_cnvkit_cns
    bcftools_vcf = ch_bcftools
    sniffles_vcf = ch_sniffles
    cnvpytor_vcf = ch_cnvpytor
    clair3_vcf   = ch_clair3
    joint        = ch_joint
    versions     = ch_versions
}
