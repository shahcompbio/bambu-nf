/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { PREPROCESS_READS                    } from '../subworkflows/local/preprocess_reads/main'
include { SAMTOOLS_VIEW as CRAM_TO_BAM        } from '../modules/nf-core/samtools/view/main'
include { NANOPLOT                            } from '../modules/nf-core/nanoplot/main'
include { BAMBU_ASSEMBLY as BAMBU             } from '../modules/local/bambu/assembly/main'
include { BAMBU_ASSEMBLY as BAMBU_MERGE       } from '../modules/local/bambu/assembly/main'
include { BAMBU_ASSEMBLY as BAMBU_MERGE_QUANT } from '../modules/local/bambu/assembly/main'
include { BAMBU_ASSEMBLY as BAMBU_QUANT       } from '../modules/local/bambu/assembly/main'
include { SEMERGE                             } from '../modules/local/semerge/main'
include { SEMERGE as SEQUANT_MERGE            } from '../modules/local/semerge/main'
include { BAMBU_FILTER                        } from '../modules/local/bambu/filter/main'
include { MULTIQC                             } from '../modules/nf-core/multiqc/main'
include { paramsSummaryMap                    } from 'plugin/nf-schema'
include { paramsSummaryMultiqc                } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML              } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText              } from '../subworkflows/local/utils_nfcore_bambu-nf_pipeline'
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow BAMBU_NF {
    take:
    ch_samplesheet // channel: samplesheet read in from --input

    main:
    // begin workflow
    ch_versions = Channel.empty()
    ch_multiqc_files = Channel.empty()

    // detect CRAM vs BAM inputs and convert CRAM to BAM
    ch_samplesheet
        .map { meta, bam, bai, rds -> tuple(meta, bam, bai, rds) }
        .branch { meta, bam, bai, rds ->
            cram: bam.toString().endsWith('.cram')
            return tuple(meta, bam, bai, rds)
            bam: true
            return tuple(meta, bam, bai, rds)
        }
        .set { ch_input_branched }

    // convert CRAM to BAM using samtools view
    ch_cram_for_convert = ch_input_branched.cram.map { meta, cram, crai, rds -> tuple(meta, cram, crai) }
    CRAM_TO_BAM(
        ch_cram_for_convert,
        [[id: 'genome'], file(params.fasta)],
        [],
        "bai",
    )
    ch_versions = ch_versions.mix(CRAM_TO_BAM.out.versions)

    // rejoin converted BAMs with native BAMs
    ch_converted = CRAM_TO_BAM.out.bam
        .join(CRAM_TO_BAM.out.bai)
        .join(ch_input_branched.cram.map { meta, bam, bai, rds -> tuple(meta, rds) })
        .map { meta, bam, bai, rds -> tuple(meta, bam, bai, rds) }

    ch_unified = ch_input_branched.bam.mix(ch_converted)

    // preprocess reads by filtering and creating read classes
    if (!params.skip_preprocessing) {
        input_ch = ch_unified.map { meta, bam, bai, rds -> tuple(meta, bam, bai) }
        PREPROCESS_READS(input_ch, params.skip_filter_reads, params.filter_acc_reads)
        rc_ch = PREPROCESS_READS.out.reads
        bam_ch = PREPROCESS_READS.out.bam
        ch_versions = ch_versions.mix(PREPROCESS_READS.out.versions)
    }
    else {
        rc_ch = ch_unified.map { meta, bam, bai, rds -> tuple(meta, rds) }
        bam_ch = ch_unified.map { meta, bam, bai, rds -> tuple(meta, bam) }
    }
    // qc samples
    if (!params.skip_qc) {
        NANOPLOT(bam_ch)
        ch_multiqc_files = ch_multiqc_files.mix(NANOPLOT.out.txt.collect { it[1] })
        ch_versions = ch_versions.mix(NANOPLOT.out.versions)
    }
    // perform assembly & quantification with bambu
    // make an NDR channel
    if (params.recommended_NDR && params.NDR != null) {
        ch_NDR = channel.of("DEFAULT", params.NDR)
    }
    else if (params.recommended_NDR) {
        ch_NDR = channel.of("DEFAULT")
    }
    else {
        ch_NDR = channel.of(params.NDR)
    }
    // add NDR to metamap
    def NDRmetamap = { meta, rds, NDR ->
        def new_meta = meta.clone()
        new_meta.NDR = NDR
        return [new_meta, rds]
    }
    ref_gtf = params.gtf ? file(params.gtf, checkIfExists: true) : []
    ch_annotations = params.annotations ? file(params.annotations, checkIfExists: true) : []
    def fasta_fai_file = file("${params.fasta}.fai")
    ch_fasta_fai = fasta_fai_file.exists() ? fasta_fai_file : []
    single_se_ch = Channel.empty()
    merge_se_ch = Channel.empty()
    quantonly_se_ch = Channel.empty()
    // run single sample assembly & quant with read classes
    // count samples; if only one sample is provided, run single sample mode
    sample_count = countSamples(params.input)
    if ((sample_count == 1 || params.single_sample) && !params.quant_only) {
        if (sample_count == 1) {
            log.info "1 sample detected; switching to single sample mode"
        }
        // combine read classes and NDR channels
        bambu_input_ch = rc_ch
            .combine(ch_NDR)
            .map(NDRmetamap)
            .map { meta, rds -> [meta, rds, ref_gtf] }
        BAMBU(bambu_input_ch, params.yieldsize, params.fasta, ch_fasta_fai, ch_annotations)
        single_se_ch = BAMBU.out.se
        ch_versions = ch_versions.mix(BAMBU.out.versions)
    }
    else if (!params.skip_multisample && !params.quant_only) {
        // run multisample mode; assembly then quant
        merge_ch = rc_ch
            .collect { meta, rds -> rds }
            .map { rds -> [["id": "merge"], rds] }
        merge_input_ch = merge_ch
            .combine(ch_NDR)
            .map(NDRmetamap)
            .map { meta, rds -> [meta, rds, ref_gtf] }
        // merge_input_ch.view()
        BAMBU_MERGE(merge_input_ch, params.yieldsize, params.fasta, ch_fasta_fai, ch_annotations)
        ch_versions = ch_versions.mix(BAMBU_MERGE.out.versions)
        // run multisample quantification
        if (params.multisample_quant) {
            // run bambu in quantification mode with merged gtf
            merge_quant_ch = bam_ch
                .combine(BAMBU_MERGE.out.gtf)
                .map { meta1, bam, meta2, ext_gtf ->
                    def meta = meta1.clone()
                    meta.NDR = meta2.NDR
                    return [meta, bam, ext_gtf]
                }
            // merge_quant_ch.view()
            BAMBU_MERGE_QUANT(merge_quant_ch, params.yieldsize, params.fasta, ch_fasta_fai, [])
            ch_versions = ch_versions.mix(BAMBU_MERGE_QUANT.out.versions)
            // collect all summarized experiments for each NDR
            se_ch = BAMBU_MERGE_QUANT.out.se
                .map { meta, se ->
                    def fmeta = meta.clone()
                    fmeta.id = "merge"
                    return [fmeta, se]
                }
                .groupTuple(by: 0)
            SEMERGE(se_ch)
            merge_se_ch = SEMERGE.out.se
            ch_versions = ch_versions.mix(SEMERGE.out.versions)
        }
    }
    else {
        // run bambu in quantification mode only
        input_quant_ch = bam_ch
            .combine(ch_NDR)
            .map(NDRmetamap)
            .map { meta, bam -> [meta, bam, ref_gtf] }
        BAMBU_QUANT(input_quant_ch, params.yieldsize, params.fasta, ch_fasta_fai, ch_annotations)
        ch_versions = ch_versions.mix(BAMBU_QUANT.out.versions)

        if (!params.skip_multisample && sample_count > 1) {
            // collect all summarized experiments
            se_quant_ch = BAMBU_QUANT.out.se
                .map { meta, se ->
                    def fmeta = meta.clone()
                    fmeta.id = "merge"
                    return [fmeta, se]
                }
                .groupTuple(by: 0)
            SEQUANT_MERGE(se_quant_ch)
            quantonly_se_ch = SEQUANT_MERGE.out.se
            ch_versions = ch_versions.mix(SEQUANT_MERGE.out.versions)
        }
        else {
            quantonly_se_ch = BAMBU_QUANT.out.se
        }
    }
    // filter for detected transcripts
    if (sample_count == 1 || params.single_sample || params.multisample_quant) {
        all_se_ch = merge_se_ch.mix(single_se_ch, quantonly_se_ch)
        BAMBU_FILTER(all_se_ch)
        ch_versions = ch_versions.mix(BAMBU_FILTER.out.versions)
    }

    // collect versions
    softwareVersionsToYAML(ch_versions)
        .collectFile(
            storeDir: "${params.outdir}/pipeline_info",
            name: 'bambu-nf_software_' + 'mqc_' + 'versions.yml',
            sort: true,
            newLine: true,
        )
        .set { ch_collated_versions }


    //
    // MODULE: MultiQC
    //
    ch_multiqc_config = Channel.fromPath(
        "${projectDir}/assets/multiqc_config.yml",
        checkIfExists: true
    )
    ch_multiqc_custom_config = params.multiqc_config
        ? Channel.fromPath(params.multiqc_config, checkIfExists: true)
        : Channel.empty()
    ch_multiqc_logo = params.multiqc_logo
        ? Channel.fromPath(params.multiqc_logo, checkIfExists: true)
        : Channel.empty()

    summary_params = paramsSummaryMap(
        workflow,
        parameters_schema: "nextflow_schema.json"
    )
    ch_workflow_summary = Channel.value(paramsSummaryMultiqc(summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(
        ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml')
    )
    ch_multiqc_custom_methods_description = params.multiqc_methods_description
        ? file(params.multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    ch_methods_description = Channel.value(
        methodsDescriptionText(ch_multiqc_custom_methods_description)
    )

    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    ch_multiqc_files = ch_multiqc_files.mix(
        ch_methods_description.collectFile(
            name: 'methods_description_mqc.yaml',
            sort: true,
        )
    )

    MULTIQC(
        ch_multiqc_files.collect(),
        ch_multiqc_config.toList(),
        ch_multiqc_custom_config.toList(),
        ch_multiqc_logo.toList(),
        [],
        [],
    )

    emit:
    multiqc_report = MULTIQC.out.report.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions // channel: [ path(versions.yml) ]
}
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

def countSamples(input) {
    def lines = file(input).readLines().findAll { it.trim() }
    def sample_count = lines.size() - 1
    return sample_count
}
