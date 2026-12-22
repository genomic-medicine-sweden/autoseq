/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { paramsSummaryMap                                    } from 'plugin/nf-schema'
include { paramsSummaryMultiqc                                } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML                              } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText                              } from '../subworkflows/local/utils_nfcore_autoseq_pipeline'


include { FASTQC                                              } from '../modules/nf-core/fastqc/main'
include { MULTIQC                                             } from '../modules/nf-core/multiqc/main'
include { FASTP                                               } from '../modules/nf-core/fastp/main'
include { CAT_FASTQ                                           } from '../modules/nf-core/cat/fastq/main'
include { SAMTOOLS_INDEX                                      } from '../modules/nf-core/samtools/index/main'
include { CLASSIFY_TUMOR_ONLY_SNVS                            } from '../modules/local/classify_tumor_only_snvs/main'
include { PREPARE_HETSNPS_FOR_FRANKENPLOT                     } from '../modules/local/prepare_hetsnps_for_frankenplot/main'

include { ALIGNMENT                                           } from '../subworkflows/local/alignment/main.nf'
include { FASTQ_CREATE_UMI_CONSENSUS_FGBIO as UMI_PROCESSING  } from '../subworkflows/nf-core/fastq_create_umi_consensus_fgbio/main'
include { QC_ALIGNMENT                                        } from '../subworkflows/local/qc_alignment/main.nf'
include { CALL_SOMATIC_SNVS                                   } from '../subworkflows/local/call_somatic_snvs/main.nf'
include { CALL_GERMLINE_SNVS                                  } from '../subworkflows/local/call_germline_snvs/main.nf'
include { CALL_CNVS                                           } from '../subworkflows/local/call_cnvs/main.nf'
include { CALL_SVS                                            } from '../subworkflows/local/call_svs/main.nf'
include { PROFILE_TUMOR_BIOMARKERS                            } from '../subworkflows/local/profile_tumor_biomarkers/main.nf'
include { ANNOTATE_GERMLINE_TAF                               } from '../subworkflows/local/annotate_germline_taf/main.nf'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow AUTOSEQ {

    take:
    ch_bwamem2_index                   // channel: [mandatory] [ val(meta), path(index) ] reference genome bwa-mem2 index
    ch_curation_ann                    // channel: [mandatory] [ val(meta), path(csv) ] CNV curation annotation CSV
    ch_dbsnp_vcf                       // channel: [optional]  [ val(meta), path(vcf) ] dbSNP VCF for germline SNV annotation
    ch_dbsnp_vcf_tbi                   // channel: [optional]  [ val(meta), path(tbi) ] dbSNP VCF index
    ch_dict                            // channel: [mandatory] [ val(meta), path(dict) ] reference genome sequence dictionary
    ch_ensembl_vep_cache               // channel: [mandatory] [ val(meta), path(dir) ] Ensembl VEP cache directory
    ch_genome_fai                      // channel: [mandatory] [ val(meta), path(fai) ] reference genome FASTA index
    ch_genome_fasta                    // channel: [mandatory] [ val(meta), path(fasta) ] reference genome FASTA
    ch_germline_resource               // channel: [mandatory] [ val(meta), path(vcf) ] germline resource VCF for Mutect2
    ch_germline_resource_tbi           // channel: [mandatory] [ val(meta), path(tbi) ] germline resource VCF index
    ch_gridss_config                   // channel: [optional]  [ val(meta), path(config) ] GRIDSS configuration file
    ch_gridss_index                    // channel: [mandatory] [ val(meta), path(dir) ] GRIDSS genome index directory
    ch_gridss_known_fusions            // channel: [mandatory] [ val(meta), path(bedpe) ] known fusions for SV filtering
    ch_gridss_pon_breakends            // channel: [mandatory] [ val(meta), path(bed) ] panel of normals breakends for SV calling
    ch_gridss_pon_breakpoints          // channel: [mandatory] [ val(meta), path(bedpe) ] panel of normals breakpoints for SV calling
    ch_gridss_repeatmasker_annotations // channel: [mandatory] [ val(meta), path(bed) ] RepeatMasker annotations for SV filtering
    ch_hmf_ensembl_data                // channel: [mandatory] [ val(meta), path(dir) ] HMF Ensembl data resources directory
    ch_interval_list                   // channel: [mandatory] [ val(meta), path(interval_list) ] target regions interval list
    ch_jumble_ref                      // channel: [mandatory] [ val(meta), path(rds) ] Jumble CNV reference
    ch_msisensor2_models               // channel: [mandatory] [ val(meta), path(dir) ] MSIsensor2 models
    ch_mutect2_pon_tbi                 // channel: [optional] [ val(meta), path(tbi) ] Mutect2 panel of normals TBI
    ch_mutect2_pon_vcf                 // channel: [optional] [ val(meta), path(vcf) ] Mutect2 panel of normals VCF
    ch_sage_highconf_regions           // channel: [mandatory] [ val(meta), path(bed) ] SAGE high-confidence regions
    ch_sage_known_hotspots_somatic     // channel: [mandatory] [ val(meta), path(vcf) ] SAGE somatic hotspots
    ch_sage_pon                        // channel: [mandatory] [ val(meta), path(pon) ] SAGE panel of normals
    ch_samplesheet                     // channel: [mandatory] [ val(meta), path(reads) ] samplesheet read in from --input
    ch_targets_bed                     // channel: [mandatory] [ val(meta), path(bed) ] target regions BED
    val_ensemblvep_version             // string:  [mandatory] Ensembl VEP cache version
    val_genome                         // string:  [mandatory] genome assembly (e.g. "GRCh37")
    val_min_baseq                      // integer: [mandatory] minimum base quality
    val_multiqc_config                 // string:  [optional]  path to MultiQC config
    val_multiqc_logo                   // string:  [optional]  path to MultiQC logo
    val_multiqc_methods_description    // string:  [optional]  path to MultiQC methods description
    val_outdir                         // string:  [mandatory] path to output directory
    val_sage_hotspot_tumor_qual        // integer: [mandatory] SAGE minimum tumor quality for hotspot variants
    val_sage_min_map_quality           // integer: [mandatory] SAGE minimum mapping quality
    val_sage_min_tumor_qual            // integer: [mandatory] SAGE minimum tumor quality for panel variants
    val_sage_min_tumor_vaf             // float:   [mandatory] SAGE minimum tumor VAF
    val_tumor_only_gnomad_af_threshold // float:   [optional]  gnomad AF threshold for likely germline SNVs for tumor-only analyses
    val_vep_species                    // string:  [mandatory] Ensembl VEP species (e.g. "homo_sapiens")

    main:

    def ch_versions = channel.empty()
    def ch_multiqc_files = channel.empty()

    //
    // MODULE: Run FastQC
    //
    FASTQC (
        ch_samplesheet
    )

    //
    // SUBWORKFLOW: ALIGNMENT
    //

    if (params.umi_structure) {

        // UMI reads skip FASTP and go to fgbio untrimmed, so the inline UMIs stay intact
        def ch_input_reads = ch_samplesheet
            .map { meta, reads ->
                def id = "${meta.case_id}.${meta.sample_name}".toString()
                meta   = meta + [id: id]
                return [meta.sample_name, [meta , reads]]
            }
            .groupTuple()
            .map { _sample_name, grouped_reads ->
                // groupTuple is unordered. Sort before concatenating to
                // ensure consistent FASTQ read order and reproducible
                // downstream results (alignments, UMIs, variants).
                def sorted = grouped_reads.sort(false) { it -> it[1].name }
                def metas = sorted.collect{it -> it[0]}
                def files = sorted.collect{it -> it[1]}.flatten()
                return [metas[0], files]
            }

        CAT_FASTQ (
            ch_input_reads
        )

        // `.collect()` restores the value-channel semantics lost by `combine`, so that the
        // reference can be reused by every sample inside UMI_PROCESSING
        def ch_fasta_fai_dict = ch_genome_fasta
            .combine(ch_genome_fai)
            .combine(ch_dict)
            .map { meta, fasta, _meta_fai, fai, _meta_dict, dict ->
                [meta, fasta, fai, dict]
            }
            .collect()

        UMI_PROCESSING(
            CAT_FASTQ.out.reads,
            ch_fasta_fai_dict,
            ch_bwamem2_index,
            "paired",
            "bwa-mem2",
            params.duplex,
            params.min_reads,
            val_min_baseq,
            params.max_base_error_rate
        )

        SAMTOOLS_INDEX(
            UMI_PROCESSING.out.mappedconsensusbam
        )

        ch_aligned_bam = UMI_PROCESSING.out.mappedconsensusbam
            .join(SAMTOOLS_INDEX.out.index)

    } else {

        //
        // MODULE: Run FastP
        //
        FASTP (
            ch_samplesheet.map { meta, reads -> [meta, reads, []] }, // adapter_fasta: not used in this pipeline
            params.discard_trimmed_pass,
            params.save_trimmed_fail,
            params.save_merged
        )

        ch_multiqc_files = ch_multiqc_files.mix(FASTP.out.json.collect{it -> it[1]}.ifEmpty([]))

        ALIGNMENT(
            ch_bwamem2_index,
            ch_genome_fai,
            ch_genome_fasta,
            FASTP.out.reads,
        )

        ch_multiqc_files = ch_multiqc_files.mix(ALIGNMENT.out.dedup_metrics.collect{it -> it[1]}.ifEmpty([]))
        ch_aligned_bam = ALIGNMENT.out.dedup_bam
            .join(ALIGNMENT.out.dedup_bai)
    }

    //
    // SUBWORKFLOW: QC of aligned BAM files
    //

    QC_ALIGNMENT(
        ch_aligned_bam,
        ch_dict,
        ch_genome_fai,
        ch_genome_fasta,
        ch_interval_list
    )

    //
    // SUBWORKFLOW: Somatic SNV and INDELs Calling
    //

    // Branch samples by tumor/normal
    ch_aligned_bam
        .branch { meta, _bam, _bai ->
            tumor: meta.sample_type == "tumor"
            normal: meta.sample_type == "normal"
        }
        .set { samples }

    // Prepare tumor channel with case_id as key
    tumor_ch = samples.tumor
        .map { meta, bam, bai ->
            [meta.case_id, meta, bam, bai]
        }

    // Prepare normal channel with case_id as key
    normal_ch = samples.normal
        .map { meta, bam, bai ->
            [meta.case_id, meta, bam, bai]
        }

    // Join tumor and normal by case_id and create somatic calling format
    ch_call_somatic_snvs_in = ch_aligned_bam
        .map {meta, bam, bai -> [meta.case_id, meta.sample_type, meta, bam, bai] }
        .groupTuple() // Group by case_id
        .map { case_id, sample_type_list, meta_list, bam_list, bai_list ->

            def tumor_index = sample_type_list.indexOf("tumor")
            def tumor_meta = meta_list[tumor_index]
            def tumor_bai  = bai_list[tumor_index]
            def tumor_bam  = bam_list[tumor_index]

            // Create comprehensive meta map
            def meta = [
                id: case_id,
                case_id: case_id,
                tumor_id: tumor_meta.id,
                tumor_sample: tumor_meta.sample_name,
                analysis_type: tumor_meta.analysis_type,
            ]

            if (meta.analysis_type == "tumor_only") {
                return [meta, tumor_bam, tumor_bai, [], []]
            }
            else {
                def normal_index = sample_type_list.indexOf("normal")
                def normal_meta = meta_list[normal_index]
                def normal_bam = bam_list[normal_index]
                def normal_bai = bai_list[normal_index]

                meta.normal_id = normal_meta.id
                meta.normal_sample = normal_meta.sample_name

                return [meta, tumor_bam, tumor_bai, normal_bam, normal_bai]
            }
        }

    // genome version for sage and gripss
    def genome_version = val_genome.equals("GRCh37") ? '37' : '38'

    CALL_SOMATIC_SNVS (
        ch_call_somatic_snvs_in,
        ch_hmf_ensembl_data,
        ch_ensembl_vep_cache,
        ch_genome_fai,
        ch_genome_fasta,
        ch_dict,
        ch_germline_resource.collect{it -> it[1]},
        ch_germline_resource_tbi.collect{it -> it[1]},
        ch_interval_list.collect{ it -> it[1] },
        ch_mutect2_pon_vcf.map{ it -> it[1] },
        ch_mutect2_pon_tbi.map{ it -> it[1] },
        ch_sage_highconf_regions,
        ch_sage_known_hotspots_somatic,
        ch_sage_pon,
        val_ensemblvep_version,
        val_genome,
        genome_version,
        val_min_baseq,
        val_sage_hotspot_tumor_qual,
        val_sage_min_map_quality,
        val_sage_min_tumor_qual,
        val_sage_min_tumor_vaf,
        val_vep_species,
    )

    ch_versions = ch_versions.mix(CALL_SOMATIC_SNVS.out.versions)

    //
    // GERMLINE Variant calling and classification
    //

    // CALL_GERMLINE_SNVS for tumor-normal analyses
    ch_germline_input = normal_ch
        .combine(ch_interval_list)
        .map { _case_id, meta, bam, bai, _meta_intervals, intervals ->
            [meta, bam, bai, intervals, []]
        }


    CALL_GERMLINE_SNVS(
        ch_germline_input,  // normal samples only
        ch_dbsnp_vcf,
        ch_dbsnp_vcf_tbi,
        ch_dict,
        ch_genome_fai,
        ch_genome_fasta,
        ch_ensembl_vep_cache,
        val_ensemblvep_version,
        val_genome,
        val_vep_species,
    )

    // CLASSIFY_TUMOR_ONLY_SNVS for tumor-only analyses
    ch_classify_tumor_only_snvs_in = CALL_SOMATIC_SNVS.out.vep_vcf
        .filter {
            meta, _vcf ->
            meta.analysis_type == "tumor_only"
        }

    CLASSIFY_TUMOR_ONLY_SNVS(
        ch_classify_tumor_only_snvs_in,
        val_tumor_only_gnomad_af_threshold
    )

    // Ensure correct output file for each analysis type
    // - tumor_normal analysis: from CALL_SOMATIC_SNVS
    // - tumor_only analysis: from CLASSIFY_TUMOR_ONLY_SNVS

    ch_somatic_vcf = CALL_SOMATIC_SNVS.out.somatic_vcf
        .filter { meta, _vcf -> meta.analysis_type == "tumor_normal" }
        .mix(CLASSIFY_TUMOR_ONLY_SNVS.out.somatic_vcf)

    ch_somatic_tbi = CALL_SOMATIC_SNVS.out.somatic_tbi
        .filter { meta, _tbi -> meta.analysis_type == "tumor_normal" }
        .mix(CLASSIFY_TUMOR_ONLY_SNVS.out.somatic_tbi)

    //
    // SUBWORKFLOW: CNV Calling
    //

    CALL_CNVS(
        ch_aligned_bam,
        ch_curation_ann,
        ch_jumble_ref,
    )

    //
    // SUBWORKFLOW: SV Calling
    //

    CALL_SVS(
        ch_aligned_bam,
        ch_genome_fai,
        ch_genome_fasta,
        ch_gridss_config,
        ch_gridss_index,
        ch_gridss_known_fusions,
        ch_gridss_pon_breakends,
        ch_gridss_pon_breakpoints,
        ch_gridss_repeatmasker_annotations,
        ch_targets_bed,
        genome_version,
    )

    //
    // SUBWORKFLOW: Annotate Germline Variants with Tumor AF
    //

    // The germline VCFs carry the normal meta, so they are re-keyed on `case_id`
    // to be joined with the tumor BAM. The tumor meta is kept downstream.
    def ch_germline_vep_vcf_by_case = CALL_GERMLINE_SNVS.out.vep_vcf
        .join(CALL_GERMLINE_SNVS.out.vep_tbi)
        .map { meta, vep_vcf, vep_tbi ->
            return [meta.case_id, vep_vcf, vep_tbi]
        }

    def ch_germline_taf_input = tumor_ch
        .join(ch_germline_vep_vcf_by_case)
        .map { _case_id, meta, tumor_bam, tumor_bai, germline_vcf, germline_tbi ->
            return [meta, tumor_bam, tumor_bai, germline_vcf, germline_tbi]
        }

    ANNOTATE_GERMLINE_TAF(
        ch_germline_taf_input,
        ch_genome_fasta,
        ch_genome_fai,
        ch_dict
    )

    //
    // MODULE: Prepare Heterozygous SNPs for Frankenplot BAF plotting
    //

    def ch_germline_vcf_by_case = CALL_GERMLINE_SNVS.out.haplotypecaller_vcf
        .join(CALL_GERMLINE_SNVS.out.haplotypecaller_tbi)
        .map { meta, vcf, tbi ->
            return [meta.case_id, vcf, tbi]
        }

    def ch_hetsnps_input = tumor_ch
        .join(ch_germline_vcf_by_case)
        .map { _case_id, meta, tumor_bam, tumor_bai, germline_vcf, germline_tbi ->
            return [meta, germline_vcf, germline_tbi, tumor_bam, tumor_bai]
        }

    PREPARE_HETSNPS_FOR_FRANKENPLOT(
        ch_hetsnps_input
    )

    //
    // SUBWORKFLOW: Tumor Biomarker Profiling (e.g. purity/ploidy, MSI, TMB, etc.)
    //

    ch_tumor_cnr = CALL_CNVS.out.cnr
        .filter { meta, _cnr -> meta.sample_type == "tumor" }

    ch_tumor_seg = CALL_CNVS.out.seg
        .filter { meta, _seg -> meta.sample_type == "tumor" }

    PROFILE_TUMOR_BIOMARKERS(
        ch_tumor_cnr,
        ch_tumor_seg,
        CALL_SOMATIC_SNVS.out.mutect2_unfiltered_vcf,
        ch_aligned_bam,
        ANNOTATE_GERMLINE_TAF.out.germline_taf_vcf,
        PREPARE_HETSNPS_FOR_FRANKENPLOT.out.vcf,
        CALL_CNVS.out.jumble_cns,
        CALL_CNVS.out.bins_csv,
        ch_msisensor2_models,
        CALL_SOMATIC_SNVS.out.vep_vcf,
    )

    //
    // Collate and save software versions
    //
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    def ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${val_outdir}/pipeline_info",
            name:  'autoseq_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        )

    //
    // MODULE: MultiQC
    //
    ch_multiqc_files = ch_multiqc_files.mix(FASTQC.out.zip.collect{it -> it[1]}.ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(QC_ALIGNMENT.out.multiple_metrics.collect{it -> it[1]}.ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(QC_ALIGNMENT.out.hs_metrics.collect{it -> it[1]}.ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(QC_ALIGNMENT.out.flagstat.collect{it -> it[1]}.ifEmpty([]))


    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    def ch_multiqc_custom_methods_description = val_multiqc_methods_description
        ? file(val_multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
    ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))

    MULTIQC(
        ch_multiqc_files.flatten().collect().map { files ->
            [
                [id: 'autoseq'],
                files,
                val_multiqc_config
                    ? file(val_multiqc_config, checkIfExists: true)
                    : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                val_multiqc_logo ? file(val_multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }
    )


    emit:
    annotated_cns                  = CALL_CNVS.out.annotated_cns                                    // channel: [ val(meta), path(cns) ]
    bai                            = ch_aligned_bam.map { meta, _bam, bai -> [ meta, bai ] }        // channel: [ val(meta), path(bai) ]
    bam                            = ch_aligned_bam.map { meta, bam, _bai -> [ meta, bam ] }        // channel: [ val(meta), path(bam) ]
    cnr                            = CALL_CNVS.out.cnr                                              // channel: [ val(meta), path(cnr) ]
    cnv_plot_png                   = CALL_CNVS.out.cnv_plot_png                                     // channel: [ val(meta), path(png) ]
    contamination_table            = CALL_SOMATIC_SNVS.out.contamination_table                      // channel: [ val(meta), path(table) ]
    dpyd_csv                       = PROFILE_TUMOR_BIOMARKERS.out.dpyd_csv                          // channel: [ val(meta), path(csv) ]
    dpyd_json                      = PROFILE_TUMOR_BIOMARKERS.out.dpyd_json                         // channel: [ val(meta), path(json) ]
    flagstat                       = QC_ALIGNMENT.out.flagstat                                      // channel: [ val(meta), path(flagstat) ]
    frankenplot_html               = PROFILE_TUMOR_BIOMARKERS.out.frankenplot_html                  // channel: [ val(meta), path(html) ]
    frankenplot_png                = PROFILE_TUMOR_BIOMARKERS.out.frankenplot_png                   // channel: [ val(meta), path(png) ]
    germline_taf_tbi               = ANNOTATE_GERMLINE_TAF.out.germline_taf_tbi                     // channel: [ val(meta), path(tbi) ]
    germline_taf_vcf               = ANNOTATE_GERMLINE_TAF.out.germline_taf_vcf                     // channel: [ val(meta), path(vcf) ]
    germline_tbi                   = CALL_GERMLINE_SNVS.out.haplotypecaller_tbi                     // channel: [ val(meta), path(tbi) ]
    germline_vcf                   = CALL_GERMLINE_SNVS.out.haplotypecaller_vcf                     // channel: [ val(meta), path(vcf) ]
    germline_vep_tbi               = CALL_GERMLINE_SNVS.out.vep_tbi                                 // channel: [ val(meta), path(tbi) ]
    germline_vep_vcf               = CALL_GERMLINE_SNVS.out.vep_vcf                                 // channel: [ val(meta), path(vcf) ]
    gripss_germline_filtered_vcf   = CALL_SVS.out.gripss_germline_filtered_vcf                      // channel: [ val(meta), path(vcf), path(tbi) ]
    gripss_germline_unfiltered_vcf = CALL_SVS.out.gripss_germline_unfiltered_vcf                    // channel: [ val(meta), path(vcf), path(tbi) ]
    gripss_somatic_filtered_vcf    = CALL_SVS.out.gripss_somatic_filtered_vcf                       // channel: [ val(meta), path(vcf), path(tbi) ]
    gripss_somatic_unfiltered_vcf  = CALL_SVS.out.gripss_somatic_unfiltered_vcf                     // channel: [ val(meta), path(vcf), path(tbi) ]
    hetsnps_tbi                    = PREPARE_HETSNPS_FOR_FRANKENPLOT.out.tbi                        // channel: [ val(meta), path(tbi) ]
    hetsnps_vcf                    = PREPARE_HETSNPS_FOR_FRANKENPLOT.out.vcf                        // channel: [ val(meta), path(vcf) ]
    hs_metrics                     = QC_ALIGNMENT.out.hs_metrics                                    // channel: [ val(meta), path(metrics) ]
    jumble_cns                     = CALL_CNVS.out.jumble_cns                                       // channel: [ val(meta), path(cns) ]
    likely_germline_tbi            = CLASSIFY_TUMOR_ONLY_SNVS.out.likely_germline_tbi               // channel: [ val(meta), path(tbi) ]
    likely_germline_vcf            = CLASSIFY_TUMOR_ONLY_SNVS.out.likely_germline_vcf               // channel: [ val(meta), path(vcf) ]
    msi_distribution               = PROFILE_TUMOR_BIOMARKERS.out.msi_distribution                  // channel: [ val(meta), path(dis) ]
    msi_score                      = PROFILE_TUMOR_BIOMARKERS.out.msi_score                         // channel: [ val(meta), path(msi) ]
    msi_somatic                    = PROFILE_TUMOR_BIOMARKERS.out.msi_somatic                       // channel: [ val(meta), path(somatic) ]
    multiple_metrics               = QC_ALIGNMENT.out.multiple_metrics                              // channel: [ val(meta), path(metrics) ]
    multiqc_report                 = MULTIQC.out.report.map { _meta, report -> [report] }.toList()  // channel: /path/to/multiqc_report.html
    mutect2_stats                  = CALL_SOMATIC_SNVS.out.mutect2_stats                            // channel: [ val(meta), path(stats) ]
    mutect2_tbi                    = CALL_SOMATIC_SNVS.out.mutect2_filtered_tbi                     // channel: [ val(meta), path(tbi) ]
    mutect2_vcf                    = CALL_SOMATIC_SNVS.out.mutect2_filtered_vcf                     // channel: [ val(meta), path(vcf) ]
    profile_bedgraph               = CALL_CNVS.out.profile_bedgraph                                 // channel: [ val(meta), path(bedgraph) ]
    purecn_csv                     = PROFILE_TUMOR_BIOMARKERS.out.purecn_csv                        // channel: [ val(meta), path(csv) ]
    purecn_pdf                     = PROFILE_TUMOR_BIOMARKERS.out.purecn_pdf                        // channel: [ val(meta), path(pdf) ]
    sage_tbi                       = CALL_SOMATIC_SNVS.out.sage_tbi                                 // channel: [ val(meta), path(tbi) ]
    sage_vcf                       = CALL_SOMATIC_SNVS.out.sage_vcf                                 // channel: [ val(meta), path(vcf) ]
    seg                            = CALL_CNVS.out.seg                                              // channel: [ val(meta), path(seg) ]
    segments_bedgraph              = CALL_CNVS.out.segments_bedgraph                                // channel: [ val(meta), path(bedgraph) ]
    somatic_tbi                    = ch_somatic_tbi                                                 // channel: [ val(meta), path(tbi) ]
    somatic_vcf                    = ch_somatic_vcf                                                 // channel: [ val(meta), path(vcf) ]
    vep_tbi                        = CALL_SOMATIC_SNVS.out.vep_tbi                                  // channel: [ val(meta), path(tbi) ]
    vep_vcf                        = CALL_SOMATIC_SNVS.out.vep_vcf                                  // channel: [ val(meta), path(vcf) ]
    versions                       = ch_versions                                                    // channel: [ path(versions.yml) ]

}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
