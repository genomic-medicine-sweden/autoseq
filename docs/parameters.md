# genomic-medicine-sweden/autoseq pipeline parameters

This Pipeline analyses the targeted panel sequencing data from liquid biopsy samples with more accuracy

## Input/output options

Define where the pipeline should find input data and save output data.

| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `input` | Path to comma-separated file containing information about the samples in the experiment. <details><summary>Help</summary><small>You will need to create a design file with information about the samples in your experiment before running the pipeline. Use this parameter to specify its location. It has to be a comma-separated file with 3 columns, and a header row.</small></details>| `string` |  | True |  |
| `outdir` | The output directory where the results will be saved. You have to use absolute paths to storage on Cloud infrastructure. | `string` | ./results | True |  |
| `email` | Email address for completion summary. <details><summary>Help</summary><small>Set this parameter to your e-mail address to get a summary e-mail with details of the run sent to you when the workflow exits. If set in your user config file (`~/.nextflow/config`) then you don't need to specify this on the command line for every run.</small></details>| `string` |  |  |  |
| `multiqc_title` | MultiQC report title. Printed as page header, used for filename if not otherwise specified. | `string` |  |  |  |

## Reference genome options

Reference genome related files and options required for the workflow.

| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `genome` | Name of iGenomes reference. (accepted: `GRCh37`\|`GRCh38`) <details><summary>Help</summary><small>If using a reference genome configured in the pipeline using iGenomes, use this parameter to give the ID for the reference. This is then used to build the full paths for all required reference genome files e.g. `--genome GRCh38`. <br><br>See the [nf-core website docs](https://nf-co.re/usage/reference_genomes) for more details.</small></details>| `string` | GRCh37 |  |  |
| `igenomes_ignore` | Do not load the iGenomes reference config. <details><summary>Help</summary><small>Do not load `igenomes.config` when running the pipeline. You may choose this option if you observe clashes between custom parameters and those supplied in `igenomes.config`.</small></details>| `boolean` | True |  | True |
| `igenomes_base` | The base path to the igenomes reference files | `string` | s3://ngi-igenomes/igenomes/ |  | True |
| `genome_fasta` | Path to reference genome FASTA. <details><summary>Help</summary><small>Mandatory. Must end with `.fa` or `.fasta`.</small></details>| `string` |  | True |  |
| `genome_fai` | Path to reference genome FAI. <details><summary>Help</summary><small>Mandatory. Must end with `.fai`.</small></details>| `string` |  | True |  |
| `genome_dict` | Path to reference genome dict. <details><summary>Help</summary><small>Mandatory. Must end with `.dict`.</small></details>| `string` |  | True |  |
| `bwamem2_index` | Path to reference genome bwa-mem2 index. <details><summary>Help</summary><small>Optional. If not provided, the bwa-mem2 index is built from `--genome_fasta`. Must be an existing directory.</small></details>| `string` |  |  |  |
| `dbsnp_vcf` | Path to dbSNP VCF file for variant annotation. <details><summary>Help</summary><small>Optional. Must end with `.vcf.gz`.</small></details>| `string` |  |  |  |
| `dbsnp_vcf_tbi` | Path to dbSNP VCF tabix index file. <details><summary>Help</summary><small>Optional. Must end with `.vcf.gz.tbi`.</small></details>| `string` |  |  |  |
| `germline_resource` | Path to germline resource file. <details><summary>Help</summary><small>Mandatory. Must end with `.vcf.gz`.</small></details>| `string` |  | True |  |
| `germline_resource_tbi` | Path to germline resource tabix index file. <details><summary>Help</summary><small>Mandatory. Must end with `.vcf.gz.tbi`.</small></details>| `string` |  | True |  |
| `sage_known_hotspots_somatic` | Path to known somatic hotspots file for SAGE. <details><summary>Help</summary><small>Mandatory. Must end with `.vcf.gz`.</small></details>| `string` |  | True |  |
| `sage_highconf_regions` | Path to high confidence regions file for SAGE. <details><summary>Help</summary><small>Mandatory. Must end with `.bed` or `.bed.gz`.</small></details>| `string` |  | True |  |
| `sage_pon` | Path to Panel of Normals file for SAGE. <details><summary>Help</summary><small>Mandatory. Must end with `.tsv` or `.tsv.gz`.</small></details>| `string` |  | True |  |
| `ensembl_vep_cache` | Path to Ensembl VEP cache directory or a `.tar.gz` archive of it. <details><summary>Help</summary><small>Mandatory. Can be either a directory or a `.tar.gz` archive, which is extracted at runtime.</small></details>| `string` |  | True |  |
| `hmf_ensembl_data` | Path to HMF Ensembl data resources directory or a `.tar.gz` archive of it. <details><summary>Help</summary><small>Mandatory. Can be either a directory or a `.tar.gz` archive, which is extracted at runtime.</small></details>| `string` |  | True |  |
| `curation_ann` | Path to curation annotation file. <details><summary>Help</summary><small>Mandatory. Must end with `.csv`.</small></details>| `string` |  | True |  |
| `gridss_index` | Path to GRIDSS genome index directory or a `.tar.gz` archive of it. <details><summary>Help</summary><small>Mandatory. Can be either a directory or a `.tar.gz` archive, which is extracted at runtime.</small></details>| `string` |  | True |  |
| `gridss_config` | Path to GRIDSS configuration file. <details><summary>Help</summary><small>Optional. Must end with `.properties`.</small></details>| `string` |  |  |  |
| `gridss_pon_breakends` | Path to GRIDSS Panel of Normals breakends file. <details><summary>Help</summary><small>Mandatory. Must end with `.bed` or `.bed.gz`.</small></details>| `string` |  | True |  |
| `gridss_pon_breakpoints` | Path to GRIDSS Panel of Normals breakpoints file. <details><summary>Help</summary><small>Mandatory. Must end with `.bedpe` or `.bedpe.gz`.</small></details>| `string` |  | True |  |
| `gridss_known_fusions` | Path to known fusions file for GRIDSS. <details><summary>Help</summary><small>Mandatory. Must end with `.bedpe` or `.bedpe.gz`.</small></details>| `string` |  | True |  |
| `gridss_repeatmasker_annotations` | Path to RepeatMasker annotations for GRIDSS. <details><summary>Help</summary><small>Mandatory. Must end with `.fa`, `.fasta`, `.fa.gz` or `.fasta.gz`.</small></details>| `string` |  | True |  |
| `targets_bed` | Path to the BED file containing target regions. <details><summary>Help</summary><small>Mandatory. Must end with `.bed` or `.bed.gz`.</small></details>| `string` |  | True |  |
| `interval_list` | Path to the slopped interval list file. <details><summary>Help</summary><small>Mandatory. Must end with `.interval_list`.</small></details>| `string` |  | True |  |
| `jumble_ref` | Path to the reference RDS (R data object) for Jumble. <details><summary>Help</summary><small>Mandatory. Must end with `.rds` or `.RDS`.</small></details>| `string` |  | True |  |

## Other options

Other options specific to this pipeline.

| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `trim_fastq` | Enable FASTQ trimming <details><summary>Help</summary><small>When enabled, performs quality and adapter trimming on input FASTQ files</small></details>| `boolean` | True |  |  |
| `discard_trimmed_pass` | Discard reads that pass trimming filters <details><summary>Help</summary><small>When true, discards reads that successfully pass all trimming criteria</small></details>| `boolean` |  |  |  |
| `save_trimmed_fail` | Save reads that fail trimming filters <details><summary>Help</summary><small>When true, saves reads that fail trimming quality filters to separate files</small></details>| `boolean` |  |  |  |
| `save_merged` | Save merged read pairs <details><summary>Help</summary><small>When true, saves successfully merged paired-end reads to output files</small></details>| `boolean` |  |  |  |
| `umi_structure` | UMI structure pattern for read processing <details><summary>Help</summary><small>Defines the UMI structure pattern. Format: 3M2S+T 3M2S+T where M=molecular barcode, S=spacer, T=template, + indicates read break</small></details>| `string` |  |  |  |
| `duplex` | Enable duplex UMI processing <details><summary>Help</summary><small>When enabled, processes UMIs in duplex mode for improved accuracy</small></details>| `boolean` | True |  |  |
| `min_reads` | Minimum number of reads required <details><summary>Help</summary><small>Space-separated values specifying minimum read counts for different processing stages</small></details>| `string` | 1 1 0 |  |  |
| `min_baseq` | Minimum base quality score <details><summary>Help</summary><small>Minimum Phred quality score required for bases to be considered high quality</small></details>| `integer` | 30 |  |  |
| `max_base_error_rate` | Maximum base error rate allowed <details><summary>Help</summary><small>Maximum allowable error rate for bases (0.0 = no errors allowed, 1.0 = all errors allowed)</small></details>| `number` | 0.0 |  |  |
| `sage_min_tumor_vaf` |  | `number` | 0.0002 |  |  |
| `sage_hotspot_tumor_qual` |  | `integer` | 150 |  |  |
| `sage_min_tumor_qual` |  | `integer` | 250 |  |  |
| `sage_min_map_quality` |  | `integer` | 20 |  |  |
| `ensemblvep_version` | Version of Ensembl VEP to use | `integer` | 115 |  |  |
| `cancer_type` | Cancer project code for gene-specific annotation. (accepted: `PANCANCER`\|`CBC`\|`CCR`\|`CEC`\|`COV`\|`SARC`) <details><summary>Help</summary><small>Specifies the project shorthand used to filter the master curation file. This ensures that CNV segments are annotated with comments relevant to the specific cancer biology being studied.</small></details>| `string` | PANCANCER |  |  |
| `vep_species` | Species name for Ensembl VEP annotation | `string` | homo_sapiens |  |  |
| `maxnonclonal` | Maximum fraction of subclonal variants allowed; used by PureCN to filter solutions with high subclonality | `number` | 0.2 |  |  |
| `minpurity` | Minimum tumour purity estimate accepted by PureCN; solutions below this threshold are discarded | `number` | 0.05 |  |  |
| `purecn_error` | Expected sequencing error rate passed to PureCN for modelling variant allele frequencies | `number` | 0.0005 |  |  |
| `minaf` | Minimum variant allele frequency for a SNV to be considered by PureCN | `number` | 0.01 |  |  |

## Generic options

Less common options for the pipeline, typically set in a config file.

| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `version` | Display version and exit. | `boolean` |  |  | True |
| `validate_params` | Boolean whether to validate parameters against the schema at runtime | `boolean` | True |  | True |
| `trace_report_suffix` | Suffix to add to the trace report filename. Default is the date and time in the format yyyy-MM-dd_HH-mm-ss. | `string` |  |  | True |
| `publish_dir_mode` | Method used to save pipeline results to output directory. (accepted: `symlink`\|`rellink`\|`link`\|`copy`\|`copyNoFollow`\|`move`) <details><summary>Help</summary><small>The Nextflow `publishDir` option specifies which intermediate files should be saved to the output directory. This option tells the pipeline what method should be used to move these files. See [Nextflow docs](https://www.nextflow.io/docs/latest/process.html#publishdir) for details.</small></details>| `string` | copy |  | True |
| `email_on_fail` | Email address for completion summary, only when pipeline fails. <details><summary>Help</summary><small>An email address to send a summary email to when the pipeline is completed - ONLY sent if the pipeline does not exit successfully.</small></details>| `string` |  |  | True |
| `plaintext_email` | Send plain-text email instead of HTML. | `boolean` |  |  | True |
| `max_multiqc_email_size` | File size limit when attaching MultiQC reports to summary emails. | `string` | 25.MB |  | True |
| `monochrome_logs` | Do not use coloured log outputs. | `boolean` |  |  | True |
| `multiqc_config` | Custom config file to supply to MultiQC. | `string` |  |  | True |
| `multiqc_logo` | Custom logo file to supply to MultiQC. File name must also be set in the MultiQC config file | `string` |  |  | True |
| `multiqc_methods_description` | Custom MultiQC yaml file containing HTML including a methods description. | `string` |  |  |  |
| `pipelines_testdata_base_path` | Base URL or local path to location of pipeline test dataset files | `string` | https://raw.githubusercontent.com/genomic-medicine-sweden/test-datasets/autoseq/ |  | True |
| `help` | Display the help message. | `['boolean', 'string']` |  |  |  |
| `help_full` | Display the full detailed help message. | `boolean` |  |  |  |
| `show_hidden` | Display hidden parameters in the help message (only works when --help or --help_full are provided). | `boolean` |  |  |  |

## Other parameters

| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `config_profile_name` |  | `string` |  |  |  |
| `config_profile_description` |  | `string` |  |  |  |
| `custom_config_version` |  | `string` | master |  |  |
| `custom_config_base` |  | `string` | https://raw.githubusercontent.com/nf-core/configs/master |  |  |
| `config_profile_contact` |  | `string` |  |  |  |
| `config_profile_url` |  | `string` |  |  |  |
