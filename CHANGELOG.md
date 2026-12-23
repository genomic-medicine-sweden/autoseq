# genomic-medicine-sweden/autoseq: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.0.0dev - [unreleased<!-- TODO nf-core: replace with date on release -->]

Initial release of genomic-medicine-sweden/autoseq, created with the [nf-core](https://nf-co.re/) template.

### `Added`

- [ #1 ](https://github.com/imsarath/nf-autoseq/pull/1) Added subworkflow for BAM QC, Reference genome configuration and nf-test integration
- [ #3 ](https://github.com/imsarath/nf-autoseq/pull/3) Added subworkflow for somatic variant callers - GATK4 MuTect2, Hmftools - SAGE somatic
- [ #7 ](https://github.com/imsarath/nf-autoseq/pull/7) Added subworkflow for cnv calling (Jumble) and cancer-specific information annotations.
- [ #13 ](https://github.com/imsarath/nf-autoseq/pull/13) Added subworkflow for structural variant calling - GRIDSS
- [ #16 ](https://github.com/imsarath/nf-autoseq/pull/16) Added subworkflow for germline variant calling - GATK4 haplotypecaller and minor bug fixes
- [ #19 ](https://github.com/imsarath/nf-autoseq/pull/19) Repo setup for Genome Medicine Sweden Org
- [ #21 ](https://github.com/genomic-medicine-sweden/nf-autoseq/pull/21) Added sub-workflow for tumor biomarker profiling - purecn-run and typeDPYD
- [ #40 ](https://github.com/genomic-medicine-sweden/autoseq/pull/40) Added nf-test for the `ANNOTATE_CNVS` local module covering somatic, germline, and stub cases.
- [ #42 ](https://github.com/genomic-medicine-sweden/autoseq/pull/42) Added nf-test for `gridss/extract_overlapping_fragments` module.
- [ #43 ](https://github.com/genomic-medicine-sweden/autoseq/pull/43) Added nf-test for the `gridss/preprocess` local module covering a targeted BAM scenario and stub case.
- [ #50 ](https://github.com/genomic-medicine-sweden/autoseq/pull/50) Added `PREPARE_REFERENCES` subworkflow to build the BWA-MEM2 index and untar the VEP cache, GRIDSS index and HMF ensembl_data references, with nf-test coverage.
- [ #55 ](https://github.com/genomic-medicine-sweden/autoseq/pull/55) Enabled an end-to-end `-profile test` run of the paired tumor/normal workflow on real GRCh37 test data.
- [ #71 ](https://github.com/genomic-medicine-sweden/autoseq/pull/71) Added a `test_umi` profile and pipeline-level nf-test covering the UMI alignment branch on paired tumor/normal test data.
- [ #85 ](https://github.com/genomic-medicine-sweden/autoseq/pull/85) Added nf-test and `meta.yml` for the `ALIGNMENT` subworkflow covering a multi-lane tumor sample and a stub case.
- [ #86 ](https://github.com/genomic-medicine-sweden/autoseq/pull/86) Added nf-test and `meta.yml` for the `QC_ALIGNMENT` subworkflow covering a tumor BAM with the panel interval list and a stub case.
- [ #87 ](https://github.com/genomic-medicine-sweden/autoseq/pull/87) Added nf-test and `meta.yml` for the `CALL_CNVS` subworkflow covering paired tumor/normal samples and a stub case.
- [ #88 ](https://github.com/genomic-medicine-sweden/autoseq/pull/88) Added nf-test and `meta.yml` for the `CALL_GERMLINE_SNVS` subworkflow covering a normal sample with the panel interval list and a stub case.
- [ #89 ](https://github.com/genomic-medicine-sweden/autoseq/pull/89) Added nf-test and `meta.yml` for the `CALL_SVS` subworkflow covering a paired tumor/normal case and a stub case.
- [ #90 ](https://github.com/genomic-medicine-sweden/autoseq/pull/90) Added nf-test and `meta.yml` for the `CALL_SOMATIC_SNVS` subworkflow covering a paired tumor/normal case and a stub case.
- [ #91 ](https://github.com/genomic-medicine-sweden/autoseq/pull/91) Added the `channelFromPathWithMeta` helper to build `[[id:...], file]` reference channels from a path, or `channel.empty()` when the path is null.
- [ #96 ](https://github.com/genomic-medicine-sweden/autoseq/pull/96) Added the `ANNOTATE_GERMLINE_TAF` subworkflow to annotate germline variants with the tumor allele fraction, with nf-test and `meta.yml`.
- [ #104 ](https://github.com/genomic-medicine-sweden/autoseq/pull/104) Added nf-test and `meta.yml` for the `JUMBLE_RUN` module.
- [ #103 ](https://github.com/genomic-medicine-sweden/autoseq/pull/103) Added the `PREPARE_HETSNPS_FOR_FRANKENPLOT` local module and its `prepare_hetsnps_for_frankenplot.py` script, which filters a germline VCF to heterozygous SNVs and appends a sample column with BAM-derived `GT`, `DP` and `AD` for Frankenplot BAF plotting, with nf-test and `meta.yml`.
- [ #109 ](https://github.com/genomic-medicine-sweden/autoseq/pull/109) Added the `JUMBLE_FRANKENPLOT` module to render the Frankenplot HTML genome report, with nf-test and `meta.yml`.
- [ #115 ](https://github.com/genomic-medicine-sweden/autoseq/pull/115) Integrated the `PREPARE_HETSNPS_FOR_FRANKENPLOT` module into the `AUTOSEQ` workflow, publishing the heterozygous SNP VCF to `snvs/germline`.
- [ #114 ](https://github.com/genomic-medicine-sweden/autoseq/pull/114) Integrated the `ANNOTATE_GERMLINE_TAF` subworkflow into the `AUTOSEQ` workflow, publishing the tumor allele fraction VCF to `snvs/germline`.
- [ #126 ](https://github.com/genomic-medicine-sweden/autoseq/pull/126) Added nf-test and `meta.yml` for the `SAGE_SOMATIC` module.
- [ #123 ](https://github.com/genomic-medicine-sweden/autoseq/pull/123) Integrated the `JUMBLE_FRANKENPLOT` module into the `PROFILE_TUMOR_BIOMARKERS` subworkflow, joining the Jumble CNV results, somatic and germline VCFs, heterozygous SNPs and normal DPYD typing per case, and publishing the HTML genome report to `frankenplot/`.
- [ #134 ](https://github.com/genomic-medicine-sweden/autoseq/pull/134) Added nf-test for the `GRIPSS_SOMATIC` module covering targeted, untargeted and stub cases.
- [ #135 ](https://github.com/genomic-medicine-sweden/autoseq/pull/135) Added nf-test for the `GRIPSS_GERMLINE` module covering targeted, untargeted and stub cases.
- [ #136 ](https://github.com/genomic-medicine-sweden/autoseq/pull/136) Added nf-test for the `SOMATIC_VCFMERGE` module covering Mutect2 and SAGE VCFs and a stub case.
- [ #142 ](https://github.com/genomic-medicine-sweden/autoseq/pull/142) Added nf-test for the `PREPARE_REFERENCES` subworkflow covering scenario where no indexing of reference genome or untarring of reference file directories is needed.
- [ #151 ](https://github.com/genomic-medicine-sweden/autoseq/pull/151) Added logic in samplesheet processing for determining analysis type ("tumor_only" or "tumor_normal") based on case configuration. Analysis type information is added to the meta of each sample entry.
- [ #146 ](https://github.com/genomic-medicine-sweden/autoseq/pull/146) Added MSIsensor2 MSI detection on tumor BAMs to the `PROFILE_TUMOR_BIOMARKERS` subworkflow, publishing the results to `msi/`.
- [ #161 ](https://github.com/genomic-medicine-sweden/autoseq/pull/161) Added the `CLASSIFY_TUMOR_ONLY_SNVS` local module to split tumor-only VCFs into likely somatic and likely germline VCFs.
- [ #146 ](https://github.com/genomic-medicine-sweden/autoseq/pull/146) Added the required `--msisensor2_models` input parameter, accepting the MSIsensor2 models directory or a `.tar.gz` archive of it, enforced by schema validation.
- [ #157 ](https://github.com/genomic-medicine-sweden/autoseq/pull/157) Added test config, profile and pipeline test for Tumor Only analyses.
- [ #162 ](https://github.com/genomic-medicine-sweden/autoseq/pull/162) Added test config, profile and pipeline test for Tumor Only UMI analyses.
- [ #172 ](https://github.com/genomic-medicine-sweden/autoseq/pull/172) Added the static Frankenplot tumour overview PNG as a `JUMBLE_FRANKENPLOT` module output.
- [ #172 ](https://github.com/genomic-medicine-sweden/autoseq/pull/172) Emitted the Frankenplot PNG from `PROFILE_TUMOR_BIOMARKERS` and published it to `frankenplot/` alongside the HTML report.
- [ #175 ](https://github.com/genomic-medicine-sweden/autoseq/pull/175) Added `mutect2_pon_vcf` and `mutect2_pon_tbi` input parameters.
- [ #176 ](https://github.com/genomic-medicine-sweden/autoseq/pull/176) Added Mutect2 PON file paths for tumor-only tests.
- [ #180 ](https://github.com/genomic-medicine-sweden/autoseq/pull/180) Added logic to skip `SAGE_SOMATIC` in `CALL_SOMATIC_SNVS` for tumor-only analyses.
- [ #181 ](https://github.com/genomic-medicine-sweden/autoseq/pull/181) Enable tumor only support for `CALL_SOMATIC_SNVS`.
- [ #190 ](https://github.com/genomic-medicine-sweden/autoseq/pull/190) Add tumor-only support to `GRIPSS_SOMATIC`.
- [ #192 ](https://github.com/genomic-medicine-sweden/autoseq/pull/192) Added tumor-only `CALL_SVS` subworkflow test.
- [ #194 ](https://github.com/genomic-medicine-sweden/autoseq/pull/194) Added `tumor_only_gnomad_af_threshold` input parameter.
- [ #195 ](https://github.com/genomic-medicine-sweden/autoseq/pull/195) Added `CLASSIFY_TUMOR_ONLY_SNVS` module for tumor-only analysis.
- [ #196 ](https://github.com/genomic-medicine-sweden/autoseq/pull/196) Added tumor-only support to `PROFILE_TUMOR_BIOMARKERS`.
- [ #197 ](https://github.com/genomic-medicine-sweden/autoseq/pull/197) Added tumor-only test for `CALL_CNVS`.

### `Changed`

- [ #35 ](https://github.com/genomic-medicine-sweden/nf-autoseq/pull/35) Refactor repository name from `nf-core/autoseq` to `genomic-medicine-sweden/autoseq`.
- [ #35 ](https://github.com/genomic-medicine-sweden/nf-autoseq/pull/35) Expanded `CONTRIBUTING.md` with detailed PR title conventions, review guidelines, and GMS-specific contribution workflow.
- [ #35 ](https://github.com/genomic-medicine-sweden/nf-autoseq/pull/35) Updated bug report and issue templates to remove nf-core Slack references and align with GMS organisation.
- [ #35 ](https://github.com/genomic-medicine-sweden/nf-autoseq/pull/35) Updated `README.md` contributors section.
- [ #36 ](https://github.com/genomic-medicine-sweden/autoseq/pull/36) Template update for nf-core/tools v4.0.2.
- [ #36 ](https://github.com/genomic-medicine-sweden/autoseq/pull/36) Updated multiqc module from 1.32 to 1.34 and fastqc module (included in the template update).
- [ #36 ](https://github.com/genomic-medicine-sweden/autoseq/pull/36) Updated the minimum required nextflow version to 25.10.4 (included in new template).
- [ #57 ](https://github.com/genomic-medicine-sweden/autoseq/pull/57) Regenerated the `PREPARE_REFERENCES` nf-test snapshot to match the updated HMF `ensembl_data` reference CSVs.
- [ #63 ](https://github.com/genomic-medicine-sweden/autoseq/pull/63) Updated the nf-core `fastq_create_umi_consensus_fgbio` subworkflow and its fgbio and samtools modules.
- [ #91 ](https://github.com/genomic-medicine-sweden/autoseq/pull/91) Reference channels in `main.nf` now use `channelFromPathWithMeta`.
- [ #95 ](https://github.com/genomic-medicine-sweden/autoseq/pull/95) Updated the contribution guidelines `docs/CONTRIBUTING.md` with new publishing strategy for pipeline outputs.
- [ #97 ](https://github.com/genomic-medicine-sweden/autoseq/pull/97) Updated the style conventions in `docs/CONTRIBUTING.md` with sorting rules for `include` statements and `take`/`emit`/`publish` blocks, and dropped the `ch_publish` bullets left over from the previous publishing strategy.
- [ #49 ](https://github.com/genomic-medicine-sweden/autoseq/pull/49) Replaced the nested `genomes {}` / `panels {}` config maps with flat reference-file params, passed as explicit `GENOMICMEDICINESWEDEN_AUTOSEQ` inputs instead of read from `params.*` inside the workflow.
- [ #49 ](https://github.com/genomic-medicine-sweden/autoseq/pull/49) Renamed `interval_list_slopped20` → `interval_list`, `ensembl_data_resources` → `hmf_ensembl_data`, `genome_gridss_index` → `gridss_index`, `ch_*` → `ch_gridss*` gridss reference channels and `ref_genome_*` → `genome_*`.
- [ #99 ](https://github.com/genomic-medicine-sweden/autoseq/pull/99) Replaced the local GRIDSS modules with the nf-core `gridss/extractoverlappingfragments`, `gridss/preprocess`, `gridss/assemble` and `gridss/call` modules in the `CALL_SVS` subworkflow, and removed `modules/local/gridss`.
- [ #99 ](https://github.com/genomic-medicine-sweden/autoseq/pull/99) `CALL_SVS` now indexes the targeted BAM with `SAMTOOLS_INDEX` and no longer takes the genome sequence dictionary, to match the inputs and outputs of the nf-core GRIDSS modules.
- [ #102 ](https://github.com/genomic-medicine-sweden/autoseq/pull/102) Updated the nf-core `bam_tumor_normal_somatic_variant_calling_gatk` subworkflow and its GATK4 modules, and adapted `CALL_SOMATIC_SNVS` to the new `alleles`/`alleles_tbi` inputs and the `[ meta, fai, gzi ]` index tuple.
- [ #104 ](https://github.com/genomic-medicine-sweden/autoseq/pull/104) Moved `modules/local/jumble` to `modules/local/jumble/run` and switched it to the `clinicalgenomics/jumble:0.5.5` container, with new `bins_csv`, `genes_csv`, `qc_csv` and `counts` outputs and updated the bedgraph column index values.
- [ #110 ](https://github.com/genomic-medicine-sweden/autoseq/pull/110) Replaced the single `meta.file`-tagged `autoseq_output` channel with one named emit per output, mixed by destination in the `publish`/`output` blocks.
- [ #110 ](https://github.com/genomic-medicine-sweden/autoseq/pull/110) Moved SNV outputs from `variants/` to `snvs/` and flattened the per-caller subdirectories, updating `docs/output.md` and the pipeline nf-test snapshots.
- [ #112 ](https://github.com/genomic-medicine-sweden/autoseq/pull/112) Updated the nf-core `utils_nextflow_pipeline` and `utils_nfcore_pipeline` subworkflows, so that `dumpParametersToJSON` serialises `Path`, `Duration`, `MemoryUnit` and `VersionNumber` params explicitly and resolves `outdir` as either a `Path` or a `String`.
- [ #113 ](https://github.com/genomic-medicine-sweden/autoseq/pull/113) Updated the nf-core `bwa/index`, `bwa/mem`, `bwamem2/index`, `bwamem2/mem` and `gatk4/markduplicates` modules and the `fastq_create_umi_consensus_fgbio` subworkflow. These modules now report their versions through the `versions` topic, so `ALIGNMENT` and `PREPARE_REFERENCES` no longer emit a `versions` channel.
- [ #120 ](https://github.com/genomic-medicine-sweden/autoseq/pull/120) Updated the nf-core `ensemblvep/vep` module to VEP 116.1, the optional GTF annotation source and the `versions` topic.
- [ #121 ](https://github.com/genomic-medicine-sweden/autoseq/pull/121) Updated the nf-core `fastp` module to fastp 1.3.6 and the `versions` topic.
- [ #117 ](https://github.com/genomic-medicine-sweden/autoseq/pull/117) Updated the nf-core `gatk4/haplotypecaller` module to GATK 4.7.0.0 and the `versions` topic.
- [ #118 ](https://github.com/genomic-medicine-sweden/autoseq/pull/118) Updated the nf-core `picard/collecthsmetrics`, `picard/collectmultiplemetrics`, `samtools/flagstat` and `samtools/index` modules to Picard 3.5.0, samtools 1.24 and the `versions` topic, so `QC_ALIGNMENT` no longer emits a `versions` channel.
- [ #119 ](https://github.com/genomic-medicine-sweden/autoseq/pull/119) Updated the nf-core `vt/decompose`, `vt/normalize` and `bcftools/filter` modules and the `bam_tumor_normal_somatic_variant_calling_gatk` subworkflow to bcftools 1.23.1 and the `versions` topic.
- [ #127 ](https://github.com/genomic-medicine-sweden/autoseq/pull/127) Sorted the `AUTOSEQ` workflow inputs alphabetically with type comments, and renamed them to match the reference channel names in `main.nf`.
- [ #124 ](https://github.com/genomic-medicine-sweden/autoseq/pull/124) The Mutect2 VCF is now a mandatory input to `PROFILE_TUMOR_BIOMARKERS`, so `PURECN_RUN` only runs for tumors with a VCF from the same case.
- [ #126 ](https://github.com/genomic-medicine-sweden/autoseq/pull/126) Switched the `SAGE_SOMATIC` module to the `versions` topic, so `CALL_SOMATIC_SNVS` no longer mixes its `versions.yml`.
- [ #129 ](https://github.com/genomic-medicine-sweden/autoseq/pull/129) Sorted the `ALIGNMENT` subworkflow inputs and outputs alphabetically with type comments, renamed its channels and moved its module options to `conf/subworkflows/alignment.config`.
- [ #131 ](https://github.com/genomic-medicine-sweden/autoseq/pull/131) Aligned the `QC_ALIGNMENT` subworkflow with the coding conventions.
- [ #132 ](https://github.com/genomic-medicine-sweden/autoseq/pull/132) Aligned the `CALL_GERMLINE_SNVS` subworkflow with the coding conventions.
- [ #133 ](https://github.com/genomic-medicine-sweden/autoseq/pull/133) Aligned the `CALL_CNVS` subworkflow with the coding conventions.
- [ #134 ](https://github.com/genomic-medicine-sweden/autoseq/pull/134) The `GRIPSS_SOMATIC` stub now writes gzip VCFs so the stub outputs can be snapshotted.
- [ #135 ](https://github.com/genomic-medicine-sweden/autoseq/pull/135) The `GRIPSS_GERMLINE` stub now writes gzip VCFs prefixed with `meta.tumor_id`, matching the GRIPSS output names.
- [ #136 ](https://github.com/genomic-medicine-sweden/autoseq/pull/136) The `SOMATIC_VCFMERGE` stub now writes a gzip VCF so the stub output can be snapshotted.
- [ #140 ](https://github.com/genomic-medicine-sweden/autoseq/pull/140) Aligned the `CALL_SVS` subworkflow with the coding conventions.
- [ #143 ](https://github.com/genomic-medicine-sweden/autoseq/pull/143) Upgraded `nf-test` version to 0.9.5 so that the CI check supports topic channels.
- [ #144 ](https://github.com/genomic-medicine-sweden/autoseq/pull/144) Switched `pipelines_testdata_base_path` to the `autoseq` branch of `genomic-medicine-sweden/test-datasets`.
- [ #145 ](https://github.com/genomic-medicine-sweden/autoseq/pull/145) Isolated the `CALL_SOMATIC_SNVS` nf-test config so it no longer relies on module options from the pipeline config.
- [ #141 ](https://github.com/genomic-medicine-sweden/autoseq/pull/141) Refactored `PREPARE_REFERENCES` subworkflow to adhere to the coding conventions.
- [ #138 ](https://github.com/genomic-medicine-sweden/autoseq/pull/138) Moved the `CALL_SOMATIC_SNVS` module options from `conf/modules.config` to `conf/subworkflows/call_somatic_snvs.config`.
- [ #147 ](https://github.com/genomic-medicine-sweden/autoseq/pull/147) Updated the nf-core `gridss/assemble` and `gridss/call` modules, which now symlink the BWA index files from the index directory.
- [ #148 ](https://github.com/genomic-medicine-sweden/autoseq/pull/148) Updated the `JUMBLE_RUN` and `JUMBLE_FRANKENPLOT` modules to the `clinicalgenomics/jumble:0.6.0` container.
- [ #149 ](https://github.com/genomic-medicine-sweden/autoseq/pull/149) Refactored samplesheet validation logic to decouple it from samplesheet processing.
- [ #150 ](https://github.com/genomic-medicine-sweden/autoseq/pull/150) Refactored samplesheet processing logic to remove code duplication.
- [ #152 ](https://github.com/genomic-medicine-sweden/autoseq/pull/152) Updated the nf-core `gridss/assemble`, `gridss/call`, `gridss/extractoverlappingfragments` and `gridss/preprocess` modules, which now strip JVM `Picked up ...` lines from the version capture.
- [ #153 ](https://github.com/genomic-medicine-sweden/autoseq/pull/153) Refactored test configs to include a `test_base.config` for common test parameters and a separate config with specific inputs for each analysis type.
- [ #139 ](https://github.com/genomic-medicine-sweden/autoseq/pull/139) Aligned the `CALL_SOMATIC_SNVS` subworkflow with the coding conventions.
- [ #158 ](https://github.com/genomic-medicine-sweden/autoseq/pull/158) Propagate `meta.analysis_type` beyond the alignment step for non-umi analyses.
- [ #159 ](https://github.com/genomic-medicine-sweden/autoseq/pull/159) [ #173 ](https://github.com/genomic-medicine-sweden/autoseq/pull/173) [ #174 ](https://github.com/genomic-medicine-sweden/autoseq/pull/174) Disable incompatible processes for tumor only analysis until full support is implemented.
- [ #169 ](https://github.com/genomic-medicine-sweden/autoseq/pull/169) Replaced variant calling subworkflow (aliased to `CALL_GATK_MUTECT2`) to updated `nf-core/BAM_SOMATIC_VARIANT_CALLING_GATK` subworkflow which supports tumor only analyses.
- [ #155 ](https://github.com/genomic-medicine-sweden/autoseq/pull/155) Input params `--ensembl_vep_cache`, `--gridss_index` and `--hmf_ensembl_data` now each accept either a directory or a `.tar.gz` archive. If the path ends with `.tar.gz`, `PREPARE_REFERENCES` untars it; otherwise the directory is used as is.
- [ #155 ](https://github.com/genomic-medicine-sweden/autoseq/pull/155) `PREPARE_REFERENCES` now builds the genome FASTA, BWA-MEM2 index, VEP cache, GRIDSS index and HMF Ensembl data channels with the `channelFromPathWithMeta` helper instead of `channel.fromPath`.
- [ #178 ](https://github.com/genomic-medicine-sweden/autoseq/pull/178) Wire Mutect2 PON files into the `CALL_SOMATIC_SNVS` subworkflow.
- [ #180 ](https://github.com/genomic-medicine-sweden/autoseq/pull/180) `SOMATIC_VCFMERGE` module to return `MUTECT2` vcf file when there is no `SAGE` vcf in tumor only analyses.
- [ #183 ](https://github.com/genomic-medicine-sweden/autoseq/pull/183) `CALL_SOMATIC_SNVS` config file to support tumor-only analysis.
- [ #188 ](https://github.com/genomic-medicine-sweden/autoseq/pull/188) Added support for running `GRIDSS_ASSEMBLE/CALL` for tumor-only analysis.
- [ #189 ](https://github.com/genomic-medicine-sweden/autoseq/pull/189) Add logic to ensure `GRIPSS_GERMLINE` only runs for tumor-normal analyses.
- [ #191 ](https://github.com/genomic-medicine-sweden/autoseq/pull/191) Enable `CALL_SVS` for tumor-only analyses.

### `Fixed`

- [ #35 ](https://github.com/genomic-medicine-sweden/nf-autoseq/pull/35) Rebuilt `nextflow_schema.json` to pass `nf-core schema build` validation after the organisation rename.
- [ #22 ](https://github.com/genomic-medicine-sweden/nf-autoseq/pull/22) Added PR `write` permissions for `add_pr_checklist_comment` action.
- [ #21 ](https://github.com/genomic-medicine-sweden/nf-autoseq/pull/21) Enabled synchronize in nf-test.yml so that GitHub CI/CD stays active for subsequent updates following a review request.
- [ #21 ](https://github.com/genomic-medicine-sweden/nf-autoseq/pull/21) Modified jumble-run.R to optimize the execution speed of version printing.
- [ #21 ](https://github.com/genomic-medicine-sweden/nf-autoseq/pull/21) Updated GATK Mutect2 parameters to include germline variants in the unfiltered VCF, enabling compatibility with PureCN downstream analysis.
- [ #21 ](https://github.com/genomic-medicine-sweden/nf-autoseq/pull/21) Updated the minimum Nextflow version to fix nf-test failures in the GitHub Actions workflow.
- [ #21 ](https://github.com/genomic-medicine-sweden/nf-autoseq/pull/21) Added the modified nf_core_autoseq logo images to .nf-core.yml to ignore them and resolve nf-core linting failures.
- [ #37 ](https://github.com/genomic-medicine-sweden/autoseq/pull/38) Updated documentation reference in `multiqc_config.yml` and disabled the nf-core linting check for multiqc config.
- [ #41 ](https://github.com/genomic-medicine-sweden/autoseq/pull/41) Refactored `annotate_cnvs` local module to accept `sample_type` as part of the input tuple instead of deriving it from `meta.sample_type` inside the module.
- [ #52 ](https://github.com/genomic-medicine-sweden/autoseq/pull/52) Replaced leftover `oncorefiner` references in `docs/CONTRIBUTING.md` with the correct pipeline name `autoseq`.
- [ #53 ](https://github.com/genomic-medicine-sweden/autoseq/pull/53) Added `-tumor-segmentation` argument to `GATK4_CALCULATECONTAMINATION` so the tumor segmentation table is written for downstream filtering.
- [ #54 ](https://github.com/genomic-medicine-sweden/autoseq/pull/54) Emit a tabix index for the Mutect2 pass-filtered VCF and pass it to `SOMATIC_VCFMERGE` so `bcftools concat -a` can load the index.
- [ #56 ](https://github.com/genomic-medicine-sweden/autoseq/pull/56) Use `meta.id` instead of `meta.tumor_id` for the `PURECN_RUN` output prefix.
- [ #58 ](https://github.com/genomic-medicine-sweden/autoseq/pull/58) Replaced the stubbed `PURECN_RUN` and `PROFILE_TUMOR_BIOMARKERS` nf-tests with real-VCF runs, added dedicated stub cases, and regenerated the snapshots.
- [ #59 ](https://github.com/genomic-medicine-sweden/autoseq/pull/59) Added `--normal-sample ${meta.normal_id}` to `GATK4_MUTECT2` so the normal sample is correctly identified in paired tumor/normal calling.
- [ #62 ](https://github.com/genomic-medicine-sweden/autoseq/pull/62) Excluded non-deterministic Jumble CNV outputs from the `tests/default.nf.test` content snapshot to fix md5 failures in CI.
- [ #72 ](https://github.com/genomic-medicine-sweden/autoseq/pull/72) Added `--sample` and `--library` to `FASTQTOBAM` so the read group sample name matches `meta.id` for downstream callers.
- [ #73 ](https://github.com/genomic-medicine-sweden/autoseq/pull/73) Moved the `ZIPPERBAMS_(PRE|POST)` tag options from `ext.args` to `ext.args2` so they are passed to `ZipperBams` instead of to the fgbio wrapper.
- [ #74 ](https://github.com/genomic-medicine-sweden/autoseq/pull/74) Collected the reference channel passed to `UMI_PROCESSING` so it is reusable across all samples instead of being consumed by the first one.
- [ #94 ](https://github.com/genomic-medicine-sweden/autoseq/pull/94) Sorted grouped lane FASTQs by filename before `CAT_FASTQ` in the UMI branch, since `groupTuple` does not guarantee ordering and multi-lane samples could be concatenated in a non-reproducible order.
- [ #116 ](https://github.com/genomic-medicine-sweden/autoseq/pull/116) Updated `gatk4/genotypegvcfs` to share the `gatk4-main_gcnvkernel` container with the other GATK4 modules, as its previous image stalled on a 5.2 GB layer pull and timed out in CI.
- [ #122 ](https://github.com/genomic-medicine-sweden/autoseq/pull/122) Emit the Jumble bin-level table (`bins_csv`) from the `CALL_CNVS` subworkflow so it can be used as input to the `JUMBLE_FRANKENPLOT` module for the genome report.
- [ #125 ](https://github.com/genomic-medicine-sweden/autoseq/pull/125) Write the `SAGE_SOMATIC` VCF to the task work dir root so it is published to `snvs/somatic/` instead of `snvs/somatic/somatic/`.
- [ #124 ](https://github.com/genomic-medicine-sweden/autoseq/pull/124) Joined the `PURECN_RUN` inputs on `case_id` instead of `combine`, so tumor CNR/SEG are no longer cross-paired with other cases' Mutect2 VCFs. Added `case_id` to the `PROFILE_TUMOR_BIOMARKERS` nf-test inputs and removed the "without VCF" test.
- [ #128 ](https://github.com/genomic-medicine-sweden/autoseq/pull/128) Skipped `FASTP` in the UMI branch so raw reads go straight to `CAT_FASTQ` and `UMI_PROCESSING`, and updated the `test_umi` snapshots.
- [ #137 ](https://github.com/genomic-medicine-sweden/autoseq/pull/137) Added `-i 'FILTER="PASS"'` to `PASSFILTER_FOR_MUTECT2` and `PASSFILTER_FOR_SAGE` so only PASS variants are merged by `SOMATIC_VCFMERGE`.
- [ #154 ](https://github.com/genomic-medicine-sweden/autoseq/pull/154) Patched the `vt/normalize` and `vt/decompose` containers to fix a reference mismatch error.

### `Removed`

- [ #49 ](https://github.com/genomic-medicine-sweden/autoseq/pull/49) Removed `conf/reference_genomes.config`, `conf/panels_data.config`, the `ref_genomes_base` / `panel` params and the `getPanelsAttribute()` / `panelExistsError()` helpers.
- [ #169 ](https://github.com/genomic-medicine-sweden/autoseq/pull/169) Removed deprecated subworkflow `nf-core/BAM_TUMOR_NORMAL_SOMATIC_VARIANT_CALLING_GATK`.
- [ #155 ](https://github.com/genomic-medicine-sweden/autoseq/pull/155) Removed the `--ensembl_vep_cache_tar`, `--gridss_index_tar` and `--hmf_ensembl_data_tar` params.
- [ #185 ](https://github.com/genomic-medicine-sweden/autoseq/pull/185) Removed github workflows `add_pr_checklist_comment` and `conventional_pr_title`.
- [ #187 ](https://github.com/genomic-medicine-sweden/autoseq/pull/187) Remove TO UMI pipeline test.

### `Dependencies`

### `Deprecated`
