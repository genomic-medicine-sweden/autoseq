process CLASSIFY_TUMOR_ONLY_SNVS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/be/be0fed5a63cca4fd0f70dcf67ef383c8ea1a305697bda9103e7387ca96e27967/data' :
        'community.wave.seqera.io/library/pysam_tabix_gzip:8124a02a31e03aad' }"

    input:
    tuple val(meta), path(vcf)
    val gnomad_af_threshold

    output:
    tuple val(meta), path("*.likely_germline.vcf.gz")    , emit: likely_germline_vcf
    tuple val(meta), path("*.likely_germline.vcf.gz.tbi"), emit: likely_germline_tbi
    tuple val(meta), path("*.likely_somatic.vcf.gz")     , emit: likely_somatic_vcf
    tuple val(meta), path("*.likely_somatic.vcf.gz.tbi") , emit: likely_somatic_tbi
    tuple val("${task.process}"), val('classify_tumor_only_snvs'), eval("classify_tumor_only_snvs.py --version"), topic: versions, emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args   ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    classify_tumor_only_snvs.py \\
        --input ${vcf} \\
        --output ${prefix} \\
        --gnomad-af-threshold ${gnomad_af_threshold} \\
        ${args}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    echo "" | gzip > ${prefix}.likely_germline.vcf.gz
    touch ${prefix}.likely_germline.vcf.gz.tbi
    echo "" | gzip > ${prefix}.likely_somatic.vcf.gz
    touch ${prefix}.likely_somatic.vcf.gz.tbi
    """
}
