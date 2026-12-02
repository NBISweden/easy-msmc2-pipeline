// Per sample and scaffold: bcftools consensus caller (all sites, no indels).
// HiFi uses the pacbio-ccs error model (bcftools >= 1.13).
process CALL {
    tag "${meta.id}:${scaffold}"
    label 'process_single'
    container "${ workflow.containerEngine in ['singularity', 'apptainer']
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/91/914b9b38bbfa22c458ceee6c578fd3d70ee1bffc33d3a064b0663ed4944e7872/data'
        : 'community.wave.seqera.io/library/bcftools_htslib:1.25--130aa7603bf3bf5c' }"

    input:
    tuple val(meta), path(bam), path(csi), val(scaffold), val(mean_cov)
    tuple path(fasta), path(fai)

    output:
    tuple val(meta), val(scaffold), val(mean_cov), path("${meta.id}.${scaffold}.raw.vcf.gz"), emit: vcf

    script:
    def hifi = meta.read_type == 'hifi' ? '-X pacbio-ccs' : ''
    """
    bcftools mpileup -Ou ${hifi} -r '${scaffold}' \\
            -q ${params.min_mapq} -Q ${params.min_baseq} -a FORMAT/DP \\
            -f ${fasta} ${bam} \\
      | bcftools call -c -V indels -Oz -o '${meta.id}.${scaffold}.raw.vcf.gz'
    """
}
