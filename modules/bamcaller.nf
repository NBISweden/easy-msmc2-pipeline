// msmc-tools bamCaller.py: keeps sites with 0.5x-2x the mean coverage and
// writes the callability mask. msmc-tools scripts are staged as inputs.
process BAMCALLER {
    tag "${meta.id}:${scaffold}"
    label 'process_single'
    // Python 3.12 + pip (Seqera community image used by nf-core; has ps, needed by Nextflow)
    container "${ workflow.containerEngine in ['singularity', 'apptainer']
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/99/993d88cc40cbb0e8a42a8d173f7efdae2feb0924077d41c974c11459d49b6e5b/data'
        : 'community.wave.seqera.io/library/python_pip_gemmi-program:6276064ce54c78fb' }"

    input:
    tuple val(meta), val(scaffold), val(mean_cov), path(raw_vcf)
    path msmc_tools

    output:
    tuple val(meta), val(scaffold), path("${meta.id}.${scaffold}.vcf.gz"), path("${meta.id}.${scaffold}.mask.bed.gz"), emit: calls

    script:
    """
    gzip -dc '${raw_vcf}' \\
      | PYTHONPATH=. python3 -W ignore::SyntaxWarning bamCaller.py --minMapQ ${params.min_mapq} ${mean_cov} '${meta.id}.${scaffold}.mask.bed.gz' \\
      | gzip -c > '${meta.id}.${scaffold}.vcf.gz'
    """
}
