// msmc-tools bamCaller.py: keeps sites with 0.5x-2x the mean coverage and
// writes the callability mask. msmc-tools scripts are staged as inputs.
process BAMCALLER {
    tag "${meta.id}:${scaffold}"
    label 'process_single'
    container 'python:3.12-slim'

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
