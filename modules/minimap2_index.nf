// One minimap2 index per read type, so the reference is not re-indexed for every sample.
process MINIMAP2_INDEX {
    tag "${read_type}"
    label 'process_medium'
    container "${ workflow.containerEngine in ['singularity', 'apptainer']
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/37/37671219cfd244eb9b33db9345d3543ffd83037419a1c57f4648aace493ec2c2/data'
        : 'community.wave.seqera.io/library/minimap2_samtools:b09096fc890429ce' }"

    input:
    val read_type
    tuple path(fasta), path(fai)

    output:
    tuple val(read_type), path("reference.${read_type}.mmi"), emit: index

    script:
    def preset = read_type == 'hifi' ? 'map-hifi' : 'sr'
    """
    minimap2 -t ${task.cpus} -x ${preset} -d reference.${read_type}.mmi ${fasta}
    """
}
