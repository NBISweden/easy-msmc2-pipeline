// Map reads with minimap2 (sr for Illumina, map-hifi for HiFi), sort, and
// index with CSI (works for scaffolds longer than 512 Mb).
process ALIGN {
    tag "${meta.id}"
    label 'process_high'
    container "${ workflow.containerEngine in ['singularity', 'apptainer']
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/37/37671219cfd244eb9b33db9345d3543ffd83037419a1c57f4648aace493ec2c2/data'
        : 'community.wave.seqera.io/library/minimap2_samtools:b09096fc890429ce' }"

    input:
    tuple val(meta), path(reads, stageAs: 'reads/??/*'), path(index)

    output:
    tuple val(meta), path("${meta.id}.bam"), path("${meta.id}.bam.csi"), emit: bam

    script:
    def preset = meta.read_type == 'hifi' ? 'map-hifi' : 'sr'
    def pl     = meta.read_type == 'hifi' ? 'PACBIO' : 'ILLUMINA'
    def sort_t = Math.max(1, Math.min(4, task.cpus.intdiv(4) as int))
    """
    minimap2 -t ${task.cpus} -ax ${preset} \\
        -R '@RG\\tID:${meta.id}\\tSM:${meta.id}\\tPL:${pl}' \\
        ${index} ${reads} \\
      | samtools sort -@ ${sort_t} -m ${params.sort_mem} -T tmp_${meta.id} -o ${meta.id}.bam -
    samtools index -c -@ ${task.cpus} ${meta.id}.bam
    """
}
