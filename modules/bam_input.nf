// BAM files as input. A BAM mapped to the pipeline's reference (same scaffold names and
// lengths) and coordinate-sorted is used as it is; any other BAM is turned back into
// reads and re-mapped, so that all samples end up on the same reference.

process BAM_CHECK {
    tag "${meta.id}"
    label 'process_single'
    container "${ workflow.containerEngine in ['singularity', 'apptainer']
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/87/87660348a4d032cc08d6ac8101ff9d4d27164300d39c9472043bb5001f9ba801/data'
        : 'community.wave.seqera.io/library/htslib_samtools:1.25--704fb80d75745bd4' }"

    input:
    tuple val(meta), path(bam)
    tuple path(fasta), path(fai)
    path scaffolds

    output:
    tuple val(meta), path(bam), stdout, emit: checked

    script:
    """
    samtools view -H ${bam} > header.sam
    # Every analysed scaffold must be in the BAM header with the same length
    awk 'FNR==NR {want[\$1]; next} (\$1 in want) {print \$1"\\t"\$2}' ${scaffolds} ${fai} | sort > ref.txt
    awk -F'\\t' '\$1=="@SQ" {n=""; l=""; for (i=2;i<=NF;i++) {if (\$i ~ /^SN:/) n=substr(\$i,4); if (\$i ~ /^LN:/) l=substr(\$i,4)}; print n"\\t"l}' header.sam \\
      | sort > bam.txt
    missing=\$(comm -23 ref.txt bam.txt | wc -l)
    sorted=\$(grep -c '^@HD.*SO:coordinate' header.sam || true)
    if [ "\$missing" -eq 0 ] && [ "\$sorted" -gt 0 ]; then
        echo "${meta.id}: BAM is on the pipeline reference, used as it is" >&2
        printf use
    else
        echo "${meta.id}: BAM is not on the pipeline reference (\$missing scaffolds differ) or not sorted: re-mapping" >&2
        printf remap
    fi
    """
}

process BAM_INDEX {
    tag "${meta.id}"
    label 'process_medium'
    container "${ workflow.containerEngine in ['singularity', 'apptainer']
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/87/87660348a4d032cc08d6ac8101ff9d4d27164300d39c9472043bb5001f9ba801/data'
        : 'community.wave.seqera.io/library/htslib_samtools:1.25--704fb80d75745bd4' }"

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path(bam), path("${bam}.csi"), emit: bam

    script:
    """
    samtools index -c -@ ${task.cpus} ${bam}
    """
}

// Primary alignments only (samtools fastq drops secondary and supplementary records).
process BAM_TO_FASTQ {
    tag "${meta.id}"
    label 'process_medium'
    container "${ workflow.containerEngine in ['singularity', 'apptainer']
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/87/87660348a4d032cc08d6ac8101ff9d4d27164300d39c9472043bb5001f9ba801/data'
        : 'community.wave.seqera.io/library/htslib_samtools:1.25--704fb80d75745bd4' }"

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path("${meta.id}*.fastq.gz"), emit: reads

    script:
    if (meta.read_type == 'illumina')
        """
        samtools collate -@ ${task.cpus} -u -O ${bam} tmp_collate \\
          | samtools fastq -@ ${task.cpus} -n -c 6 \\
                -1 ${meta.id}_R1.fastq.gz -2 ${meta.id}_R2.fastq.gz -0 /dev/null -s /dev/null -
        """
    else
        """
        samtools fastq -@ ${task.cpus} -c 6 -0 ${meta.id}.fastq.gz ${bam} > /dev/null
        """
}
