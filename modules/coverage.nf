// Mean depth per scaffold over covered sites (as samtools depth without -a),
// used by bamCaller.py to keep sites between 0.5x and 2x the mean.
process COVERAGE {
    tag "${meta.id}"
    label 'process_single'
    container "${ workflow.containerEngine in ['singularity', 'apptainer']
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/87/87660348a4d032cc08d6ac8101ff9d4d27164300d39c9472043bb5001f9ba801/data'
        : 'community.wave.seqera.io/library/htslib_samtools:1.25--704fb80d75745bd4' }"

    input:
    tuple val(meta), path(bam), path(csi)
    path scaffolds

    output:
    tuple val(meta), path("${meta.id}.mean_coverage.txt"), emit: coverage

    script:
    """
    samtools depth -@ ${task.cpus} ${bam} \\
      | awk 'NR==FNR {order[++n]=\$1; want[\$1]; next}
             (\$1 in want) {s[\$1]+=\$3; c[\$1]++}
             END {for (i=1; i<=n; i++) {k=order[i]; printf "%s\\t%.2f\\n", k, (c[k] ? s[k]/c[k] : 0)}}' \\
            ${scaffolds} - > ${meta.id}.mean_coverage.txt
    """
}
