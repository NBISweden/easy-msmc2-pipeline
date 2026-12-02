// Index the reference, list scaffolds longer than min_len and, when the
// mappability mask is used, write those scaffolds to a separate FASTA for GenMap.
process PREPARE_REFERENCE {
    tag "${fasta.name}"
    label 'process_single'
    container "${ workflow.containerEngine in ['singularity', 'apptainer']
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/87/87660348a4d032cc08d6ac8101ff9d4d27164300d39c9472043bb5001f9ba801/data'
        : 'community.wave.seqera.io/library/htslib_samtools:1.25--704fb80d75745bd4' }"

    input:
    path fasta
    val min_len
    val make_subset

    output:
    tuple path(fasta), path("${fasta}.*i"), emit: ref
    path "scaffolds_min${min_len}.txt",     emit: scaffolds
    path "scaffolds_subset.fa",             emit: subset, optional: true

    script:
    """
    samtools faidx ${fasta}
    awk -v min=${min_len} '\$2 > min {print \$1}' ${fasta}.fai > scaffolds_min${min_len}.txt
    if [ ! -s scaffolds_min${min_len}.txt ]; then
        echo "ERROR: no scaffolds longer than ${min_len} bp in ${fasta} (see --min_scaf_len)" >&2
        exit 1
    fi
    awk -v min=${min_len} '\$2 > min {n++; s+=\$2} END {
        printf "%d scaffolds > %d bp, total %.1f Mb\\n", n, min, s/1e6}' ${fasta}.fai

    if [ "${make_subset}" = true ]; then
        xargs samtools faidx ${fasta} < scaffolds_min${min_len}.txt > scaffolds_subset.fa
    fi
    """
}
