// Keep uniquely mappable k-mers, extend each to cover all k bases, merge,
// and split into one gzipped BED per scaffold.
process MAPPABILITY_MASK {
    label 'process_single'
    container "${ workflow.containerEngine in ['singularity', 'apptainer']
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/52/52d3fbb86c48b8c39a989733ca97bfd84cf665a9ab279be7cfbbb36f5a53c46a/data'
        : 'community.wave.seqera.io/library/bedtools:2.31.1--897920cd303d6413' }"

    input:
    path bedgraph
    path scaffolds

    output:
    path "mappable_k${params.mappability_k}_e${params.mappability_e}.bed", emit: bed
    path "per_scaffold/*.mask.bed.gz",                                     emit: masks

    script:
    def k = params.mappability_k
    """
    awk -v k=${k} 'BEGIN{OFS="\\t"} \$4 >= 1.0 {print \$1, \$2, \$3+k-1}' ${bedgraph} \\
      | sort -k1,1 -k2,2n | bedtools merge -i - > mappable_k${k}_e${params.mappability_e}.bed

    mkdir per_scaffold
    while read -r s; do
        awk -v s="\$s" 'BEGIN{OFS="\\t"} \$1==s' mappable_k${k}_e${params.mappability_e}.bed \\
          | gzip -c > "per_scaffold/\$s.k${k}.mask.bed.gz"
    done < ${scaffolds}
    """
}
