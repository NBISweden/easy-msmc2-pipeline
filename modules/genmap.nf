// GenMap mappability of the analysed scaffolds (k-mers with up to E mismatches).
process GENMAP {
    tag "k${params.mappability_k}_e${params.mappability_e}"
    label 'process_high'
    container "${ workflow.containerEngine in ['singularity', 'apptainer']
        ? 'https://depot.galaxyproject.org/singularity/genmap:1.3.0--h1b792b2_1'
        : 'quay.io/biocontainers/genmap:1.3.0--h1b792b2_1' }"

    input:
    path subset

    output:
    path "genmap_k${params.mappability_k}_e${params.mappability_e}.bedgraph", emit: bedgraph

    script:
    """
    genmap index -F ${subset} -I genmap_index
    genmap map -K ${params.mappability_k} -E ${params.mappability_e} -I genmap_index \\
        -O genmap_k${params.mappability_k}_e${params.mappability_e} -bg -T ${task.cpus}
    """
}
