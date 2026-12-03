// MSMC2 Pretty Plot: populations as thick lines, individuals as faded lines.
process PLOT {
    tag "${name}"
    label 'process_single'
    // R + ggplot2 + scales (Seqera community image used by nf-core; has ps, needed by Nextflow)
    container "${ workflow.containerEngine in ['singularity', 'apptainer']
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/e4/e4b0e10a72db4ad519c128c4e3cef6e10bc1a83440af31f105ab389a5532589a/data'
        : 'community.wave.seqera.io/library/r-ggplot2_r-gprofiler2:fab855ea9f680400' }"

    input:
    tuple val(name), path(pops, stageAs: 'msmc2_output/*'), path(inds, stageAs: 'msmc2_output/per_individual/*')

    output:
    path "msmc2_plot_${name}.{pdf,png}", emit: plots
    path "msmc2_scaled_${name}.tsv",     emit: table

    script:
    def individuals = inds ? '--individuals' : ''
    def title = params.plot_title ? "--title '${params.plot_title}'" : ''
    """
    plot_msmc2.R --mu ${params.mu} --gen ${params.gen} ${individuals} ${title} \\
        ${params.plot_args ?: ''} \\
        -o msmc2_plot_${name}.pdf,msmc2_plot_${name}.png --table msmc2_scaled_${name}.tsv msmc2_output/
    """
}
