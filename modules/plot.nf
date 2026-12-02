// MSMC2 Pretty Plot: populations as thick lines, individuals as faded lines.
process PLOT {
    tag "${name}"
    label 'process_single'
    container 'rocker/tidyverse:4.4.2'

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
