// MSMC2 on all scaffolds of a population (all within-individual pairs) or of
// one individual (its own pair, on the population's sites). meta.extra_args
// (optional) is added to --msmc2_args, e.g. for the hPSMC runs.
process MSMC2 {
    tag "${meta.name}"
    label 'process_msmc2'
    container "${ workflow.containerEngine in ['singularity', 'apptainer']
        ? 'https://depot.galaxyproject.org/singularity/msmc2:2.1.4--hdfd78af_0'
        : 'quay.io/biocontainers/msmc2:2.1.4--hdfd78af_0' }"

    input:
    tuple val(meta), path(inputs, stageAs: 'input/*')

    output:
    tuple val(meta), path("${meta.name}.final.txt"), emit: final_txt
    tuple val(meta), path("${meta.name}.{log,loop.txt,stdout}"), emit: logs

    script:
    """
    MSMC2=\$(command -v msmc2 || command -v msmc2_Linux)
    "\$MSMC2" -t ${task.cpus} -I ${meta.pairs} ${params.msmc2_args ?: ''} ${meta.extra_args ?: ''} \\
        -o ${meta.name} ${inputs} > ${meta.name}.stdout 2>&1 \\
      || { grep -v "Step\$" ${meta.name}.stdout | tail -n 20 >&2; exit 1; }
    """
}
