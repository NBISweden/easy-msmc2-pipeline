// MSMC2 (https://github.com/stschiff/msmc2): registry module nbisweden/msmc2
// Source: https://github.com/NBISweden/easy-msmc2-pipeline/tree/main/modules/nbisweden/msmc2
nextflow.enable.types = true

process MSMC2 {
    tag "${id}"
    label 'process_medium'
    label 'process_long'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/msmc2:2.1.4--hdfd78af_0'
        : 'quay.io/biocontainers/msmc2:2.1.4--hdfd78af_0'}"

    ext [
        args: { msmc2_args ?: '' },
        prefix: { output_prefix ?: "${id}" }
    ]

    input:
    record(
        id: String,
        meta: Record?,
        multihetsep: Bag<Path>,       // one file per chromosome or scaffold, from generate_multihetsep.py
        haplotype_pairs: String?,     // msmc2 -I, e.g. '0-1,2-3' for the pairs within two individuals. Null: msmc2 default (all pairs)
        msmc2_args: String?,          // other msmc2 options, e.g. '-p 1*2+25*1+1*2+1*3 -i 20'
        output_prefix: String?
    )

    output:
    record(
        id: id,
        meta: meta,
        final_txt: file("${task.ext.prefix}.final.txt"),
        loop: file("${task.ext.prefix}.loop.txt"),
        log: file("${task.ext.prefix}.log")
    )

    topic:
    record(process: "${task.process}", tool: 'msmc2', version: eval("\$(command -v msmc2 || command -v msmc2_Linux) --help 2>&1 | sed '1!d; s/^This is version //; s/\\. Usage.*//'")) >> 'versions'

    script:
    def pairs = haplotype_pairs ? "-I ${haplotype_pairs}" : ""
    """
    # The bioconda package installs the binary as msmc2_Linux
    MSMC2=\$(command -v msmc2 || command -v msmc2_Linux)

    "\$MSMC2" \\
        -t ${task.cpus} \\
        ${pairs} \\
        ${task.ext.args} \\
        -o ${task.ext.prefix} \\
        ${multihetsep.collect { f -> "${f}" }.toSorted().join(' ')}
    """

    stub:
    """
    touch ${task.ext.prefix}.final.txt
    touch ${task.ext.prefix}.loop.txt
    touch ${task.ext.prefix}.log
    """
}
