// msmc-tools generate_multihetsep.py for one population (or one individual)
// and one scaffold. Masks of all members are intersected. With several
// individuals the unphased calls are treated as phased, which is exact for
// the within-individual haplotype pairs used here.
process MULTIHETSEP {
    tag "${pop}_${run_tag}:${scaffold}"
    label 'process_single'
    container 'python:3.12-slim'

    input:
    tuple val(pop), val(run_tag), val(scaffold), path(vcfs, stageAs: 'vcf/*'), path(masks, stageAs: 'mask/*'), path(map_mask, stageAs: 'map/*')
    path msmc_tools

    output:
    tuple val(pop), val(run_tag), val(scaffold), path("${pop}_${run_tag}.${scaffold}.multihetsep.txt"), emit: multihetsep

    script:
    def vcf_list  = vcfs instanceof List ? vcfs : [vcfs]
    def mask_args = ([masks].flatten() + [map_mask].flatten()).findAll { m -> m }.collect { m -> "--mask '${m}'" }.join(' ')
    def phased    = vcf_list.size() > 1 ? '--as_phased' : ''
    """
    PYTHONPATH=. python3 -W ignore::SyntaxWarning generate_multihetsep.py ${phased} --chr '${scaffold}' ${mask_args} \\
        ${vcf_list.collect { v -> "'${v}'" }.join(' ')} \\
        > '${pop}_${run_tag}.${scaffold}.multihetsep.txt' \\
        2> >(grep -v "considered as phased" >&2)
    """
}
