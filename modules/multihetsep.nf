// msmc-tools generate_multihetsep.py for one population (or one individual)
// and one scaffold. Masks of all members are intersected. With several
// individuals the unphased calls are treated as phased, which is exact for
// the within-individual haplotype pairs used here.
process MULTIHETSEP {
    tag "${pop}_${run_tag}:${scaffold}"
    label 'process_single'
    // Python 3.12 + pip (Seqera community image used by nf-core; has ps, needed by Nextflow)
    container "${ workflow.containerEngine in ['singularity', 'apptainer']
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/99/993d88cc40cbb0e8a42a8d173f7efdae2feb0924077d41c974c11459d49b6e5b/data'
        : 'community.wave.seqera.io/library/python_pip_gemmi-program:6276064ce54c78fb' }"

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
