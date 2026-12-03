// hPSMC with MSMC2 (after Cahill et al. 2016, https://github.com/jacahill/hPSMC):
// a pseudo-diploid made of one random allele per site from each of two samples,
// MSMC2 on it, and msprime simulations of known divergence times run through the
// same MSMC2 settings to bracket the divergence time.

// One scaffold: haploidize both samples and write a two-haplotype multihetsep.
process HPSMC_PSEUDODIPLOID {
    tag "${pair.name}_${run_tag}:${scaffold}"
    label 'process_single'
    // Python 3.12 + pip (Seqera community image used by nf-core; has ps, needed by Nextflow)
    container "${ workflow.containerEngine in ['singularity', 'apptainer']
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/99/993d88cc40cbb0e8a42a8d173f7efdae2feb0924077d41c974c11459d49b6e5b/data'
        : 'community.wave.seqera.io/library/python_pip_gemmi-program:6276064ce54c78fb' }"

    input:
    tuple val(pair), val(run_tag), val(scaffold), path(vcf_a, stageAs: 'a/*'), path(mask_a, stageAs: 'a/*'), path(vcf_b, stageAs: 'b/*'), path(mask_b, stageAs: 'b/*'), path(map_mask, stageAs: 'map/*')

    output:
    tuple val(pair), val(run_tag), val(scaffold), path("${pair.name}_${run_tag}.${scaffold}.multihetsep.txt"), emit: multihetsep
    tuple val(pair), val(run_tag), path("${scaffold}.stats.tsv"),                                              emit: stats

    script:
    def extra = [map_mask].flatten().findAll { m -> m }.collect { m -> "--mask '${m}'" }.join(' ')
    """
    hpsmc_pseudodiploid.py --chr '${scaffold}' --seed ${params.hpsmc_seed} \\
        --vcf-a '${vcf_a}' --mask-a '${mask_a}' --vcf-b '${vcf_b}' --mask-b '${mask_b}' ${extra} \\
        --stats '${scaffold}.stats.tsv' \\
        > '${pair.name}_${run_tag}.${scaffold}.multihetsep.txt'
    """
}

// Ancestral Ne (unless --hpsmc_ne) and the divergence times to simulate (unless
// --hpsmc_tmin/--hpsmc_tmax), from the pseudo-diploid MSMC2 curve.
process HPSMC_SETUP {
    tag "${meta.name}"
    label 'process_single'
    // R + ggplot2 + scales (Seqera community image used by nf-core; has ps, needed by Nextflow)
    container "${ workflow.containerEngine in ['singularity', 'apptainer']
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/e4/e4b0e10a72db4ad519c128c4e3cef6e10bc1a83440af31f105ab389a5532589a/data'
        : 'community.wave.seqera.io/library/r-ggplot2_r-gprofiler2:fab855ea9f680400' }"

    input:
    tuple val(meta), path(final_txt)

    output:
    // No sims/ne files when the pair shows no divergence signal (then *.no_signal.txt)
    tuple val(meta), path("${meta.name}.sims.tsv"), path("${meta.name}.ne.txt"), emit: setup, optional: true
    tuple val(meta), path("${meta.name}.no_signal.txt"),                         emit: no_signal, optional: true
    path "${meta.name}.setup.log",                                               emit: log

    script:
    def ne   = params.hpsmc_ne   != null ? "--ne ${params.hpsmc_ne}"     : ''
    def tmin = params.hpsmc_tmin != null ? "--tmin ${params.hpsmc_tmin}" : ''
    def tmax = params.hpsmc_tmax != null ? "--tmax ${params.hpsmc_tmax}" : ''
    """
    hpsmc.R setup --data ${final_txt} --mu ${params.mu} --gen ${params.gen} \\
        ${ne} ${tmin} ${tmax} --n ${params.hpsmc_nsims} --out ${meta.name} | tee ${meta.name}.setup.log
    """
}

// Simulated pseudo-diploid for one divergence time. msprime is not in the default
// container: it is pip-installed into the task folder unless the container (see
// --hpsmc_sim_container) or the pixi environment already has it.
process HPSMC_SIMULATE {
    tag "${meta.name}"
    label 'process_single'
    // Python + pip; msprime is pip-installed unless --hpsmc_sim_container has it
    container "${ params.hpsmc_sim_container ?: (workflow.containerEngine in ['singularity', 'apptainer']
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/99/993d88cc40cbb0e8a42a8d173f7efdae2feb0924077d41c974c11459d49b6e5b/data'
        : 'community.wave.seqera.io/library/python_pip_gemmi-program:6276064ce54c78fb') }"

    input:
    val meta

    output:
    tuple val(meta), path("${meta.sim}.sim*.multihetsep.txt"), emit: multihetsep

    script:
    def rec = params.hpsmc_rec ?: params.mu
    """
    if ! python3 -c 'import msprime' 2>/dev/null; then
        python3 -m pip install --quiet --disable-pip-version-check --target pylib 'msprime>=1.3'
        export PYTHONPATH="\$PWD/pylib\${PYTHONPATH:+:\$PYTHONPATH}"
    fi
    hpsmc_simulate.py --ne ${meta.ne} --split-gen ${meta.generations} \\
        --mu ${params.mu} --rec ${rec} \\
        --chroms ${params.hpsmc_sim_chroms} --length ${params.hpsmc_sim_length} \\
        --seed ${params.hpsmc_seed} --prefix ${meta.sim}
    """
}

// hPSMC step 5: compare the simulations with the data, estimate, plot.
process HPSMC_COMPARE {
    tag "${meta.name}"
    label 'process_single'
    // R + ggplot2 + scales (Seqera community image used by nf-core; has ps, needed by Nextflow)
    container "${ workflow.containerEngine in ['singularity', 'apptainer']
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/e4/e4b0e10a72db4ad519c128c4e3cef6e10bc1a83440af31f105ab389a5532589a/data'
        : 'community.wave.seqera.io/library/r-ggplot2_r-gprofiler2:fab855ea9f680400' }"

    input:
    tuple val(meta), path(data_final), path(sims_tsv), path(ne_txt), path(sim_finals, stageAs: 'sims/*')

    output:
    path "${meta.name}.{estimate.txt,simulations.tsv,pdf,png}", emit: results

    script:
    def title = "hPSMC (MSMC2): ${meta.a} x ${meta.b}" + (meta.tag == 'nomask' ? '' : " (${meta.tag})")
    """
    hpsmc.R compare --data ${data_final} --mu ${params.mu} --gen ${params.gen} \\
        --ne \$(cat ${ne_txt}) --sims ${sims_tsv} --title '${title}' --out ${meta.name} \\
        ${sim_finals}
    """
}
