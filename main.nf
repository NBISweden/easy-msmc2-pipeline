#!/usr/bin/env nextflow
/*
================================================================================
  easy-msmc2-nf: reads + reference -> MSMC2 -> plots
  Combines easy-msmc2 (https://github.com/NBISweden/easy-msmc2) and
  MSMC2 Pretty Plot (https://github.com/aersoares81/MSMC2-Pretty-Plot).
================================================================================
*/

nextflow.enable.dsl = 2

include { PREPARE_REFERENCE } from './modules/prepare_reference'
include { MINIMAP2_INDEX    } from './modules/minimap2_index'
include { ALIGN             } from './modules/align'
include { COVERAGE          } from './modules/coverage'
include { CALL              } from './modules/call'
include { BAMCALLER         } from './modules/bamcaller'
include { GENMAP            } from './modules/genmap'
include { MAPPABILITY_MASK  } from './modules/mappability_mask'
include { MULTIHETSEP       } from './modules/multihetsep'
include { MSMC2             } from './modules/msmc2'
include { PLOT              } from './modules/plot'

// ---- Samplesheet ---------------------------------------------------------------
// CSV columns: sample,population,read_type,reads1,reads2
//   read_type: illumina (reads1 + reads2, or one interleaved file in reads1) or
//              hifi (reads1; several files separated by ';')
//   population: optional, defaults to the sample name (single-individual run)
def readSamplesheet(path) {
    def sheet = file(path, checkIfExists: true)
    def rows  = sheet.splitCsv(header: true, strip: true)
    if (!rows) error "Samplesheet ${path} is empty"
    def required = ['sample', 'read_type', 'reads1']
    def missingCols = required.findAll { !(it in rows[0].keySet()) }
    if (missingCols) error "Samplesheet ${path} is missing column(s): ${missingCols.join(', ')}"

    def seen = [] as Set
    rows.withIndex().collect { row, i ->
        def line = i + 2
        def id   = row.sample
        if (!id || !(id ==~ /[A-Za-z0-9._-]+/)) error "Samplesheet line ${line}: sample name '${id}' must use only letters, digits, '.', '_' or '-'"
        if (!seen.add(id)) error "Samplesheet line ${line}: sample '${id}' appears more than once"
        def pop = row.population ?: id
        if (!(pop ==~ /[A-Za-z0-9._-]+/)) error "Samplesheet line ${line}: population '${pop}' must use only letters, digits, '.', '_' or '-'"
        def type = row.read_type?.toLowerCase()
        if (!(type in ['illumina', 'hifi'])) error "Samplesheet line ${line}: read_type must be 'illumina' or 'hifi' (got '${row.read_type}')"

        def reads = row.reads1.tokenize(';')*.trim().collect { file(it, checkIfExists: true) }
        def r2 = row.reads2 && row.reads2 != '-' ? row.reads2.trim() : null
        if (type == 'illumina') {
            if (reads.size() != 1) error "Samplesheet line ${line}: Illumina sample '${id}' needs one file in reads1 (plus reads2, unless reads1 is interleaved)"
            // reads2 empty: reads1 is interleaved (mates adjacent, same name); minimap2 pairs them itself
            if (r2) reads << file(r2, checkIfExists: true)
        } else if (r2) {
            error "Samplesheet line ${line}: HiFi sample '${id}' should have reads2 empty or '-' (list several files in reads1, separated by ';')"
        }
        [[id: id, population: pop, read_type: type], reads]
    }
}

def helpMessage() {
    log.info """
    easy-msmc2-nf: reads + reference -> MSMC2 -> plots

    Usage:
      nextflow run main.nf -profile <singularity|apptainer|docker|pixi>[,slurm] \\
          --input samples.csv --fasta reference.fa --mu 1.5e-8 --gen 1 --outdir results

    Required:
      --input FILE             samplesheet (CSV: sample,population,read_type,reads1,reads2)
      --fasta FILE             reference genome (FASTA, plain or bgzipped)
      --mu RATE                mutation rate per site PER GENERATION (for plots)
      --gen YEARS              generation time in years (for plots)

    Main options (defaults in nextflow.config):
      --outdir DIR             results folder [${params.outdir}]
      --min_scaf_len BP        analyse scaffolds longer than this [${params.min_scaf_len}]
      --min_mapq / --min_baseq minimum mapping / base quality [${params.min_mapq} / ${params.min_baseq}]
      --mappability_mask X     true, false or both (both = run with and without) [${params.mappability_mask}]
      --mappability_k K        GenMap k-mer length [${params.mappability_k}]
      --run_per_individual     also run MSMC2 on each individual alone [${params.run_per_individual}]
      --msmc2_args "ARGS"      extra msmc2 options, e.g. "-p 1*2+25*1+1*2+1*3"
      --plot_title TEXT        plot title
      --plot_args "ARGS"       extra plot_msmc2.R options, e.g. "--trim-recent auto"
      --skip_plot              do not make plots (then --mu and --gen are not needed)
    """.stripIndent()
}

workflow {

    if (params.help) { helpMessage(); exit 0 }

    // ---- Checks ------------------------------------------------------------------
    if (!params.input) error "Missing --input (samplesheet). Run with --help for usage."
    if (!params.fasta) error "Missing --fasta (reference genome). Run with --help for usage."
    if (!params.skip_plot && (params.mu == null || params.gen == null)) {
        error "--mu (per site per generation) and --gen (years) are needed for the plots, or use --skip_plot"
    }
    def mode = params.mappability_mask.toString().toLowerCase()
    if (!(mode in ['true', 'false', 'both'])) error "--mappability_mask must be true, false or both (got '${params.mappability_mask}')"
    def use_map  = mode in ['true', 'both']
    def map_tag  = "map_k${params.mappability_k}"
    def run_tags = mode == 'true' ? [map_tag] : mode == 'false' ? ['nomask'] : ['nomask', map_tag]

    if (workflow.profile.tokenize(',').contains('pixi') && !file(params.pixi_env).exists()) {
        error "pixi environment not found at ${params.pixi_env}.\nRun 'pixi install --manifest-path ${projectDir}/pixi.toml' first, or set --pixi_env."
    }

    def samples = readSamplesheet(params.input)
    if (!use_map && samples.any { it[0].read_type == 'illumina' }) {
        log.warn "Running Illumina samples without a mappability mask; consider --mappability_mask true or both"
    }

    // Population membership, in a fixed order (by sample name). The order sets
    // the haplotype indices: individual j has haplotypes 2j and 2j+1.
    def members = samples.collect { it[0] }.groupBy { it.population }
                         .collectEntries { pop, metas -> [pop, metas*.id.sort()] }
    members.each { pop, ids -> log.info "Population ${pop}: ${ids.size()} individual(s) (${ids.join(', ')})" }

    // msmc-tools (bamCaller.py, generate_multihetsep.py and their utils.py)
    def tools_base = params.msmc_tools_dir ?: params.msmc_tools_url
    msmc_tools = Channel.value(
        ['bamCaller.py', 'generate_multihetsep.py', 'utils.py'].collect { file("${tools_base}/${it}", checkIfExists: true) }
    )

    // ---- Reference ---------------------------------------------------------------
    PREPARE_REFERENCE(file(params.fasta, checkIfExists: true), params.min_scaf_len, use_map)
    ref       = PREPARE_REFERENCE.out.ref
    scaf_file = PREPARE_REFERENCE.out.scaffolds

    // ---- Mapping ------------------------------------------------------------------
    ch_samples = Channel.fromList(samples)
    MINIMAP2_INDEX(Channel.fromList(samples.collect { it[0].read_type }.unique()), ref)

    ALIGN(
        ch_samples.map { meta, reads -> [meta.read_type, meta, reads] }
                  .combine(MINIMAP2_INDEX.out.index, by: 0)
                  .map { type, meta, reads, mmi -> [meta, reads, mmi] }
    )

    // ---- Coverage + calling per scaffold ----------------------------------------------
    COVERAGE(ALIGN.out.bam, scaf_file)

    per_scaffold = COVERAGE.out.coverage
        .flatMap { meta, f ->
            f.readLines().findAll { it }.collect { l -> def x = l.split('\t'); [meta.id, x[0], x[1] as double] }
        }
        .filter { id, scaffold, cov ->
            if (cov < 1) log.warn "${id}: ${scaffold} has mean coverage ${cov}, skipped"
            cov >= 1
        }

    CALL(
        ALIGN.out.bam.map { meta, bam, csi -> [meta.id, meta, bam, csi] }
            .combine(per_scaffold, by: 0)
            .map { id, meta, bam, csi, scaffold, cov -> [meta, bam, csi, scaffold, cov] },
        ref
    )
    BAMCALLER(CALL.out.vcf, msmc_tools)

    // ---- Mappability mask ---------------------------------------------------------
    if (use_map) {
        GENMAP(PREPARE_REFERENCE.out.subset)
        MAPPABILITY_MASK(GENMAP.out.bedgraph, scaf_file)
        map_masks = MAPPABILITY_MASK.out.masks.flatten()
            .map { f -> [f.name - ".k${params.mappability_k}.mask.bed.gz", f] }
    }

    // ---- Group per population and scaffold ---------------------------------------
    // A scaffold is used for a population only if every member has calls for it.
    grouped = BAMCALLER.out.calls
        .map { meta, scaffold, vcf, mask -> [groupKey([meta.population, scaffold], members[meta.population].size()), meta.id, vcf, mask] }
        .groupTuple(by: 0, remainder: true)
        .map { key, ids, vcfs, masks ->
            def (pop, scaffold) = [key.target[0], key.target[1]]
            if (ids.size() < members[pop].size()) {
                log.warn "Population ${pop}: ${scaffold} missing in at least one individual, excluded"
                return null
            }
            def order = ids.withIndex().sort { it[0] }*.getAt(1)   // sort members by sample name
            [pop, scaffold, order.collect { vcfs[it] }, order.collect { masks[it] }]
        }
        .filter { it != null }

    mhs_input = Channel.empty()
    if ('nomask' in run_tags) {
        mhs_input = mhs_input.mix(grouped.map { pop, s, vcfs, masks -> [pop, 'nomask', s, vcfs, masks, []] })
    }
    if (use_map) {
        mhs_input = mhs_input.mix(
            grouped.map { pop, s, vcfs, masks -> [s, pop, vcfs, masks] }
                   .combine(map_masks, by: 0)
                   .map { s, pop, vcfs, masks, mm -> [pop, map_tag, s, vcfs, masks, mm] }
        )
    }

    MULTIHETSEP(mhs_input, msmc_tools)

    usable = MULTIHETSEP.out.multihetsep.filter { pop, tag, s, f ->
        if (f.size() == 0) log.warn "Population ${pop} (${tag}): ${s} has no segregating sites, excluded"
        f.size() > 0
    }

    // ---- MSMC2 ----------------------------------------------------------------------
    per_pop = usable
        .map { pop, tag, s, f -> [[pop, tag], f] }
        .groupTuple(by: 0)
        .map { key, files -> [key[0], key[1], files.sort { it.name }] }

    msmc_runs = per_pop.flatMap { pop, tag, files ->
        def ids   = members[pop]
        def n     = ids.size()
        def pairs = (0..<n).collect { j -> "${2 * j}-${2 * j + 1}" }.join(',')
        def runs  = [[[name: "${pop}_${tag}", population: pop, tag: tag, type: 'population', pairs: pairs], files]]
        if (params.run_per_individual && n > 1) {
            ids.eachWithIndex { id, j ->
                runs << [[name: "${pop}_${id}_${tag}", population: pop, tag: tag, type: 'individual', pairs: "${2 * j}-${2 * j + 1}"], files]
            }
        }
        runs
    }

    MSMC2(msmc_runs)

    // Haplotype index -> individual, for reference
    Channel.fromList(members.collect { pop, ids ->
            ["${pop}.individuals.txt", ids.withIndex().collect { id, j -> "${id}\t${2 * j}-${2 * j + 1}" }.join('\n') + '\n']
        })
        .collectFile(storeDir: "${params.outdir}/msmc2_input")

    // ---- Plot -------------------------------------------------------------------------
    if (!params.skip_plot) {
        // One plot per mask setting (populations + faded individuals) and, with
        // --mappability_mask both, one plot comparing the two settings.
        finals = MSMC2.out.final_txt
        pops = finals.filter { meta, f -> meta.type == 'population' }.map { meta, f -> [meta.tag, f] }.groupTuple()
        inds = finals.filter { meta, f -> meta.type == 'individual' }.map { meta, f -> [meta.tag, f] }.groupTuple()
        per_tag = pops.join(inds, remainder: true)
            .filter { tag, p, i -> p }
            .map { tag, p, i -> [tag, p.sort { it.name }, i ? i.sort { it.name } : []] }
        plot_input = per_tag
        if (run_tags.size() > 1) {
            plot_input = plot_input.mix(
                pops.map { tag, p -> p }.collect().map { p -> ['mask_comparison', p.sort { it.name }, []] }
            )
        }
        PLOT(plot_input)
    }

}
