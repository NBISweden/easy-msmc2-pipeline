# easy-msmc2-nf

A Nextflow pipeline from **reads + reference genome** to **MSMC2 results and plots**, for one
diploid genome or for several individuals from one or more populations, from Illumina or
PacBio HiFi reads (both can be mixed).

It combines two earlier projects into one command:

- [easy-msmc2](https://github.com/NBISweden/easy-msmc2): mapping, calling, masks and MSMC2 (SLURM scripts)
- [MSMC2 Pretty Plot](https://github.com/aersoares81/MSMC2-Pretty-Plot): plots of the results

The analysis steps and defaults are the same as in easy-msmc2. Nextflow adds parallel jobs
per sample and per scaffold, resuming (`-resume`), containers, and any scheduler (SLURM,
local, cloud) without editing the scripts.

## What it does

```
reads ─► minimap2 (sr / map-hifi) ─► mean coverage per scaffold
                                   └► bcftools mpileup | call -c (per scaffold)
                                        └► bamCaller.py  (calls + 0.5x–2x coverage mask)
reference ─► scaffolds > min_scaf_len ─► GenMap mappability mask (optional)
                                                │
      per population and scaffold: generate_multihetsep.py (masks intersected)
                                                │
      MSMC2 per population (-I 0-1,2-3,...)  +  each individual alone (QC)
                                                │
      plot_msmc2.R (MSMC2 Pretty Plot)  ─►  plots + scaled table (years, Ne)
```

## Requirements

- [Nextflow](https://www.nextflow.io/) ≥ 24.04 (needs Java 17+)
- One of:
  - **Singularity/Apptainer** (recommended on clusters), or **Docker**: images are pulled automatically
  - **pixi**: `pixi install` in the pipeline folder, once

[msmc-tools](https://github.com/stschiff/msmc-tools) (`bamCaller.py`, `generate_multihetsep.py`) is
not packaged anywhere, so the pipeline downloads the scripts from a pinned commit when it starts.
If your login node has no internet access, clone msmc-tools and pass `--msmc_tools_dir /path/to/msmc-tools`.

## Quick start

```bash
git clone https://github.com/NBISweden/easy-msmc2-pipeline.git
cd easy-msmc2-pipeline

# Test run (10 monkeyflower individuals, 100 kb, a few minutes)
nextflow run main.nf -profile test,singularity
# or, without containers:
pixi install && nextflow run main.nf -profile test,pixi
```

Real run on a SLURM cluster:

```bash
nextflow run main.nf -profile singularity,slurm \
    --slurm_account my_project \
    --input samples.csv --fasta reference.fa \
    --mu 1.5e-8 --gen 1 \
    --outdir results -resume
```

Run Nextflow itself on a login node inside `screen`/`tmux` (or as a small long-running job);
it submits one SLURM job per task.

## Samplesheet

CSV with a header (see `assets/test_samplesheet.csv`):

```csv
sample,population,read_type,reads1,reads2
ind01,popA,hifi,/data/ind01.hifi.fastq.gz,
ind02,popA,hifi,/data/ind02_run1.fastq.gz;/data/ind02_run2.fastq.gz,
ind03,popB,illumina,/data/ind03_R1.fastq.gz,/data/ind03_R2.fastq.gz
```

- `read_type`: `illumina` (paired: `reads1` + `reads2`) or `hifi` (`reads1`; several files separated by `;`).
- Interleaved Illumina reads (both mates in one file, one after the other with the same name, as
  from `fasterq-dump --split-spot`): put the file in `reads1` and leave `reads2` empty. minimap2
  pairs adjacent reads with the same name. Reads joined into one long read
  (`fasterq-dump --concatenate-reads`) must be split first.
- `population`: optional. If empty, the sample is its own population, which is the
  single-individual run of easy-msmc2.
- Concatenate Illumina lanes beforehand.

## Options

| Option | Default | What it does |
|---|---|---|
| `--input` | | samplesheet (required) |
| `--fasta` | | reference FASTA, plain or bgzipped (required) |
| `--mu` | | mutation rate per site **per generation** (for plots) |
| `--gen` | | generation time in years (for plots) |
| `--outdir` | `results` | results folder |
| `--min_scaf_len` | `10000000` | analyse scaffolds longer than this (bp) |
| `--min_mapq`, `--min_baseq` | `20`, `20` | minimum mapping / base quality |
| `--mappability_mask` | `true` | `true`, `false` or `both` (runs with and without, for comparison) |
| `--mappability_k`, `--mappability_e` | `35`, `1` | GenMap k-mer length and mismatches (e.g. k=150 for HiFi-only data) |
| `--run_per_individual` | `true` | also run MSMC2 on each individual alone, on the population's sites |
| `--msmc2_args` | | extra msmc2 options, e.g. `"-p 1*2+25*1+1*2+1*3"` |
| `--plot_title` | | plot title |
| `--plot_args` | | extra `plot_msmc2.R` options, e.g. `"--trim-recent auto --log-y"` |
| `--skip_plot` | `false` | no plots (then `--mu`/`--gen` are not needed) |
| `--save_bam` | `true` | publish the BAM files |
| `--msmc2_cpus`, `--msmc2_time` | `16`, `4.d` | resources for MSMC2 |
| `--max_cpus`, `--max_memory`, `--max_time` | `36`, `128.GB`, `7.d` | caps for any single job (set to your node size) |
| `--slurm_account` | | SLURM account (`-A`) with `-profile slurm` |
| `--msmc_tools_dir` | | local msmc-tools folder instead of downloading |

`nextflow run main.nf --help` prints a short version. Resources per step are in `conf/base.config`;
override them in your own config with `-c my.config`.

### Mappability mask

As in easy-msmc2: recommended for Illumina (k=35). HiFi reads map uniquely through most
repeats, so the mask is optional there; run `--mappability_mask both` (with `--mappability_k 150`)
to check that the results do not depend on it.

## Outputs

```
results/
├── scaffolds_min10000000.txt          scaffolds analysed
├── samples/<sample>/
│   ├── bam/                           sorted BAM + CSI index
│   ├── calls/                         per-scaffold VCFs + coverage masks
│   └── mean_coverage.txt              mean coverage per scaffold
├── mappability/                       GenMap mask (if used)
├── msmc2_input/
│   ├── <pop>_<tag>.<scaffold>.multihetsep.txt
│   └── <pop>.individuals.txt          which haplotype indices belong to which individual
├── msmc2_output/
│   ├── <pop>_<tag>.final.txt          MSMC2 result per population
│   └── per_individual/<pop>_<sample>_<tag>.final.txt
├── plots/
│   ├── msmc2_plot_<tag>.{pdf,png}     populations + faded individuals
│   ├── msmc2_plot_mask_comparison.*   with --mappability_mask both
│   └── msmc2_scaled_<tag>.tsv         years and Ne for every step
└── pipeline_info/                     Nextflow report, timeline, trace
```

`<tag>` is `nomask` or `map_k<K>`. To change a plot (title, trimming, axis limits), run
`bin/plot_msmc2.R` on `results/msmc2_output/` yourself; see its `--help` or the
[Pretty Plot README](https://github.com/aersoares81/MSMC2-Pretty-Plot).

## Notes

Carried over from easy-msmc2:

- **Within-individual pairs only.** MSMC2 is run with the two haplotypes within each individual
  (`-I 0-1,2-3,...`). These need no phasing, so the unphased calls are used directly
  (`generate_multihetsep.py --as_phased`). Cross-individual pairs and cross-population analyses
  need phased data and are not included.
- **Callable sites.** Only sites callable in all individuals of a population are used, and a
  scaffold is dropped for a population if any individual has no calls on it (mean coverage
  below 1x). One low-coverage individual therefore reduces the data for its whole population;
  check `mean_coverage.txt`.
- **Coverage.** `bamCaller.py` keeps sites between half and twice the mean coverage. Below about
  15x, heterozygous sites are missed and Ne is biased downwards.
- **Scaling.** years = `left_time_boundary / mu * gen`; Ne = `(1 / lambda) / (2 * mu)`.

The test data are far too short (100 kb) for meaningful MSMC2 estimates; the `test` profile
uses a coarse time pattern (`-p 4*4`) just to check that every step runs.

## Reusable module: `nbisweden/msmc2`

`modules/nbisweden/msmc2` is the MSMC2 step as a [Nextflow Registry](https://registry.nextflow.io)
module (typed record in and out, Nextflow ≥ 26.10), so other pipelines, such as
[BioVAT](https://github.com/NBISweden/biovat), can use it. It has a `meta.yml`, a README and
nf-test tests (`nf-test test modules/nbisweden/msmc2/tests/main.nf.test`).

Once published, another pipeline includes it with:

```bash
nextflow module install nbisweden/msmc2
```
```nextflow
include { MSMC2 } from 'nbisweden/msmc2'
```

To publish a new version (needs the `nbisweden` namespace claimed in the registry and an access token):

```bash
nextflow module spec ./modules/nbisweden/msmc2       # update meta.yml after changing main.nf
nextflow module validate ./modules/nbisweden/msmc2
NXF_REGISTRY_TOKEN=<token> nextflow module publish ./modules/nbisweden/msmc2
```

The pipeline itself still uses its own MSMC2 process (`modules/msmc2.nf`); it will switch to
this module when the pipeline moves to Nextflow 26.10 and typed processes.

## Credits

- Built on [easy-msmc2](https://github.com/NBISweden/easy-msmc2) (NBIS) and [MSMC2 Pretty Plot](https://github.com/aersoares81/MSMC2-Pretty-Plot).
- Test data: monkeyflower (*Diplacus*) reads from [NBISweden/pgip-data](https://github.com/NBISweden/pgip-data),
  originally from Stankowski et al. (2019) *PLoS Biol* 17:e3000391.
- Containers from [BioContainers](https://biocontainers.pro/) and Seqera community containers
  (the same images as the nf-core modules).

## References

- Schiffels S, Wang K (2020). MSMC and MSMC2: the Multiple Sequentially Markovian Coalescent. *Methods Mol Biol* 2090:147–166.
- Li H (2018). Minimap2: pairwise alignment for nucleotide sequences. *Bioinformatics* 34:3094–3100.
- Danecek P et al. (2021). Twelve years of SAMtools and BCFtools. *GigaScience* 10:giab008.
- Pockrandt C et al. (2020). GenMap: ultra-fast computation of genome mappability. *Bioinformatics* 36:3687–3692.
- Di Tommaso P et al. (2017). Nextflow enables reproducible computational workflows. *Nat Biotechnol* 35:316–319.
