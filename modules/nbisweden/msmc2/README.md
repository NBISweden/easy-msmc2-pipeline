# nbisweden/msmc2

Runs [MSMC2](https://github.com/stschiff/msmc2) on one or more multihetsep files (one per
chromosome or scaffold) and returns the `final.txt` result with the per-iteration `loop.txt`
and the `log`.

```nextflow
include { MSMC2 } from 'nbisweden/msmc2'

workflow {
    runs = channel.of(record(
        id: 'popA',
        meta: null,
        multihetsep: files('input/popA.*.multihetsep.txt'),
        haplotype_pairs: '0-1,2-3,4-5',   // the two haplotypes within each of three individuals
        msmc2_args: null,                 // e.g. '-p 1*2+25*1+1*2+1*3'
        output_prefix: null               // default: id
    ))
    results = MSMC2(runs)                 // record(id, meta, final_txt, loop, log)
}
```

Requires Nextflow 26.10 or later (typed process with record input and output). The MSMC2
version is sent to the `versions` topic as `record(process, tool, version)`.

## Inputs

| Field | Type | Description |
|---|---|---|
| `id` | String | Name of the run; default output prefix |
| `meta` | Record? | Passed through unchanged; not read by the process |
| `multihetsep` | Bag<Path> | Input files from msmc-tools `generate_multihetsep.py` |
| `haplotype_pairs` | String? | msmc2 `-I`, e.g. `0-1,2-3`. Null: all pairs (needs phased data) |
| `msmc2_args` | String? | Other msmc2 options. `-t` comes from `task.cpus` |
| `output_prefix` | String? | Prefix of the output files |

`ext.args` and `ext.prefix` in a config override `msmc2_args` and `output_prefix`.

## Outputs

`record(id, meta, final_txt, loop, log)`. Convert `final_txt` to years and Ne with a mutation
rate `mu` (per site per generation) and generation time `g`:
years = `left_time_boundary / mu * g`, Ne = `(1 / lambda) / (2 * mu)`.

## Notes

- Pairs of haplotypes from different individuals need phased data. With unphased calls, use
  only the pairs within each individual (`0-1,2-3,...`) and make the multihetsep files with
  `generate_multihetsep.py --as_phased`.
- The bioconda package installs the binary as `msmc2_Linux`; the module uses `msmc2` or
  `msmc2_Linux`, whichever is on the path.
- Container: BioContainers `msmc2:2.1.4`.

## Tests

`tests/main.nf.test` (nf-test) runs MSMC2 on five monkeyflower individuals over two contigs,
one individual with an output prefix, a haplotype index beyond the input (fails) and a stub.
The test input is in `tests/data/` (see its README).

## Citation

Schiffels S, Wang K (2020). MSMC and MSMC2: the Multiple Sequentially Markovian Coalescent.
*Methods Mol Biol* 2090:147–166. doi:10.1007/978-1-0716-0199-0_7
