#!/usr/bin/env python3
"""
Simulate an hPSMC pseudo-diploid with a known divergence time (msprime).

As hPSMC_quantify_split_time.py (Cahill et al. 2016) does with ms: one haploid genome from
each of two populations that split T generations ago from an ancestral population of
constant size Ne, with no gene flow after the split. Output is one two-haplotype
multihetsep file per simulated chromosome, ready for MSMC2 -I 0-1, so that the
simulations go through exactly the same MSMC2 settings as the real pseudo-diploid.

  hpsmc_simulate.py --ne 50000 --split-gen 100000 --mu 2.61e-9 --rec 2.61e-9 \
      --chroms 20 --length 10000000 --seed 1 --prefix sim_T100000
"""
import argparse
import sys

import msprime


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--ne", type=float, required=True, help="ancestral (diploid) effective size")
    p.add_argument("--split-gen", type=float, required=True, help="divergence time in generations")
    p.add_argument("--mu", type=float, required=True, help="mutation rate per site per generation")
    p.add_argument("--rec", type=float, required=True, help="recombination rate per site per generation")
    p.add_argument("--chroms", type=int, default=20)
    p.add_argument("--length", type=int, default=10_000_000)
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--prefix", required=True)
    a = p.parse_args()

    dem = msprime.Demography()
    for name in ("A", "B", "ANC"):
        dem.add_population(name=name, initial_size=a.ne)
    dem.add_population_split(time=a.split_gen, derived=["A", "B"], ancestral="ANC")

    samples = [msprime.SampleSet(1, population="A", ploidy=1),
               msprime.SampleSet(1, population="B", ploidy=1)]
    total_sites = total_diff = 0
    for c in range(1, a.chroms + 1):
        seed = a.seed * 1000 + c
        ts = msprime.sim_ancestry(samples=samples, demography=dem, ploidy=2,
                                  sequence_length=a.length, recombination_rate=a.rec,
                                  random_seed=seed)
        ts = msprime.sim_mutations(ts, rate=a.mu, model=msprime.JC69(), random_seed=seed)
        name = f"sim{c}"
        last = 0
        with open(f"{a.prefix}.{name}.multihetsep.txt", "w") as out:
            for v in ts.variants():
                g = v.genotypes
                if g[0] == g[1]:
                    continue
                pos = int(v.site.position) + 1
                out.write(f"{name}\t{pos}\t{pos - last}\t{v.alleles[g[0]]}{v.alleles[g[1]]}\n")
                last = pos
                total_diff += 1
        total_sites += a.length
    print(f"T = {a.split_gen:g} generations, Ne = {a.ne:g}: {total_diff} differences in "
          f"{total_sites} sites (d = {total_diff / total_sites:.5f})", file=sys.stderr)


if __name__ == "__main__":
    main()
