#!/usr/bin/env python3
"""
hPSMC-style pseudo-diploid for MSMC2 (after Cahill et al. 2016, Phil Trans R Soc B 371:20150138).

Takes the bamCaller.py output (VCF of non-reference sites + callability mask) of two
samples mapped to the same reference, draws ONE random allele per sample at every site
(haploidization), and writes a two-haplotype multihetsep file: haplotype 0 from sample A,
haplotype 1 from sample B. Only sites callable in both samples (and inside any extra
--mask) are counted. MSMC2 on this file (-I 0-1) estimates the coalescence rate between
the two genomes, which drops to zero more recently than their divergence.

Python 3 standard library only.

  hpsmc_pseudodiploid.py --chr chr1 --seed 42 \
      --vcf-a A.chr1.vcf.gz --mask-a A.chr1.mask.bed.gz \
      --vcf-b B.chr1.vcf.gz --mask-b B.chr1.mask.bed.gz \
      [--mask mappability.chr1.bed.gz ...] [--stats stats.tsv] > out.multihetsep.txt
"""
import argparse
import bisect
import gzip
import random
import sys
import zlib


def open_text(path):
    with open(path, "rb") as fh:
        magic = fh.read(2)
    return gzip.open(path, "rt") if magic == b"\x1f\x8b" else open(path, "rt")


def read_mask(path, chrom):
    """Sorted, merged 0-based half-open intervals of one chromosome."""
    iv = []
    with open_text(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.split("\t")
            if f[0] != chrom:
                continue
            iv.append((int(f[1]), int(f[2])))
    iv.sort()
    merged = []
    for s, e in iv:
        if merged and s <= merged[-1][1]:
            if e > merged[-1][1]:
                merged[-1][1] = e
        else:
            merged.append([s, e])
    return [tuple(x) for x in merged]


def intersect(a, b):
    out, i, j = [], 0, 0
    while i < len(a) and j < len(b):
        s, e = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if s < e:
            out.append((s, e))
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return out


class Callable:
    """Number of callable sites up to a position, from merged intervals."""

    def __init__(self, iv):
        self.starts = [s for s, _ in iv]
        self.ends = [e for _, e in iv]
        self.cum = [0]
        for s, e in iv:
            self.cum.append(self.cum[-1] + e - s)
        self.total = self.cum[-1]

    def count_upto(self, pos1):
        """Callable sites with 1-based position <= pos1."""
        x = pos1  # 0-based half-open end
        k = bisect.bisect_right(self.starts, x - 1)
        if k == 0:
            return 0
        return self.cum[k - 1] + min(x, self.ends[k - 1]) - self.starts[k - 1]

    def contains(self, pos1):
        k = bisect.bisect_right(self.starts, pos1 - 1)
        return k > 0 and pos1 - 1 < self.ends[k - 1]


def read_genotypes(path, chrom):
    """pos -> (allele1, allele2) for SNVs where the sample is not homozygous reference."""
    gts, sample_count = {}, None
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("#"):
                sample_count = len(line.rstrip("\n").split("\t")) - 9
                if sample_count != 1:
                    sys.exit(f"ERROR: {path} has {sample_count} samples; one per VCF expected")
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] != chrom:
                continue
            ref, alt = f[3].upper(), f[4].upper()
            if len(ref) != 1:
                continue
            alleles = [ref] + [a for a in alt.split(",")]
            fmt = f[8].split(":")
            gt = f[9].split(":")[fmt.index("GT")] if "GT" in fmt else f[9].split(":")[0]
            idx = gt.replace("|", "/").split("/")
            if len(idx) != 2 or "." in idx:
                continue
            a1, a2 = alleles[int(idx[0])], alleles[int(idx[1])]
            if a1 not in "ACGT" or a2 not in "ACGT" or len(a1) != 1 or len(a2) != 1:
                continue
            if a1 == ref and a2 == ref:
                continue
            gts[int(f[1])] = (a1, a2, ref)
    return gts


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--chr", required=True)
    p.add_argument("--vcf-a", required=True)
    p.add_argument("--mask-a", required=True)
    p.add_argument("--vcf-b", required=True)
    p.add_argument("--mask-b", required=True)
    p.add_argument("--mask", action="append", default=[], help="extra mask (e.g. mappability), repeatable")
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--stats", help="append one line of statistics to this TSV")
    a = p.parse_args()

    # Same seed + chromosome name -> same haploidization (reproducible, independent per chromosome)
    rng = random.Random(a.seed * 1000003 + zlib.crc32(a.chr.encode()))

    iv = read_mask(a.mask_a, a.chr)
    for m in [a.mask_b] + a.mask:
        iv = intersect(iv, read_mask(m, a.chr))
    cal = Callable(iv)

    ga, gb = read_genotypes(a.vcf_a, a.chr), read_genotypes(a.vcf_b, a.chr)
    out = sys.stdout
    last = 0       # callable count up to last written site
    n_diff = n_het_a = n_het_b = 0
    for pos in sorted(set(ga) | set(gb)):
        if not cal.contains(pos):
            continue
        ref = (ga.get(pos) or gb.get(pos))[2]
        ra = ga.get(pos, (ref, ref, ref))
        rb = gb.get(pos, (ref, ref, ref))
        n_het_a += ra[0] != ra[1]
        n_het_b += rb[0] != rb[1]
        hap_a = rng.choice(ra[:2]) if ra[0] != ra[1] else ra[0]
        hap_b = rng.choice(rb[:2]) if rb[0] != rb[1] else rb[0]
        if hap_a == hap_b:
            continue
        c = cal.count_upto(pos)
        out.write(f"{a.chr}\t{pos}\t{c - last}\t{hap_a}{hap_b}\n")
        last = c
        n_diff += 1

    if a.stats:
        with open(a.stats, "a") as fh:
            fh.write(f"{a.chr}\t{cal.total}\t{n_diff}\t{n_het_a}\t{n_het_b}\n")
    print(f"{a.chr}: {cal.total} callable sites in both, {n_diff} differences "
          f"(d = {n_diff / cal.total if cal.total else 0:.5f}); hets A {n_het_a}, B {n_het_b}",
          file=sys.stderr)


if __name__ == "__main__":
    main()
