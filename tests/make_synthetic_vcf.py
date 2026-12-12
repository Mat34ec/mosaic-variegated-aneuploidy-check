#!/usr/bin/env python3
"""
Build a synthetic VCF that exercises the copy-number discriminator, so the
method can be validated by anyone, with no real sample data and no
API key.

Why this exists. The central methodological claim of this method is that
depth alone cannot distinguish a real mosaic chromosome gain from paralogous
mismapping, and that the SHAPE of the heterozygous allele-balance distribution
can. A reviewer has no quick way to check that claim against controlled-access
data, so this fixture reproduces both situations with known ground
truth and gives them the identical depth lift. If the discriminator works, it
must separate them anyway.

Six synthetic contigs, all with the same number of sites:

  chrNORM   clean diploid.          depth 1.00x, het AB ~ Binomial(DP, 0.5)
  chrGAIN   mosaic trisomy, f=0.30. depth 1.15x, het AB drawn from the two
                                    modes a real gain produces,
                                    (1+f)/(2+f)=0.565 and 1/(2+f)=0.435
  chrMAP    paralogous mismapping.  depth 1.15x  <-- deliberately identical
                                    to chrGAIN, but the extra reads all match
                                    the reference, so AB is pushed LOW only
  chrHEMI   hemizygous contig.      depth 0.50x. One copy, so no heterozygous
                                    calls: no allele-balance tails and no
                                    E[z^2], only depth and the lost hets
  chrLOSS   mosaic monosomy, f=0.30. depth 0.85x, het AB modes
                                    1/(2-f)=0.588 and (1-f)/(2-f)=0.412
  chrLOWDP  diploid at half depth.  depth 0.50x, het AB ~ Binomial(DP, 0.5):
                                    a negative control for copy number. The
                                    fixed 0.40/0.60 windows catch more sites
                                    at low depth from binomial spread alone.

Expected behaviour, asserted in test_discriminator.py:

  chrGAIN   depth up AND both tails up        -> copy-number change
  chrMAP    depth up AND only the low tail up -> mismapping
  chrHEMI   depth ratio ~ 0.50, het calls gone -> one-copy region
  chrLOSS   depth down AND both tails up      -> copy-number change
  chrLOWDP  both tails up from binomial spread, but the depth-standardised
            E[z^2] of the LOH scan stays near 1 -> no copy-number change

The four original contigs are generated first and from the same random
stream as before, so their values are unchanged by the two added contigs.

A second fixture, built with --sweep, holds a mosaic-fraction sweep for
tests/test_sweep.py, which measures the detection floor: a mosaic gain, a
mosaic loss and a copy-neutral LOH at f = 0.05 to 0.30, ten replicates of
each, and ten diploid baseline contigs. Its allele counts are
beta-binomial, with an overdispersion chosen to match the real genome the
method was built on (see build_sweep), so the floor is not set by an
idealised noise model.

chrGAIN and chrMAP differ in no summary statistic except tail symmetry. That
is the whole point: a method that only looks at depth calls them the same.

Usage:
    python tests/make_synthetic_vcf.py --out tests/synthetic.vcf.gz
"""

import argparse
import os
import random

CONTIGS = {
    "chrNORM": 5_000_000,
    "chrGAIN": 5_000_000,
    "chrMAP": 5_000_000,
    "chrHEMI": 5_000_000,
    "chrLOSS": 5_000_000,
    "chrLOWDP": 5_000_000,
}

SWEEP_FRACTIONS = (0.05, 0.10, 0.15, 0.20, 0.25, 0.30)
SWEEP_REPLICATES = 10
# Beta-binomial overdispersion of allele counts in the sweep. 0.003 gives a
# baseline (median of the ten diploid contigs) E[z^2] of 1.20 for z > 0 at
# 44x, against 1.19, the median of the 10 Mb bins of the real genome, and a
# high tail (AB > 0.60) of 0.106, inside the real genome's range of 0.095 to
# 0.126 across chromosomes. Pure binomial noise (0) gives 1.07 and 0.091,
# and would understate the floor.
SWEEP_RHO = 0.003

HEADER = """##fileformat=VCFv4.2
##FILTER=<ID=PASS,Description="All filters passed">
##FILTER=<ID=LowQual,Description="Low quality">
##INFO=<ID=AF,Number=A,Type=Float,Description="Per-sample allele fraction (NOT population frequency)">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths for the ref and alt alleles">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Approximate read depth">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">
"""

BASES = "ACGT"


def draw_depth(base_depth, ratio, rng):
    """Poisson-ish depth around base_depth * ratio."""
    mean = base_depth * ratio
    # sum of a few uniforms approximates the spread of real coverage well
    # enough for this purpose and avoids a scipy dependency
    d = int(round(mean + rng.gauss(0, mean ** 0.5)))
    return max(10, min(d, 300))


def binom(n, p, rng):
    return sum(1 for _ in range(n) if rng.random() < p)


def emit(fh, chrom, pos, ref, alt, gt, ref_n, alt_n, flt="PASS", gq=99):
    dp = ref_n + alt_n
    af = alt_n / dp if dp else 0.0
    fh.write(
        f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t500\t{flt}\tAF={af:.4f}\t"
        f"GT:AD:DP:GQ\t{gt}:{ref_n},{alt_n}:{dp}:{gq}\n"
    )


def build(path, n_sites=4000, base_depth=44, seed=20261024):
    """Write a BGZF-compressed, tabix-indexed VCF.

    Plain gzip will not do: tabix requires BGZF block compression, and pysam
    raises "seek not implemented in files compressed by method 1" on a plain
    gzip file. Written uncompressed first, then compressed and indexed with
    pysam's own helpers so the fixture needs no external bcftools/tabix.
    """
    import pysam
    rng = random.Random(seed)
    f = 0.30                       # mosaic fraction for chrGAIN
    hi = (1 + f) / (2 + f)         # 0.5652
    lo = 1 / (2 + f)               # 0.4348

    plain = path[:-3] if path.endswith(".gz") else path + ".vcf"
    with open(plain, "w") as fh:
        fh.write(HEADER)
        for c, ln in CONTIGS.items():
            fh.write(f"##contig=<ID={c},length={ln}>\n")
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYNTH01\n")

        for chrom in CONTIGS:
            pos = 1000
            for _ in range(n_sites):
                pos += rng.randint(400, 1600)
                ref = rng.choice(BASES)
                alt = rng.choice([b for b in BASES if b != ref])

                if chrom == "chrNORM":
                    dp = draw_depth(base_depth, 1.00, rng)
                    if rng.random() < 0.62:
                        a = binom(dp, 0.5, rng)
                        emit(fh, chrom, pos, ref, alt, "0/1", dp - a, a)
                    else:
                        emit(fh, chrom, pos, ref, alt, "1/1", 0, dp)

                elif chrom == "chrGAIN":
                    # real mosaic trisomy: depth up, het AB splits into TWO
                    # modes, symmetric about 0.5
                    dp = draw_depth(base_depth, 1.15, rng)
                    if rng.random() < 0.62:
                        p = hi if rng.random() < 0.5 else lo
                        a = binom(dp, p, rng)
                        emit(fh, chrom, pos, ref, alt, "0/1", dp - a, a)
                    else:
                        emit(fh, chrom, pos, ref, alt, "1/1", 0, dp)

                elif chrom == "chrMAP":
                    # paralogous mismapping: SAME depth lift, but every extra
                    # read matches the reference, so AB only ever drops
                    dp_true = draw_depth(base_depth, 1.00, rng)
                    extra_ref = int(round(dp_true * 0.15))
                    if rng.random() < 0.62:
                        a = binom(dp_true, 0.5, rng)
                        emit(fh, chrom, pos, ref, alt, "0/1",
                             dp_true - a + extra_ref, a)
                    else:
                        emit(fh, chrom, pos, ref, alt, "1/1", extra_ref, dp_true)

                elif chrom == "chrHEMI":
                    # hemizygous: one copy, so no heterozygous site at all.
                    # Earlier versions wrote 4% of sites as balanced hets, which
                    # is diploid noise at half depth, not what one copy gives.
                    # The two draws stay so that the contigs after this one
                    # keep their values.
                    dp = draw_depth(base_depth, 0.50, rng)
                    if rng.random() < 0.04:
                        binom(dp, 0.5, rng)
                    emit(fh, chrom, pos, ref, alt, "1/1", 0, dp)

                elif chrom == "chrLOSS":
                    # real mosaic monosomy: depth down, het AB splits into
                    # two modes, symmetric about 0.5
                    f_loss = 0.30
                    dp = draw_depth(base_depth, 1 - f_loss / 2, rng)
                    if rng.random() < 0.62:
                        p = (1 / (2 - f_loss) if rng.random() < 0.5
                             else (1 - f_loss) / (2 - f_loss))
                        a = binom(dp, p, rng)
                        emit(fh, chrom, pos, ref, alt, "0/1", dp - a, a)
                    else:
                        emit(fh, chrom, pos, ref, alt, "1/1", 0, dp)

                elif chrom == "chrLOWDP":
                    # diploid, no copy change, but sequenced at half depth
                    dp = draw_depth(base_depth, 0.50, rng)
                    if rng.random() < 0.62:
                        a = binom(dp, 0.5, rng)
                        emit(fh, chrom, pos, ref, alt, "0/1", dp - a, a)
                    else:
                        emit(fh, chrom, pos, ref, alt, "1/1", 0, dp)
    pysam.tabix_compress(plain, path, force=True)
    pysam.tabix_index(path, preset="vcf", force=True)
    os.remove(plain)
    return path


def sweep_contigs(fractions=SWEEP_FRACTIONS, reps=SWEEP_REPLICATES):
    """(contig name, event, f) for every contig of the sweep fixture."""
    out = [(f"chrNORM_r{r}", "norm", 0.0) for r in range(reps)]
    for event, tag in (("gain", "GAIN"), ("loss", "LOSS"), ("cnloh", "CNLOH")):
        for f in fractions:
            out += [(f"chr{tag}{int(round(f * 100)):02d}_r{r}", event, f)
                    for r in range(reps)]
    return out


def sweep_model(event, f):
    """Depth ratio and the two allele-balance modes of a heterozygous site
    for a clone fraction f:

      gain   depth 1 + f/2, modes 1/(2+f) and (1+f)/(2+f)
      loss   depth 1 - f/2, modes (1-f)/(2-f) and 1/(2-f)
      cnloh  depth 1,       modes (1-f)/2 and (1+f)/2
    """
    if event == "gain":
        return 1 + f / 2, 1 / (2 + f), (1 + f) / (2 + f)
    if event == "loss":
        return 1 - f / 2, (1 - f) / (2 - f), 1 / (2 - f)
    if event == "cnloh":
        return 1.0, (1 - f) / 2, (1 + f) / 2
    return 1.0, 0.5, 0.5


def build_sweep(path, n_sites=9000, base_depth=44, seed=20261211, rho=SWEEP_RHO):
    """Write the sweep fixture (see sweep_contigs and sweep_model).

    9,000 sites per contig, about 5,600 of them heterozygous, keep each
    contig inside one 10 Mb bin of the LOH scan, so its E[z^2] is a
    whole-contig value; a real 10 Mb bin holds a similar number of
    heterozygous sites. Allele counts are beta-binomial with
    overdispersion rho (SWEEP_RHO). Drawn with numpy for speed.
    """
    import numpy as np
    import pysam
    rng = np.random.default_rng(seed)
    contigs = sweep_contigs()
    span = n_sites * 1700
    shape = (1 - rho) / rho if rho > 0 else None
    plain = path[:-3] if path.endswith(".gz") else path + ".vcf"
    with open(plain, "w") as fh:
        fh.write(HEADER)
        for name, _, _ in contigs:
            fh.write(f"##contig=<ID={name},length={span}>\n")
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYNTH01\n")
        for name, event, f in contigs:
            ratio, p_lo, p_hi = sweep_model(event, f)
            mean = base_depth * ratio
            pos = 1000 + np.cumsum(rng.integers(400, 1601, n_sites))
            ref = rng.integers(0, 4, n_sites)
            alt = (ref + rng.integers(1, 4, n_sites)) % 4
            dp = np.clip(np.rint(mean + rng.normal(0, mean ** 0.5, n_sites)),
                         10, 300).astype(int)
            het = rng.random(n_sites) < 0.62
            p = np.where(rng.random(n_sites) < 0.5, p_lo, p_hi)
            if shape:
                p = rng.beta(p * shape, (1 - p) * shape)
            a = np.where(het, rng.binomial(dp, p), dp)
            fh.write("".join(
                f"{name}\t{pos[i]}\t.\t{BASES[ref[i]]}\t{BASES[alt[i]]}\t500\tPASS\t"
                f"AF={a[i] / dp[i]:.4f}\tGT:AD:DP:GQ\t"
                f"{'0/1' if het[i] else '1/1'}:{dp[i] - a[i]},{a[i]}:{dp[i]}:99\n"
                for i in range(n_sites)))
    pysam.tabix_compress(plain, path, force=True)
    pysam.tabix_index(path, preset="vcf", force=True)
    os.remove(plain)
    return path


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="tests/synthetic.vcf.gz")
    ap.add_argument("--sites", type=int, default=4000)
    ap.add_argument("--depth", type=int, default=44)
    ap.add_argument("--seed", type=int, default=20261024)
    ap.add_argument("--sweep", action="store_true",
                    help="write the mosaic-fraction sweep instead "
                         "(default output tests/sweep.vcf.gz)")
    a = ap.parse_args()
    if a.sweep:
        out = a.out if a.out != "tests/synthetic.vcf.gz" else "tests/sweep.vcf.gz"
        p = build_sweep(out, base_depth=a.depth)
        print(f"wrote {p}: {SWEEP_REPLICATES} replicates each of a diploid baseline "
              f"and a gain, a loss and a copy-neutral LOH at f = "
              f"{', '.join(f'{f:.2f}' for f in SWEEP_FRACTIONS)}")
        raise SystemExit(0)
    p = build(a.out, a.sites, a.depth, a.seed)
    print(f"wrote {p}: {len(CONTIGS)} contigs x {a.sites} sites at ~{a.depth}x")
    print("  chrNORM  diploid            expect ratio 1.00, symmetric tails")
    print("  chrGAIN  mosaic trisomy 30% expect ratio >1,   BOTH tails up")
    print("  chrMAP   mismapping         expect ratio >1,   LOW tail only")
    print("  chrHEMI  hemizygous         expect ratio ~0.50, het calls gone")
    print("  chrLOSS  mosaic monosomy 30% expect ratio <1,  BOTH tails up")
    print("  chrLOWDP diploid, half depth expect tails up, E[z^2] ~ 1")
