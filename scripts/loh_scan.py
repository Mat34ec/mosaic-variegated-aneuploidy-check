#!/usr/bin/env python3
"""
Genome-wide scan for subclonal loss of heterozygosity, per 10 Mb bin.
The second check after aneu.py.

    python scripts/loh_scan.py --vcf sample.vcf.gz            # chr1-22, X, Y
    python scripts/loh_scan.py --vcf sample.vcf.gz chr7 chr8  # chosen contigs
    python scripts/loh_scan.py --vcf trio.vcf.gz --sample CHILD  # one of several samples

At each heterozygous site with alternate count a and depth d,
z = (a - d/2) / sqrt(d/4), the binomial deviate. Because z is scaled by
the site's own depth, E[z^2] does not rise when depth alone falls, unlike
the share of sites outside fixed allele-balance windows (aneu.py).

Why E[z^2]: splitting var(z) by the sign of z gives the variance of a
truncated half-normal, which is not comparable to the null value of 1.
The side-specific statistic is E[z^2], which is about 1 on BOTH sides
under clean germline heterozygosity. So:

  E[z^2] up on both sides  -> copy-number imbalance (LOH or gain)
  E[z^2] up only for z<0   -> paralogous mismapping, reference-matching
                              reads added on one side only

Sites with z = 0 count to neither side. At an even depth d that happens
with probability P0 = C(d, d/2) / 2^d (0.12 at d = 44), which raises the
null E[z^2] on each side to 1 / (1 - P0) (1.14); an odd depth has no z = 0
and a null of exactly 1. Over the mixed depths of a real sample the null
is 1 / (1 - P0/2): about 1.06 at 44x and 1.10 at 20x, a 3% difference
across that range. Real data add dispersion on top (1.19 in the genome
this was built on). So read E[z^2] against the sample's own baseline, the
median of the autosomes, as for the tails. The benchmark calls a side
raised above 1.3x that baseline. (tests/test_edge_cases.py pins this.)

The scan runs genome wide rather than at one locus. A clone carrying
arm-level or chromosome-level copy change should appear as an overdispersed
bin somewhere, not only at the gene of interest, so a clean genome-wide
result is a much stronger statement than a clean result at one locus.
"""
import argparse
import json
import os
import re
import sys

import numpy as np
import pysam

def resolve_vcf(cli_value=None):
    """Locate the VCF without hardcoding anyone's directory layout.

    Order: --vcf argument, then $MVA_VCF, then a *.vcf.gz in the working folder. Keeping
    this resolvable is what lets the script run against the synthetic test
    fixture in tests/, so the method can be validated without any real
    sample data.
    """
    import glob
    if cli_value:
        return cli_value
    env = os.environ.get("MVA_VCF")
    if env:
        return env
    # No filename is hardcoded here, so the VCF is located by pattern.
    for pattern in ("*.vcf.gz", "data/*.vcf.gz",
                    os.path.join(os.environ.get("MVA_DATA", ""), "*.vcf.gz")):
        if not pattern.strip("*/."):
            continue
        hits = sorted(glob.glob(pattern))
        if hits:
            return hits[0]
    raise SystemExit(
        "No VCF found. Pass --vcf PATH, or set MVA_VCF to the file or "
        "MVA_DATA to its folder."
    )
BIN = 10_000_000
STANDARD = re.compile(r"^(chr)?([1-9]|1[0-9]|2[0-2]|X|Y)$")


def default_contigs(vcf):
    """chr1-22, X and Y as the VCF header names them; every contig if none match."""
    names = list(pysam.VariantFile(vcf).header.contigs)
    std = [c for c in names if STANDARD.match(c)]
    return std or names


def med(xs):
    return float(np.median(xs)) if xs else float("nan")


def pick_sample(v, wanted=None):
    """The sample to analyse: the one named, or the only one in the VCF."""
    samples = list(v.header.samples)
    if wanted:
        if wanted not in samples:
            raise SystemExit(f"--sample {wanted}: not in the VCF, whose samples are "
                             + ", ".join(samples))
        return wanted
    if len(samples) == 1:
        return samples[0]
    if not samples:
        raise SystemExit("the VCF has no sample columns")
    shown = ", ".join(samples[:6]) + (", ..." if len(samples) > 6 else "")
    raise SystemExit(f"the VCF has {len(samples)} samples ({shown}). "
                     "Name the one to analyse with --sample.")


def run(chroms, vcf, sample=None):
    v = pysam.VariantFile(vcf)
    s = pick_sample(v, sample)
    out = {}
    for c in chroms:
        acc = {}
        try:
            it = v.fetch(c)
        except ValueError:
            print(f"  {c}: not in index, skipped", flush=True)
            continue
        for rec in it:
            if rec.filter.keys() and "PASS" not in rec.filter.keys():
                continue
            if not rec.alts or len(rec.alts) != 1:
                continue
            if len(rec.ref) != 1 or len(rec.alts[0]) != 1:
                continue
            g = rec.samples[s]
            gt = g.get("GT")
            if gt is None or None in gt or len(set(gt)) < 2:
                continue
            gq = g.get("GQ")
            if gq is None or gq < 30:
                continue
            ad = g.get("AD")
            if not ad or len(ad) < 2:
                continue
            r, a = int(ad[0]), int(ad[1])
            dp = r + a
            if dp < 20 or dp > 200:
                continue
            z = (a - dp / 2) / np.sqrt(dp / 4)
            b = rec.pos // BIN
            if b not in acc:
                acc[b] = {"n": 0, "sz": 0.0, "z2p": 0.0, "np_": 0,
                          "z2n": 0.0, "nn": 0}
            d = acc[b]
            d["n"] += 1
            d["sz"] += z
            if z > 0:
                d["z2p"] += z * z
                d["np_"] += 1
            elif z < 0:
                d["z2n"] += z * z
                d["nn"] += 1
        out[c] = {
            str(b): {
                "n": d["n"],
                "mean_z": d["sz"] / d["n"],
                "ez2_pos": d["z2p"] / d["np_"] if d["np_"] else None,
                "ez2_neg": d["z2n"] / d["nn"] if d["nn"] else None,
            }
            for b, d in sorted(acc.items()) if d["n"] >= 300
        }
        if out[c]:
            pos = [v["ez2_pos"] for v in out[c].values() if v["ez2_pos"] is not None]
            neg = [v["ez2_neg"] for v in out[c].values() if v["ez2_neg"] is not None]
            print(f"  {c}: {len(out[c])} bin(s) with >=300 het sites   median E[z^2]  "
                  f"z>0 {med(pos):.2f}   z<0 {med(neg):.2f}", flush=True)
        else:
            print(f"  {c}: no 10 Mb bin with >=300 het sites", flush=True)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("chroms", nargs="*",
                    help="contigs to scan (default: chr1-22, X and Y)")
    ap.add_argument("--vcf", default=None, help="VCF path (else $MVA_VCF)")
    ap.add_argument("--sample", default=None,
                    help="the sample to analyse, if the VCF has several (e.g. a trio)")
    ap.add_argument("--out", default=None, help="JSON output (default loh_bins.json)")
    ap.add_argument("--append", action="store_true",
                    help="add to an existing JSON instead of replacing it, for runs on the "
                         "SAME VCF split by chromosome")
    args = ap.parse_args()
    vcf = resolve_vcf(args.vcf)
    res = run(args.chroms or default_contigs(vcf), vcf, args.sample)
    print("\nE[z^2] is about 1 on both sides for clean heterozygous sites; read it")
    print("against the sample's own baseline (median of the autosomes).")
    print("Both sides up: copy-number change or LOH. Only z<0 up: mismapping.")
    p = args.out or "loh_bins.json"
    allr = {}
    if args.append and os.path.exists(p):
        # merging is opt-in: a file left by another VCF would mix two samples
        with open(p) as fh:
            allr = json.load(fh)
    allr.update(res)
    with open(p, "w") as fh:
        json.dump(allr, fh)
    print(f"wrote {len(res)} contig(s) to {p}"
          + (f"; it now holds {len(allr)}" if args.append else ""))
