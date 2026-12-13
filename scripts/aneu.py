#!/usr/bin/env python3
"""
Per-chromosome test for mosaic aneuploidy, from depth and allele balance
jointly, for one sample of a VCF.

    python scripts/aneu.py --vcf sample.vcf.gz             # chr1-22, X, Y
    python scripts/aneu.py --vcf sample.vcf.gz chr7 chr8   # chosen contigs
    python scripts/aneu.py --vcf trio.vcf.gz --sample CHILD  # one of several samples

Chromosome is the unit. Aneuploidy in MVA is characteristically
whole-chromosome, and a genome-wide test would dilute a single-chromosome
event below notice. 10 Mb bins are stored too, for smaller events.

The statistic. For a chromosome at copy number CN in a fraction f of cells:

  depth ratio      = 1 + f(CN-2)/2
  het allele balance splits into two modes, not one shifted mode:
      trisomy  -> (1+f)/(2+f) and 1/(2+f)
      monosomy -> 1/(2-f)     and (1-f)/(2-f)

So the MEAN allele balance stays at 0.5 by symmetry for both gain and
loss, and the signal is in the SPREAD. Testing the mean is the wrong test
and would return a false negative. The scan therefore tracks the fraction
of het sites below 0.40 and above 0.60 separately, alongside depth. A real
change lifts both tails. Reads mismapped from a paralogue carry the
reference base and lift only the low tail. Chromosomes differ in GC content
and mappability, which moves depth on its own, so depth alone is not
evidence.

The fixed 0.40/0.60 windows also catch more sites when depth falls, from
binomial spread alone: a diploid chromosome at half depth lifts both tails
with no copy change (chrLOWDP in the benchmark). Where depth is off
baseline, confirm a tail flag with loh_scan.py, whose E[z^2] is scaled by
each site's own depth.

Prints one row per chromosome with a flag, and writes per-chromosome and
10 Mb-bin stats as JSON (aneu_parts.json).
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
DP_HIST_MAX = 300
AB_BINS = 200

STANDARD = re.compile(r"^(chr)?([1-9]|1[0-9]|2[0-2]|X|Y)$")
AUTOSOME = re.compile(r"^(chr)?([1-9]|1[0-9]|2[0-2])$")

# Flag thresholds. They are the ones the benchmark asserts
# (tests/test_discriminator.py), so the flags mean what the benchmark tested.
TAIL_UP = 1.3              # a tail is "up" above 1.3x baseline (checks 4 and 5)
DEPTH_FLAT = (0.95, 1.05)  # depth ratio read as unchanged (check 7)
MIN_HET = 100              # below this many het sites the tails are noise


def default_contigs(vcf):
    """chr1-22, X and Y as the VCF header names them; every contig if none match."""
    names = list(pysam.VariantFile(vcf).header.contigs)
    std = [c for c in names if STANDARD.match(c)]
    return std or names


def blank():
    return {
        "dp_hist": np.zeros(DP_HIST_MAX + 1, dtype=np.int64),
        "ab_hist": np.zeros(AB_BINS + 1, dtype=np.int64),
        "n_het": 0,
        "n_homalt": 0,
        "n_used": 0,
        "n_seen": 0,
    }


def add(acc, dp, ab, zyg):
    acc["n_seen"] += 1
    acc["n_used"] += 1
    acc["dp_hist"][min(dp, DP_HIST_MAX)] += 1
    if zyg == "het":
        acc["n_het"] += 1
        acc["ab_hist"][int(round(ab * AB_BINS))] += 1
    else:
        acc["n_homalt"] += 1


def hist_quantiles(h, qs, scale=1.0):
    """Quantiles straight from a count histogram, so nothing is stored."""
    tot = h.sum()
    if tot == 0:
        return [float("nan")] * len(qs)
    c = np.cumsum(h)
    out = []
    for q in qs:
        idx = int(np.searchsorted(c, q * tot))
        out.append(float(min(idx, len(h) - 1)) * scale)
    return out


def summarize(acc):
    if acc["n_used"] == 0:
        return None
    dp_q = hist_quantiles(acc["dp_hist"], [0.25, 0.5, 0.75])
    ab_q = hist_quantiles(acc["ab_hist"], [0.25, 0.5, 0.75], scale=1.0 / AB_BINS)
    ab = acc["ab_hist"]
    n_ab = int(ab.sum())
    lo = int(ab[: int(0.40 * AB_BINS)].sum())
    hi = int(ab[int(0.60 * AB_BINS) + 1 :].sum())
    centres = np.arange(len(ab)) / AB_BINS
    mean_ab = float((centres * ab).sum() / n_ab) if n_ab else float("nan")
    return {
        "n_used": acc["n_used"],
        "n_het": acc["n_het"],
        "n_homalt": acc["n_homalt"],
        "het_frac": acc["n_het"] / acc["n_used"],
        "dp_q25": dp_q[0], "dp_med": dp_q[1], "dp_q75": dp_q[2],
        "ab_q25": ab_q[0], "ab_med": ab_q[1], "ab_q75": ab_q[2],
        "ab_iqr": ab_q[2] - ab_q[0],
        "ab_mean": mean_ab,
        "ab_out_lo": lo / n_ab if n_ab else float("nan"),
        "ab_out_hi": hi / n_ab if n_ab else float("nan"),
        "ab_outside": (lo + hi) / n_ab if n_ab else float("nan"),
    }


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
        whole, bins = blank(), {}
        try:
            it = v.fetch(c)
        except ValueError:
            print(f"  {c}: not in index, skipped", flush=True)
            continue
        for rec in it:
            # Biallelic PASS SNVs only. Indels and multiallelics carry
            # depth and allele-balance artefacts that would swamp a few
            # percent of mosaicism.
            if rec.filter.keys() and "PASS" not in rec.filter.keys():
                continue
            alts = rec.alts
            if not alts or len(alts) != 1:
                continue
            if len(rec.ref) != 1 or len(alts[0]) != 1:
                continue
            g = rec.samples[s]
            gt = g.get("GT")
            if gt is None or None in gt or all(a == 0 for a in gt):
                continue
            gq = g.get("GQ")
            if gq is None or gq < 30:
                continue
            ad = g.get("AD")
            if not ad or len(ad) < 2:
                continue
            ref_n, alt_n = int(ad[0]), int(ad[1])
            dp = ref_n + alt_n
            if dp < 10 or dp > DP_HIST_MAX:
                continue
            zyg = "het" if len(set(gt)) > 1 else "homalt"
            ab = alt_n / dp
            add(whole, dp, ab, zyg)
            b = rec.pos // BIN
            if b not in bins:
                bins[b] = blank()
            add(bins[b], dp, ab, zyg)
        w = summarize(whole)
        out[c] = {
            "whole": w,
            "bins": {str(k): summarize(a) for k, a in sorted(bins.items())},
        }
        if w:
            print(f"  {c}: {w['n_used']:>9,} sites  dp_med {w['dp_med']:>5.1f}  "
                  f"het_frac {w['het_frac']:.3f}  ab_med {w['ab_med']:.3f}  "
                  f"ab_iqr {w['ab_iqr']:.3f}  outside40-60 {w['ab_outside']:.3f}",
                  flush=True)
    return out


def flag(w, ratio, base_lo, base_hi):
    """The three reading rules, as a prompt for where to look."""
    if w["n_het"] < MIN_HET:
        return "too few het sites"
    lo_up = w["ab_out_lo"] > TAIL_UP * base_lo
    hi_up = w["ab_out_hi"] > TAIL_UP * base_hi
    if lo_up and hi_up:
        if ratio > DEPTH_FLAT[1]:
            return "both tails up, depth up: gain?"
        if ratio < DEPTH_FLAT[0]:
            return "both tails up, depth down: loss?"
        return "both tails up, depth flat: LOH?"
    if lo_up:
        return "low tail only: mismapping?"
    if hi_up:
        return "high tail only: check the sites"
    return "-"


def num(x, width, prec):
    """A number for the table, or n/a where there is none (no heterozygous sites)."""
    return f"{'n/a':>{width}}" if x != x else f"{x:>{width}.{prec}f}"


def report(res, baseline=None):
    """One row per chromosome: depth ratio, both tails, hi/lo and a flag."""
    rows = {c: d["whole"] for c, d in res.items() if d.get("whole")}
    if not rows:
        print("\nno usable sites on the requested contigs")
        return
    if baseline:
        base = [c for c in baseline if c in rows]
        if not base:
            raise SystemExit("--baseline: none of these were scanned: "
                             + ", ".join(baseline))
        how = ", ".join(base)
    else:
        auto = [c for c in rows if AUTOSOME.match(c)]
        base = auto or list(rows)
        how = f"median of {len(base)} {'autosomes' if auto else 'scanned contigs'}"
    b_dp = float(np.median([rows[c]["dp_med"] for c in base]))
    # a contig with too few heterozygous sites has no tails, so it cannot set them
    tails = [c for c in base if rows[c]["n_het"] >= MIN_HET] or base
    b_lo = float(np.nanmedian([rows[c]["ab_out_lo"] for c in tails]))
    b_hi = float(np.nanmedian([rows[c]["ab_out_hi"] for c in tails]))
    wid = max(6, max(len(c) for c in rows))
    print(f"\n{'contig':<{wid}}  {'sites':>9}  {'het_frac':>8}  {'depth_ratio':>11}  "
          f"{'AB<0.40':>7}  {'AB>0.60':>7}  {'hi/lo':>5}  flag")
    for c, w in rows.items():
        ratio = w["dp_med"] / b_dp if b_dp else float("nan")
        lo, hi = w["ab_out_lo"], w["ab_out_hi"]
        hilo = hi / lo if lo else float("nan")
        print(f"{c:<{wid}}  {w['n_used']:>9,}  {w['het_frac']:>8.3f}  {ratio:>11.3f}  "
              f"{num(lo, 7, 3)}  {num(hi, 7, 3)}  {num(hilo, 5, 2)}  "
              f"{flag(w, ratio, b_lo, b_hi)}")
    print(f"\nbaseline: {how} (depth {b_dp:.1f}, AB<0.40 {b_lo:.3f}, AB>0.60 {b_hi:.3f})")
    print(f"a tail is up above {TAIL_UP}x baseline; depth is flat within "
          f"{DEPTH_FLAT[0]}-{DEPTH_FLAT[1]} (the benchmark's thresholds).")
    print("lower depth alone widens the 0.40/0.60 windows (binomial spread), so where")
    print("depth is off baseline, confirm a tail flag with loh_scan.py: its E[z^2] is")
    print("scaled by each site's depth. flags say where to look, not what to call.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("chroms", nargs="*",
                    help="contigs to scan (default: chr1-22, X and Y)")
    ap.add_argument("--vcf", default=None, help="VCF path (else $MVA_VCF)")
    ap.add_argument("--sample", default=None,
                    help="the sample to analyse, if the VCF has several (e.g. a trio)")
    ap.add_argument("--out", default=None, help="JSON output (default aneu_parts.json)")
    ap.add_argument("--append", action="store_true",
                    help="add to an existing JSON instead of replacing it, for runs on the "
                         "SAME VCF split by chromosome")
    ap.add_argument("--baseline", default=None, metavar="C1,C2",
                    help="contigs that set the baseline, comma-separated "
                         "(default: median of the scanned autosomes)")
    args = ap.parse_args()
    vcf = resolve_vcf(args.vcf)
    res = run(args.chroms or default_contigs(vcf), vcf, args.sample)
    report(res, args.baseline.split(",") if args.baseline else None)
    path = args.out or "aneu_parts.json"
    allres = {}
    if args.append and os.path.exists(path):
        # merging is opt-in: a file left by another VCF would mix two samples
        with open(path) as fh:
            allres = json.load(fh)
    allres.update(res)
    with open(path, "w") as fh:
        json.dump(allres, fh)
    print(f"\nwrote {len(res)} chromosome(s) to {path}"
          + (f"; it now holds {len(allres)}" if args.append else ""))
