#!/usr/bin/env python3
"""
Detection floor of the copy-number checks, from a mosaic-fraction sweep.

Runs with **no real sample data and no API key**. Builds a synthetic VCF
(tests/make_synthetic_vcf.py --sweep) with ten diploid baseline contigs and,
at each clone fraction f from 0.05 to 0.30, ten replicates each of a mosaic
gain, a mosaic loss and a copy-neutral LOH, at about 44x. Allele counts are
overdispersed to match the real genome the method was built on (SWEEP_RHO
in the generator). It runs the unmodified scanners and asks, per replicate:

  tails   does aneu.py's flag read "both tails up" (each tail above 1.3x the
          baseline)? And does the flag name the right event (depth up for a
          gain, down for a loss, flat for LOH)?
  E[z^2]  is loh_scan.py's E[z^2] above 1.3x the baseline on both sides?

The baseline is the median of the ten diploid contigs, as aneu.py takes the
median of the autosomes. The floor of a check is the smallest f at which it
detects all ten replicates, here and at every larger f. It holds for 44x
and these thresholds.

    python tests/test_sweep.py        # standalone, prints the table
    pytest tests/                     # or under pytest
"""

import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
sys.path.insert(0, HERE)

from make_synthetic_vcf import (SWEEP_FRACTIONS, SWEEP_REPLICATES,  # noqa: E402
                                sweep_contigs)
from test_discriminator import UP, analyse  # noqa: E402

FIXTURE = os.path.join(HERE, "sweep.vcf.gz")
EVENTS = (("gain", "gain", "depth up"),
          ("loss", "loss", "depth down"),
          ("cnloh", "copy-neutral LOH", "depth flat"))


def ensure_fixture():
    import pysam
    names = {c for c, _, _ in sweep_contigs()}
    ok = os.path.exists(FIXTURE) and os.path.exists(FIXTURE + ".tbi")
    if ok:
        try:
            ok = names <= set(pysam.VariantFile(FIXTURE).header.contigs)
        except (OSError, ValueError):
            ok = False
    if not ok:
        print("building the sweep fixture (a few seconds)", flush=True)
        r = subprocess.run([sys.executable, os.path.join(HERE, "make_synthetic_vcf.py"),
                            "--sweep", "--out", FIXTURE],
                           capture_output=True, text=True)
        if r.returncode != 0 or not os.path.exists(FIXTURE):
            raise SystemExit("Could not build the sweep fixture.\n"
                             f"  stdout: {r.stdout.strip()[-600:]}\n"
                             f"  stderr: {r.stderr.strip()[-600:]}")
    return FIXTURE


def sweep():
    contigs = sweep_contigs()
    norms = [c for c, ev, _ in contigs if ev == "norm"]
    st, base = analyse(ensure_fixture(), [c for c, _, _ in contigs],
                       baseline=norms, quiet=True)
    rows = []
    for event, label, depth_word in EVENTS:
        for f in SWEEP_FRACTIONS:
            reps = [st[c] for c, ev, ff in contigs if ev == event and ff == f]
            n = len(reps)
            mean = lambda k: sum(r[k] for r in reps) / n  # noqa: E731
            tails = [r["flag"].startswith("both tails up") for r in reps]
            rows.append({
                "event": event, "label": label, "f": f, "n": n,
                "ratio": mean("ratio"),
                "lo_x": mean("lo") / base["lo"], "hi_x": mean("hi") / base["hi"],
                "pos_x": mean("ez2_pos") / base["ez2_pos"],
                "neg_x": mean("ez2_neg") / base["ez2_neg"],
                "tails": sum(tails),
                "named": sum(t and depth_word in r["flag"] for t, r in zip(tails, reps)),
                "ez2": sum(r["ez2_pos_up"] and r["ez2_neg_up"] for r in reps),
            })
    norm_flags = [st[c]["flag"] for c in norms]
    return st, base, rows, norm_flags


def floor(rows, event, key):
    """Smallest f at which every replicate is detected, here and at every
    larger f. None if never."""
    fs = [r for r in rows if r["event"] == event]
    for i, r in enumerate(fs):
        if all(x[key] == x["n"] for x in fs[i:]):
            return r["f"]
    return None


def report(base, rows, norm_flags):
    print(f"\nbaseline (median of {len(norm_flags)} diploid contigs): depth {base['dp']:.0f}, "
          f"AB<0.40 {base['lo']:.3f}, AB>0.60 {base['hi']:.3f}, "
          f"E[z^2] {base['ez2_pos']:.2f} (z>0) / {base['ez2_neg']:.2f} (z<0)")
    print("Means over replicates; the tails and E[z^2] columns are fold changes over")
    print(f"the baseline. Detected = above {UP}x baseline on both tails or both sides.\n")
    print(f"{'event':<17} {'f':>4} {'depth':>6} {'<0.40':>6} {'>0.60':>6} {'Ez2+':>5} "
          f"{'Ez2-':>5}  {'tails':>6} {'named':>6} {'E[z^2]':>6}")
    for r in rows:
        n = r["n"]
        print(f"{r['label']:<17} {r['f']:>4.2f} {r['ratio']:>6.3f} {r['lo_x']:>6.2f} "
              f"{r['hi_x']:>6.2f} {r['pos_x']:>5.2f} {r['neg_x']:>5.2f}  "
              f"{str(r['tails']) + '/' + str(n):>6} {str(r['named']) + '/' + str(n):>6} "
              f"{str(r['ez2']) + '/' + str(n):>6}")
    print("\ntails, named and E[z^2] = replicates detected: both tails up; both tails up")
    print("and the flag names the event (depth up, down or flat); E[z^2] up on both sides.")
    print(f"Detection floor at about 44x (smallest f detected in all {SWEEP_REPLICATES} "
          "replicates, and at every larger f):")
    show = lambda x: "above 0.30" if x is None else f"{x:.2f}"  # noqa: E731
    for event, label, _ in EVENTS:
        print(f"  {label:<17} tails {show(floor(rows, event, 'tails')):<10} "
              f"named {show(floor(rows, event, 'named')):<10} "
              f"E[z^2] {show(floor(rows, event, 'ez2'))}")


def run_checks(rows, norm_flags):
    checks = []

    def chk(name, ok, detail=""):
        checks.append((name, ok, detail))

    chk("no diploid baseline contig is flagged",
        all(fl == "-" for fl in norm_flags),
        ", ".join(sorted(set(norm_flags))))
    top = [r for r in rows if r["f"] == max(SWEEP_FRACTIONS)]
    chk("at the largest fraction, every replicate is detected by both checks and named",
        all(r["tails"] == r["n"] and r["named"] == r["n"] and r["ez2"] == r["n"] for r in top),
        "; ".join(f"{r['label']}: {r['tails']}/{r['named']}/{r['ez2']} of {r['n']}"
                  for r in top))
    low = [r for r in rows if r["f"] == min(SWEEP_FRACTIONS)]
    chk("at the smallest fraction, no replicate is detected by either check",
        not any(r["tails"] or r["ez2"] for r in low),
        "; ".join(f"{r['label']}: {r['tails']}/{r['ez2']} of {r['n']}" for r in low))
    grows = True
    for event, _, _ in EVENTS:
        seq = [r for r in rows if r["event"] == event]
        for k in ("lo_x", "hi_x", "pos_x", "neg_x"):
            grows &= all(a[k] < b[k] for a, b in zip(seq, seq[1:]))
    chk("every mean signal grows with the clone fraction", grows)
    return checks


def main():
    _, base, rows, norm_flags = sweep()
    report(base, rows, norm_flags)
    checks = run_checks(rows, norm_flags)
    print()
    bad = 0
    for name, ok, detail in checks:
        print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"\n         {detail}" if detail else ""))
        bad += not ok
    print()
    if bad:
        print(f"{bad} of {len(checks)} sweep checks FAILED")
        return 1
    print(f"all {len(checks)} sweep checks passed")
    return 0


# pytest entry point
def test_sweep():
    _, _, rows, norm_flags = sweep()
    for name, ok, detail in run_checks(rows, norm_flags):
        assert ok, f"{name}: {detail}"


if __name__ == "__main__":
    sys.exit(main())
