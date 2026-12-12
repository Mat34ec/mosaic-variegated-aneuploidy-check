#!/usr/bin/env python3
"""
Validate the copy-number / mismapping discriminator against known ground truth.

Runs with **no real sample data and no API key**. Builds a synthetic VCF with six
contigs of known composition (tests/make_synthetic_vcf.py), runs the unmodified
analysis code from scripts/aneu.py and scripts/loh_scan.py against it, and
asserts that the method behaves as the preprint claims.

The claim under test (preprint, Results, "Allele balance separates a mosaic
gain from mismapping"):

    Depth alone cannot separate a real mosaic chromosome gain from paralogous
    mismapping. The shape of the heterozygous allele-balance distribution can,
    because a gain widens it SYMMETRICALLY (the extra copy duplicates either
    allele with equal probability) while mismapping only ever adds
    reference-matching reads and so widens the LOW side alone.

The fixture gives chrGAIN and chrMAP the *identical* depth lift on purpose. If
the discriminator is doing real work it must separate them anyway; if it is
secretly just reading depth, this test fails.

Two controls test the depth confound. The fixed 0.40/0.60 windows catch more
heterozygous sites at lower depth from binomial spread alone, so a contig at
half depth (chrLOWDP, diploid) raises both tails with no copy change. The
LOH scan's E[z^2] divides by the binomial variance at each site's own depth,
so it stays at baseline there and rises only for a real imbalance (chrGAIN,
chrLOSS). The hemizygous contig (chrHEMI) has no heterozygous sites, so it
has no tails and no E[z^2]; it is recognised by its depth ratio and by the
loss of heterozygous calls.

    python tests/test_discriminator.py        # standalone, prints a table
    pytest tests/                             # or under pytest
"""

import os
import subprocess
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))

HERE = os.path.dirname(os.path.abspath(__file__))
FIXTURE = os.path.join(HERE, "synthetic.vcf.gz")

# Ground truth built into make_synthetic_vcf.py
TRUTH = {
    "chrNORM": "clean diploid",
    "chrGAIN": "mosaic trisomy, f=0.30",
    "chrMAP": "paralogous mismapping",
    "chrHEMI": "hemizygous",
    "chrLOSS": "mosaic monosomy, f=0.30",
    "chrLOWDP": "diploid, half depth",
}

# One threshold for every "raised" call: 1.3x the baseline contig, the same
# factor aneu.py uses for the tails (aneu.TAIL_UP).
UP = 1.3


def fixture_is_current():
    """True if the fixture exists and holds every contig in TRUTH. A fixture
    left over from an older version of the generator is rebuilt."""
    if not os.path.exists(FIXTURE):
        return False
    import pysam
    try:
        have = set(pysam.VariantFile(FIXTURE).header.contigs)
    except (OSError, ValueError):
        return False
    return set(TRUTH) <= have and os.path.exists(FIXTURE + ".tbi")


def ensure_fixture():
    if not fixture_is_current():
        r = subprocess.run(
            [sys.executable, os.path.join(HERE, "make_synthetic_vcf.py"),
             "--out", FIXTURE],
            capture_output=True, text=True)
        if r.returncode != 0 or not os.path.exists(FIXTURE):
            # Surface the real reason. Swallowing this makes a build failure
            # look like a test failure, which wastes a reviewer's time.
            raise SystemExit(
                "Could not build the test fixture.\n"
                f"  exit code: {r.returncode}\n"
                f"  stdout: {r.stdout.strip()[-600:]}\n"
                f"  stderr: {r.stderr.strip()[-600:]}\n"
                "  Most likely cause: pysam is missing (pip install pysam numpy),\n"
                "  or the tests/ directory is not writable."
            )
    return FIXTURE


def contig_ez2(bins):
    """Contig-level E[z^2] on each side from loh_scan.run's 10 Mb bins.
    Each synthetic contig is shorter than one bin, so there is at most one.
    A contig with too few heterozygous sites for a bin (chrHEMI) gets None."""
    if not bins:
        return None, None
    if len(bins) != 1:
        raise SystemExit(f"expected one 10 Mb bin per synthetic contig, got {len(bins)}")
    b = next(iter(bins.values()))
    return b["ez2_pos"], b["ez2_neg"]


def fmt(x, spec):
    return "n/a" if x is None or x != x else format(x, spec)


def analyse(vcf=None, contigs=None, baseline=("chrNORM",), quiet=False):
    """Run the unmodified scanners and collect, per contig, the depth ratio,
    both tails, hi/lo, the heterozygous fraction, E[z^2] on each side and the
    flag aneu.py prints, all read against the baseline: the median of the
    baseline contigs, as aneu.py takes the median of the autosomes."""
    import contextlib
    import io

    import numpy as np

    import aneu
    import loh_scan
    vcf = vcf or ensure_fixture()
    contigs = contigs or list(TRUTH)
    with contextlib.redirect_stdout(io.StringIO()) if quiet else contextlib.nullcontext():
        res = aneu.run(contigs, vcf)
        loh = loh_scan.run(contigs, vcf)
    out = {}
    for c, d in res.items():
        w = d["whole"]
        pos, neg = contig_ez2(loh[c])
        out[c] = {
            "w": w,
            "dp": w["dp_med"],
            "lo": w["ab_out_lo"],        # fraction of het sites below AB 0.40
            "hi": w["ab_out_hi"],        # fraction above AB 0.60
            "outside": w["ab_outside"],  # both tails together
            "het_frac": w["het_frac"],
            "n": w["n_used"],
            "ez2_pos": pos,
            "ez2_neg": neg,
        }
        out[c]["sym"] = out[c]["hi"] / out[c]["lo"] if out[c]["lo"] else float("nan")
    b = {k: float(np.median([out[c][k] for c in baseline]))
         for k in ("dp", "lo", "hi", "ez2_pos", "ez2_neg")}
    for c, s in out.items():
        s["ratio"] = s["dp"] / b["dp"]
        s["flag"] = aneu.flag(s["w"], s["ratio"], b["lo"], b["hi"])
        s["ez2_pos_up"] = s["ez2_pos"] is not None and s["ez2_pos"] > UP * b["ez2_pos"]
        s["ez2_neg_up"] = s["ez2_neg"] is not None and s["ez2_neg"] > UP * b["ez2_neg"]
    return out, b


def report(st):
    print(f"\n{'contig':<9} {'truth':<24} {'dp':>3} {'ratio':>6} {'het':>6} "
          f"{'<0.40':>6} {'>0.60':>6} {'hi/lo':>5} {'Ez2+':>5} {'Ez2-':>5}  flag (aneu.py)")
    for c, t in TRUTH.items():
        s = st[c]
        print(f"{c:<9} {t:<24} {s['dp']:>3.0f} {s['ratio']:>6.3f} {s['het_frac']:>6.3f} "
              f"{fmt(s['lo'], '>6.3f'):>6} {fmt(s['hi'], '>6.3f'):>6} {fmt(s['sym'], '>5.2f'):>5} "
              f"{fmt(s['ez2_pos'], '>5.2f'):>5} {fmt(s['ez2_neg'], '>5.2f'):>5}  {s['flag']}")
    print("\nhet = heterozygous fraction of called sites. Ez2+ and Ez2- = E[z^2] for")
    print("z > 0 and z < 0 (loh_scan.py). Baseline = chrNORM; a value is raised")
    print(f"above {UP}x baseline. n/a: no heterozygous sites, or too few for a 10 Mb bin.")


def run_checks(st):
    checks = []

    def chk(name, ok, detail):
        checks.append((name, ok, detail))

    g, m, n, h = st["chrGAIN"], st["chrMAP"], st["chrNORM"], st["chrHEMI"]
    lo_, ld = st["chrLOSS"], st["chrLOWDP"]

    # 1. The method resolves a real one-copy change. Any single-copy
    #    chromosome in a real sample plays the same positive-control role.
    chk("hemizygous contig detected at ~0.50 depth ratio",
        0.45 <= h["ratio"] <= 0.56,
        f"ratio={h['ratio']:.3f}")

    # 2. Depth cannot discriminate: the fixture gave both the same lift.
    chk("depth alone CANNOT separate gain from mismapping",
        abs(g["ratio"] - m["ratio"]) < 0.05,
        f"gain={g['ratio']:.3f} map={m['ratio']:.3f}")

    # 3. Neither can total spread.
    chk("total spread alone CANNOT separate them either",
        abs(g["outside"] - m["outside"]) < 0.08,
        f"gain={g['outside']:.3f} map={m['outside']:.3f}")

    # 4. The discriminator does. A true gain lifts BOTH tails.
    chk("true gain raises the HIGH tail above baseline",
        g["hi"] > n["hi"] * 1.3,
        f"gain hi={g['hi']:.3f} vs norm hi={n['hi']:.3f}")

    # 5. Mismapping does not.
    chk("mismapping leaves the HIGH tail at baseline",
        m["hi"] <= n["hi"] * 1.3,
        f"map hi={m['hi']:.3f} vs norm hi={n['hi']:.3f}")

    # 6. The symmetry statistic separates them cleanly.
    chk("symmetry statistic separates gain from mismapping",
        g["sym"] > 0.70 and m["sym"] < 0.50,
        f"gain hi/lo={g['sym']:.2f}  map hi/lo={m['sym']:.2f}")

    # 7. Sanity: the clean contig looks clean.
    chk("clean diploid contig is symmetric and at baseline depth",
        0.95 <= n["ratio"] <= 1.05 and n["sym"] > 0.70,
        f"ratio={n['ratio']:.3f} hi/lo={n['sym']:.2f}")

    # 8. A one-copy region is recognised by the loss of heterozygous calls
    #    as well as by depth. It has no heterozygous sites, so no tails.
    chk("hemizygous contig has lost its heterozygous calls",
        h["het_frac"] < 0.10 and n["het_frac"] > 0.50,
        f"het fraction hemi={h['het_frac']:.3f} norm={n['het_frac']:.3f}")

    # 9. A real loss widens allele balance symmetrically, like a gain.
    chk("mosaic loss raises BOTH tails, symmetrically, with depth down",
        lo_["lo"] > n["lo"] * UP and lo_["hi"] > n["hi"] * UP
        and lo_["ratio"] < 0.95 and lo_["sym"] > 0.70,
        f"loss <0.40={lo_['lo']:.3f} >0.60={lo_['hi']:.3f} "
        f"ratio={lo_['ratio']:.3f} hi/lo={lo_['sym']:.2f}")

    # 10. The depth-standardised statistic confirms both real imbalances.
    chk("E[z^2] is raised on BOTH sides for the gain and the loss",
        g["ez2_pos_up"] and g["ez2_neg_up"] and lo_["ez2_pos_up"] and lo_["ez2_neg_up"],
        f"gain {g['ez2_pos']:.2f}/{g['ez2_neg']:.2f}  loss {lo_['ez2_pos']:.2f}/"
        f"{lo_['ez2_neg']:.2f}  vs norm {n['ez2_pos']:.2f}/{n['ez2_neg']:.2f}")

    # 11. ...and reads mismapping as one-sided.
    chk("E[z^2] is raised on the negative side only for mismapping",
        m["ez2_neg_up"] and not m["ez2_pos_up"],
        f"map z>0 {m['ez2_pos']:.2f}  z<0 {m['ez2_neg']:.2f}  "
        f"vs norm {n['ez2_pos']:.2f}/{n['ez2_neg']:.2f}")

    # 12. The depth confound, and its remedy. Lower depth alone widens the
    #     fixed 0.40/0.60 windows, so the tails rise with no copy change;
    #     E[z^2] is standardised for depth and stays at baseline.
    chk("half depth raises the fixed tails but NOT E[z^2]",
        ld["lo"] > n["lo"] * UP and ld["hi"] > n["hi"] * UP
        and not ld["ez2_pos_up"] and not ld["ez2_neg_up"]
        and ld["ez2_pos"] < 1.15 * n["ez2_pos"] and ld["ez2_neg"] < 1.15 * n["ez2_neg"],
        f"low-depth <0.40={ld['lo']:.3f} >0.60={ld['hi']:.3f}  "
        f"E[z^2] {ld['ez2_pos']:.2f}/{ld['ez2_neg']:.2f} vs norm "
        f"{n['ez2_pos']:.2f}/{n['ez2_neg']:.2f}")

    return checks


def main():
    st, _ = analyse()
    report(st)
    checks = run_checks(st)
    print()
    bad = 0
    for name, ok, detail in checks:
        print(f"  [{'PASS' if ok else 'FAIL'}] {name}\n         {detail}")
        bad += not ok
    print()
    if bad:
        print(f"{bad} of {len(checks)} checks FAILED")
        return 1
    print(f"all {len(checks)} checks passed: the discriminator separates copy-number\n"
          "change from mismapping on contigs that are indistinguishable by depth, and\n"
          "E[z^2] separates a real imbalance from the effect of lower depth.")
    return 0


# pytest entry points
def test_discriminator():
    st, _ = analyse()
    for name, ok, detail in run_checks(st):
        assert ok, f"{name}: {detail}"


if __name__ == "__main__":
    sys.exit(main())
