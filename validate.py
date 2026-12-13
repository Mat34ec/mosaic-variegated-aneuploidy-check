#!/usr/bin/env python3
"""
One-command validation of the copy-number checks and the gene check.

    python validate.py

Runs with **no real sample data and no API key**, in about half a minute.

1. The benchmark (tests/test_discriminator.py). Builds a synthetic VCF with
   six contigs of known composition, runs the unmodified analysis code from
   scripts/aneu.py and scripts/loh_scan.py against it, and checks that the
   method does what the preprint claims: separate a real mosaic gain or loss
   from paralogous mismapping on contigs that are indistinguishable by read
   depth, and separate a real allelic imbalance from the effect of lower
   depth. 12 checks.
2. The sweep (tests/test_sweep.py). Gains, losses and copy-neutral LOH at
   clone fractions from 5% to 30%, ten replicates each, to measure the
   detection floor at 44x. 4 checks.
3. The edge cases (tests/test_edge_cases.py). Tiny inputs whose right
   answer is known by hand: indel frequencies, multiallelic records and
   phase in the triage (with fixed VEP records, offline), z = 0 and the
   null E[z^2] in loh_scan.py, and the JSON outputs. 19 checks.
4. The VCF input (tests/test_vcf_input.py). The gene check reading a VCF
   directly: rows identical to bcftools query, sample choice, contig names,
   the GRCh37 guard, the gene list from the BED, and the demo genome
   (tests/demo.vcf.gz, written here) end to end, offline. 11 checks.

Saved output: results/discriminator_validation.txt,
results/mosaic_sweep.txt, results/edge_cases.txt and results/vcf_input.txt.

Requires only pysam and numpy:

    pip install -r requirements.txt

Other entry points:

    python validate.py --panel     rebuild the 12-gene panel live from Ensembl
                                   (needs network, no data and no key)
    python validate.py --clean     remove generated fixtures and outputs
"""

import argparse
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def run(cmd, **kw):
    print("$ " + " ".join(cmd), flush=True)
    return subprocess.run(cmd, check=False, **kw).returncode


def do_validate():
    missing = []
    for m in ("pysam", "numpy"):
        try:
            __import__(m)
        except ImportError:
            missing.append(m)
    if missing:
        print(f"Missing: {', '.join(missing)}\n  pip install {' '.join(missing)}")
        return 1
    bad = 0
    for test in ("test_discriminator.py", "test_sweep.py", "test_edge_cases.py",
                 "test_vcf_input.py"):
        bad += run([sys.executable, os.path.join(HERE, "tests", test)]) != 0
        print(flush=True)
    print("validation " + ("FAILED" if bad else
                           "passed: benchmark, sweep, edge cases and VCF input"))
    return 1 if bad else 0


def do_panel():
    return run([sys.executable, os.path.join(HERE, "scripts", "make_panel_bed.py"),
                "--build", "GRCh38", "--pad", "5000", "--out", "mva_panel"])


def do_clean():
    import shutil
    gone = []
    for p in ("tests/synthetic.vcf.gz", "tests/synthetic.vcf.gz.tbi",
              "tests/sweep.vcf.gz", "tests/sweep.vcf.gz.tbi",
              "tests/demo.vcf.gz", "tests/demo.vcf.gz.tbi",
              "aneu_parts.json", "loh_bins.json"):
        f = os.path.join(HERE, p)
        if os.path.exists(f):
            os.remove(f)
            gone.append(p)
    for root, dirs, _ in os.walk(HERE):
        for d in list(dirs):
            if d == "__pycache__":
                shutil.rmtree(os.path.join(root, d), ignore_errors=True)
                dirs.remove(d)
    print("removed: " + (", ".join(gone) if gone else "nothing to remove"))
    return 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--panel", action="store_true", help="rebuild the panel from Ensembl")
    ap.add_argument("--clean", action="store_true", help="remove generated files")
    a = ap.parse_args()
    if a.clean:
        sys.exit(do_clean())
    if a.panel:
        sys.exit(do_panel())
    sys.exit(do_validate())
