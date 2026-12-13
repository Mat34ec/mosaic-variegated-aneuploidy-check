#!/usr/bin/env python3
"""
Check that the workflow does what the paper says, with no patient data and no API key,
in about half a minute:

    python validate.py           run the four tests below
    python validate.py --panel   build the 12-gene panel BED from Ensembl (needs network)

1. tests/test_discriminator.py  the six-contig benchmark: a mosaic gain or loss against
                                mismapping and lower depth. 12 checks.
2. tests/test_sweep.py          the detection floor for gains, losses and copy-neutral LOH
                                at 44x. 4 checks.
3. tests/test_edge_cases.py     tiny inputs with hand-computed answers for the triage and
                                the scans (offline). 19 checks.
4. tests/test_vcf_input.py      the gene check reading a VCF, and the demo genome
                                (tests/demo.vcf.gz, written here) end to end. 11 checks.

Expected output is saved in results/.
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
        print(f"Missing: {', '.join(missing)}. Run: pip install -r requirements.txt")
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
                "--pad", "5000", "--out", "mva_panel"])


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--panel", action="store_true", help="rebuild the panel from Ensembl")
    a = ap.parse_args()
    if a.panel:
        sys.exit(do_panel())
    sys.exit(do_validate())
