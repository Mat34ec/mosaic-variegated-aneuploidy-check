#!/usr/bin/env python3
"""
Edge cases, each checked on a tiny input whose right answer is known by hand.

Runs offline, with no real sample data and no API key, in a few seconds.
The triage checks replace the Ensembl VEP call with fixed records written
the way VEP writes them, so they test the code in this repository, not VEP.
All variants are synthetic, on a made-up contig.

  triage (scripts/annotate_and_triage.py)
    1. an indel's gnomAD frequency is read under VEP's allele: '-' for the
       deletion CA>C, 'TT' for the insertion C>CTT. A common deletion is set
       aside, not ranked as if absent from gnomAD
    2. a multiallelic record is split per allele: 1/2 gives two heterozygous
       rows in trans, 2/2 one homozygous row, and a '*' allele no row
    3. two heterozygous variants phased on the same reads (same PID) are cis
       with the same PGT and trans with a different one; a gene whose alleles
       are in cis is not scored as compound het. Without a shared PID the
       phase stays unknown
  scanners (scripts/loh_scan.py, scripts/aneu.py)
    4. sites with z = 0 count in n but on neither side of E[z^2]
    5. the null E[z^2] is 1/(1 - P0) at an even depth, 1 at an odd depth, and
       1/(1 - P0/2) over both, as the loh_scan.py docstring states
    6. the JSON output is replaced by default and merged only with --append
    7. a contig with no heterozygous sites does not set aneu.py's tail baseline

    python tests/test_edge_cases.py     # standalone
    pytest tests/                       # or under pytest
"""

import contextlib
import io
import json
import math
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = os.path.join(HERE, "..", "scripts")
sys.path.insert(0, SCRIPTS)
sys.path.insert(0, HERE)

import aneu as AN                                # noqa: E402
import annotate_and_triage as AT                 # noqa: E402
import loh_scan as LS                            # noqa: E402
from make_synthetic_vcf import HEADER, emit      # noqa: E402

CHROM = "chrT"


# ---- triage, with VEP replaced by fixed records ----------------------------

def variant(pos, ref, alt, gt, ad, pgt=".", pid="."):
    """One line of the bcftools query output the triage reads (12 columns)."""
    dp = sum(int(x) for x in ad.split(","))
    return "\t".join([CHROM, str(pos), ref, alt, "PASS", "50", gt, ad, str(dp), "99",
                      pgt, pid])


def vep(pos, ref, alt, allele_string, gene, term, freqs=None):
    """A VEP region record, keyed by the input line the triage sends for it."""
    key = f"{CHROM} {pos} . {ref} {alt} . . ."
    return key, {
        "input": key,
        "allele_string": allele_string,
        "most_severe_consequence": term,
        "transcript_consequences": [{"gene_symbol": gene, "consequence_terms": [term],
                                     "canonical": 1}],
        "colocated_variants": [{"frequencies": freqs}] if freqs else [],
    }


LINES = [
    # 1. indels: VEP writes CA>C as A/- and C>CTT as -/TT, and keys gnomAD by that
    variant(1000, "CA", "C", "0/1", "20,20"),
    variant(1100, "C", "CTT", "0/1", "20,20"),
    # 2. multiallelic records
    variant(2000, "G", "A,T", "1/2", "2,19,21"),
    variant(3000, "A", "C,G", "2/2", "0,1,40"),
    variant(3100, "T", "C,*", "1/2", "15,20,10"),
    # 3. phase: cis, trans, unknown
    variant(4000, "G", "A", "0|1", "20,20", "0|1", "4000_G_A"),
    variant(4050, "C", "T", "0|1", "20,20", "0|1", "4000_G_A"),
    variant(5000, "G", "A", "0|1", "20,20", "0|1", "5000_G_A"),
    variant(5050, "C", "T", "1|0", "20,20", "1|0", "5000_G_A"),
    variant(6000, "G", "A", "0/1", "20,20"),
    variant(6050, "C", "T", "0/1", "20,20"),
]

RECS = dict([
    vep(1000, "CA", "C", "A/-", "CEP57", "frameshift_variant",
        {"-": {"gnomade": 0.25, "gnomadg": 0.21}}),
    vep(1100, "C", "CTT", "-/TT", "CEP57", "frameshift_variant",
        {"TT": {"gnomadg": 0.0001}}),
    vep(2000, "G", "A", "G/A", "TRIP13", "missense_variant"),
    vep(2000, "G", "T", "G/T", "TRIP13", "missense_variant"),
    vep(3000, "A", "C", "A/C", "CENATAC", "missense_variant"),
    vep(3000, "A", "G", "A/G", "CENATAC", "missense_variant"),
    vep(3100, "T", "C", "T/C", "SMC5", "missense_variant"),
    vep(4000, "G", "A", "G/A", "SLF2", "missense_variant"),
    vep(4050, "C", "T", "C/T", "SLF2", "missense_variant"),
    vep(5000, "G", "A", "G/A", "MAD1L1", "missense_variant"),
    vep(5050, "C", "T", "C/T", "MAD1L1", "missense_variant"),
    vep(6000, "G", "A", "G/A", "BUB1", "missense_variant"),
    vep(6050, "C", "T", "C/T", "BUB1", "missense_variant"),
])


def read_tsv(path):
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(head, l.rstrip("\n").split("\t"))) for l in fh]


def run_triage():
    """Run the unmodified triage on LINES with VEP answered from RECS."""
    sent = []

    def fake_post(variants, rich=True, retries=4):
        sent.extend(variants)
        return [RECS[v] for v in variants if v in RECS]

    real_post, real_sleep, real_release = AT.vep_post, AT.time.sleep, AT.ensembl_release
    old_argv, old_cwd = sys.argv, os.getcwd()
    buf = io.StringIO()
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "variants.tsv")
        with open(path, "w") as fh:
            fh.write("\n".join(LINES) + "\n")
        AT.vep_post, AT.time.sleep = fake_post, (lambda s: None)
        AT.ensembl_release = lambda: ""
        sys.argv = ["annotate_and_triage.py", "--input", path]
        os.chdir(tmp)
        try:
            with contextlib.redirect_stdout(buf):
                AT.main()
            ann = read_tsv(os.path.join(tmp, "panel_annotated.tsv"))
            cand = read_tsv(os.path.join(tmp, "candidates.tsv"))
        finally:
            os.chdir(old_cwd)
            sys.argv = old_argv
            AT.vep_post, AT.time.sleep = real_post, real_sleep
            AT.ensembl_release = real_release
    return ann, cand, buf.getvalue(), sent


def triage_checks():
    ann, cand, out, sent = run_triage()
    row = {(int(r["pos"]), r["alt"]): r for r in ann}
    model = {c["gene"]: c["model"] for c in cand}
    score = {c["gene"]: int(c["score"]) for c in cand}
    checks = []

    def chk(name, ok, detail):
        checks.append((name, bool(ok), detail))

    # 1. indel frequencies
    dele, ins = row.get((1000, "C"), {}), row.get((1100, "CTT"), {})
    chk("a deletion's gnomAD frequency is read under VEP's '-'",
        dele.get("af") == "0.25" and dele.get("af_pop") == "gnomade",
        f"CA>C AF={dele.get('af')} ({dele.get('af_pop')}), expected 0.25 (gnomade)")
    chk("an insertion's gnomAD frequency is read under VEP's inserted bases",
        ins.get("af") == "0.0001" and ins.get("af_pop") == "gnomadg",
        f"C>CTT AF={ins.get('af')} ({ins.get('af_pop')}), expected 0.0001 (gnomadg)")
    chk("a common deletion is set aside, not ranked as absent from gnomAD",
        model.get("CEP57") == "single het only"
        and "chrT:1000CA>C" not in next(c["detail"] for c in cand if c["gene"] == "CEP57")
        and "gnomAD AF above --af-max" in out,
        f"CEP57 model '{model.get('CEP57')}', expected 'single het only' (the rare "
        "insertion alone)")

    # 2. multiallelic records
    a, t = row.get((2000, "A"), {}), row.get((2000, "T"), {})
    chk("a 1/2 record gives two heterozygous rows, one per allele, sent to VEP singly",
        a.get("gt") == "1/0" and t.get("gt") == "0/1"
        and a.get("ad") == "2,19" and t.get("ad") == "2,21"
        and f"{CHROM} 2000 . G A,T . . ." not in sent,
        f"GT {a.get('gt')} / {t.get('gt')}, AD {a.get('ad')} / {t.get('ad')}")
    chk("the two alleles of a 1/2 record are labelled trans",
        model.get("TRIP13") == "compound het, trans",
        f"TRIP13 model '{model.get('TRIP13')}'")
    g = row.get((3000, "G"), {})
    chk("a 2/2 record gives one homozygous row and drops the allele not carried",
        g.get("gt") == "1/1" and g.get("ad") == "0,40" and (3000, "C") not in row
        and model.get("CENATAC") == "homozygous",
        f"GT {g.get('gt')}, AD {g.get('ad')}, model '{model.get('CENATAC')}'")
    chk("a '*' allele gives no row",
        (3100, "C") in row and (3100, "*") not in row
        and model.get("SMC5") == "single het only"
        and "4 of them come from multiallelic records" in out,
        f"rows at 3100: {sorted(k[1] for k in row if k[0] == 3100)}, "
        f"model '{model.get('SMC5')}'")

    # 3. phase
    chk("two hets on the same reads with the same PGT are cis, not compound het",
        model.get("SLF2") == "alleles in cis"
        and score.get("SLF2", 999) < min(score.get("MAD1L1", 0), score.get("BUB1", 0)),
        f"SLF2 '{model.get('SLF2')}' score {score.get('SLF2')}, below the compound hets "
        f"{score.get('MAD1L1')} and {score.get('BUB1')}")
    chk("two hets on the same reads with different PGT are trans",
        model.get("MAD1L1") == "compound het, trans", f"MAD1L1 '{model.get('MAD1L1')}'")
    chk("two hets without a shared PID stay unknown",
        model.get("BUB1") == "possible compound het", f"BUB1 '{model.get('BUB1')}'")
    return checks


# ---- scanners, on a small VCF -------------------------------------------------

def pmf(d, a):
    return math.comb(d, a) / 2 ** d


def p0(d):
    return pmf(d, d // 2) if d % 2 == 0 else 0.0


def z(a, d):
    return (a - d / 2) / math.sqrt(d / 4)


def binomial_sites(d, n):
    """Alternate counts in proportion to Binomial(d, 0.5), n sites in all."""
    return [a for a in range(d + 1) for _ in range(round(pmf(d, a) * n))]


def ez2(sites, sign):
    """E[z^2] on one side, computed by hand from (a, d) pairs."""
    zs = [z(a, d) for a, d in sites]
    side = [v * v for v in zs if v * sign > 0]
    return sum(side) / len(side)


N = 10000
CONTIGS = {
    # 300 sites each at z = 0, +3/sqrt(11) and -3/sqrt(11): E[z^2] is 9/11 on
    # both sides if z = 0 counts on neither, and n is 900 either way
    "chrZERO": [(a, 44) for a in (22, 25, 19) for _ in range(300)],
    "chrEVEN": [(a, 44) for a in binomial_sites(44, N)],
    "chrODD": [(a, 45) for a in binomial_sites(45, N)],
    "chrMIX44": [(a, 44) for a in binomial_sites(44, N)]
                + [(a, 45) for a in binomial_sites(45, N)],
    "chrMIX20": [(a, 20) for a in binomial_sites(20, N)]
                + [(a, 21) for a in binomial_sites(21, N)],
    "chrNOHET": [(44, 44)] * 500,               # one copy: homozygous calls only
}


def build_vcf(path):
    import pysam
    plain = path[:-3]
    with open(plain, "w") as fh:
        fh.write(HEADER)
        for c in CONTIGS:
            fh.write(f"##contig=<ID={c},length=1000000>\n")
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYNTH01\n")
        for c, sites in CONTIGS.items():
            for i, (a, d) in enumerate(sites, start=1):
                gt = "1/1" if c == "chrNOHET" else "0/1"
                emit(fh, c, i * 10, "A", "G", gt, d - a, a)
    pysam.tabix_compress(plain, path, force=True)
    pysam.tabix_index(path, preset="vcf", force=True)
    os.remove(plain)


def quiet(fn, *args):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        res = fn(*args)
    return res, buf.getvalue()


def json_keys(vcf, script, out, contig, append=False):
    cmd = [sys.executable, os.path.join(SCRIPTS, script), "--vcf", vcf, contig,
           "--out", out] + (["--append"] if append else [])
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        return [f"exit {r.returncode}: {(r.stderr.strip().splitlines() or [''])[-1]}"]
    with open(out) as fh:
        return sorted(json.load(fh))


def scanner_checks():
    checks = []

    def chk(name, ok, detail):
        checks.append((name, bool(ok), detail))

    with tempfile.TemporaryDirectory() as tmp:
        vcf = os.path.join(tmp, "edge.vcf.gz")
        build_vcf(vcf)
        loh, _ = quiet(LS.run, list(CONTIGS), vcf)

        # 4. z = 0
        b = loh["chrZERO"]["0"]
        chk("sites with z = 0 count in n but on neither side of E[z^2]",
            b["n"] == 900 and abs(b["ez2_pos"] - 9 / 11) < 1e-12
            and abs(b["ez2_neg"] - 9 / 11) < 1e-12,
            f"n={b['n']}  E[z^2] z>0 {b['ez2_pos']:.4f}  z<0 {b['ez2_neg']:.4f}  "
            f"(expected 900 and 9/11 = {9 / 11:.4f})")

        # 5. the null, against hand computation and the docstring's formulas
        for c, want, label in (
                ("chrEVEN", 1 / (1 - p0(44)), "1/(1-P0) at 44x"),
                ("chrODD", 1.0, "1 at 45x"),
                ("chrMIX44", 1 / (1 - p0(44) / 2), "1/(1-P0/2) at 44-45x"),
                ("chrMIX20", 1 / (1 - p0(20) / 2), "1/(1-P0/2) at 20-21x")):
            b = loh[c]["0"]
            hand = (ez2(CONTIGS[c], +1), ez2(CONTIGS[c], -1))
            chk(f"null E[z^2] is {label} = {want:.3f}",
                abs(b["ez2_pos"] - hand[0]) < 1e-9 and abs(b["ez2_neg"] - hand[1]) < 1e-9
                and abs(b["ez2_pos"] - want) < 0.005 and abs(b["ez2_neg"] - want) < 0.005,
                f"{c}: z>0 {b['ez2_pos']:.4f}  z<0 {b['ez2_neg']:.4f}")
        chk("a contig with no heterozygous sites gives no E[z^2] bin",
            loh["chrNOHET"] == {}, f"chrNOHET bins: {loh['chrNOHET']}")

        # 6. JSON outputs
        for script in ("aneu.py", "loh_scan.py"):
            out = os.path.join(tmp, script + ".json")
            first = json_keys(vcf, script, out, "chrEVEN")
            second = json_keys(vcf, script, out, "chrODD")
            merged = json_keys(vcf, script, out, "chrEVEN", append=True)
            chk(f"{script} replaces its JSON by default and merges only with --append",
                first == ["chrEVEN"] and second == ["chrODD"]
                and merged == ["chrEVEN", "chrODD"],
                f"after run 1 {first}, run 2 {second}, run 3 with --append {merged}")

        # 7. aneu.py baseline with a contig that has no heterozygous sites
        res, _ = quiet(AN.run, ["chrEVEN", "chrODD", "chrNOHET"], vcf)
        _, table = quiet(AN.report, res)
        base = next((l for l in table.splitlines() if l.startswith("baseline:")), "")
        nohet = next((l for l in table.splitlines() if l.startswith("chrNOHET")), "")
        chk("a contig with no heterozygous sites does not set the tail baseline",
            base and "nan" not in base and "n/a" in nohet and "too few het sites" in nohet,
            f"{base.strip()}\n         {nohet.strip()}")
    return checks


def run_checks():
    return triage_checks() + scanner_checks()


def main():
    checks = run_checks()
    bad = 0
    for name, ok, detail in checks:
        print(f"  [{'PASS' if ok else 'FAIL'}] {name}\n         {detail}")
        bad += not ok
    print()
    if bad:
        print(f"{bad} of {len(checks)} edge-case checks FAILED")
        return 1
    print(f"all {len(checks)} edge-case checks passed")
    return 0


# pytest entry point
def test_edge_cases():
    for name, ok, detail in run_checks():
        assert ok, f"{name}: {detail}"


if __name__ == "__main__":
    sys.exit(main())
