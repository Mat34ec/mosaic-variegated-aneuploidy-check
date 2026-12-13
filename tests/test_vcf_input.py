#!/usr/bin/env python3
"""
The gene check reading a VCF directly (annotate_and_triage.py --vcf), each
case checked against an answer known in advance.

Runs offline, with no real sample data and no API key, in a few seconds.
VEP and the Ensembl release lookup are replaced by fixed records, so this
tests the code in this repository, not VEP. The VCFs are synthetic.

  1. records are written exactly as the README's bcftools query writes them,
     pinned below from bcftools 1.19: missing values, phase fields, several
     FILTER values, a multiallelic record, a site with no ALT, a haploid call
     and the formatting of QUAL
  2. a VCF with several samples needs --sample, in the gene check and in both
     scanners, and --sample takes that sample's genotypes
  3. contig names match with or without 'chr'; a record in two overlapping or
     neighbouring regions is written once; a deletion that starts before a
     region and reaches into it is read, as bcftools -R reads it
  4. a GRCh37 VCF or a GRCh37 panel BED is refused
  5. the gene list and tiers come from the BED: the 12-gene BED gives the
     built-in panel, old gene symbols included, and a custom BED its own genes
  6. the demo genome (tests/demo.vcf.gz), end to end: ranking, set-aside
     reasons, the ClinVar check, the FILTER path and the provenance file
  7. only variant sites are sent to Ensembl, never genotypes or sample names

    python tests/test_vcf_input.py     # standalone
    pytest tests/                      # or under pytest
"""

import contextlib
import io
import os
import re
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = os.path.join(HERE, "..", "scripts")
sys.path.insert(0, SCRIPTS)
sys.path.insert(0, HERE)

import pysam                                     # noqa: E402

import annotate_and_triage as AT                 # noqa: E402
import make_demo_vcf                             # noqa: E402
import make_panel_bed as MPB                     # noqa: E402

DEMO = os.path.join(HERE, "demo.vcf.gz")

# mva_panel.GRCh38.chr.bed as python validate.py --panel wrote it (Ensembl release 116)
PANEL_BED = """\
chr2\t110630467\t110683098\tBUB1|T2\t0\t-
chr5\t887848\t924357\tTRIP13|T1\t0\t+
chr6\t43624493\t43645960\tMAD2L1BP|T2\t0\t+
chr7\t1810786\t2238243\tMAD1L1|T1\t0\t-
chr9\t70253269\t70359874\tSMC5|T1\t0\t+
chr10\t100907962\t100970134\tSLF2|T1\t0\t+
chr10\t123149364\t123318144\tBUB3|T3\t0\t+
chr11\t95784964\t95842070\tCEP57|T1\t0\t+
chr11\t118993050\t119020811\tCENATAC|T1\t0\t+
chr15\t40155983\t40226137\tBUB1B|T1\t0\t+
chr17\t58977632\t59111921\tTRIM37|T3\t0\t-
chr18\t12986282\t13130053\tCEP192|T2\t0\t+
"""

HEAD = """##fileformat=VCFv4.2
##FILTER=<ID=PASS,Description="All filters passed">
##FILTER=<ID=LowQual,Description="Low quality">
##FILTER=<ID=VQSRTrancheSNP99.90to100.00,Description="VQSR tranche">
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">
##INFO=<ID=END,Number=1,Type=Integer,Description="End position">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">
"""
PHASE = """##FORMAT=<ID=PGT,Number=1,Type=String,Description="Physical phasing haplotype">
##FORMAT=<ID=PID,Number=1,Type=String,Description="Physical phasing ID">
"""

# 1. a trio VCF with the awkward records, on GRCh38
TRIO = HEAD + PHASE + """##contig=<ID=chr1,length=248956422>
##contig=<ID=chr5,length=181538259>
##contig=<ID=chr11,length=135086622>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tMOM\tCHILD\tDAD
chr5\t887900\t.\tA\tG\t1234.56\tPASS\t.\tGT:AD:DP:GQ:PGT:PID\t0/1:10,12:22:99:0|1:887900_A_G\t0|1:9,11:20:99:0|1:887900_A_G\t0/0:20,0:20:60:.:.
chr5\t887950\t.\tC\tT,G\t.\tLowQual;VQSRTrancheSNP99.90to100.00\t.\tGT:AD:DP:GQ\t1/2:0,8,9:17:40\t./.:.:.:.\t2/2:0,0,15:15:45
chr5\t888000\t.\tCA\tC\t0.01\t.\t.\tGT:AD:DP:GQ\t0/1:5,.:5:3\t1/1:0,30:30:90\t.:.:.:.
chr5\t890000\t.\tG\tA\t1e7\tPASS\t.\tGT:AD\t0/1:3,4\t0/1:5,6\t0/0:7,0
chr5\t900000\t.\tT\t<DEL>\t50\tPASS\tSVTYPE=DEL;END=900500\tGT\t0/1\t0/1\t0/0
chr5\t924350\t.\tACGTACGTAC\tA\t77.7\tPASS\t.\tGT:AD:DP:GQ\t0/1:10,10:20:50\t1|0:7,8:15:30\t0/0:20,0:20:60
chr5\t930000\t.\tG\tA\t50\tPASS\t.\tGT:AD:DP:GQ\t0/1:10,10:20:50\t0/1:10,10:20:50\t0/1:10,10:20:50
chr11\t95790000\t.\tG\t.\t30\tPASS\t.\tGT:AD:DP:GQ\t0/0:20:20:60\t0/0:22:22:63\t0/0:21:21:60
chr11\t95812970\t.\tC\tT\t99.999999\tPASS\t.\tGT:AD:DP:GQ\t1:0,10:10:99\t0/1:9,9:18:99\t0/0:15,0:15:45
"""
TRIO_BED = "chr5\t887848\t924357\tTRIP13|T1\nchr11\t95784964\t95842070\tCEP57|T1\n"

# the same records through bcftools 1.19:
#   bcftools query -s SAMPLE -R TRIO_BED -f "$SITE$GENO" trio.vcf.gz
# (chr5:930000 lies outside the regions)
SITES = ["chr5\t887900\tA\tG\tPASS\t1234.56",
         "chr5\t887950\tC\tT,G\tLowQual;VQSRTrancheSNP99.90to100.00\t.",
         "chr5\t888000\tCA\tC\t.\t0.01",
         "chr5\t890000\tG\tA\tPASS\t1e+07",
         "chr5\t900000\tT\t<DEL>\tPASS\t50",
         "chr5\t924350\tACGTACGTAC\tA\tPASS\t77.7",
         "chr11\t95790000\tG\t.\tPASS\t30",
         "chr11\t95812970\tC\tT\tPASS\t100"]
CALLS = {
    "MOM": ["0/1\t10,12\t22\t99\t0|1\t887900_A_G", "1/2\t0,8,9\t17\t40\t.\t.",
            "0/1\t5,.\t5\t3\t.\t.", "0/1\t3,4\t.\t.\t.\t.", "0/1\t.\t.\t.\t.\t.",
            "0/1\t10,10\t20\t50\t.\t.", "0/0\t20\t20\t60\t.\t.", "1\t0,10\t10\t99\t.\t."],
    "CHILD": ["0|1\t9,11\t20\t99\t0|1\t887900_A_G", "./.\t.\t.\t.\t.\t.",
              "1/1\t0,30\t30\t90\t.\t.", "0/1\t5,6\t.\t.\t.\t.", "0/1\t.\t.\t.\t.\t.",
              "1|0\t7,8\t15\t30\t.\t.", "0/0\t22\t22\t63\t.\t.", "0/1\t9,9\t18\t99\t.\t."],
    "DAD": ["0/0\t20,0\t20\t60\t.\t.", "2/2\t0,0,15\t15\t45\t.\t.", ".\t.\t.\t.\t.\t.",
            "0/0\t7,0\t.\t.\t.\t.", "0/0\t.\t.\t.\t.\t.", "0/0\t20,0\t20\t60\t.\t.",
            "0/0\t21\t21\t60\t.\t.", "0/0\t15,0\t15\t45\t.\t."],
}

# 3. contigs named without 'chr' and no phase tags in the header
NOCHR = HEAD + """##contig=<ID=1,length=248956422>
##contig=<ID=5,length=181538259>
##contig=<ID=11,length=135086622>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
5\t887840\t.\tACGTACGTACGTACG\tA\t50\tPASS\t.\tGT:AD:DP:GQ\t0/1:10,10:20:50
5\t887900\t.\tA\tG\t50\tPASS\t.\tGT:AD:DP:GQ\t0/1:10,10:20:50
5\t895000\t.\tACGTACGTACGTACGTACGTA\tA\t50\tPASS\t.\tGT:AD:DP:GQ\t0/1:10,10:20:50
5\t895030\t.\tA\tG\t50\tPASS\t.\tGT:AD:DP:GQ\t0/1:10,10:20:50
11\t95812970\t.\tC\tT\t50\tPASS\t.\tGT:AD:DP:GQ\t0/1:9,9:18:99
"""
# two overlapping regions, a gap that the chr5:895000 deletion spans, a contig not in the VCF
NOCHR_BED = ("chr5\t887849\t895005\tTRIP13|T1\nchr5\t890000\t895005\tTRIP13|T1\n"
             "chr5\t895010\t924357\tTRIP13|T1\nchr11\t95784964\t95842070\tCEP57|T1\n"
             "chr17\t58977632\t59111921\tTRIM37|T3\n")
NOCHR_ROWS = ["5\t887840\tACGTACGTACGTACG\tA\tPASS\t50\t0/1\t10,10\t20\t50\t.\t.",
              "5\t887900\tA\tG\tPASS\t50\t0/1\t10,10\t20\t50\t.\t.",
              "5\t895000\tACGTACGTACGTACGTACGTA\tA\tPASS\t50\t0/1\t10,10\t20\t50\t.\t.",
              "5\t895030\tA\tG\tPASS\t50\t0/1\t10,10\t20\t50\t.\t.",
              "11\t95812970\tC\tT\tPASS\t50\t0/1\t9,9\t18\t99\t.\t."]

# 4. a GRCh37 header
GRCH37 = HEAD + """##contig=<ID=1,length=249250621>
##contig=<ID=5,length=180915260>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
5\t892000\t.\tA\tG\t50\tPASS\t.\tGT:AD:DP:GQ\t0/1:10,10:20:50
"""


def vep(key, gene, term, freqs=None, clin=None, hgvsp=""):
    """A VEP region record in the shape rest.ensembl.org returns."""
    tc = {"gene_symbol": gene, "consequence_terms": [term], "canonical": 1}
    if hgvsp:
        tc["hgvsp"] = hgvsp
    cv = {}
    if freqs:
        cv["frequencies"] = freqs
    if clin:
        cv["clin_sig"] = [clin]
    return key, {"input": key, "allele_string": key.split()[3] + "/" + key.split()[4],
                 "most_severe_consequence": term, "transcript_consequences": [tc],
                 "colocated_variants": [cv] if cv else []}


# fixed answers for the demo genome, as release 116 gives them
DEMO_VEP = dict([
    vep("chr5 901414 . G A . . .", "TRIP13", "missense_variant",
        {"A": {"gnomade_remaining": 1.656e-05}}, "pathogenic", "p.Arg173Gln"),
    vep("chr5 906000 . G A . . .", "TRIP13", "intron_variant"),
    vep("chr5 907987 . G C . . .", "TRIP13", "splice_acceptor_variant", None, "pathogenic"),
    vep("chr11 95812970 . C T . . .", "CEP57", "stop_gained",
        {"T": {"gnomade_nfe": 2.698e-06}}, "pathogenic", "p.Arg81Ter"),
    vep("chr11 95815000 . G A . . .", "CEP57", "intron_variant"),
    vep("chr17 59079879 . T C . . .", "TRIM37", "splice_acceptor_variant",
        {"C": {"gnomadg_fin": 0.008868}}, "pathogenic"),
])


def write_vcf(path, text):
    plain = path[:-3]
    with open(plain, "w") as fh:
        fh.write(text)
    pysam.tabix_compress(plain, path, force=True)
    pysam.tabix_index(path, preset="vcf", force=True)
    os.remove(plain)
    return path


def write(path, text):
    with open(path, "w") as fh:
        fh.write(text)
    return path


def read_lines(path):
    with open(path) as fh:
        return fh.read().splitlines()


def run_main(argv, recs=None, sent=None):
    """AT.main() with these arguments and VEP answered from recs.
    Returns (exit message or None, stdout)."""
    def fake_post(variants, rich=True, retries=4):
        if sent is not None:
            sent.extend(variants)
        return [recs[v] for v in variants if v in (recs or {})]

    real = AT.vep_post, AT.time.sleep, AT.ensembl_release
    old_argv = sys.argv
    AT.vep_post, AT.time.sleep, AT.ensembl_release = fake_post, (lambda s: None), (lambda: "116")
    sys.argv = ["annotate_and_triage.py"] + argv
    buf = io.StringIO()
    try:
        with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(io.StringIO()):
            AT.main()
        return None, buf.getvalue()
    except SystemExit as e:
        return str(e.code), buf.getvalue()
    finally:
        sys.argv = old_argv
        AT.vep_post, AT.time.sleep, AT.ensembl_release = real


def exits(fn, *args):
    """The message a call exits with, or None if it returns."""
    try:
        fn(*args)
    except SystemExit as e:
        return str(e.code)
    return None


def run_checks():
    checks = []

    def chk(name, ok, detail):
        checks.append((name, bool(ok), detail))

    with tempfile.TemporaryDirectory() as tmp:
        trio = write_vcf(os.path.join(tmp, "trio.vcf.gz"), TRIO)
        trio_bed = write(os.path.join(tmp, "trio.bed"), TRIO_BED)
        regions, _ = AT.read_bed(trio_bed)
        vf = pysam.VariantFile(trio)

        # 1. the same rows as bcftools query
        wrong = []
        for sample, calls in CALLS.items():
            path = os.path.join(tmp, f"{sample}.tsv")
            n, missing = AT.extract(vf, regions, sample, path)
            want = [f"{s}\t{c}" for s, c in zip(SITES, calls)]
            got = read_lines(path)
            wrong += [f"{sample} row {i + 1}" for i, (g, w) in
                      enumerate(zip(got, want)) if g != w]
            if len(got) != len(want) or missing:
                wrong.append(f"{sample}: {len(got)} rows, missing contigs {missing}")
        chk("records are written as bcftools query writes them",
            not wrong,
            "24 of 24 rows match bcftools 1.19 for MOM, CHILD and DAD" if not wrong
            else "; ".join(wrong))

        # 2. several samples
        msg = exits(AT.pick_sample, vf)
        named = AT.pick_sample(vf, "CHILD")
        unknown = exits(AT.pick_sample, vf, "NOBODY")
        child = read_lines(os.path.join(tmp, "CHILD.tsv"))
        chk("a VCF with several samples needs --sample, which picks that sample",
            msg and "3 samples (MOM, CHILD, DAD)" in msg and "--sample" in msg
            and named == "CHILD" and unknown and "not in the VCF" in unknown
            and child[0].split("\t")[6] == "0|1",
            f"without --sample: '{msg}'")
        codes = []
        for script in ("aneu.py", "loh_scan.py"):
            base = [sys.executable, os.path.join(SCRIPTS, script), "--vcf", trio, "chr5",
                    "--out", os.path.join(tmp, script + ".json")]
            without = subprocess.run(base, capture_output=True, text=True)
            named_run = subprocess.run(base + ["--sample", "CHILD"],
                                       capture_output=True, text=True)
            codes.append((script, without.returncode,
                          "--sample" in without.stderr, named_run.returncode))
        chk("both scanners need --sample on a VCF with several samples",
            all(rc != 0 and said and rc2 == 0 for _, rc, said, rc2 in codes),
            ", ".join(f"{s}: exit {rc} without, {rc2} with --sample CHILD"
                      for s, rc, _, rc2 in codes))

        # 3. naming, overlaps and spanning deletions
        nochr = write_vcf(os.path.join(tmp, "nochr.vcf.gz"), NOCHR)
        nochr_bed = write(os.path.join(tmp, "nochr.bed"), NOCHR_BED)
        regions3, _ = AT.read_bed(nochr_bed)
        path = os.path.join(tmp, "nochr.tsv")
        n, missing = AT.extract(pysam.VariantFile(nochr), regions3, "S1", path)
        got = read_lines(path)
        only17 = write(os.path.join(tmp, "only17.bed"), NOCHR_BED.splitlines()[-1] + "\n")
        none_msg, _ = run_main(["--vcf", nochr, "--bed", only17, "--out-dir", tmp])
        chk("contigs match with or without 'chr'; each record is read once",
            got == NOCHR_ROWS and missing == ["chr17"]
            and none_msg and "none of the panel's contigs" in none_msg,
            f"{len(got)} rows (expected 5, as bcftools -R gives), "
            f"contigs not in the VCF: {missing}")

        # 4. GRCh37
        g37 = write_vcf(os.path.join(tmp, "g37.vcf.gz"), GRCH37)
        vcf_msg, _ = run_main(["--vcf", g37, "--bed", nochr_bed, "--out-dir", tmp])
        bed37 = write(os.path.join(tmp, "mva_panel.GRCh37.chr.bed"), TRIO_BED)
        bed_msg, _ = run_main(["--vcf", trio, "--sample", "CHILD", "--bed", bed37,
                               "--out-dir", tmp])
        chk("a GRCh37 VCF or a GRCh37 panel BED is refused",
            vcf_msg and "is on GRCh37" in vcf_msg and bed_msg and "GRCh37 panel" in bed_msg,
            "VCF with chr1 of 249,250,621 bp and a BED named GRCh37 both stop the run")

        # 5. the gene list from the BED
        _, panel = AT.read_bed(write(os.path.join(tmp, "panel.bed"), PANEL_BED))
        custom_bed = write(os.path.join(tmp, "custom.bed"),
                           "chr20\t100\t200\tCDC20|3\nchr15\t100\t200\tKNL1\n")
        _, custom = AT.read_bed(custom_bed)
        genes = MPB.read_genes(write(os.path.join(tmp, "genes.txt"),
                                     "# my panel\nCDC20  3\nKNL1\n\nBUB1B\tT1   # known\n"))
        chk("the gene list and tiers come from the BED",
            panel == AT.PANEL_TIER and custom == {"CDC20": "T3", "KNL1": ""}
            and genes == [("CDC20", "T3"), ("KNL1", ""), ("BUB1B", "T1")],
            f"12-gene BED gives the built-in panel ({len(panel)} symbols with CCDC84 and "
            f"FAM178A); custom BED gives {custom}")

        # 6. the demo genome, end to end
        make_demo_vcf_quiet(DEMO)
        bed = write(os.path.join(tmp, "mva_panel.GRCh38.chr.bed"), PANEL_BED)
        out = os.path.join(tmp, "demo")
        sent = []
        err, text = run_main(["--vcf", DEMO, "--bed", bed, "--out-dir", out],
                             DEMO_VEP, sent)
        cand = [l.split("\t")[:4] for l in read_lines(os.path.join(out, "candidates.tsv"))[1:]]
        prov = dict(l.split("\t", 1) for l in read_lines(os.path.join(out,
                                                                       "triage_provenance.tsv")))
        chk("the demo genome ranks the TRIP13 pair first and the CEP57 carrier second",
            err is None and cand == [["117", "TRIP13", "T1", "possible compound het"],
                                     ["45", "CEP57", "T1", "single het only"]],
            "TRIP13 80 + 20 (truncating) + 2 (hets) + 15 (tier 1) = 117; "
            "CEP57 20 + 10 + 15 = 45; got " + "; ".join(" ".join(c) for c in cand))
        chk("the demo's set-aside variants are counted and the ClinVar one is named",
            "skipped       1  filtered:LowQual" in text
            and "        1  consequence class 'intronic'" in text
            and "        1  gnomAD AF above --af-max 0.005" in text
            and re.search(r"^    chr17:59079879 T>C 0/1 TRIM37 ", text, re.M),
            "LowQual skipped, intronic and AF 0.009 set aside, TRIM37 named by ClinVar")
        err2, text2 = run_main(["--vcf", DEMO, "--bed", bed, "--out-dir", out,
                                "--keep-nonpass"], DEMO_VEP)
        prov2 = dict(l.split("\t", 1) for l in read_lines(os.path.join(out,
                                                                        "triage_provenance.tsv")))
        chk("--keep-nonpass reads the LowQual record, which is then set aside as intronic",
            err2 is None and "        2  consequence class 'intronic'" in text2
            and prov2.get("variants_annotated") == "6",
            f"variants annotated {prov.get('variants_annotated')} without, "
            f"{prov2.get('variants_annotated')} with --keep-nonpass")
        chk("the provenance file records sample, panel, release and options",
            prov.get("sample") == "DEMO" and prov.get("ensembl_release") == "116"
            and prov.get("panel") == bed and prov.get("af_max") == "0.005"
            and prov.get("keep_nonpass") == "no"
            and prov.get("genes", "").split(",")[:2] == ["BUB1|T2", "TRIP13|T1"]
            and len(prov.get("genes", "").split(",")) == 12,
            "sample DEMO, Ensembl release 116, 12 genes from the BED, af_max 0.005")

        # 7. what goes to Ensembl
        site = re.compile(r"^\S+ \d+ \. [ACGTN]+ [ACGTN]+ \. \. \.$")
        chk("only variant sites are sent to Ensembl, never genotypes or sample names",
            len(sent) == 5 and all(site.match(s) for s in sent)
            and not any("DEMO" in s or "0/1" in s for s in sent),
            f"{len(sent)} lines sent, each 'CHROM POS . REF ALT . . .', e.g. '{sent[0]}'"
            if sent else "nothing sent")
    return checks


def make_demo_vcf_quiet(path):
    with contextlib.redirect_stdout(io.StringIO()):
        make_demo_vcf.main(path)


def main():
    checks = run_checks()
    bad = 0
    for name, ok, detail in checks:
        print(f"  [{'PASS' if ok else 'FAIL'}] {name}\n         {detail}")
        bad += not ok
    print()
    if bad:
        print(f"{bad} of {len(checks)} VCF-input checks FAILED")
        return 1
    print(f"all {len(checks)} VCF-input checks passed")
    return 0


# pytest entry point
def test_vcf_input():
    for name, ok, detail in run_checks():
        assert ok, f"{name}: {detail}"


if __name__ == "__main__":
    sys.exit(main())
