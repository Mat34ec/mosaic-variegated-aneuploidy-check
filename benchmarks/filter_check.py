#!/usr/bin/env python3
"""
What do common variant filters lose in the MVA genes? A check on public alleles.

    python benchmarks/filter_check.py              # offline, from the frozen snapshot
    python benchmarks/filter_check.py --refresh    # rebuild the snapshot from Ensembl

No patient data. The alleles are every ClinVar pathogenic or likely pathogenic allele
inside the 12-gene panel regions, as Ensembl imports them, annotated by Ensembl VEP with
the same options the gene check uses. Each allele is placed in synthetic single-sample
genotypes (homozygous, and compound heterozygous with every other allele in the same
gene). Each genotype is then run through the UNMODIFIED triage in
scripts/annotate_and_triage.py, once as released and once with one common upstream
step added. Only that step changes between runs, so any loss is caused by it.

Recipes, one change at a time:

  panel       the gene check as released: gnomAD frequency from VEP, absence counted
              as frequency 0, both recessive models
  excl_rule   a 1% frequency filter written as an exclusion rule ("drop AF >= 0.01"),
              which keeps a missing value
  incl_rule   the frequency filter written as an inclusion rule. "keep AF < 0.01" in
              bcftools -i, pandas or awk evaluates to false on a missing value, so
              every allele absent from gnomAD is dropped
  info_af     "AF < 0.01" applied to INFO/AF of a single-sample GATK VCF, which is the
              sample's own allele fraction (0.5 or 1.0), not a population frequency
  lof_only    only HIGH-impact (loss-of-function) consequences kept
  hom_only    only homozygous genotypes considered

A genotype counts as kept if the triage still reports its gene under a biallelic model.
The snapshot (benchmarks/clinvar_panel_snapshot.json.gz) makes the check offline and
reproducible; --refresh rebuilds it from the current Ensembl release.
"""

import argparse
import contextlib
import gzip
import io
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
import urllib.request
from collections import Counter, defaultdict
from datetime import datetime, timezone
from itertools import combinations

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "scripts"))

import annotate_and_triage as AT  # noqa: E402  the unmodified panel triage

SNAPSHOT = os.path.join(HERE, "clinvar_panel_snapshot.json.gz")
ALLELES_TSV = os.path.join(HERE, "clinvar_panel_alleles.tsv")
RESULT_TXT = os.path.join(ROOT, "results", "filter_check.txt")
REST = "https://rest.ensembl.org"
PAD = 5000  # same padding as the panel BED

PATHOGENIC = {"pathogenic", "likely pathogenic", "pathogenic/likely pathogenic"}
DISQUALIFY = {"benign", "likely benign", "benign/likely benign", "uncertain significance",
              "conflicting interpretations of pathogenicity",
              "conflicting classifications of pathogenicity"}
OUTSIDE = {"upstream_gene_variant", "downstream_gene_variant", "intergenic_variant"}
RECIPES = ["panel", "excl_rule", "incl_rule", "info_af", "lof_only", "hom_only"]
RECIPE_LABEL = {
    "panel": "Gene check as released",
    "excl_rule": "Frequency filter as exclusion rule (drop AF >= 0.01)",
    "incl_rule": "Frequency filter as inclusion rule (keep AF < 0.01)",
    "info_af": "Frequency filter on INFO/AF (keep AF < 0.01)",
    "lof_only": "Loss-of-function consequences only",
    "hom_only": "Homozygous genotypes only",
}


# --------------------------------------------------------------------------- refresh
def http_json(url, data=None, retries=5):
    body = json.dumps(data).encode() if data is not None else None
    req = urllib.request.Request(url, data=body, headers={
        "Content-Type": "application/json", "Accept": "application/json"})
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(req, timeout=180) as r:
                return json.loads(r.read().decode())
        except Exception as e:  # noqa: BLE001  network errors are retried, then raised
            if attempt == retries - 1:
                raise
            print(f"  retry {attempt + 1} after {type(e).__name__}", file=sys.stderr)
            time.sleep(3 * (attempt + 1))


def sig_terms(values):
    return {str(v).strip().lower().replace("_", " ") for v in values or [] if str(v).strip()}


def to_vcf_alleles(chrom, start, end, ref, alt, anchors):
    """Ensembl allele strings to a VCF-style (pos, ref, alt). Indels get an anchor base."""
    if ref != "-" and alt != "-":
        if len(ref) == len(alt) or ref[0] == alt[0]:
            return start, ref, alt
        a = anchors[(chrom, start - 1)]
        return start - 1, a + ref, a + alt
    if alt == "-":                        # deletion of ref
        a = anchors[(chrom, start - 1)]
        return start - 1, a + ref, a
    a = anchors[(chrom, end)]             # insertion between end and start (= end + 1)
    return end, a, a + alt


def allele_significance(rec, vep_alt):
    """ClinVar terms for this exact alternate allele, from VEP's colocated variants."""
    terms = set()
    for cv in rec.get("colocated_variants") or []:
        if not cv.get("clin_sig"):
            continue
        cv_alleles = (cv.get("allele_string") or "").split("/")
        if vep_alt not in cv_alleles[1:]:
            continue
        csa = cv.get("clin_sig_allele")
        if csa:
            for tok in csa.split(";"):
                a, _, s = tok.partition(":")
                if a == vep_alt:
                    terms |= sig_terms([s])
        elif len(cv_alleles) == 2:        # one alternate allele: the site-level term is its own
            terms |= sig_terms(cv["clin_sig"])
    return terms


def trim(rec):
    """Keep only the fields the panel triage reads, so the snapshot stays small."""
    keep_cv = ("id", "allele_string", "clin_sig", "clin_sig_allele", "frequencies")
    keep_tc = ("gene_symbol", "mane_select", "canonical", "consequence_terms", "hgvsc",
               "hgvsp", "impact", "alphamissense", "cadd_phred", "loeuf", "transcript_id")
    return {
        "input": rec.get("input"),
        "allele_string": rec.get("allele_string"),
        "most_severe_consequence": rec.get("most_severe_consequence"),
        "colocated_variants": [{k: cv[k] for k in keep_cv if k in cv}
                               for cv in rec.get("colocated_variants") or []],
        "transcript_consequences": [{k: t[k] for k in keep_tc if k in t}
                                    for t in rec.get("transcript_consequences") or []
                                    if t.get("gene_symbol") in AT.PANEL_TIER],
    }


def refresh():
    import make_panel_bed as MPB  # same gene list, tiers and alias fallback as the panel

    release = http_json(f"{REST}/info/data")["releases"][0]
    print(f"Ensembl release {release}")
    features, genes = [], {}
    for symbol, tier in MPB.PANEL:
        rec, used = MPB.resolve(REST, symbol)
        chrom, s, e = str(rec["seq_region_name"]), int(rec["start"]) - PAD, int(rec["end"]) + PAD
        genes[symbol] = {"tier": tier, "ensembl_id": rec["id"], "region": f"{chrom}:{s}-{e}",
                         "symbol_used": used}
        url = (f"{REST}/overlap/region/human/{chrom}:{s}-{e}"
               "?feature=variation;variant_set=ClinVar")
        feats = http_json(url)
        hits = [f for f in feats if sig_terms(f.get("clinical_significance")) & PATHOGENIC]
        genes[symbol].update(clinvar_sites=len(feats), pathogenic_sites=len(hits))
        print(f"  {symbol:<9} {chrom}:{s}-{e}  ClinVar sites {len(feats):>5}  "
              f"with a P/LP term {len(hits):>4}")
        for f in hits:
            f["_gene"], f["_chrom"] = symbol, chrom
        features += hits
        time.sleep(0.2)

    # anchor bases for indels, fetched in one batch per 50 positions
    need = set()
    for f in features:
        ref, *alts = f.get("alleles") or ["?"]
        for alt in alts:
            if ref == "-":
                need.add((f["_chrom"], int(f["end"])))
            elif alt == "-" or (len(ref) != len(alt) and ref[0] != alt[0]):
                need.add((f["_chrom"], int(f["start"]) - 1))
    anchors, need = {}, sorted(need)
    for i in range(0, len(need), 50):
        chunk = need[i:i + 50]
        out = http_json(f"{REST}/sequence/region/human",
                        {"regions": [f"{c}:{p}..{p}:1" for c, p in chunk]})
        for (c, p), o in zip(chunk, out):
            anchors[(c, p)] = o["seq"].upper()
        time.sleep(0.2)

    lines, origin, skipped = [], {}, Counter()
    for f in features:
        ref, *alts = f.get("alleles") or ["?"]
        for alt in alts:
            if not set(ref + alt) <= set("ACGT-"):
                skipped["non-sequence allele"] += 1
                continue
            pos, vref, valt = to_vcf_alleles(f["_chrom"], int(f["start"]), int(f["end"]),
                                             ref, alt, anchors)
            line = f"{f['_chrom']} {pos} . {vref} {valt} . . ."
            if line not in origin:
                lines.append(line)
                origin[line] = {"gene": f["_gene"], "id": f.get("id"), "chrom": f["_chrom"],
                                "pos": pos, "ref": vref, "alt": valt}

    print(f"annotating {len(lines)} candidate alleles with VEP")
    kept, records = [], []
    for i in range(0, len(lines), AT.BATCH):
        for rec in AT.vep_post(lines[i:i + AT.BATCH], rich=True):
            o = origin.get(rec.get("input"))
            if o is None:
                continue
            vep_alt = (rec.get("allele_string") or "/").split("/")[-1]
            terms = allele_significance(rec, vep_alt)
            if not terms & PATHOGENIC:
                skipped["allele not P/LP (another allele at the site is)"] += 1
                continue
            if terms & DISQUALIFY:
                skipped["P/LP with a benign, VUS or conflicting term"] += 1
                continue
            if AT.pick_consequence(rec) is None:
                skipped["no panel-gene transcript"] += 1
                continue
            records.append(trim(rec))
            kept.append(dict(o, clinvar=";".join(sorted(terms))))
        time.sleep(0.5)

    snap = {
        "about": "ClinVar P/LP alleles in the 12-gene MVA panel regions, as imported by "
                 "Ensembl, with trimmed Ensembl VEP records. Public data, no patient data.",
        "ensembl_release": release,
        "retrieved_utc": datetime.now(timezone.utc).strftime("%Y-%m-%d"),
        "padding_bp": PAD,
        "genes": genes,
        "skipped": dict(skipped),
        "alleles": kept,
        "records": records,
    }
    with gzip.open(SNAPSHOT, "wt") as fh:
        json.dump(snap, fh, separators=(",", ":"), sort_keys=True)
    print(f"kept {len(kept)} P/LP alleles; skipped {dict(skipped)}")
    print(f"wrote {os.path.relpath(SNAPSHOT, ROOT)}")


# --------------------------------------------------------------------------- analysis
def allele_table(snap):
    """One row per allele, annotated by the panel's own functions."""
    recs = {r["input"]: r for r in snap["records"]}
    rows = []
    for a in snap["alleles"]:
        key = f"{a['chrom']} {a['pos']} . {a['ref']} {a['alt']} . . ."
        rec = recs[key]
        tc = AT.pick_consequence(rec)
        af, af_pop = AT.max_gnomad_af(rec.get("colocated_variants"), AT.vep_allele(rec, a["alt"]))
        # the gene is whatever the panel itself assigns, so the check reads its own output
        rows.append(dict(a, key=key, gene=tc.get("gene_symbol", a["gene"]),
                         region_gene=a["gene"],
                         klass=AT.classify(tc.get("consequence_terms", [])),
                         impact=tc.get("impact", ""),
                         consequence=",".join(tc.get("consequence_terms", [])),
                         hgvsc=tc.get("hgvsc", ""), hgvsp=tc.get("hgvsp", ""),
                         af=af, absent=(af_pop == "absent"),
                         tier=AT.PANEL_TIER.get(tc.get("gene_symbol", ""), ""),
                         in_gene=not set(tc.get("consequence_terms", [])) <= OUTSIDE))
    return rows, recs


def genotypes(rows):
    by_gene = defaultdict(list)
    for r in rows:
        by_gene[r["gene"]].append(r)
    out = []
    for gene, vs in sorted(by_gene.items()):
        out += [("hom", gene, (v,)) for v in vs]
        out += [("comphet", gene, pair) for pair in combinations(vs, 2)]
    return out


def tsv_line(v, gt):
    ad = "0,30" if gt == "1/1" else "15,15"
    return "\t".join([v["chrom"], str(v["pos"]), v["ref"], v["alt"], "PASS", "50",
                      gt, ad, "30", "99", ".", "."])


def upstream_keep(recipe, v):
    """The one upstream step each recipe adds before the unmodified triage."""
    if recipe == "excl_rule":
        return v["absent"] or v["af"] < 0.01
    if recipe == "incl_rule":
        return (not v["absent"]) and v["af"] < 0.01
    if recipe == "info_af":
        return False   # GATK INFO/AF of a called genotype is 0.5 or 1.0, never < 0.01
    if recipe == "lof_only":
        return v["impact"] == "HIGH"
    return True


@contextlib.contextmanager
def cached_vep(recs):
    real_post, real_sleep, real_release = AT.vep_post, AT.time.sleep, AT.ensembl_release
    AT.vep_post = lambda variants, rich=True, retries=4: [recs[x] for x in variants if x in recs]
    AT.time.sleep = lambda s: None
    AT.ensembl_release = lambda: ""            # offline: the snapshot records its release
    try:
        yield
    finally:
        AT.vep_post, AT.time.sleep, AT.ensembl_release = real_post, real_sleep, real_release


def run_triage(lines, workdir):
    """Run the released triage on one synthetic genotype; return {gene: model}."""
    path = os.path.join(workdir, "panel_variants.tsv")
    with open(path, "w") as fh:
        fh.write("".join(l + "\n" for l in lines))
    old_argv, old_cwd = sys.argv, os.getcwd()
    sys.argv = ["annotate_and_triage.py", "--input", path]
    os.chdir(workdir)
    buf = io.StringIO()
    try:
        with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(io.StringIO()):
            try:
                AT.main()
            except SystemExit:
                pass               # "nothing to annotate": an empty input after filtering
        models, named = {}, set()
        cand = os.path.join(workdir, "candidates.tsv")
        if lines and os.path.exists(cand):
            with open(cand) as fh:
                next(fh)
                for l in fh:
                    f = l.rstrip("\n").split("\t")
                    models[f[1]] = f[3]
                    for item in f[5].split("; "):
                        named.add(item.split(" ")[0])          # chrom:posREF>ALT
            annotated = sum(1 for _ in open(os.path.join(workdir, "panel_annotated.tsv"))) - 1
        else:
            annotated = 0
        for l in buf.getvalue().splitlines():                  # set-aside ClinVar lines
            if l.startswith("    ") and ":" in l and ">" in l:
                loc, change = l.split()[:2]
                named.add(loc + change)
        for p in ("candidates.tsv", "panel_annotated.tsv"):
            if os.path.exists(os.path.join(workdir, p)):
                os.remove(os.path.join(workdir, p))
        return models, annotated, named
    finally:
        sys.argv = old_argv
        os.chdir(old_cwd)


def evaluate(rows, recs):
    """Run every genotype through every recipe; return one outcome row per genotype."""
    eligible = lambda v: v["klass"] in ("truncating", "missense", "splice_region") and v["af"] <= 0.005  # noqa: E731
    outcomes, checks = [], []
    work = tempfile.mkdtemp(prefix="filtercheck_")
    try:
        with cached_vep(recs):
            for kind, gene, vs in genotypes(rows):
                gt = "1/1" if kind == "hom" else "0/1"
                o = {"kind": kind, "gene": gene, "tier": vs[0]["tier"],
                     "eligible": all(eligible(v) for v in vs)}
                for recipe in RECIPES:
                    passed = [v for v in vs if upstream_keep(recipe, v)]
                    models, annotated, named = run_triage([tsv_line(v, gt) for v in passed], work)
                    model = models.get(gene, "")
                    o[recipe] = model == "homozygous" if recipe == "hom_only" else \
                        model in ("homozygous", "possible compound het", "compound het, trans")
                    if recipe == "panel":
                        if o["eligible"] and not o["panel"]:
                            checks.append(f"panel lost an eligible {kind} genotype in {gene}")
                        if annotated != len(vs):
                            checks.append(f"panel table dropped a variant in {gene}")
                        for v in vs:
                            if f"{v['chrom']}:{v['pos']}{v['ref']}>{v['alt']}" not in named:
                                checks.append(f"panel left {v['chrom']}:{v['pos']} unnamed")
                outcomes.append(o)
    finally:
        shutil.rmtree(work, ignore_errors=True)
    return outcomes, checks


def bcftools_demo():
    """If bcftools is installed, show the two spellings of one filter disagree."""
    if not shutil.which("bcftools"):
        return ["bcftools not on PATH: skipped the bcftools demonstration"]
    d = tempfile.mkdtemp(prefix="fc_bcf_")
    try:
        vcf = os.path.join(d, "toy.vcf")
        with open(vcf, "w") as fh:
            fh.write("##fileformat=VCFv4.2\n##contig=<ID=1,length=1000>\n"
                     '##INFO=<ID=gnomAD_AF,Number=A,Type=Float,Description="gnomAD AF">\n'
                     "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                     "1\t100\tcommon\tA\tG\t50\tPASS\tgnomAD_AF=0.2\n"
                     "1\t200\trare\tC\tT\t50\tPASS\tgnomAD_AF=0.0001\n"
                     "1\t300\tabsent\tG\tA\t50\tPASS\t.\n")
        out = []
        for flag, expr in (("-i", "INFO/gnomAD_AF<0.01"), ("-e", "INFO/gnomAD_AF>=0.01")):
            ids = subprocess.run(["bcftools", "view", "-H", flag, expr, vcf], check=True,
                                 capture_output=True, text=True).stdout
            kept = [l.split("\t")[2] for l in ids.splitlines()]
            out.append(f"bcftools view {flag} '{expr}'  keeps: {', '.join(kept)}")
        return out
    finally:
        shutil.rmtree(d, ignore_errors=True)


def pct(a, b):
    return f"{100 * a / b:.0f}%" if b else "n/a"


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--refresh", action="store_true",
                    help="rebuild the snapshot from Ensembl REST (needs network)")
    a = ap.parse_args()
    if a.refresh:
        refresh()
    with gzip.open(SNAPSHOT, "rt") as fh:
        snap = json.load(fh)

    all_rows, recs = allele_table(snap)
    outside = [r for r in all_rows if not r["in_gene"]]
    rows = [r for r in all_rows if r["in_gene"]]

    with open(ALLELES_TSV, "w") as fh:
        cols = ["gene", "tier", "chrom", "pos", "ref", "alt", "id", "clinvar", "klass",
                "impact", "consequence", "hgvsc", "hgvsp", "af", "absent", "in_gene"]
        fh.write("\t".join(cols) + "\n")
        for r in sorted(all_rows, key=lambda r: (r["gene"], r["pos"], r["alt"])):
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")

    outcomes, checks = evaluate(rows, recs)

    # the same intent, spelled two ways, on missing values (pure Python = pandas semantics)
    nan = float("nan")
    spelled = [0.2, 0.0001, nan]
    incl = sum(1 for x in spelled if x < 0.01)
    excl = sum(1 for x in spelled if not x >= 0.01)
    if incl != 1 or excl != 2:
        checks.append("missing-value semantics differ from what the paper states")

    sets = [("Tier 1 genes", lambda t: t == "T1"), ("All 12 genes", lambda t: True)]
    L = []
    L.append("Filter check on public pathogenic alleles (no patient data)")
    L.append(f"Ensembl release {snap['ensembl_release']}, retrieved {snap['retrieved_utc']}, "
             f"panel regions padded {snap['padding_bp']} bp")
    L.append(f"Left out: {len(outside)} P/LP alleles that sit in the padding outside the panel "
             f"genes' transcripts (asserted for neighbouring genes)")
    L.append("")
    head = f"{'ALLELES':<52}" + "".join(f"{name:>18}" for name, _ in sets)
    L.append(head)

    def arow(label, pick):
        cells = []
        for _, inset in sets:
            rs = [r for r in rows if inset(r["tier"])]
            k = sum(1 for r in rs if pick(r))
            cells.append(f"{k:>7} ({pct(k, len(rs)):>4})")
        return f"{label:<52}" + "".join(f"{c:>18}" for c in cells)

    L.append(f"{'ClinVar P/LP alleles in panel-gene transcripts':<52}" + "".join(
        f"{sum(1 for r in rows if inset(r['tier'])):>18}" for _, inset in sets))
    L.append(arow("  absent from gnomAD", lambda r: r["absent"]))
    L.append(arow("  loss-of-function (VEP HIGH impact)", lambda r: r["impact"] == "HIGH"))
    L.append("kept by")
    L.append(arow("  panel annotation table", lambda r: True))
    L.append(arow("  panel ranked list (damaging class, AF <= 0.005)",
                  lambda r: r["klass"] in ("truncating", "missense", "splice_region")
                  and r["af"] <= 0.005))
    L.append(arow("  frequency filter, exclusion rule (drop AF >= 0.01)",
                  lambda r: r["absent"] or r["af"] < 0.01))
    L.append(arow("  frequency filter, inclusion rule (keep AF < 0.01)",
                  lambda r: (not r["absent"]) and r["af"] < 0.01))
    L.append(arow("  frequency filter on INFO/AF (keep AF < 0.01)", lambda r: False))
    L.append(arow("  loss-of-function only", lambda r: r["impact"] == "HIGH"))
    L.append("")
    for name, inset in sets:
        os_ = [o for o in outcomes if inset(o["tier"])]
        nh = sum(o["kind"] == "hom" for o in os_)
        nc = sum(o["kind"] == "comphet" for o in os_)
        L.append(f"GENOTYPES, {name}: {nh} homozygous, {nc} compound heterozygous "
                 f"(every pair within a gene; a stress test, not a model of which occur)")
        L.append(f"  {'recipe, then the released triage':<55}{'homozygous':>16}"
                 f"{'compound het':>18}")
        for r in RECIPES:
            h = sum(o[r] for o in os_ if o["kind"] == "hom")
            c = sum(o[r] for o in os_ if o["kind"] == "comphet")
            L.append(f"  {RECIPE_LABEL[r]:<55}{h:>8} ({pct(h, nh):>4}){c:>10} ({pct(c, nc):>4})")
        eh = sum(o["eligible"] for o in os_ if o["kind"] == "hom")
        ec = sum(o["eligible"] for o in os_ if o["kind"] == "comphet")
        L.append(f"  eligible genotypes (all alleles damaging class, AF <= 0.005): "
                 f"{eh} homozygous, {ec} compound het")
        L.append("")
    L.append("The same filter spelled two ways, on an allele with no gnomAD record:")
    L.append(f"  keep if AF < 0.01        keeps {incl} of 3  (missing compares false)")
    L.append(f"  drop if AF >= 0.01       keeps {excl} of 3")
    L += ["  " + s for s in bcftools_demo()]
    L.append("")
    if checks:
        L.append(f"SELF-CHECKS FAILED ({len(checks)}):")
        L += ["  " + c for c in sorted(set(checks))[:30]]
    else:
        L.append("self-checks passed: the panel ranked every eligible genotype, kept every "
                 "variant in its table, and named every allele it did not rank")
    text = "\n".join(L) + "\n"
    print(text)
    with open(RESULT_TXT, "w") as fh:
        fh.write(text)
    return 1 if checks else 0


if __name__ == "__main__":
    sys.exit(main())
