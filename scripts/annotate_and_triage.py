#!/usr/bin/env python3
"""
Annotate panel variants via Ensembl VEP REST, then triage for a recessive
two-hit pattern.

Input:  a bgzipped, indexed VCF (--vcf), read inside the panel BED, or the
        output of the bcftools query in the README (--input)
Output: panel_variants.tsv   the panel's records for the sample (--vcf only)
        panel_annotated.tsv  every variant with consequence + population AF
        candidates.tsv       genes showing a plausible recessive pattern
        triage_provenance.tsv  input, sample, panel, Ensembl release, options

Only variant sites (chromosome, position, REF, ALT) are sent to the Ensembl
REST API. Genotypes, depths and sample names stay on this machine.

Design notes that matter for correctness:
  * INFO/AF in the source VCF is per-sample allele fraction, NOT population
    frequency. Population AF here comes only from VEP's colocated_variants.
  * A variant ABSENT from gnomAD is treated as AF 0.0, not as unknown.
    Dropping unseen variants would discard exactly the class of ultra-rare
    allele that causes a severe recessive disorder.
  * The frequency is looked up under the allele as VEP writes it. VEP drops
    the base an indel shares with its reference (the deletion CA>C is A/-),
    and keys its frequencies by that allele, so a lookup under the VCF allele
    finds nothing and would report a common indel as absent from gnomAD.
  * A multiallelic record is split into one row per alternate allele, with
    the other alternate alleles written as reference, as bcftools norm -m-
    does. A 1/2 genotype then becomes two heterozygous rows in one gene,
    which are in trans: one diploid genotype puts them on different copies.
  * Two heterozygous variants that GATK phased on the same reads (same PID)
    are labelled cis (same PGT) or trans (different PGT). A gene whose rare
    damaging heterozygotes are all in cis is not scored as compound het.
  * Both compound-heterozygous and homozygous models are scored. Homozygous
    is common in consanguineous MVA pedigrees, so assuming compound het
    a priori would bias the search.
  * Nothing leaves the ranking silently. Every variant the triage does not
    rank is counted by reason, and any set-aside variant at a site ClinVar
    lists as pathogenic is named in the output.

  * The gene list and tiers come from the panel BED (column 4, GENE|TIER, as
    make_panel_bed.py writes it), so a custom panel is one file. Without a
    BED (--input alone) the built-in 12-gene panel is used.

Usage:
    python validate.py --panel     # once: mva_panel.GRCh38.chr.bed from Ensembl
    python scripts/annotate_and_triage.py --vcf sample.vcf.gz
    python scripts/annotate_and_triage.py --vcf trio.vcf.gz --sample CHILD
    python scripts/annotate_and_triage.py --vcf sample.vcf.gz --af-max 0.001 --keep-nonpass
    python scripts/annotate_and_triage.py --input variants.tsv   # bcftools query output
    python scripts/annotate_and_triage.py --minimal ...          # if rich plugins 400
"""

import argparse
import json
import os
import sys
import time
import urllib.error
import urllib.request
from collections import defaultdict
from datetime import datetime, timezone

REST = "https://rest.ensembl.org"
BATCH = 200
DEFAULT_BED = "mva_panel.GRCh38.chr.bed"   # written by: python validate.py --panel
PLUGINS_DROPPED = False                    # set if VEP rejected the plugin options

# The length of chr1 in the VCF header tells the assembly. VEP REST at
# rest.ensembl.org annotates GRCh38 positions only.
CHR1_LENGTH = {248956422: "GRCh38", 249250621: "GRCh37"}

PANEL_TIER = {
    "BUB1B": "T1", "CEP57": "T1", "TRIP13": "T1", "CENATAC": "T1",
    "CCDC84": "T1", "SLF2": "T1", "FAM178A": "T1", "SMC5": "T1",
    "MAD1L1": "T1",
    "MAD2L1BP": "T2", "BUB1": "T2", "CEP192": "T2",
    "TRIM37": "T3", "BUB3": "T3",
}

# Symbols these genes had before HGNC renamed them, which VEP may still report.
OLD_SYMBOLS = {"CENATAC": ("CCDC84",), "SLF2": ("FAM178A",)}

TRUNCATING = {
    "transcript_ablation", "stop_gained", "frameshift_variant",
    "splice_acceptor_variant", "splice_donor_variant", "start_lost",
}
MISSENSE_LIKE = {
    "missense_variant", "inframe_deletion", "inframe_insertion",
    "protein_altering_variant", "stop_lost",
}
SPLICE_REGION = {
    "splice_region_variant", "splice_donor_5th_base_variant",
    "splice_polypyrimidine_tract_variant", "splice_donor_region_variant",
}

# rough severity ordering, most severe first
SEVERITY = (list(TRUNCATING) + list(MISSENSE_LIKE) + list(SPLICE_REGION) +
            ["synonymous_variant", "5_prime_UTR_variant", "3_prime_UTR_variant",
             "intron_variant", "upstream_gene_variant", "downstream_gene_variant",
             "intergenic_variant"])
SEV_RANK = {c: i for i, c in enumerate(SEVERITY)}


def severity_rank(consequences):
    return min((SEV_RANK.get(c, 999) for c in consequences), default=999)


def vep_post(variants, rich=True, retries=4):
    """POST a batch of 'CHROM POS . REF ALT . . .' strings to VEP REST."""
    global PLUGINS_DROPPED
    params = {
        "hgvs": 1, "canonical": 1, "mane": 1, "numbers": 1,
        "variant_class": 1, "domains": 1,
    }
    if rich:
        params.update({"AlphaMissense": 1, "CADD": 1, "LOEUF": 1})

    qs = "&".join(f"{k}={v}" for k, v in params.items())
    url = f"{REST}/vep/human/region?{qs}"
    body = json.dumps({"variants": variants}).encode()
    req = urllib.request.Request(
        url, data=body,
        headers={"Content-Type": "application/json",
                 "Accept": "application/json"},
    )

    for attempt in range(retries):
        try:
            with urllib.request.urlopen(req, timeout=120) as resp:
                return json.loads(resp.read().decode())
        except urllib.error.HTTPError as e:
            if e.code == 400 and rich:
                print("  rich plugin options rejected, falling back to minimal",
                      file=sys.stderr)
                PLUGINS_DROPPED = True
                return vep_post(variants, rich=False, retries=retries)
            if e.code in (429, 503, 504):
                wait = 3 * (attempt + 1)
                print(f"  server busy ({e.code}), retrying in {wait}s",
                      file=sys.stderr)
                time.sleep(wait)
                continue
            if attempt == retries - 1:
                raise
            time.sleep(2 * (attempt + 1))
        except urllib.error.URLError:
            if attempt == retries - 1:
                raise
            time.sleep(3 * (attempt + 1))
    return []


def ensembl_release():
    """The Ensembl release behind the REST server, for the record; '' if unreadable."""
    req = urllib.request.Request(f"{REST}/info/data",
                                 headers={"Content-Type": "application/json",
                                          "Accept": "application/json"})
    try:
        with urllib.request.urlopen(req, timeout=30) as resp:
            return str(json.loads(resp.read().decode())["releases"][0])
    except (OSError, ValueError, KeyError, IndexError, TypeError):
        return ""


# ---- reading the panel and the VCF ------------------------------------------

def read_bed(path):
    """Regions and gene list of a panel BED. Column 4 is GENE|TIER, as
    make_panel_bed.py writes it (a tier of 1, 2 or 3 also reads as T1, T2, T3).
    Returns ([(contig, start, end), ...], {gene: tier}), with old symbols of
    renamed genes added under the same tier."""
    regions, panel = [], {}
    with open(path) as fh:
        for line in fh:
            f = line.split()
            if not f or f[0].startswith(("#", "track", "browser")):
                continue
            regions.append((f[0], int(f[1]), int(f[2])))
            if len(f) > 3 and f[3] != ".":
                gene, _, tier = f[3].partition("|")
                panel[gene] = f"T{tier}" if tier.isdigit() else tier
    if not panel:
        sys.exit(f"{path}: no gene names in column 4. The triage takes its gene list "
                 "from there, as GENE|TIER (make_panel_bed.py writes them).")
    for gene, olds in OLD_SYMBOLS.items():
        for old in olds:
            if gene in panel:
                panel.setdefault(old, panel[gene])
    return regions, panel


def vcf_assembly(vf):
    """GRCh38 or GRCh37 from the length of chr1 in the VCF header; '' if absent."""
    for name in ("chr1", "1"):
        if name in vf.header.contigs:
            length = vf.header.contigs[name].length
            if length:
                return CHR1_LENGTH.get(length, f"an assembly with chr1 of {length:,} bp")
    return ""


def pick_sample(vf, wanted=None):
    """The sample to analyse: the one named, or the only one in the VCF."""
    samples = list(vf.header.samples)
    if wanted:
        if wanted not in samples:
            sys.exit(f"--sample {wanted}: not in the VCF, whose samples are "
                     + ", ".join(samples))
        return wanted
    if len(samples) == 1:
        return samples[0]
    if not samples:
        sys.exit("the VCF has no sample columns")
    shown = ", ".join(samples[:6]) + (", ..." if len(samples) > 6 else "")
    sys.exit(f"the VCF has {len(samples)} samples ({shown}). "
             "Name the one to analyse with --sample.")


def fmt(value):
    """A FORMAT value as bcftools query prints it: '.' if missing, vectors joined by ','."""
    if value is None:
        return "."
    if isinstance(value, tuple):
        if all(v is None for v in value):
            return "."
        return ",".join("." if v is None else str(v) for v in value)
    return str(value)


def query_row(rec, sample):
    """One record as the README's bcftools query writes it (12 columns)."""
    call = rec.samples[sample]

    def get(key):
        try:
            return call[key]
        except KeyError:      # tag not defined in this VCF's header
            return None

    gt = get("GT")
    if not gt:
        gt_s = "."
    else:
        gt_s = ("|" if call.phased else "/").join(
            "." if a is None else str(a) for a in gt)
    filters = list(rec.filter.keys())
    return "\t".join([
        rec.chrom, str(rec.pos), rec.ref, ",".join(rec.alts) if rec.alts else ".",
        ";".join(filters) if filters else ".",
        "." if rec.qual is None else format(rec.qual, "g"),
        gt_s, fmt(get("AD")), fmt(get("DP")), fmt(get("GQ")),
        fmt(get("PGT")), fmt(get("PID")),
    ])


def extract(vf, regions, sample, out_path):
    """Write the sample's records inside the regions, in VCF order, as the README's
    bcftools query does. Contig names are matched with or without 'chr'.
    Returns (records written, BED contigs missing from the VCF)."""
    names = set(vf.header.contigs)
    try:
        names |= set(vf.index.keys())
    except (AttributeError, TypeError, ValueError):
        pass

    def in_vcf(contig):
        for c in (contig, contig[3:] if contig.startswith("chr") else "chr" + contig):
            if c in names:
                return c
        return None

    spans, missing = defaultdict(list), []
    for contig, start, end in regions:
        c = in_vcf(contig)
        if c is None:
            missing.append(contig)
        else:
            spans[c].append((start, end))
    order = {c: i for i, c in enumerate(vf.header.contigs)}
    n = 0
    with open(out_path, "w") as out:
        for c in sorted(spans, key=lambda x: (order.get(x, len(order)), x)):
            merged = []
            for start, end in sorted(spans[c]):
                if merged and start <= merged[-1][1]:
                    merged[-1][1] = max(merged[-1][1], end)
                else:
                    merged.append([start, end])
            prev_end = -1
            for start, end in merged:
                for rec in vf.fetch(c, start, end):
                    if rec.start < prev_end:     # also overlaps the previous region
                        continue
                    out.write(query_row(rec, sample) + "\n")
                    n += 1
                prev_end = end
    return n, sorted(set(missing))


def max_gnomad_af(colocated, alt):
    """Highest gnomAD population AF across any subpopulation.

    Returns (af, source_label). Absence from gnomAD returns (0.0, 'absent'),
    which is deliberate: unseen means ultra-rare, not unknown.
    """
    best, label, seen_any = 0.0, "absent", False
    for cv in colocated or []:
        freqs = cv.get("frequencies") or {}
        for allele, pops in freqs.items():
            if allele != alt:
                continue
            for pop, val in pops.items():
                if not pop.lower().startswith("gnomad"):
                    continue
                try:
                    v = float(val)
                except (TypeError, ValueError):
                    continue
                seen_any = True
                if v > best:
                    best, label = v, pop
    if not seen_any:
        return 0.0, "absent"
    return best, label


def vep_allele(rec, vcf_alt):
    """The alternate allele as VEP writes it, which is the key of its frequencies.

    VEP drops the base an indel shares with its reference: the VCF deletion
    CA>C is A/- and its gnomAD frequencies sit under '-', and the insertion
    C>CTT is -/TT. Falls back to the VCF allele if VEP gives no allele string.
    """
    alleles = (rec.get("allele_string") or "").split("/")
    return alleles[-1] if len(alleles) > 1 and alleles[-1] else vcf_alt


def clin_sig(colocated):
    sigs = set()
    for cv in colocated or []:
        for s in cv.get("clin_sig") or []:
            sigs.add(s)
    return ";".join(sorted(sigs)) if sigs else ""


def rsid(colocated):
    for cv in colocated or []:
        i = cv.get("id", "")
        if i.startswith("rs"):
            return i
    return ""


def pick_consequence(rec, panel=None):
    """Best transcript consequence restricted to panel genes (default: the
    built-in panel). Prefers MANE Select, then Ensembl canonical, then most severe.
    """
    panel = PANEL_TIER if panel is None else panel
    tcs = [t for t in rec.get("transcript_consequences", [])
           if t.get("gene_symbol") in panel]
    if not tcs:
        return None

    def key(t):
        return (
            0 if t.get("mane_select") else 1,
            0 if t.get("canonical") else 1,
            severity_rank(t.get("consequence_terms", [])),
        )

    return sorted(tcs, key=key)[0]


def classify(terms):
    s = set(terms)
    if s & TRUNCATING:
        return "truncating"
    if s & MISSENSE_LIKE:
        return "missense"
    if s & SPLICE_REGION:
        return "splice_region"
    if "synonymous_variant" in s:
        return "synonymous"
    if s & {"5_prime_UTR_variant", "3_prime_UTR_variant"}:
        return "utr"
    if "intron_variant" in s:
        return "intronic"
    return "other"


def allele_gt(gt, k):
    """Genotype for the k-th alternate allele of a multiallelic record: allele k
    becomes 1 and every other alternate allele 0, as bcftools norm -m- writes it.
    Phase and allele order are kept, so 1|2 gives 1|0 for allele 1, 0|1 for 2."""
    sep = "|" if "|" in gt else "/"
    return sep.join("1" if x == str(k) else ("." if x == "." else "0")
                    for x in gt.replace("|", "/").split("/"))


def load_variants(path, keep_nonpass):
    rows, skipped = [], defaultdict(int)
    with open(path) as fh:
        for record, line in enumerate(fh, start=1):
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                skipped["malformed"] += 1
                continue
            chrom, pos, ref, alt, filt, qual, gt, ad, dp, gq, pgt, pid = f[:12]

            if alt in (".", "*"):
                skipped["no_alt"] += 1
                continue
            if gt in ("0/0", "0|0", "./.", ".|.", "."):
                skipped["not_carried"] += 1
                continue
            if not keep_nonpass and filt not in ("PASS", "."):
                skipped[f"filtered:{filt}"] += 1
                continue

            alts = alt.split(",")
            ads = ad.split(",")
            for k, one in enumerate(alts, start=1):
                multi = len(alts) > 1
                if one in (".", "*"):
                    skipped["no_alt"] += 1
                    continue
                g = allele_gt(gt, k) if multi else gt
                if "1" not in g.replace("|", "/").split("/"):
                    skipped["not_carried"] += 1
                    continue
                rows.append({
                    "chrom": chrom, "pos": int(pos), "ref": ref, "alt": one,
                    "filter": filt, "qual": qual, "gt": g,
                    "ad": f"{ads[0]},{ads[k]}" if multi and len(ads) > k else ad,
                    "dp": dp, "gq": gq,
                    "pgt": allele_gt(pgt, k) if multi and pgt not in ("", ".") else pgt,
                    "pid": pid, "multiallelic": multi, "record": record,
                })
    return rows, skipped


def pair_phase(a, b):
    """cis, trans or unknown for two heterozygous rows. Two alternate alleles of
    one record (a split 1/2) are trans. Otherwise GATK's read-backed phase
    fields decide: same PID means phased together; same PGT then means cis."""
    if a.get("record") is not None and a.get("record") == b.get("record"):
        return "trans"
    if a["pid"] in ("", ".") or a["pid"] != b["pid"]:
        return "unknown"
    if a["pgt"] in ("", ".") or b["pgt"] in ("", "."):
        return "unknown"
    return "cis" if a["pgt"] == b["pgt"] else "trans"


def gene_phase(hets):
    """trans if any pair is phased in trans, cis if every pair is phased in cis,
    otherwise unknown. Unknown is not trans."""
    phases = {pair_phase(a, b) for i, a in enumerate(hets) for b in hets[i + 1:]}
    if "trans" in phases:
        return "trans"
    if phases == {"cis"}:
        return "cis"
    return "unknown"


def main():
    ap = argparse.ArgumentParser(
        description="Gene check: annotate the panel's variants with Ensembl VEP and "
                    "rank genes under both recessive models.")
    ap.add_argument("--vcf", help="bgzipped, indexed VCF (GRCh38); the panel's records "
                                  "are read from it directly")
    ap.add_argument("--sample", help="the sample to analyse, if the VCF has several")
    ap.add_argument("--bed", help=f"panel BED with GENE|TIER in column 4 (default with "
                                  f"--vcf: {DEFAULT_BED}, from python validate.py --panel)")
    ap.add_argument("--input", help="instead of --vcf, the 12-column output of the "
                                    "bcftools query in the README "
                                    "(default: panel_variants.tsv)")
    ap.add_argument("--out-dir", default=".",
                    help="folder for the output files (default: the current folder)")
    ap.add_argument("--af-max", type=float, default=0.005,
                    help="max gnomAD popmax AF to call a variant rare "
                         "(default 0.005; severe recessive disease)")
    ap.add_argument("--keep-nonpass", action="store_true",
                    help="keep variants failing the GATK FILTER column")
    ap.add_argument("--minimal", action="store_true",
                    help="skip AlphaMissense/CADD/LOEUF plugin options")
    args = ap.parse_args()
    if args.vcf and args.input:
        sys.exit("give --vcf or --input, not both")
    global PLUGINS_DROPPED
    PLUGINS_DROPPED = False
    os.makedirs(args.out_dir, exist_ok=True)

    def out(name):
        return os.path.normpath(os.path.join(args.out_dir, name))

    panel, sample, bed = PANEL_TIER, "", args.bed
    if args.vcf:
        bed = bed or DEFAULT_BED
        if not os.path.exists(bed):
            sys.exit(f"no panel BED at {bed}. Build it with 'python validate.py --panel' "
                     "(needs network), or pass --bed.")
    if bed:
        if "GRCh37" in os.path.basename(bed):
            sys.exit(f"{bed} is a GRCh37 panel. The gene check annotates GRCh38 "
                     "positions; use the GRCh38 BED and a GRCh38 VCF.")
        regions, panel = read_bed(bed)
    if args.vcf:
        import pysam
        vf = pysam.VariantFile(args.vcf)
        assembly = vcf_assembly(vf)
        if assembly and assembly != "GRCh38":
            sys.exit(f"{args.vcf} is on {assembly}. The gene check annotates GRCh38 "
                     "positions through rest.ensembl.org, so lift the VCF over to GRCh38 "
                     "first. The copy-number checks (aneu.py, loh_scan.py) work on "
                     "either assembly.")
        if not assembly:
            print("note: the VCF header gives no length for chr1, so the assembly was "
                  "not checked. The gene check assumes GRCh38.")
        sample = pick_sample(vf, args.sample)
        input_path = out("panel_variants.tsv")
        n, missing = extract(vf, regions, sample, input_path)
        if len(missing) == len({r[0] for r in regions}):
            sys.exit(f"none of the panel's contigs ({', '.join(missing)}) is in "
                     f"{args.vcf}. Check that the VCF and the BED share an assembly.")
        print(f"read {n} records of sample {sample} inside {bed} from {args.vcf}"
              + (f"; contigs not in the VCF: {', '.join(missing)}" if missing else ""))
        print(f"wrote {input_path}")
    else:
        input_path = args.input or "panel_variants.tsv"

    rows, skipped = load_variants(input_path, args.keep_nonpass)
    print(f"loaded {len(rows)} carried variants from {input_path}")
    n_multi = sum(r["multiallelic"] for r in rows)
    if n_multi:
        print(f"  {n_multi} of them come from multiallelic records, one row per allele")
    for k, v in sorted(skipped.items(), key=lambda x: -x[1]):
        print(f"  skipped {v:>7}  {k}")
    if not rows:
        sys.exit("nothing to annotate, check the extraction step")

    # VEP join key must match the 'input' echo exactly
    for r in rows:
        r["vep_in"] = f"{r['chrom']} {r['pos']} . {r['ref']} {r['alt']} . . ."

    release = ensembl_release()
    print(f"Ensembl release {release} ({REST})" if release else
          f"Ensembl release not read ({REST}/info/data did not answer)")
    annotations = {}
    batches = [rows[i:i + BATCH] for i in range(0, len(rows), BATCH)]
    print(f"annotating in {len(batches)} VEP batches")
    for i, batch in enumerate(batches, 1):
        results = vep_post([r["vep_in"] for r in batch], rich=not args.minimal)
        for rec in results:
            annotations[rec.get("input", "")] = rec
        print(f"  batch {i}/{len(batches)}  ({len(results)} returned)")
        time.sleep(0.4)   # stay under the published rate limit

    out_rows = []
    for r in rows:
        rec = annotations.get(r["vep_in"])
        if rec is None:
            r.update(gene="", tier="", consequence="unannotated", klass="unknown",
                     hgvsc="", hgvsp="", af=0.0, af_pop="no_vep_result",
                     clinvar="", rs="", am="", cadd="", loeuf="", mane="")
            out_rows.append(r)
            continue

        tc = pick_consequence(rec, panel)
        col = rec.get("colocated_variants")
        af, af_pop = max_gnomad_af(col, vep_allele(rec, r["alt"]))

        if tc is None:
            r.update(gene="", tier="", consequence=rec.get("most_severe_consequence", ""),
                     klass="off_panel_transcript", hgvsc="", hgvsp="", mane="")
        else:
            terms = tc.get("consequence_terms", [])
            gene = tc.get("gene_symbol", "")
            r.update(
                gene=gene,
                tier=panel.get(gene, ""),
                consequence=",".join(terms),
                klass=classify(terms),
                hgvsc=tc.get("hgvsc", ""),
                hgvsp=tc.get("hgvsp", ""),
                mane=tc.get("mane_select", "") or "",
                am=tc.get("alphamissense", {}).get("am_pathogenicity", "")
                   if isinstance(tc.get("alphamissense"), dict) else "",
                cadd=tc.get("cadd_phred", ""),
                loeuf=tc.get("loeuf", ""),
            )
        r.update(af=af, af_pop=af_pop, clinvar=clin_sig(col), rs=rsid(col))
        out_rows.append(r)

    cols = ["chrom", "pos", "ref", "alt", "gene", "tier", "klass", "consequence",
            "hgvsc", "hgvsp", "gt", "af", "af_pop", "clinvar", "rs",
            "cadd", "am", "loeuf", "filter", "qual", "ad", "dp", "gq",
            "pgt", "pid", "mane"]
    with open(out("panel_annotated.tsv"), "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in out_rows:
            fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    print(f"\nwrote {out('panel_annotated.tsv')} ({len(out_rows)} variants)")

    # ---- triage -------------------------------------------------------
    DAMAGING = {"truncating", "missense", "splice_region"}
    by_gene = defaultdict(list)
    set_aside = defaultdict(list)   # every variant the triage does not rank, by reason
    for r in out_rows:
        if not r["gene"]:
            set_aside["no panel-gene transcript"].append(r)
            continue
        if r["klass"] not in DAMAGING:
            set_aside[f"consequence class '{r['klass']}'"].append(r)
            continue
        if r["af"] > args.af_max:
            set_aside[f"gnomAD AF above --af-max {args.af_max:g}"].append(r)
            continue
        by_gene[r["gene"]].append(r)

    def is_hom(gt):
        a = gt.replace("|", "/").split("/")
        return len(a) == 2 and a[0] == a[1] and a[0] not in ("0", ".")

    candidates = []
    for gene, vs in by_gene.items():
        homs = [v for v in vs if is_hom(v["gt"])]
        hets = [v for v in vs if not is_hom(v["gt"])]
        trunc = [v for v in vs if v["klass"] == "truncating"]

        model, score = None, 0
        if homs:
            model = "homozygous"
            score = 100 + (20 if any(v["klass"] == "truncating" for v in homs) else 0)
        elif len(hets) >= 2 and gene_phase(hets) == "cis":
            model = "alleles in cis"
            score = 20 + (10 if trunc else 0)
        elif len(hets) >= 2:
            model = ("compound het, trans" if gene_phase(hets) == "trans"
                     else "possible compound het")
            score = 80 + (20 if trunc else 0) + min(len(hets), 4)
        elif len(hets) == 1:
            model = "single het only"
            score = 20 + (10 if trunc else 0)

        if model:
            tier_bonus = {"T1": 15, "T2": 8, "T3": 3}.get(vs[0]["tier"], 0)
            candidates.append((score + tier_bonus, gene, model, vs))

    candidates.sort(reverse=True, key=lambda x: x[0])

    with open(out("candidates.tsv"), "w") as fh:
        fh.write("score\tgene\ttier\tmodel\tn_rare_damaging\tdetail\n")
        for score, gene, model, vs in candidates:
            detail = "; ".join(
                f"{v['chrom']}:{v['pos']}{v['ref']}>{v['alt']} {v['gt']} "
                f"{v['klass']} {v['hgvsp'] or v['hgvsc']} AF={v['af']:g}"
                for v in sorted(vs, key=lambda x: x["pos"])
            )
            fh.write(f"{score}\t{gene}\t{vs[0]['tier']}\t{model}\t{len(vs)}\t{detail}\n")

    # what a methods section needs to say about this run
    old = {o for olds in OLD_SYMBOLS.values() for o in olds}
    prov = [
        ("run_utc", datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")),
        ("input", args.vcf or input_path),
        ("sample", sample or "as extracted"),
        ("panel", bed or "built-in 12-gene panel"),
        ("genes", ",".join(f"{g}|{t}" if t else g for g, t in panel.items() if g not in old)),
        ("ensembl_rest", REST),
        ("ensembl_release", release or "not read"),
        ("vep_plugins", "none (--minimal)" if args.minimal else
         "AlphaMissense, CADD, LOEUF; rejected by the server for at least one batch, "
         "which was annotated without them" if PLUGINS_DROPPED else
         "AlphaMissense, CADD, LOEUF"),
        ("af_max", f"{args.af_max:g}"),
        ("keep_nonpass", "yes" if args.keep_nonpass else "no"),
        ("variants_annotated", str(len(out_rows))),
        ("candidate_genes", str(len(candidates))),
    ]
    with open(out("triage_provenance.tsv"), "w") as fh:
        fh.write("".join(f"{k}\t{v}\n" for k, v in prov))

    print(f"wrote {out('candidates.tsv')} and {out('triage_provenance.tsv')}\n")
    print("=== triage ===")
    if not candidates:
        print("NO candidate gene met the recessive pattern.")
        print("Do not stop here. Next moves, in order:")
        print("  1. rerun with --keep-nonpass (the causal variant may be FILTER-flagged)")
        print("  2. relax --af-max to 0.02")
        print("  3. inspect panel_annotated.tsv for intronic/UTR variants by hand")
        print("  4. escalate to the genome-wide backstop: the panel may be wrong")
    else:
        for score, gene, model, vs in candidates[:8]:
            print(f"  {score:>4}  {gene:<9} {vs[0]['tier']}  {model:<22} "
                  f"{len(vs)} rare damaging allele(s)")
            for v in sorted(vs, key=lambda x: x["pos"]):
                phase = f" PID={v['pid']}" if v["pid"] not in ("", ".") else ""
                print(f"          {v['chrom']}:{v['pos']} {v['ref']}>{v['alt']} "
                      f"{v['gt']} {v['klass']:<13} {v['hgvsp'] or v['hgvsc']} "
                      f"AF={v['af']:g} ({v['af_pop']}){phase}")

    # Nothing leaves the ranking silently: count every reason, and name any set-aside
    # variant at a site ClinVar lists as pathogenic (site-level, so check the allele).
    PATHOGENIC = {"pathogenic", "likely_pathogenic", "pathogenic/likely_pathogenic"}
    print("\n=== set aside by triage (all still in panel_annotated.tsv) ===")
    if not set_aside:
        print("  nothing")
    for reason, vs in sorted(set_aside.items(), key=lambda x: -len(x[1])):
        print(f"  {len(vs):>7}  {reason}")
    flagged = [(reason, v) for reason, vs in set_aside.items() for v in vs
               if PATHOGENIC & set(v["clinvar"].split(";"))]
    if flagged:
        print("  ClinVar lists pathogenic at these set-aside sites. Check each by hand:")
        for reason, v in sorted(flagged, key=lambda x: (x[1]["chrom"], x[1]["pos"])):
            print(f"    {v['chrom']}:{v['pos']} {v['ref']}>{v['alt']} {v['gt']} "
                  f"{v['gene'] or '-'} {v['consequence']} AF={v['af']:g}  ({reason})")

    print("\nPhase: two variants with the same PID were phased by GATK on the same reads,"
          " and are\nlabelled cis (same PGT) or trans. Different or empty PID means phase "
          "is UNKNOWN, not trans.")


if __name__ == "__main__":
    main()
