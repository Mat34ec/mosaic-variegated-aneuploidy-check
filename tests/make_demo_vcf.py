#!/usr/bin/env python3
"""
A small demo genome for the gene check, built from public ClinVar alleles.

    python tests/make_demo_vcf.py      # writes tests/demo.vcf.gz and its index
    python scripts/annotate_and_triage.py --vcf tests/demo.vcf.gz --out-dir demo

One synthetic sample, DEMO, on GRCh38. Each variant is either a public ClinVar
pathogenic allele in a panel gene (as frozen in
benchmarks/clinvar_panel_snapshot.json.gz, Ensembl release 116) or a made-up
intronic change whose reference base was read from GRCh38. The genotypes are
invented to take each path of the triage once. No patient data.

  TRIP13  two rare damaging heterozygotes, phase unknown  possible compound het
  CEP57   one truncating heterozygote                      single het only
  TRIM37  a ClinVar-pathogenic splice allele at 0.9% in    set aside by --af-max,
          gnomAD genomes (Finnish)                         named by the ClinVar check
  TRIP13  an intronic change                               set aside by consequence
  CEP57   an intronic change that failed the caller's      skipped unless
          filter (LowQual)                                 --keep-nonpass
"""

import os

import pysam

HERE = os.path.dirname(os.path.abspath(__file__))

# GRCh38 primary assembly (Ensembl /info/assembly/homo_sapiens)
LENGTHS = [("chr1", 248956422), ("chr2", 242193529), ("chr3", 198295559),
           ("chr4", 190214555), ("chr5", 181538259), ("chr6", 170805979),
           ("chr7", 159345973), ("chr8", 145138636), ("chr9", 138394717),
           ("chr10", 133797422), ("chr11", 135086622), ("chr12", 133275309),
           ("chr13", 114364328), ("chr14", 107043718), ("chr15", 101991189),
           ("chr16", 90338345), ("chr17", 83257441), ("chr18", 80373285),
           ("chr19", 58617616), ("chr20", 64444167), ("chr21", 46709983),
           ("chr22", 50818468), ("chrX", 156040895), ("chrY", 57227415),
           ("chrM", 16569)]

# chrom, pos, id, ref, alt, qual, filter, GT, AD     (ClinVar term, HGVS)
VARIANTS = [
    ("chr5", 901414, "rs759712974", "G", "A", 431.6, "PASS", "0/1", (17, 15)),    # P, TRIP13 p.Arg173Gln
    ("chr5", 906000, ".", "G", "A", 389.6, "PASS", "0/1", (16, 14)),              # made up, intronic
    ("chr5", 907987, "rs1131692330", "G", "C", 512.6, "PASS", "0/1", (18, 19)),   # P, TRIP13 c.673-1G>C
    ("chr11", 95812970, "rs387906977", "C", "T", 468.6, "PASS", "0/1", (20, 17)), # P, CEP57 p.Arg81Ter
    ("chr11", 95815000, ".", "G", "A", 18.2, "LowQual", "0/1", (21, 3)),          # made up, intronic
    ("chr17", 59079879, "rs186251998", "T", "C", 455.6, "PASS", "0/1", (15, 18)), # P, TRIM37 c.493-2A>G
]

HEADER = """##fileformat=VCFv4.2
##FILTER=<ID=PASS,Description="All filters passed">
##FILTER=<ID=LowQual,Description="Low quality">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths for the ref and alt alleles">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">
##FORMAT=<ID=PGT,Number=1,Type=String,Description="Physical phasing haplotype information">
##FORMAT=<ID=PID,Number=1,Type=String,Description="Physical phasing ID information">
"""


def main(path=os.path.join(HERE, "demo.vcf.gz")):
    plain = path[:-3]
    with open(plain, "w") as fh:
        fh.write(HEADER)
        for name, length in LENGTHS:
            fh.write(f"##contig=<ID={name},length={length},assembly=GRCh38>\n")
        fh.write("##source=tests/make_demo_vcf.py (synthetic demo from public ClinVar alleles)\n")
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tDEMO\n")
        for chrom, pos, vid, ref, alt, qual, filt, gt, ad in VARIANTS:
            gq = 99 if filt == "PASS" else 12
            fh.write(f"{chrom}\t{pos}\t{vid}\t{ref}\t{alt}\t{qual}\t{filt}\t.\tGT:AD:DP:GQ\t"
                     f"{gt}:{ad[0]},{ad[1]}:{sum(ad)}:{gq}\n")
    pysam.tabix_compress(plain, path, force=True)
    pysam.tabix_index(path, preset="vcf", force=True)
    os.remove(plain)
    print(f"wrote {path} ({len(VARIANTS)} variants, sample DEMO)")


if __name__ == "__main__":
    main()
