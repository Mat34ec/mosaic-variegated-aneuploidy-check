# Mosaic variegated aneuploidy check

[![validate](https://github.com/Mat34ec/mosaic-variegated-aneuploidy-check/actions/workflows/validate.yml/badge.svg)](https://github.com/Mat34ec/mosaic-variegated-aneuploidy-check/actions/workflows/validate.yml)

Two checks for a suspected case of **mosaic variegated aneuploidy (MVA)**, run on the
whole-genome VCF you already have:

1. **Mosaic aneuploidy or mismapping?** The allele-balance symmetry test reads every chromosome
   and tells a real mosaic gain or loss from reads mismapped from a paralogue.
2. **Two hits in a known MVA gene?** A 12-gene panel led by *BUB1B*, *CEP57* and *TRIP13*,
   analysed exhaustively under both recessive models. Anything it does not rank is counted
   and, if ClinVar calls it pathogenic, named.

One single-sample VCF. No matched normal, no parents, no reference panel. For research, not for
diagnosis.

## Why MVA needs this

MVA is defined by mosaic chromosome gains and losses, so a copy-number signal is exactly what a
team hopes to find in an MVA genome. It is also the easiest signal to fake. Reads mismapped from
a paralogue raise depth just like a real gain, and depth alone cannot tell them apart.

The direction of the allele-balance shift can:

- A real gain or loss widens **both** tails of the heterozygous allele-balance
  (B-allele frequency) distribution.
- Mismapped reads carry the reference base, so they widen **only the low tail**.

```
hi/lo = P(AB > 0.60) / P(AB < 0.40)      near 1: real change      well below 1: mismapping
```

## 1. Check that it works (about a second, no data)

```bash
git clone https://github.com/Mat34ec/mosaic-variegated-aneuploidy-check
cd mosaic-variegated-aneuploidy-check
pip install -r requirements.txt
python validate.py
```

The last lines should say `all 7 checks passed`. Runs on Linux or macOS with Python 3.11 or
newer. On Windows, use WSL: pysam, which reads the VCF, does not install on native Windows.

## 2. Check for mosaic aneuploidy

```bash
python scripts/aneu.py --vcf sample.vcf.gz
```

Input: a bgzipped, indexed VCF (`.vcf.gz` plus `.tbi`) with GT, GQ and AD for one sample.
GATK HaplotypeCaller output works as is. It scans chr1-22, X and Y, named with or without
`chr`. To scan other contigs, list them after the file name.

You get one row per chromosome. On the benchmark VCF it looks like this
(`python scripts/aneu.py --vcf tests/synthetic.vcf.gz --baseline chrNORM`):

```
contig       sites  het_frac  depth_ratio  AB<0.40  AB>0.60  hi/lo  flag
chrNORM      4,000     0.620        1.000    0.084    0.092   1.10  -
chrGAIN      4,000     0.607        1.159    0.161    0.158   0.98  both tails up, depth up: gain?
chrMAP       4,000     0.634        1.159    0.306    0.005   0.02  low tail only: mismapping?
chrHEMI      4,000     0.044        0.500    0.160    0.154   0.96  both tails up, depth down: loss?
```

GAIN and MAP have the same depth. They are 49-fold apart on hi/lo.

## 3. Read the flag

| flag | what it means | next step |
|---|---|---|
| `-` | tails at the sample's own baseline | nothing to do |
| `both tails up, depth up: gain?` | allele balance and depth agree on an extra copy | check the 10 Mb bins in `aneu_parts.json`, then confirm with a karyotype or FISH |
| `both tails up, depth down: loss?` | they agree on a missing copy | same |
| `both tails up, depth flat: LOH?` | copy-neutral loss of heterozygosity | run the second check below |
| `low tail only: mismapping?` | reference reads piling in from a paralogue | don't call aneuploidy here from depth |
| `high tail only: check the sites` | neither mechanism predicts this | look at the sites |
| `too few het sites` | fewer than 100 heterozygous sites | no reading |

A tail counts as up above 1.3 times the baseline. The baseline is the median of the scanned
autosomes; pick others with `--baseline chr1,chr2`. Depth counts as flat within 0.95 to 1.05.
These are the thresholds the benchmark asserts. Flags tell you where to look, not what to call.

Any single-copy chromosome in your sample, such as chrX in an XY sample, is a free positive
control: its depth ratio should sit near 0.50.

**What to expect in MVA.** In MVA, different cells carry different chromosome errors, often each
in a minority of cells. A test on bulk DNA sees a chromosome only when enough cells share the same
error to split its allele-balance peak. In the benchmark, a gain in 30% of cells at 44x is clear;
much lower fractions merge into the central peak. So a clean table does not rule MVA out, and a
karyotype or FISH on cells stays the reference test. What the table does reliably is stop
mismapping from passing as aneuploidy, and show clones big enough to see.

### Second check: subclonal LOH

```bash
python scripts/loh_scan.py --vcf sample.vcf.gz
```

For each 10 Mb bin it computes E[z²] of the allele-count z-score, split by the sign of z.
Clean heterozygous sites give 1 on both sides. Both sides up: copy-number change or LOH.
Only z < 0 up: mismapping. Per-bin values go to `loh_bins.json`.

## 4. Check the known MVA genes

Twelve genes in three tiers, each analysed exhaustively instead of filtered:

| tier | genes | meaning |
|---|---|---|
| 1 | *BUB1B*, *CEP57*, *TRIP13*, *CENATAC*, *SLF2*, *SMC5*, *MAD1L1* | established cause of MVA or a closely related aneuploidy syndrome |
| 2 | *MAD2L1BP*, *BUB1*, *CEP192* | reported in one or a few families |
| 3 | *TRIM37*, *BUB3* | indirect or very recent evidence |

```bash
python validate.py --panel      # builds the panel BED live from Ensembl, with provenance
bcftools query -R mva_panel.GRCh38.chr.bed \
  -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t%QUAL[\t%GT\t%AD\t%DP\t%GQ\t%PGT\t%PID]\n' \
  sample.vcf.gz > panel_variants.tsv
python scripts/annotate_and_triage.py --input panel_variants.tsv
```

Population frequency comes from gnomAD through Ensembl VEP, never from `INFO/AF`. In GATK VCFs
that field is a per-sample allele fraction, and filtering on it can delete the causal alleles.
Variants absent from gnomAD count as frequency 0. Both homozygous and compound heterozygous models
are scored. The PGT and PID fields are GATK's; edit the query for other callers. Needs bcftools
and network access to Ensembl REST.

Nothing leaves the ranking silently. The triage counts every variant it does not rank, by reason,
and names any set-aside variant at a site ClinVar lists as pathogenic. A founder allele just above
`--af-max` shows up there instead of disappearing. Every variant stays in `panel_annotated.tsv`.

## 5. See what common filters lose (about ten seconds, no data)

```bash
python benchmarks/filter_check.py
```

This takes every ClinVar pathogenic or likely pathogenic allele in the panel genes (Ensembl
release 116, frozen in `benchmarks/`), builds synthetic homozygous and compound heterozygous
genotypes from them, and runs the unmodified triage on each: once as released, and once with one
common filter step added before it. For the seven Tier 1 genes:

| step added before the triage | alleles kept | compound hets kept |
|---|---|---|
| none (panel as released) | 65 of 65 | 872 of 872 |
| 1% frequency filter written `drop AF >= 0.01` | 65 | 872 |
| the same filter written `keep AF < 0.01` | 38 (58%) | 231 (26%) |
| the same filter on GATK's `INFO/AF` | 0 | 0 |
| loss-of-function consequences only | 58 (89%) | 785 (90%) |
| homozygous genotypes only | 65 | 0 |

42% of these alleles have no gnomAD record. In `bcftools view -i` and in pandas, `AF < 0.01`
compares false on a missing value, so the inclusion form drops all of them without a warning.
`--refresh` rebuilds the snapshot from the current Ensembl release. Expected output:
`results/filter_check.txt`.

## What the benchmarks do

`validate.py` builds a synthetic VCF with four contigs of known composition and runs the
unmodified analysis code on it. GAIN and MAP get the same depth lift on purpose. Seven
assertions run, and two of them fail if the test is secretly just reading depth. Expected
output: `results/discriminator_validation.txt`.

`benchmarks/filter_check.py` runs the gene-panel triage on synthetic genotypes built from public
ClinVar alleles, as in section 5. It fails if the triage loses a genotype it should rank, drops a
variant from its table, or leaves an allele it did not rank unnamed. Expected output:
`results/filter_check.txt`.

## Figures

```bash
pip install matplotlib
python figures/fig1.py fig1                         # the workflow
python figures/fig2.py tests/synthetic.vcf.gz fig2  # synthetic benchmark (run validate.py first)
python figures/fig3.py fig3                         # filter check (run benchmarks/filter_check.py first)
```

## Limits

- The benchmark is synthetic. It does not model GC bias, reference bias, or two mechanisms in one bin.
- The flag thresholds come from that benchmark. Check them against your own data.
- The filter check uses ClinVar as Ensembl imports it, without a review-status filter. Its
  genotypes are every pair of alleles within a gene: a stress test, not a model of which occur.
- Low mosaic fractions merge into the central peak (see What to expect in MVA).
- The next step is validation on MVA genomes with a matching karyotype. If you run it on one,
  I would like to hear how it did.

## Questions and feedback

Open an issue for questions, bugs or results. Please never post patient data in an issue.

## Where this comes from

This is the clean, minimal release of the method in the preprint. It started as part of my
MVA Hackathon 2026 submission, which holds the original code:
[github.com/Mat34ec/mva-hackathon-2026](https://github.com/Mat34ec/mva-hackathon-2026).

**No patient data is in this repository.**

This work was made possible through the Hackathon, organized by Sage Bionetworks in partnership
with the MVA Society, Hugging Face, and BEACON (The Benchmarking, Evaluation, and Assessment
Consortium for Science), with prize sponsorship from AWS and Anthropic.

## Cite

Preprint DOI to be added. See `CITATION.cff`.

## Licence

CC BY 4.0, code included, as the hackathon asks of its outputs. See `LICENSE`.
