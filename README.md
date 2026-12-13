# Mosaic variegated aneuploidy check

[![validate](https://github.com/Mat34ec/mosaic-variegated-aneuploidy-check/actions/workflows/validate.yml/badge.svg)](https://github.com/Mat34ec/mosaic-variegated-aneuploidy-check/actions/workflows/validate.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25147366.svg)](https://doi.org/10.5281/zenodo.25147366)

Two checks for a suspected case of **mosaic variegated aneuploidy (MVA)**, run on the
whole-genome VCF you already have:

1. **Mosaic aneuploidy or mismapping?** The allele-balance symmetry test reads every chromosome
   and tells a real mosaic gain or loss from reads mismapped from a paralogue.
2. **Two hits in a known MVA gene?** A 12-gene panel led by *BUB1B*, *CEP57* and *TRIP13*,
   annotated with public gnomAD and ClinVar data through the Ensembl VEP service (no database
   to download) and analysed exhaustively under both recessive models. Anything it does not
   rank is counted and, if ClinVar calls it pathogenic, named.

It needs one sample's calls: no matched normal, no parents, no reference panel. It is a
first-line analysis, meant to run before or alongside dedicated copy-number callers, not to
replace them. For research, not for diagnosis. This is the code of the preprint *Finding the
genetic cause of mosaic variegated aneuploidy in a single whole genome* (see
[Paper to code](#paper-to-code)).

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

The gene check guards against a quieter failure. The alleles most likely to cause a severe
recessive disorder are often too rare to be in gnomAD at all: 24 of the 65 known pathogenic
alleles in the seven established MVA genes have no gnomAD frequency. A hand-written
`keep AF < 0.01` filter treats the missing value as a failure and drops all 24 without warning
([section 5](#5-see-what-an-ad-hoc-filter-script-loses-about-20-seconds-no-data)). The gene
check counts a missing frequency as zero and lists every variant it sets aside, so an empty
result can be told apart from a lost one.

## 1. Set up and check that it works (a few minutes, no data)

You need git and Python 3.11, 3.12 or 3.13, on Linux or macOS. On Windows, use WSL (Ubuntu):
pysam, which reads the VCF, does not install on native Windows.

```bash
python3 --version                  # 3.11, 3.12 or 3.13
git clone https://github.com/Mat34ec/mosaic-variegated-aneuploidy-check
cd mosaic-variegated-aneuploidy-check
python3 -m venv .venv              # a separate Python environment for this tool
source .venv/bin/activate          # again in each new terminal
pip install -r requirements.txt    # pysam, NumPy and Matplotlib, at the tested versions
python validate.py                 # about half a minute
```

The last line should read `validation passed: benchmark, sweep, edge cases and VCF input`.

- **Another Python version:** install Python 3.12 (from python.org, with
  `brew install python@3.12` on macOS, or with conda as below) and write `python3.12` in place
  of `python3`.
- **Ubuntu or WSL:** if `python3 -m venv` fails, run `sudo apt install python3-venv` first.
- **conda:** replace the two `.venv` lines with `conda create -n mva python=3.12` and
  `conda activate mva`.

The copy-number checks then run offline. The gene check also needs internet access, to reach
the Ensembl REST API.

## Your own genome, in four commands

```bash
python scripts/aneu.py --vcf sample.vcf.gz                  # copy number, per chromosome
python scripts/loh_scan.py --vcf sample.vcf.gz              # the depth-proof confirmation
python validate.py --panel                                  # once: the gene panel, from Ensembl
python scripts/annotate_and_triage.py --vcf sample.vcf.gz   # the known MVA genes
```

Input: a bgzipped, indexed VCF (`.vcf.gz` plus `.tbi`) with GT, GQ and AD, as GATK
HaplotypeCaller writes it. For a VCF with several samples, such as a trio, name the child with
`--sample` in each command. Sections 2 to 4 explain the outputs, and [Adapt it](#adapt-it) shows
how to change the genes and thresholds.

## 2. Check for mosaic aneuploidy

```bash
python scripts/aneu.py --vcf sample.vcf.gz
```

It scans chr1-22, X and Y, named with or without `chr`, on either assembly. To scan other
contigs, list them after the file name. Results go to `aneu_parts.json`, which each run
replaces; to scan one VCF in several runs, add `--append` to the later ones.

You get one row per chromosome. On the benchmark VCF it looks like this
(`python scripts/aneu.py --vcf tests/synthetic.vcf.gz --baseline chrNORM`):

```
contig        sites  het_frac  depth_ratio  AB<0.40  AB>0.60  hi/lo  flag
chrNORM       4,000     0.620        1.000    0.084    0.092   1.10  -
chrGAIN       4,000     0.607        1.159    0.161    0.158   0.98  both tails up, depth up: gain?
chrMAP        4,000     0.634        1.159    0.306    0.005   0.02  low tail only: mismapping?
chrHEMI       4,000     0.000        0.500      n/a      n/a    n/a  too few het sites
chrLOSS       4,000     0.611        0.841    0.218    0.220   1.01  both tails up, depth down: loss?
chrLOWDP      4,000     0.625        0.500    0.157    0.153   0.97  both tails up, depth down: loss?
```

GAIN and MAP have the same depth. They are 49-fold apart on hi/lo. LOWDP is a diploid contig
at half depth, and its flag is wrong on purpose: the fixed 0.40 and 0.60 windows catch more
sites when depth falls, from binomial spread alone. The second check below is scaled by depth
and is not fooled (section 3). HEMI is a one-copy contig: it has no heterozygous calls and so
no tails, and what marks it is a depth ratio of 0.50 with `het_frac` at zero.

## 3. Read the flag

| flag | what it means | next step |
|---|---|---|
| `-` | tails at the sample's own baseline | nothing to do |
| `both tails up, depth up: gain?` | allele balance and depth agree on an extra copy | check the 10 Mb bins in `aneu_parts.json` and E[z²] below, then confirm with a karyotype or FISH |
| `both tails up, depth down: loss?` | they agree on a missing copy, or depth alone is lower | check E[z²] below: it rises for a real loss, not for lower depth |
| `both tails up, depth flat: LOH?` | copy-neutral loss of heterozygosity | run the second check below |
| `low tail only: mismapping?` | reference reads piling in from a paralogue | don't call aneuploidy here from depth |
| `high tail only: check the sites` | neither mechanism predicts this | look at the sites |
| `too few het sites` | fewer than 100 heterozygous sites | no reading |

A tail counts as up above 1.3 times the baseline. The baseline is the median of the scanned
autosomes; pick others with `--baseline chr1,chr2`. Depth counts as flat within 0.95 to 1.05.
These are the thresholds the benchmark asserts. Flags tell you where to look, not what to call.

Any single-copy chromosome in your sample, such as chrX in an XY sample, is a free positive
control: its depth ratio should sit near 0.50 and its heterozygous fraction near zero.

**What to expect in MVA.** In MVA, different cells carry different chromosome errors, often each
in a minority of cells. A test on bulk DNA sees a chromosome only when enough cells share the
same error to split its allele-balance peak. The sweep in `validate.py` measures how many: at
44x, with allele-count dispersion matched to a real genome, every replicate was detected from
25% of cells for a gain, 20% for a loss and 10% for copy-neutral LOH, and none at 5%
(`results/mosaic_sweep.txt`). So a clean table does not rule MVA out, and a karyotype or FISH
on cells stays the reference test. What the table does reliably is stop mismapping from passing
as aneuploidy, and show clones big enough to see.

### Second check: subclonal LOH, and a depth-proof confirmation

```bash
python scripts/loh_scan.py --vcf sample.vcf.gz
```

At each heterozygous site, z = (a − d/2) / √(d/4) for alternate count a at depth d. For each
10 Mb bin the scan reports E[z²] separately for z > 0 and z < 0. Both sides up: copy-number
change or LOH. Only z < 0 up: mismapping. Because z is scaled by each site's own depth, E[z²]
does not rise when depth alone falls, which is what separates a real loss from a chromosome
that is simply covered less. Clean sites give about 1 on both sides. Sites with z = 0 count to
neither side, which lifts that null to about 1.06 at 44x and 1.10 at 20x, and real data add
dispersion on top, so read E[z²] against the median of your autosomes, with the same 1.3-fold
rule as the tails. Per-bin values go to `loh_bins.json`, which each run replaces (`--append`
adds to it, as for `aneu.py`).

## 4. Check the known MVA genes

Twelve genes in three tiers, each analysed exhaustively instead of filtered:

| tier | genes | meaning |
|---|---|---|
| 1 | *BUB1B*, *CEP57*, *TRIP13*, *CENATAC*, *SLF2*, *SMC5*, *MAD1L1* | established cause of MVA or a closely related aneuploidy syndrome |
| 2 | *MAD2L1BP*, *BUB1*, *CEP192* | reported in one or a few families |
| 3 | *TRIM37*, *BUB3* | indirect evidence (*TRIM37*), or a mechanistic candidate with no human report (*BUB3*) |

```bash
python validate.py --panel                                  # once: mva_panel.GRCh38.chr.bed
python scripts/annotate_and_triage.py --vcf sample.vcf.gz   # --sample NAME for a trio VCF
```

The first command builds the panel BED live from Ensembl, with a provenance file of gene IDs,
coordinates and date. The second reads the panel's records from the VCF, annotates them
through the Ensembl VEP REST API and writes four files (`--out-dir` puts them in a folder):

| file | contents |
|---|---|
| `candidates.tsv` | genes ranked under both recessive models, with their rare damaging alleles |
| `panel_annotated.tsv` | every variant read, with consequence, gnomAD frequency and ClinVar status |
| `panel_variants.tsv` | the records read from the VCF |
| `triage_provenance.tsv` | input, sample, panel, Ensembl release and options, for a methods section |

Try it first on the demo genome, which `python validate.py` writes: one synthetic sample
carrying public ClinVar alleles (made by `tests/make_demo_vcf.py`).

```bash
python scripts/annotate_and_triage.py --vcf tests/demo.vcf.gz --out-dir demo
```

```
=== triage ===
   117  TRIP13    T1  possible compound het  2 rare damaging allele(s)
          chr5:901414 G>A 0/1 missense      ENSP00000166345.3:p.Arg173Gln AF=1.656e-05 (gnomade_remaining)
          chr5:907987 G>C 0/1 truncating    ENST00000166345.8:c.673-1G>C AF=0 (absent)
    45  CEP57     T1  single het only        1 rare damaging allele(s)
          chr11:95812970 C>T 0/1 truncating    ENSP00000317902.5:p.Arg81Ter AF=2.698e-06 (gnomade_nfe)

=== set aside by triage (all still in panel_annotated.tsv) ===
        1  consequence class 'intronic'
        1  gnomAD AF above --af-max 0.005
  ClinVar lists pathogenic at these set-aside sites. Check each by hand:
    chr17:59079879 T>C 0/1 TRIM37 splice_acceptor_variant AF=0.008868  (gnomAD AF above --af-max 0.005)
```

The two *TRIP13* alleles rank first. Their phase is unknown, so they are a possible compound
heterozygote until parental or read-backed phase puts them in trans. The *CEP57* carrier comes
second. The *TRIM37* allele, pathogenic in ClinVar but at 0.9% in Finnish gnomAD genomes, is set
aside by the frequency cut-off and named; an intronic variant is set aside by its consequence;
and a call that failed the caller's filter is skipped (`--keep-nonpass` reads it). Output from
Ensembl release 116.

Only variant sites (chromosome, position and alleles) are sent to the Ensembl REST API.
Genotypes, depths and sample names stay on your machine, and the copy-number checks run
offline. Check that your data-use terms allow sending variant sites before you run the gene
check on patient data.

The gene check needs GRCh38, the assembly the Ensembl REST service annotates, and stops on a
GRCh37 VCF; lift such a VCF over first, for example with Picard `LiftoverVcf`. Contigs may be
named with or without `chr`.

Population frequency comes from gnomAD through Ensembl VEP (gnomAD v4.1 exomes and genomes in
Ensembl release 116), never from `INFO/AF`. In GATK VCFs that field is a per-sample allele
fraction, and filtering on it can delete the causal alleles. The frequency is read under the
allele as VEP writes it, which for an indel drops the shared first base (`CA>C` is `A/-`), so
indels keep their gnomAD frequency. A variant with no gnomAD frequency counts as frequency 0.
A multiallelic record becomes one row per alternate allele, as `bcftools norm -m-` writes it.

Both homozygous and compound heterozygous models are scored, and a gene with a single rare
damaging heterozygote is listed as `single het only`. Two heterozygous variants that GATK
phased on the same reads (the same PID) are labelled by their PGT: `compound het, trans` if
they sit on different copies, `alleles in cis` if they sit on the same one, which scores like
a single het. The two alleles of a `1/2` genotype are trans. Without phase information the
label stays `possible compound het`.

Nothing leaves the ranking silently. The triage counts every variant it does not rank, by reason,
and names any set-aside variant at a site ClinVar lists as pathogenic. An allele just above
`--af-max` shows up there instead of disappearing. Every variant stays in `panel_annotated.tsv`.

**A single truncating variant in a Tier 1 gene is not a negative result.** In some families with
*BUB1B*-related disease the second allele is a non-coding variant about 44 kb upstream of the
gene, outside the panel's 5 kb padding (Matsuura et al. 2006; Ochiai et al. 2014). Look beyond
the panel before calling such a case unsolved.

The study extracted the panel's records with bcftools, and `--input` still reads that output.
`--vcf` writes the same rows (checked in `tests/test_vcf_input.py`):

```bash
SITE='%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t%QUAL'
GENO='[\t%GT\t%AD\t%DP\t%GQ\t%PGT\t%PID]\n'
bcftools query -s SAMPLE -R mva_panel.GRCh38.chr.bed -f "$SITE$GENO" sample.vcf.gz > variants.tsv
python scripts/annotate_and_triage.py --input variants.tsv --bed mva_panel.GRCh38.chr.bed
```

With bcftools, use `mva_panel.GRCh38.nochr.bed` if your VCF names chromosomes without `chr`, and
for a VCF without PGT and PID put `.` in their place: `GENO='[\t%GT\t%AD\t%DP\t%GQ\t.\t.]\n'`.

## 5. See what an ad-hoc filter script loses (about 20 seconds, no data)

```bash
python benchmarks/filter_check.py
```

This takes every ClinVar pathogenic or likely pathogenic allele in the panel genes (Ensembl
release 116, frozen in `benchmarks/`), builds synthetic homozygous and compound heterozygous
genotypes from them, and runs the unmodified triage on each: once as released, and once with one
filter step of the kind written in quick `bcftools` or pandas scripts added before it. For the
seven Tier 1 genes:

| step added before the triage | alleles kept | compound hets kept |
|---|---|---|
| none (panel as released) | 65 of 65 | 872 of 872 |
| 1% frequency filter written `drop AF >= 0.01` | 65 | 872 |
| the same filter written `keep AF < 0.01` | 41 (63%) | 294 (34%) |
| the same filter on GATK's `INFO/AF` | 0 | 0 |
| loss-of-function consequences only | 58 (89%) | 785 (90%) |
| homozygous genotypes only | 65 | 0 |

37% of these alleles have no gnomAD frequency in the VEP output. In `bcftools view -i` and in
pandas, `AF < 0.01` compares false on a missing value, so the inclusion form drops all of them
without a warning. Established prioritisation tools do not make this error: Exomiser fails a
variant only when a recorded frequency exceeds the cut-off, and slivar gives an allele absent
from gnomAD the value −1. The risk is in hand-written filters. `--refresh` rebuilds the
snapshot from the current Ensembl release. Expected output: `results/filter_check.txt`.

## Adapt it

**Other genes.** Write one gene per line, followed by its tier (1, 2 or 3) if it should get the
tier bonus, and build a panel from that file:

```bash
python scripts/make_panel_bed.py --genes my_genes.txt --build GRCh38 --out my_panel
python scripts/annotate_and_triage.py --vcf sample.vcf.gz --bed my_panel.GRCh38.chr.bed
```

The triage takes its gene list and tiers from the BED's name column (`GENE|T1`), so the regions
it reads and the genes it ranks always match. `--pad` sets the flank around each gene (default
5 kb).

**Cut-offs of the gene check.** `--af-max` sets the highest gnomAD frequency that counts as rare
(default 0.005, for a severe recessive disorder; try 0.02 if nothing ranks), and
`--keep-nonpass` keeps calls that failed the caller's filter. The ranking scores (homozygous
100, compound heterozygous 80, single heterozygote 20, with bonuses for a truncating allele and
for the tier) are in `scripts/annotate_and_triage.py`.

**Thresholds of the copy-number checks.** They are constants at the top of the scripts:
`TAIL_UP` (1.3), `DEPTH_FLAT` (0.95 to 1.05) and `MIN_HET` (100) in `scripts/aneu.py`, and the
10 Mb bin (`BIN`) in both scanners. Both read biallelic PASS SNVs with GQ of at least 30, at
depths of 10 to 300 (`aneu.py`) or 20 to 200 (`loh_scan.py`). The benchmark asserts the
defaults, so run `python validate.py` after changing one: a check that fails shows what the
change does to inputs of known composition.

## What the benchmarks do

`validate.py` runs four tests on synthetic inputs, with the unmodified analysis code.

- **The benchmark** (`tests/test_discriminator.py`): six contigs of known composition: clean
  diploid, a 30% mosaic trisomy, mismapping with the same depth lift as the trisomy,
  hemizygous, a 30% mosaic monosomy, and diploid at half depth. Twelve assertions. Two of them
  fail if the test is secretly just reading depth, and one checks that lower depth alone moves
  the tails but not E[z²]. Expected output: `results/discriminator_validation.txt`.
- **The sweep** (`tests/test_sweep.py`): a gain, a loss and a copy-neutral LOH at clone
  fractions of 5, 10, 15, 20, 25 and 30%, ten replicates each, at 44x. Allele counts are
  beta-binomial with an overdispersion (0.003) that reproduces the real genome's median E[z²]
  of 1.19 and puts the high tail inside its observed range. It reports the detection floor.
  Expected output: `results/mosaic_sweep.txt`.
- **The edge cases** (`tests/test_edge_cases.py`): tiny inputs whose right answer is known by
  hand. Indel frequencies, multiallelic records and phase labels in the triage, with VEP
  replaced by fixed records so it runs offline; sites with z = 0 and the null E[z²] at even,
  odd and mixed depths; and the JSON outputs. 19 checks. Expected output:
  `results/edge_cases.txt`.
- **The VCF input** (`tests/test_vcf_input.py`): the gene check reading a VCF directly. Rows
  identical to `bcftools query` output, pinned for a trio VCF with missing values, phase fields,
  several filters and a multiallelic record; sample choice in all three scripts; contig names;
  the GRCh37 guard; the gene list from the BED; the demo genome end to end, offline; and that
  only variant sites reach Ensembl. 11 checks. Expected output: `results/vcf_input.txt`.

`benchmarks/filter_check.py` runs the gene-panel triage on synthetic genotypes built from public
ClinVar alleles, as in section 5. It fails if the triage loses a genotype it should rank, drops a
variant from its table, or leaves an allele it did not rank unnamed. Expected output:
`results/filter_check.txt`.

## Figures

```bash
python figures/fig1.py fig1                         # the workflow
python figures/fig2.py tests/synthetic.vcf.gz fig2  # synthetic benchmark (run validate.py first)
python figures/fig3.py fig3                         # filter check (run benchmarks/filter_check.py first)
```

## Paper to code

Everything in the preprint that does not need the child's genome is reproduced here. The
checks on the child's genome were run during the data access period with the scripts of the
original hackathon submission,
[github.com/Mat34ec/mva-hackathon-2026](https://github.com/Mat34ec/mva-hackathon-2026)
(called *hackathon repo* below); the data have since been deleted, as the access terms require.

| paper item | script | output or note |
|---|---|---|
| Fig. 1 | `figures/fig1.py` | the workflow diagram |
| Fig. 2 | `figures/fig2.py` | four of the six benchmark contigs |
| Fig. 3 | `figures/fig3.py` | from `results/filter_check.txt` |
| Table 1 | `scripts/make_panel_bed.py` (`python validate.py --panel`) | panel BED files with Ensembl IDs, assembly and date |
| Supplementary Table 1 | `tests/test_discriminator.py` | `results/discriminator_validation.txt` |
| Supplementary Table 2 | `tests/test_sweep.py` | `results/mosaic_sweep.txt` |
| Supplementary Table 3 | `benchmarks/filter_check.py` | `results/filter_check.txt` |
| Methods, null value of E[z²] | `tests/test_edge_cases.py` | `results/edge_cases.txt` |
| Results on the child's genome: copy number and LOH | hackathon repo `scripts/aneu.py`, `scripts/loh_scan.py` | same statistics as `scripts/` here |
| Table 2, AVI decomposition | hackathon repo `scripts/atlas_decompose.py` | needs an AlphaGenome API key |
| Table 2, splicing (AlphaGenome) | hackathon repo `scripts/score_bub1b_alphagenome.py`, `scripts/score_controls_alphagenome.py` | needs an AlphaGenome API key |
| Table 2, splicing (SpliceAI) | not saved as a script | SpliceAI v1.3.1; set-up in the hackathon repo README |
| Table 2, saturation scoring | hackathon repo `scripts/atlas_percentile.py`, `scripts/atlas_context_scan.py`, `scripts/check_context_hits.py` | needs an AlphaGenome API key |
| Table 2, runs of homozygosity | not saved as a script | |
| Table 2, depth and heterozygosity | hackathon repo `scripts/panel_cnv_pgx.py` | per-gene depth from called sites in the VCF |
| Table 2, codon check | public sequence, no script needed | the reference codon, read from GRCh38 through the Ensembl REST sequence endpoint |

## Limits

- The benchmark and the sweep are synthetic. They do not model GC bias, reference bias, or two
  mechanisms in one bin. The sweep's dispersion is matched to one 44x genome; at lower depth or
  higher dispersion the floor rises.
- The flag thresholds come from the benchmark. Check them against your own data.
- The filter check uses ClinVar as Ensembl imports it, without a review-status filter. Its
  genotypes are every pair of alleles within a gene: a stress test, not a model of which occur.
- Per-gene depth from a VCF describes called sites only. A homozygous deletion leaves no calls,
  so look at the alignments for that.
- The next step is validation on MVA genomes with a matching karyotype. Results from such a
  genome, positive or negative, are welcome as an issue.

## Questions and feedback

Open an issue for questions, bugs or results. Please never post patient data in an issue.

## Where this comes from

This is the clean, minimal release of the method in the preprint. It grew out of an MVA
Hackathon 2026 submission, whose repository holds the original code:
[github.com/Mat34ec/mva-hackathon-2026](https://github.com/Mat34ec/mva-hackathon-2026).
The hackathon dataset is cited under References.

**No patient data is in this repository.**

This work was made possible through the Hackathon, organized by Sage Bionetworks in partnership
with the MVA Society, Hugging Face, and BEACON (The Benchmarking, Evaluation, and Assessment
Consortium for Science), with prize sponsorship from AWS and Anthropic. We are deeply grateful to
the child and their family who generously contributed their data and their story to advance
research into this rare disease. We acknowledge their trust in making this Hackathon possible.

## Cite

Cite the preprint (DOI to be added) and, for the code, the release you used, archived at Zenodo.
[doi:10.5281/zenodo.25147366](https://doi.org/10.5281/zenodo.25147366) cites all versions and
resolves to the latest; each release has its own DOI on that page. The preprint used version
1.1.0, [doi:10.5281/zenodo.25148531](https://doi.org/10.5281/zenodo.25148531). `CITATION.cff`
holds the citation.

## References

- Andreoletti G et al. Rare Disease, Real Kid. The 2026 MVA Hackathon. Synapse, 2026.
  doi:10.7303/syn76251147 (the hackathon dataset; controlled access)
- Matsuura S et al. Monoallelic *BUB1B* mutations and defective mitotic-spindle checkpoint in
  seven families with premature chromatid separation (PCS) syndrome. *Am J Med Genet A*
  2006;140:358–367. doi:10.1002/ajmg.a.31069
- Ochiai H et al. TALEN-mediated single-base-pair editing identification of an intergenic
  mutation upstream of *BUB1B* as causative of PCS (MVA) syndrome. *Proc Natl Acad Sci USA*
  2014;111:1461–1466. doi:10.1073/pnas.1317008111
- Pedersen BS et al. Effective variant filtering and expected candidate variant yield in studies
  of rare human disease (slivar). *NPJ Genom Med* 2021;6:60. doi:10.1038/s41525-021-00227-3
- Smedley D et al. Next-generation diagnostics and disease-gene discovery with the Exomiser.
  *Nat Protoc* 2015;10:2004–2015. doi:10.1038/nprot.2015.124

## Licence

Code: MIT (`LICENSE`). Text, figures and the frozen ClinVar snapshot in `benchmarks/`:
CC BY 4.0 (`LICENSE-CC-BY-4.0`); the records in the snapshot come from ClinVar and gnomAD
through Ensembl, under their own terms. The hackathon submission this grew from stays under
CC BY 4.0, as the hackathon rules require of submissions.
