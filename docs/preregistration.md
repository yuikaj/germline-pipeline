# Analysis plan, written before the depth experiment

This plan was committed before any accuracy result of the depth experiment was produced.
Later changes are listed at the end with their reason.

## Question

How do two germline variant callers lose accuracy as sequencing depth falls, which genomic
regions lose it first, and what does each caller cost in compute time and memory?

## What was already known when this was written

- Accuracy on the 200 kb test region (chr20:6,200,001-6,400,000) at about 10x, 20x and 32x,
  for both callers. These runs checked that the pipeline works.
- The number of GATK calls, but not their accuracy, at about 28x in chr20:30,000,001-33,000,000
  and chr20:45,000,001-47,000,000.
- hap.py, and later the whole pipeline, were run on the second region to measure time and to
  test the pipeline on full-size inputs. Their accuracy output was not looked at.

None of these results was used to choose a threshold, a depth or a seed.

## Data

| Item | Choice |
|---|---|
| Sample | HG002, one person |
| Reads | GIAB HiSeq 2500 2x148 bp, about 300x, extracted from the published chr20 BAM |
| Reference | GRCh38 no-alt analysis set, all contigs |
| Region called | chr20 |
| Primary truth set | GIAB v5.0q small variants |
| Second truth set | GIAB v4.2.1 |
| Region evaluated | the benchmark BED file of each truth set, with nothing else excluded |

Files, sizes and checksums are in `resources/data_manifest.tsv`.

## Design

- Target depths: 5, 10, 15, 20, 30 and 50x.
- Seeds: 1, 2, 3, 4 and 5 at each depth. This gives 30 read sets and, with two callers, 60 call sets.
- Read pairs are sampled before alignment with `samtools view --subsample`. The kept fraction is
  the target depth divided by 278, the full depth estimated from a one-in-ten sample (27.8x).
- With one seed, the reads of a lower depth are a subset of the reads of a higher depth.
- Reported depth is the mean depth measured by mosdepth over chr20 after duplicate marking.
- Every read set is aligned to the whole reference and gets duplicates marked. Both callers
  read the same BAM file.

## Callers

| Caller | Version | Settings |
|---|---|---|
| GATK HaplotypeCaller | 4.6.2.0 | defaults, single-sample mode |
| bcftools mpileup and call | 1.25 | defaults, `call -m -v` |

Base quality scores are not recalibrated. This keeps the input identical for both callers, but
GATK is then not run with all steps that its authors recommend.

## Filters

Every result is reported twice: for all calls, and for calls that pass these rules.
A rule whose annotation is missing does not fail a record. Sites with both SNP and indel
alleles use the indel rules.

| Caller | Type | A call fails if any of these is true |
|---|---|---|
| GATK | SNP | QD < 2, QUAL < 30, SOR > 3, FS > 60, MQ < 40, MQRankSum < -12.5, ReadPosRankSum < -8 |
| GATK | indel | QD < 2, QUAL < 30, FS > 200, ReadPosRankSum < -20 |
| bcftools | both | QUAL < 20, DP > 2 x mean depth of chr20 |

Sources, read on 2026-12-23:

- GATK: [generic hard-filter thresholds](https://gatk.broadinstitute.org/hc/en-us/articles/360035531112)
- bcftools: [variant calling guide](https://samtools.github.io/bcftools/howtos/variant-calling.html).
  It gives QUAL 20 as a simple example and names twice the average depth as a sign of problem regions.

The [samtools filtering guide](https://www.htslib.org/workflow/filter.html) has more detailed
rules. They are not used because their thresholds were derived from HG002, the sample evaluated here.

The two rule sets differ in strictness. A difference between filtered results is therefore a
difference between caller and rules together, not between callers alone.

## Measures

- Precision, recall and F1, separately for SNPs and indels. These are the primary measures.
- Calls are compared with the truth by rtg vcfeval 3.13. An allele found with the wrong genotype
  counts as an error.
- True positives, false positives and false negatives are counted from the annotated records, so
  that both callers have the same number of truth variants in the denominator of recall.
- Precision-recall curves use QUAL, which both callers write.

### Regions

GIAB stratifications v3.6: all difficult regions, tandem repeats and homopolymers, low
mappability, segmental duplications, and the complement of each. The comparison is run once on
the whole benchmark region, and the labelled records are then counted per stratum.

For each stratum, the loss at a depth is the recall at 50x minus the recall at that depth,
averaged over seeds. The region that degrades first is the one with the largest loss at 20x. The
same comparison is reported at every depth. Strata overlap, so they are not independent.

### Compute

Run time and peak memory come from the Nextflow trace. Time comparisons use a separate set of
runs, one task at a time with a fixed number of CPUs, on an otherwise idle machine. GATK runs as
an x86 program under Rosetta on an Apple processor and bcftools runs natively, so these times do
not show which caller is faster on a server.

## How results are summarized

- For each depth, caller, type and filter setting: the mean, minimum and maximum over five seeds.
- Callers are compared within each read set, as the difference in F1.
- A caller is described as better at a depth only if the difference has the same sign for all
  five seeds, both with and without filters. Otherwise the result is described as unclear.
- Conclusions are repeated with the v4.2.1 truth set. Any conclusion that changes is reported.
- No significance tests are made. Seeds measure the randomness of sampling reads from one
  library set. They do not measure variation between people, libraries or instruments.

## Checks

- hap.py 0.3.12 with its vcfeval engine is run on seed 1 at 30x for both callers. Differences from
  the pipeline's counts are explained.
- Ten false positives and ten false negatives per caller, drawn at random from seed 1 at 30x, are
  inspected by eye, as GIAB recommends for this truth set.
- A failed run is repeated with the same settings. Any run that still fails is reported as missing.

## Known limits

- One person and one chromosome do not represent the genome or the population.
- The reads come from a chr20 BAM file. Read pairs from chr20 that were first aligned elsewhere
  are missing, and some reads from other places are included. This matters most in regions that
  are hard to map.
- The instrument is about ten years older than current ones.
- The reads come from several libraries but are marked for duplicates as one, because the BAM
  file does not record the library.
- GIAB describes v5.0q as a draft that is still being developed.

## Changes after this plan was committed

### 2026-12-23: details of the stratified counts

Added after the depth experiment had finished and part of its overall results had been seen, but
before any count per stratum was made. The plan did not define these points:

- A record belongs to a stratum if any base of its REF allele overlaps it, and to the complement
  otherwise. The complement is computed this way instead of being read from the GIAB "notin" files,
  so that a stratum and its complement always add up to the total.
- "The region that degrades first" is chosen among the four named strata, separately for each
  caller, variant type and filter setting. Complements are shown for comparison only.

### 2026-12-23: calls whose REF alleles overlap

Added after all results had been seen. The hap.py check showed that the pipeline counts some
correct calls as errors. By default vcfeval does not accept calls whose REF alleles overlap, even
if the shared bases do not change. bcftools writes an indel in a repeat with the whole repeat in
REF, so a correct call next to it can be rejected. GATK calls are affected too. hap.py runs
vcfeval with `--ref-overlap`, which accepts them.

The primary results still use the settings of the original plan. All comparisons were repeated
with `--ref-overlap` for both truth sets, and any conclusion that changes is reported.

### 2026-12-23: load on the machine during the timing runs

Added after the timing runs. The plan required an idle machine, but macOS background services and a
few desktop programs kept running. The four busiest other programs were recorded once a minute.
Together they used 0.4 of 10 cores at the median and 1.3 cores or more in one sample out of ten.
Smaller programs are not counted. Two samples exceeded 4 cores, both during GATK at 10x. All runs are kept. The three runs of a caller on the
same reads differ by at most 9% (GATK at 10x), and by 5% or less at the other depths. Alignment was
timed once per depth, so its variation is not known.
