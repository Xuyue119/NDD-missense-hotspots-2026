# NDD Missense Hotspot Analysis

This repository contains analysis scripts and derived datasets associated
with the study *Large-scale mapping of de novo missense hotspots identifies
candidate genes for neurodevelopmental disorders*.

The repository provides workflows for missense variant clustering,
mutation-rate estimation, single-cell RNA sequencing analysis, protein
structural characterization, and figure generation.

## 1. Missense variant clustering

### 1.1 Denovonear

Denovonear was used to assess variant clustering along coding sequences
and within three-dimensional protein structures.

Software: https://github.com/jeremymcrae/denovonear

Required reference files:

- GENCODE v38 gene annotation
- GRCh38.p13 reference genome
- AlphaFold Protein Structure Database human proteome, version 6

```bash
GTF="ref/gencode.v38.annotation.gtf"
FASTA="ref/GRCh38.p13.genome.fa"
STRUCTURES="ref/UP000005640_9606_HUMAN_v6.tar"
```

#### Sequence-based clustering

```bash
denovonear cluster \
    --in grch38.dnms.txt \
    --gencode "$GTF" \
    --fasta "$FASTA" \
    --out output/denovonear_sequence.txt \
    --genome-build grch38
```

#### Structure-based clustering

```bash
denovonear cluster-structure \
    --in grch38.dnms.txt \
    --structures "$STRUCTURES" \
    --gencode "$GTF" \
    --fasta "$FASTA" \
    --out output/denovonear_structure.txt \
    --genome-build grch38
```

### 1.2 3D-CLUMP

3D-CLUMP was used to assess spatial clustering relative to population
reference variants from TOPMed and gnomAD.

Software: https://github.com/TNTurnerLab/3D-CLUMP

The following command documents the modified 3D-CLUMP implementation
used in this study.

```bash
python 3D-CLUMP.modified.py \
    -f inputfile \
    -p protein_lengths \
    -s structurepath \
    -m 5 \
    -t \
    -z 100000
```

Analyses were performed separately for TOPMed and gnomAD using the
corresponding reference datasets and coverage-matched inputs.

The clustering commands require appropriately formatted cohort-specific
variant and reference files.

### 1.3 Hotspot gene classification

The Benjamini-Hochberg procedure was applied separately within each
of the four clustering analyses using an FDR threshold of 5%.

Genes with significant missense clustering in at least one analysis
were retained after negative-control filtering.

The stringent gene set comprised 115 genes with evaluable results
from at least one Denovonear analysis and at least one 3D-CLUMP analysis.

| Class | Clustering support | Number of genes |
| I | Both-supported | 44 |
| II | Denovonear-supported | 23 |
| III | 3D-CLUMP-supported | 48 |

## 2. Mutation-rate estimation

### 2.1 Gene-level mutation probabilities

Gene-specific missense mutation probabilities were estimated using
the sequence-context-dependent mutation model implemented in
Denovonear.

Required files:

- `ref/gencode.v38.annotation.gtf`
- `ref/GRCh38.p13.genome.fa`
- `ref/GRCh38.p13.genome.fa.fai`
- `data/genes_115_denovonear.tsv`

Run:

```bash
bash analysis/rate.sh
```

Output:

```text
output/denovonear_transcript_rates_115.tsv
```

### 2.2 Expected dnMIS counts

Gene-specific haploid missense mutation probabilities were converted
to expected de novo missense variant counts using the number of eligible
individuals in each cohort and diagnostic group.

The analysis included 62,378 NDD probands and 12,140 unaffected siblings.
The X-linked gene CLCN4 was excluded, leaving 114 autosomal hotspot genes.

For an autosomal gene with haploid missense mutation probability `mu`
and `N` eligible individuals, the expected count was calculated as:

```text
Expected = 2 × N × mu
```

Expected counts were summed across genes and cohorts before calculating
observed-to-expected ratios.

```text
O/E = sum(Observed) / sum(Expected)
```

The following R example illustrates the calculation from log10-scale
mutation probabilities when all autosomal genes have the same number
of eligible individuals.

```r
rates <- read.delim(
  "output/denovonear_transcript_rates_115.tsv",
  stringsAsFactors=FALSE
)

rates <- subset(rates, transcript_id != "CLCN4")

stopifnot(
  nrow(rates)==114,
  !anyDuplicated(rates$transcript_id)
)

mu <- 10^rates$missense_rate

expected_pro <- sum(2*62378*mu)
expected_sib <- sum(2*12140*mu)

print(expected_pro)
print(expected_sib)
```

The corresponding study results were:

| Group | Observed | Expected | O/E |
|---|---:|---:|---:|
| NDD probands | 1,243 | 306.270 | 4.059 |
| Unaffected siblings | 106 | 59.606 | 1.778 |

Two-sided one-sample exact Poisson tests were used to obtain
95% confidence intervals and P values.

```r
d <- read.csv("data/Figure4_forest.csv")

d <- subset(d,Panel=="B")

stopifnot(nrow(d)==8)

tests <- lapply(seq_len(nrow(d)),function(i){
  poisson.test(
    d$Observed[i],
    T=d$Expected[i],
    r=1,
    alternative="two.sided"
  )
})

d$OE <- d$Observed/d$Expected

d$Lower <- sapply(tests,function(x)x$conf.int[1])
d$Upper <- sapply(tests,function(x)x$conf.int[2])

d$P_raw <- sapply(tests,function(x)x$p.value)

d$P_adj <- p.adjust(d$P_raw,method="BH")

print(d[,c("Category","Group","Observed","Expected",
           "OE","Lower","Upper","P_raw","P_adj")])
```

Benjamini-Hochberg correction was applied across eight comparisons,
covering the overall gene set and three hotspot gene classes in both
diagnostic groups.

Gene-level observed and expected counts are provided in
`data/hotspot115_genes.csv`.

Summary statistics for Figure 4A and Figure 4B are provided in
`data/Figure4_forest.csv`.

### 2.3 Site-specific mutation probabilities

Site-specific missense mutation probabilities were estimated using
the Denovonear SiteRates implementation.

Required inputs:

- `data/genes_115_denovonear.tsv`
- `data/selected_transcripts_115.tsv`
- `data/observed_unique_SNVs_115.tsv`
- `output/denovonear_transcript_rates_115.tsv`

Run:

```bash
python analysis/siterate.py
```

Output:

```text
output/AllPossibleMissenseSNVs_115_GRCh38.tsv.gz
```

The resulting probabilities were used to evaluate sequence-context
and functional-site enrichment relative to mutation-rate-based
neutral expectations.

## 3. Protein structural characterization

The structural analysis scripts calculate 27 protein structural
descriptors from paired wild-type and mutant structures predicted
using ColabFold.

## 4. Figure generation

The following scripts generate individual figure panels using
the supplied datasets and analysis workflows.

| Script | Figure panels |
|---|---|
| `Figure2.R` | Figure 2B-E |
| `Figure3D.R` | Figure 3D |
| `Figure4.R` | Figure 4A-D and Figure S4B statistical analyses |
| `Figure5.R` | Figure 5B-D |
| `Figure5E.R` | Figure 5E |
| `Figure5F.R` | Figure 5F |
| `Figure6.R` | Figure 6B-D |
| `FigureS2.R` | Figure S2A-D |
| `FigureS4.R` | Figure S4A-D |
| `FigureS5.R` | Figure S5B-D |
| `FigureS5F.R` | Figure S5F |
| `FigureS5G.R` | Figure S5G |
| `FigureS6.R` | Figure S6C |

## 5. Data availability

Derived datasets supporting the analyses and figures are provided
in the `data/` directory.

Access to individual-level genomic and phenotypic data is subject
to the data-use requirements of the original cohorts.

Reference genomes, protein structure collections, and single-cell
expression resources are available from their original providers.

Further information on data sources and access procedures is provided
in the manuscript.
