# MC-HYD: a curated hydrogenase database and annotation toolkit

[![forthebadge](https://forthebadge.com/images/badges/made-with-python.svg)](https://forthebadge.com)
[![forthebadge](https://forthebadge.com/images/badges/powered-by-coffee.svg)](https://forthebadge.com)
[![forthebadge](https://forthebadge.com/images/badges/built-with-science.svg)](https://forthebadge.com)
[![forthebadge](https://forthebadge.com/images/badges/60-percent-of-the-time-works-every-time.svg)](https://forthebadge.com)

[![giovannellilab](https://img.shields.io/badge/BY-Giovannelli_Lab-blue)](https://www.donatogiovannelli.com)
[![funded-by-erc](https://img.shields.io/badge/Funded%20by-ERC-ff6400.svg)](https://erc.europa.eu/homepage)
[![project-coevolve](https://img.shields.io/badge/Project-ERC%20CoEvolve-000fa9.svg)](https://www.coevolve.eu/)
![Django badge](https://img.shields.io/badge/My%20dog%20Django%20was-not%20helpful%20for%20this%20project-yellow)

MC-HYD is the Giovannelli Lab's curated, versioned resource for the consistent identification and functional classification of hydrogenases across genomes, metagenome-assembled genomes (MAGs), and metagenomic sequencing reads.

Database release **20261025** contains:

- **7,134 curated hydrogenase catalytic-subunit proteins**
- **39 subgroup-specific hidden Markov models (HMMs)**
- **7,148 normalized protein segments indexed for Kaiju**

The difference between protein and segment counts is intentional: sequence normalization can produce multiple indexed segments per protein.

MC-HYD provides two independent annotation workflows:

- `mc_hyd_annotate.py`: HMMER-based annotation of protein sequences, including predicted proteomes from genomes and MAGs.
- `mc_hyd_reads.py`: KaijuX-based annotation and abundance profiling directly from paired-end metagenomic sequencing reads, without requiring assembly or gene prediction.

Both workflows identify hydrogenases belonging to the three major families and assign them to functional subgroups.

| Family | Subgroups | HMMs |
|---|---|---:|
| [NiFe] | 1a–1l, 2a–2e, 3a–3d, 4a–4i | 30 |
| [FeFe] | A1–A4, B, C1–C3 | 8 |
| [Fe] | Fe | 1 |
| **Total** | | **39** |

Assignments describe hydrogenase functional subgroups, not organism taxonomy.

## Table of contents

- [Installation](#installation)
- [Genome and MAG annotation](#genome-and-mag-annotation)
- [Metagenomic read annotation](#metagenomic-read-annotation)
- [Validation and limitations](#validation-and-limitations)
- [Running and troubleshooting](#running-and-troubleshooting)
- [Repository contents](#repository-contents)
- [Provenance and citation](#provenance-and-citation)
- [Licenses](#licenses)

## Installation

Clone the repository:

```bash
git clone https://github.com/giovannellilab/MC_HYD.git
cd MC_HYD
```

Both Python scripts use only Python's standard library and require Python 3.8 or later. No additional Python packages are needed.

The two annotation workflows are independent. Install HMMER for protein annotation, Kaiju for metagenomic read annotation, or both if needed.

### Protein annotation: HMMER 3

On Ubuntu/Debian:

```bash
sudo apt update
sudo apt install python3 hmmer
```

Alternatively, using Conda/Bioconda:

```bash
conda create -n mc-hyd-hmm -c conda-forge -c bioconda python=3.11 hmmer
conda activate mc-hyd-hmm
```

Verify the installation:

```bash
command -v hmmscan
command -v hmmpress
hmmscan -h
```

See the [official HMMER website](https://www.hmmer.org/), [installation instructions](https://www.hmmer.org/install.html), and [documentation](https://www.hmmer.org/documentation.html).

### Read annotation: Kaiju

Using Conda/Bioconda:

```bash
conda create -n mc-hyd-reads -c conda-forge -c bioconda python=3.11 kaiju=1.10.3
conda activate mc-hyd-reads
```

Verify the installation:

```bash
command -v kaijux
kaijux -h
```

MC-HYD requires **`kaijux`**, not the conventional `kaiju` taxonomy classification command.

Kaiju 1.10.3 is the recommended version. The [Bioconda build recipe](https://github.com/bioconda/bioconda-recipes/blob/master/recipes/kaiju/build.sh) installs the `kaiju*` executables, including `kaijux`.

For source installation and additional information, see the [official Kaiju repository](https://github.com/bioinformatics-centre/kaiju).

The hydrogenase-specific FM-index and reference-to-subgroup mapping are included in this repository. No taxonomy dumps, additional database downloads, or database construction are required.

## Genome and MAG annotation

The `mc_hyd_annotate.py` script identifies and classifies hydrogenases in amino-acid FASTA files using the bundled library of 39 subgroup-specific HMMs.

The input can be a predicted proteome from an isolate genome, a metagenome-assembled genome (MAG), a single-amplified genome (SAG), or any collection of protein sequences.

### Usage

```bash
python mc_hyd_annotate.py proteins.faa -o results/MAG_001 --threads 8
```

### Command-line arguments

| Argument | Description |
|---|---|
| `proteins` | Input amino-acid FASTA file |
| `-o`, `--output` | Output directory |
| `--threads` | Number of HMMER worker threads (default: 1) |
| `-h`, `--help` | Display command-line help |

The output directory must not already exist.

### Annotating multiple MAGs

Each invocation processes one protein FASTA file. Multiple MAGs can be annotated independently using a shell loop:

```bash
for faa in MAGs/*.faa; do
    name=$(basename "$faa" .faa)

    python mc_hyd_annotate.py "$faa" \
        -o "results/$name" \
        --threads 8
done
```

On HPC systems, independent MAGs can also be distributed across jobs or job arrays.

### Input requirements

Input sequences must be in amino-acid FASTA format, with nonempty sequences and unique identifiers.

The first whitespace-delimited token after `>` is used as the protein identifier. Original identifiers are preserved, but additional FASTA header descriptions are not included in the output.

Selenocysteine (`U`) is converted to cysteine (`C`) in a temporary query FASTA, consistent with the bundled HMM library. The original input file is not modified.

### Annotation procedure

The script:

1. Validates and normalizes the input protein sequences.
2. Prepares the HMMER binary indexes using `hmmpress` if they are missing or outdated.
3. Searches the protein sequences against the MC-HYD HMM library using `hmmscan`.
4. Retains hits meeting the group-specific minimum full-sequence bit score.
5. Assigns each accepted protein to its highest-scoring hydrogenase subgroup.
6. Generates protein-level annotations and subgroup-level counts.

The following full-sequence bit-score thresholds are applied during post-processing:

| Hydrogenase group | Minimum bitscore |
|---|---:|
| [Fe] | 400 |
| [FeFe] | 400 |
| [NiFe] groups 1–3 | 360 |
| [NiFe] group 4 except 4f | 360 |
| [NiFe] 4f | 390 |

Each protein is assigned to the highest-scoring model among hits passing their respective thresholds. The lower [NiFe] thresholds improve recovery of divergent sequences, with a stricter 4f exception motivated by interference from EhrL homologs.

Domain scores are not used for classification. The reported E-value is the full-sequence E-value. Equal-score ties retain the first hit encountered in the HMMER output.

No additional score normalization or sequence filtering is applied.

Each accepted protein contributes exactly once to the final hydrogenase summary.

### HMM indexing

The HMM library directory must be writable when the binary indexes are first generated.

If multiple annotation jobs will be launched simultaneously against the same installation, prepare the indexes once before launching the jobs:

```bash
hmmpress -f hmm/MC_HYD_DB_HMM_20261025.hmm
```

### Output files

| File | Description |
|---|---|
| `hydrogenases.tsv` | Protein-level hydrogenase annotations |
| `hydrogenase_summary.tsv` | Hydrogenase counts by family and subgroup |
| `hmmscan.tbl` | Original HMMER tabular output |
| `hmmscan.filtered.tbl` | All hits passing their group-specific thresholds |
| `hmm_thresholds.tsv` | Minimum full-sequence bit scores applied during the run |
| `hmmscan.log` | HMMER report and diagnostics |

The `hydrogenases.tsv` file contains:

| Column | Description |
|---|---|
| `protein_id` | Original protein identifier |
| `family` | Hydrogenase family |
| `subgroup` | Assigned hydrogenase subgroup |
| `bitscore` | Full-sequence HMMER bit score |
| `evalue` | Full-sequence HMMER E-value |

Example:

| protein_id | family | subgroup | bitscore | evalue |
|---|---|---|---:|---:|
| MAG_001_00452 | [NiFe] | 1a | 512.4 | 2.1e-154 |
| MAG_001_01283 | [NiFe] | 4i | 689.2 | 4.3e-208 |
| MAG_001_01842 | [FeFe] | A1 | 478.6 | 7.8e-144 |

The `hydrogenase_summary.tsv` file contains:

| family | subgroup | count |
|---|---|---:|
| [NiFe] | 1a | 1 |
| [NiFe] | 4i | 1 |
| [FeFe] | A1 | 1 |

Example values are illustrative.

Only detected subgroups are included in the per-proteome summary.

A protein absent from the predictions has no accepted hit under the applicable group-specific threshold. This does not establish biological absence of hydrogenases in an incomplete genome or proteome.

## Metagenomic read annotation

The `mc_hyd_reads.py` script identifies hydrogenase-associated sequences directly from paired-end metagenomic reads using KaijuX and the MC-HYD protein FM-index.

The workflow does not require metagenome assembly, gene prediction, or genome binning. It produces both raw and sequencing-depth-normalized hydrogenase abundance profiles for individual samples and collections of samples.

The implementation is designed for large metagenomic datasets and HPC environments, minimizing Python processing, memory usage, and disk I/O.

### Input requirements

The script accepts quality-controlled, gzip-compressed, paired-end FASTQ files (`.fastq.gz`).

Reads should have already been processed using a quality-control tool such as fastp or Trimmomatic. The script does not perform adapter trimming, quality filtering, host-read removal, or other preprocessing.

Each sample must have exactly one R1/R2 file pair within its own directory.

The two filenames must be identical apart from the `R1` and `R2` mate identifiers. Examples of supported filenames include:

```text
sample_R1.fastq.gz
sample_R2.fastq.gz
```

```text
sample_R1_001.fastq.gz
sample_R2_001.fastq.gz
```

Paired FASTQ files must contain synchronized reads with matching identifiers and equal numbers of records. Read identifiers must be unique within each sample after KaijuX identifier parsing.

Conventional Illumina read identifiers and terminal `/1` and `/2` mate suffixes are supported. Avoid additional slash characters within read identifiers, as KaijuX may truncate them.

The script checks that the two mates contain the same number of reads based on KaijuX output. It does not independently verify every paired read identifier or perform an additional FASTQ validation pass.

Single-end reads, interleaved paired-end FASTQ files, uncompressed FASTQ files, and multiple R1/R2 pairs within the same sample directory are not supported by the current implementation.

### Annotating a single sample

Organize the input files as follows:

```text
sample_001/
├── sample_001_R1.fastq.gz
└── sample_001_R2.fastq.gz
```

Run:

```bash
python mc_hyd_reads.py /path/to/sample_001 \
    -o results \
    --threads 32
```

The sample name is automatically taken from the input directory name.

### Annotating multiple samples

Organize the samples in separate subdirectories under a common parent directory:

```text
metagenomes/
├── sample_001/
│   ├── sample_001_R1.fastq.gz
│   └── sample_001_R2.fastq.gz
├── sample_002/
│   ├── sample_002_R1.fastq.gz
│   └── sample_002_R2.fastq.gz
└── sample_003/
    ├── sample_003_R1.fastq.gz
    └── sample_003_R2.fastq.gz
```

Run:

```bash
python mc_hyd_reads.py /path/to/metagenomes \
    -o results \
    --threads 32
```

The script automatically discovers samples in the immediate subdirectories of the input directory, identifies their R1/R2 files, processes each sample sequentially, and generates combined hydrogenase abundance matrices.

If FASTQ files are present directly in the input directory, the directory is treated as a single sample.

### Command-line arguments

| Argument | Description |
|---|---|
| `input` | Sample directory or parent directory containing sample subdirectories |
| `-o`, `--output` | Output directory |
| `--threads` | Number of KaijuX worker threads |
| `-h`, `--help` | Display command-line help |

The output directory must not already exist.

If `--threads` is not specified, the script detects the available CPUs from the Slurm allocation, CPU affinity, or system CPU count, and reserves two CPUs for overhead, with a minimum of one KaijuX worker thread.

### Classification procedure

Each mate is searched independently against the hydrogenase-specific FM-index using KaijuX:

```bash
kaijux \
    -f kaiju/kaiju_hydrogenases_20261025.fmi \
    -i READS.fastq.gz \
    -a greedy \
    -e 3 \
    -z THREADS
```

The classification parameters are:

| Parameter | Value |
|---|---|
| Search mode | Greedy |
| Maximum substitutions | 3 |
| Minimum fragment length | 11 |
| Minimum greedy score | 65 |
| E-value cutoff | 0.01 |
| SEG low-complexity filtering | Enabled |

Parameters other than search mode, maximum substitutions, and thread count retain the Kaiju 1.10.3 defaults. Use the pinned Kaiju version to reproduce these settings.

The KaijuX search-stage minimum score is distinct from the MC-HYD post-processing confidence thresholds. HMMER bit-score thresholds do not apply to KaijuX.

Reference protein identifiers reported by KaijuX are mapped to hydrogenase families and subgroups using the bundled `protein_to_subgroup.tsv` file.

### Paired-end counting and ambiguous assignments

The counting unit is the **read pair**, rather than the individual sequencing read.

R1 and R2 are classified independently, rather than using Kaiju's native joint paired-end classification.

The candidate assignments for each read pair are the union of the hydrogenase subgroups supported by either mate. Confidence thresholds are subsequently applied to each pair/subgroup combination.

The following rules apply:

- If only one mate supports a hydrogenase subgroup, the pair contributes one count to that subgroup.
- If both mates support the same subgroup, the pair contributes one count to that subgroup.
- If multiple reference proteins from the same subgroup are reported, the pair still contributes only one count to that subgroup.
- If different subgroups are supported, the pair contributes one count to each supported subgroup.
- Ambiguous assignments are retained rather than resolved using an arbitrary tie-break.

For example:

| R1 assignment | R2 assignment | Final pair assignment |
|---|---|---|
| [NiFe] 1a | Unclassified | [NiFe] 1a |
| [NiFe] 1a | [NiFe] 1a | [NiFe] 1a |
| [NiFe] 1a | [NiFe] 1b | [NiFe] 1a and 1b |
| Unclassified | [FeFe] A1 | [FeFe] A1 |
| Unclassified | Unclassified | None |

Each candidate pair/subgroup combination generates one prediction row, including rejected candidates.

The reported score is the highest observed KaijuX score supporting that subgroup across the two mates. Only reference protein identifiers associated with the highest score for that subgroup are retained and deduplicated.

Because ambiguous read pairs can contribute to multiple subgroups, the sum of subgroup counts may exceed the total number of unique hydrogenase-positive read pairs.

### Score thresholds and confidence categories

MC-HYD applies the following confidence thresholds to the bundled reference FM-index:

| Hydrogenase group | Minimum score | Confirmed score |
|---|---:|---:|
| [Fe] | 80 | 100 |
| [NiFe] groups 1–3 | 80 | 100 |
| [NiFe] group 4 | 90 | 120 |
| [FeFe] | 120 | 200 |

- `confirmed`: score at or above the confirmed threshold.
- `unconfirmed`: score at or above the minimum threshold but below the confirmed threshold.
- `rejected`: score below the minimum threshold.

Confirmed and unconfirmed assignments constitute the combined retained abundance. Rejected candidates remain in the read-level table and per-sample summary, but are excluded from abundance matrices. Confidence is assigned separately to each supported subgroup. A pair may contribute to different confidence categories across subgroups; the sample-level summary counts each pair once at its highest confidence level. Applied thresholds are recorded per subgroup in `kaijux_thresholds.tsv`.

The HMM and KaijuX workflows remain independent. HMM confirmation is not required for read-based annotation.

### Abundance normalization

The script reports both raw read-pair counts and abundances normalized to the total number of input read pairs.

Normalized abundances are expressed as **read pairs per million input read pairs (RPM)**:

$$
\mathrm{RPM}_{g,s} =
\frac{N_{g,s}}{N_s} \times 10^6
$$

where:

- $N_{g,s}$ is the number of read pairs assigned to subgroup $g$ in sample $s$ for the relevant confidence category (confirmed plus unconfirmed for combined abundance).
- $N_s$ is the total number of quality-controlled read pairs analyzed for sample $s$.

For example, if 250 read pairs are assigned to a hydrogenase subgroup in a metagenome containing 50 million input read pairs:

$$
\mathrm{RPM} =
\frac{250}{50{,}000{,}000} \times 10^6 = 5
$$

Total read-pair counts are obtained directly from the streamed KaijuX output. No additional FASTQ parsing or read-counting step is required.

The denominator includes all input read pairs, including those without hydrogenase assignments. Normalization is therefore relative to total sequencing depth, not to the total number of hydrogenase-positive reads.

Despite the output column names `raw_reads` and `normalized_reads`, the counting unit in both cases is the read pair.

RPM normalization does not account for hydrogenase gene length, genome size, gene copy number, or differences in subgroup-specific detection efficiency. It provides a sequencing-depth-normalized measure of hydrogenase-associated read abundance, not absolute gene or cellular abundance.

### Output files

The output directory contains individual sample results and combined abundance matrices:

```text
results/
├── sample_001/
│   ├── R1.log
│   ├── R2.log
│   ├── hydrogenase_reads.tsv
│   └── hydrogenase_read_summary.tsv
├── sample_002/
│   ├── R1.log
│   ├── R2.log
│   ├── hydrogenase_reads.tsv
│   └── hydrogenase_read_summary.tsv
├── sample_003/
│   ├── R1.log
│   ├── R2.log
│   ├── hydrogenase_reads.tsv
│   └── hydrogenase_read_summary.tsv
├── kaijux_thresholds.tsv
├── hydrogenase_type_by_sample_raw.tsv
├── hydrogenase_type_by_sample_normalized.tsv
├── hydrogenase_type_by_sample_confirmed_raw.tsv
├── hydrogenase_type_by_sample_confirmed_normalized.tsv
├── hydrogenase_type_by_sample_unconfirmed_raw.tsv
├── hydrogenase_type_by_sample_unconfirmed_normalized.tsv
├── sample_summary.tsv
└── COMPLETED
```

#### Per-sample output

| File | Description |
|---|---|
| `hydrogenase_reads.tsv` | All candidate pair/subgroup assignments, including rejected candidates |
| `hydrogenase_read_summary.tsv` | Raw and RPM-normalized counts by subgroup and confidence |
| `R1.log` | KaijuX diagnostics for forward reads |
| `R2.log` | KaijuX diagnostics for reverse reads |

The `hydrogenase_reads.tsv` file contains:

| Column | Description |
|---|---|
| `read_id` | Read-pair identifier without terminal mate suffix |
| `family` | Hydrogenase family |
| `subgroup` | Supported hydrogenase subgroup |
| `score` | Highest KaijuX score supporting the subgroup |
| `protein_ids` | Comma-separated reference IDs supporting the highest subgroup score |
| `confidence` | `confirmed`, `unconfirmed` or `rejected` |

KaijuX scores are not equivalent to HMMER bit scores.

The `hydrogenase_read_summary.tsv` file contains:

| Column | Description |
|---|---|
| `family` | Hydrogenase family |
| `subgroup` | Hydrogenase subgroup |
| `raw_reads` | Combined confirmed and unconfirmed pair count |
| `normalized_reads` | Combined abundance in RPM |
| `confirmed_raw_reads` | Confirmed pair count |
| `confirmed_normalized_reads` | Confirmed RPM |
| `unconfirmed_raw_reads` | Unconfirmed pair count |
| `unconfirmed_normalized_reads` | Unconfirmed RPM |
| `rejected_raw_reads` | Rejected candidate pair count |
| `rejected_normalized_reads` | Rejected candidate RPM |

All 39 subgroups are included, including zero-count subgroups.

#### Combined abundance matrices

Six abundance matrices are generated: raw and RPM-normalized counts for combined, confirmed-only and unconfirmed-only assignments. The combined matrices include confirmed and unconfirmed assignments.

**`hydrogenase_type_by_sample_raw.tsv`**

Contains combined confirmed and unconfirmed read-pair counts for each subgroup and sample.

| family | subgroup | sample_001 | sample_002 | sample_003 |
|---|---|---:|---:|---:|
| [NiFe] | 1a | 250 | 130 | 0 |
| [NiFe] | 4i | 1200 | 450 | 870 |
| [FeFe] | A1 | 750 | 980 | 320 |
| [FeFe] | C3 | 50 | 0 | 90 |

**`hydrogenase_type_by_sample_normalized.tsv`**

Contains combined confirmed and unconfirmed RPM-normalized abundances for each subgroup and sample.

| family | subgroup | sample_001 | sample_002 | sample_003 |
|---|---|---:|---:|---:|
| [NiFe] | 1a | 5.000000 | 3.250000 | 0.000000 |
| [NiFe] | 4i | 24.000000 | 11.250000 | 14.500000 |
| [FeFe] | A1 | 15.000000 | 24.500000 | 5.333333 |
| [FeFe] | C3 | 1.000000 | 0.000000 | 1.500000 |

The four additional matrices have the same structure:

| File | Description |
|---|---|
| `hydrogenase_type_by_sample_confirmed_raw.tsv` | Confirmed raw counts |
| `hydrogenase_type_by_sample_confirmed_normalized.tsv` | Confirmed RPM |
| `hydrogenase_type_by_sample_unconfirmed_raw.tsv` | Unconfirmed raw counts |
| `hydrogenase_type_by_sample_unconfirmed_normalized.tsv` | Unconfirmed RPM |

All six matrices contain all 39 subgroups, including zeros for undetected subgroups, and have identical row and column ordering.

Normalized values are reported with six decimal places.

#### Sample summary

The `sample_summary.tsv` file reports total sequencing depth and overall hydrogenase detection for each sample.

| Column | Description |
|---|---|
| `sample` | Sample directory name |
| `read_pairs` | Total input read pairs |
| `hydrogenase_positive_pairs` | Unique pairs with at least one confirmed or unconfirmed assignment |
| `hydrogenase_positive_pairs_normalized` | Retained pairs in RPM |
| `confirmed_pairs` | Unique pairs with at least one confirmed assignment |
| `confirmed_pairs_normalized` | Confirmed pairs in RPM |
| `unconfirmed_pairs` | Unique pairs with unconfirmed assignments but no confirmed assignment |
| `unconfirmed_pairs_normalized` | Unconfirmed pairs in RPM |
| `rejected_pairs` | Unique candidate pairs with only rejected assignments |
| `rejected_pairs_normalized` | Rejected pairs in RPM |
| `unclassified_pairs` | Input pairs with no KaijuX candidate assignment |

The four pair-level categories are mutually exclusive and sum to the total input pair count. Hydrogenase-positive pairs are the sum of confirmed and unconfirmed pairs. Subgroup counts may exceed these unique-pair totals because a pair can support multiple subgroups.

All example values are illustrative.

### Computational performance

The read annotation workflow is designed to minimize computational overhead outside KaijuX.

- Compressed FASTQ files are passed directly to KaijuX.
- No preliminary FASTQ parsing or read counting is performed.
- KaijuX output is streamed directly into Python.
- Unclassified reads are counted and immediately discarded.
- Only KaijuX candidate assignments are retained in memory, including subsequently rejected candidates.
- Read-pair and subgroup deduplication are performed in memory.
- No temporary databases or intermediate classification tables are generated.
- Only final results and diagnostic logs are written to disk.

Samples are processed sequentially, and the read-level assignments for each sample are released from memory after its results have been written.

The Python memory requirement therefore scales primarily with the number of KaijuX candidate read pairs and their associated subgroup assignments within an individual sample, rather than with the total number of sequencing reads or samples.

The full unfiltered KaijuX classification output is not retained. The candidate table preserves the maximum score and corresponding references for each pair/subgroup combination, permitting future score-threshold recalibration without rerunning KaijuX.

### Running on HPC systems

The script supports automatic thread allocation under Slurm through the `SLURM_CPUS_PER_TASK` environment variable.

Example Slurm submission script:

```bash
#!/bin/bash

#SBATCH --job-name=MC_HYD
#SBATCH --cpus-per-task=32
#SBATCH --output=mc_hyd_%j.log

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate mc-hyd-reads

python /path/to/MC_HYD/mc_hyd_reads.py \
    /path/to/metagenomes \
    -o /path/to/results
```

In this example, the script automatically allocates 30 KaijuX worker threads.

Memory and wall-time requests should be adjusted according to the size and characteristics of the metagenomic datasets.

For large collections, individual samples or batches of samples can also be distributed across independent Slurm jobs or job arrays. Each independent run must use a separate output directory. Combined abundance matrices are generated for the samples processed within each invocation.

## Validation and limitations

### HMM-based protein annotation

The group-specific full-sequence bitscore thresholds are informed by internal and independent hydrogenase reference sequences, curated non-target homologs, and screening of complete microbial proteomes. The calibration panel includes 312,951 predicted proteins from 100 RefSeq assemblies. The more permissive [NiFe] thresholds accommodate divergent hydrogenases, while the stricter 4f cutoff limits interference from related non-target proteins.

Full-sequence score filtering can exclude fragmented hydrogenases, particularly in incomplete genomes or fragmented metagenomic assemblies.

### KaijuX-based read annotation

Read-classification calibration uses simulated reads from hydrogenase reference proteins, independent hydrogenases, curated confounders, reviewed UniProtKB/Swiss-Prot proteins, and microbial genomes. The Swiss-Prot screen comprises 2,988,588 simulated read pairs from 498,098 proteins.

The calibration identifies subgroup-dependent recruitment of non-target sequence fragments, particularly from regulatory and chemotaxis proteins for [FeFe] C2 and C3, complex I and formate dehydrogenase proteins for A3, and rubrerythrin and other oxidoreductases for A1. Consequently, MC-HYD applies more stringent read-score thresholds to [FeFe] than to [NiFe]. Group 4 [NiFe] hydrogenases also receive stricter thresholds than groups 1–3 because of their similarity to non-hydrogenase respiratory complex subunits.

Confidence categories reflect operational score thresholds for the bundled reference index, rather than calibrated probabilities of correct classification. Detection sensitivity and specificity vary among subgroups and depend on the abundance of related non-target proteins in the sampled community. Confirmed-only results provide a more conservative estimate; unconfirmed assignments are available separately for further investigation.

### Interpretation of hydrogenase abundance

The protein-based and read-based annotation workflows serve different purposes and have different detection characteristics.

HMM-based annotation identifies candidate hydrogenase catalytic-subunit proteins using subgroup-specific sequence models and group-specific full-sequence score thresholds.

KaijuX-based annotation identifies hydrogenase-associated sequence fragments directly from metagenomic reads and reports confirmed and unconfirmed assignments separately. Combined abundance includes both categories; confirmed-only abundance provides a more conservative sequence-based estimate.

Hydrogenase-associated read abundances can be affected by:

- Sequencing depth and read length.
- Hydrogenase gene length and copy number.
- Sequence divergence from reference proteins.
- Conserved regions shared among hydrogenases and related non-target proteins.
- Differences in subgroup-specific detection sensitivity and specificity.
- Ambiguous assignments to multiple hydrogenase subgroups.

Raw counts and RPM-normalized abundances should therefore be interpreted as operational measures of hydrogenase-associated sequence abundance.

Neither annotation workflow provides evidence of gene expression or enzymatic activity without additional supporting data.

## Running and troubleshooting

Both scripts resolve bundled reference files relative to their own location and can be executed from any working directory using an absolute path to the script.

Use `--help` to display the command-line interface:

```bash
python mc_hyd_annotate.py --help
python mc_hyd_reads.py --help
```

### Output directories

Each run requires a new output directory to prevent stale results from being mistaken for a successful analysis.

Parent directories are created automatically.

Failed runs return a nonzero exit status and may leave partially generated output files or logs for inspection. Use a new output directory when restarting a failed run.

### Successful completion

Both scripts report:

```text
MC-HYD annotation completed
```

The read annotation workflow additionally creates a zero-byte `COMPLETED` marker in the main output directory after all samples and combined abundance matrices have been successfully generated.

The absence of this marker indicates that the read annotation workflow did not reach successful completion.

### Samples with no hydrogenase assignments

Samples with no accepted hydrogenase assignments are retained in the results.

For protein annotation, the prediction and summary tables contain only their headers.

For read annotation:

- The read-level prediction table contains only its header if KaijuX reports no candidate hits; otherwise rejected candidates are retained.
- The individual sample summary includes all 39 subgroups, with zero retained counts and any rejected counts.
- All subgroup abundances are zero in the six abundance matrices.
- The sample summary reports the input read-pair count and zero hydrogenase-positive pairs.

Empty FASTQ inputs, in contrast, are treated as errors.

### Common errors

| Error | Possible cause or solution |
|---|---|
| `kaijux not found` | Install Kaiju and activate the appropriate environment |
| `hmmscan is not on PATH` | Install HMMER and activate the appropriate environment |
| `MC-HYD database files missing` | Verify that the complete repository has been cloned |
| `Expected exactly one R1/R2 FASTQ.gz pair` | Check mate filenames and sample directory structure |
| `R1/R2 read counts differ` | Check upstream read pairing and quality-control output |
| `Unknown reference` | Ensure that the Kaiju index and reference mapping originate from the same database release |
| `Duplicate reference ID` | Check the integrity of the reference-to-subgroup mapping file |
| `Output folder already exists` | Specify a new output directory |
| `KaijuX failed` | Inspect the corresponding `R1.log` or `R2.log` file |

## Repository contents

```text
MC_HYD/
├── README.md
├── LICENSE
├── LICENSE-DATA.md
├── .gitignore
├── mc_hyd_annotate.py
├── mc_hyd_reads.py
├── database/
│   └── MC_HYD_DB_20261025.fasta
├── hmm/
│   └── MC_HYD_DB_HMM_20261025.hmm
└── kaiju/
    ├── kaiju_hydrogenases_20261025.fmi
    └── protein_to_subgroup.tsv
```

| Resource | Description |
|---|---|
| `MC_HYD_DB_20261025.fasta` | Curated hydrogenase reference protein sequences |
| `MC_HYD_DB_HMM_20261025.hmm` | Library of 39 subgroup-specific HMMs |
| `kaiju_hydrogenases_20261025.fmi` | Hydrogenase-specific Kaiju FM-index |
| `protein_to_subgroup.tsv` | Mapping of indexed reference identifiers to hydrogenase families and subgroups |
| `mc_hyd_annotate.py` | Protein annotation workflow |
| `mc_hyd_reads.py` | Metagenomic read annotation and abundance profiling workflow |

All four reference assets are tracked directly in Git.

Generated HMMER indexes, annotation results, software environments, and development notebooks are not release assets.

## Provenance and citation

MC-HYD builds on the original HydDB classification framework, with additional sequences from NCBI RefSeq/NR and other publicly available sources.

Original reference accessions and source annotations are retained in the reference FASTA.

The MC-HYD database and validation manuscript is **in preparation**.

Please cite MC-HYD by repository URL and database release, together with the relevant foundational resources:

- Søndergaard, D., Pedersen, C. N. S., & Greening, C. (2016). HydDB: A web tool for hydrogenase classification and analysis. *Scientific Reports*, 6, 34212. https://doi.org/10.1038/srep34212
- Eddy, S. R. (2011). Accelerated Profile HMM Searches. *PLoS Computational Biology*, 7(10), e1002195. https://doi.org/10.1371/journal.pcbi.1002195
- Menzel, P., Ng, K. L., & Krogh, A. (2016). Fast and sensitive taxonomic classification for metagenomics with Kaiju. *Nature Communications*, 7, 11257. https://doi.org/10.1038/ncomms11257

### Reporting MC-HYD in publications

Report the MC-HYD database release, repository version or commit, annotation method, external tool version, and relevant classification parameters.

Example for genome and MAG annotation:

> Hydrogenases were identified and classified using the MC-HYD database (release 20261025; https://github.com/giovannellilab/MC_HYD) and HMMER hmmscan. Protein sequences were searched against a library of 39 subgroup-specific hidden Markov models, retaining the highest-scoring passing subgroup assignment per protein. Minimum full-sequence bit scores were 400 for [Fe] and [FeFe], 360 for [NiFe] groups 1–3 and group 4 excluding 4f, and 390 for [NiFe] 4f.

Example for metagenomic read annotation:

> Hydrogenase-associated metagenomic reads were identified using the MC-HYD database (release 20261025; https://github.com/giovannellilab/MC_HYD) and KaijuX in greedy mode, allowing up to three substitutions (`-a greedy -e 3`). Quality-controlled paired-end reads were classified independently, and hydrogenase subgroup assignments were combined across mates. Each read pair contributed at most one count per subgroup, retaining ambiguous assignments to multiple subgroups. Minimum/confirmed KaijuX scores were 80/100 for [Fe] and [NiFe] groups 1–3, 90/120 for [NiFe] group 4, and 120/200 for [FeFe]. Confirmed and unconfirmed counts were reported separately and in combination; rejected candidates were excluded from abundance estimates. Hydrogenase-associated read abundances were normalized to the total number of quality-controlled read pairs and expressed as read pairs per million input read pairs (RPM).

## Licenses

Original Python scripts are distributed under the **MIT License** in [LICENSE](LICENSE).

Original MC-HYD curation, annotations, organization, and derived models are licensed under **Creative Commons Attribution 4.0 International (CC BY 4.0)**, to the extent applicable. The standard text and scope are provided in [LICENSE-DATA.md](LICENSE-DATA.md).

Attribute MC-HYD and the relevant upstream sources when using or redistributing these resources.

Individual amino-acid sequences remain subject to applicable upstream rights. MC-HYD does not claim exclusive ownership of these sequences.

HMMER and Kaiju are separately licensed third-party software, installed by the user and not bundled with this repository.
