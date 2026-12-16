# Briareus - Bait-guided Read Identification and Assembly for REcovery of Uncharacterized Sequences): a protein-guided tool for gene recovery from taxonomically underrepresented sequencing datasets

**Mining target genes from raw NCBI SRA sequencing data via tBLASTn, and reference-guided assembly.**

Briareus is a bioinformatics pipeline for mining target-gene sequences (e.g., *ACE2*, *VP35*, *ANPEP*, *DPP4*) directly from raw sequencing data deposited in the NCBI Sequence Read Archive (SRA), using known homologous proteins ("baits") as search queries via tBLASTn. The pipeline recovers and assembles the sequences even when the gene was never deposited in GenBank for that taxon — making it especially useful for taxonomically underrepresented groups.

A full, detailed user manual (objective / input / output / exact commands / parameters for every script) is available in this repository:
- [`Manual_Briareus_EN.docx`](./Manual_Briareus_EN.docx) (English)
- [`Manual_Briareus_PT.docx`](./Manual_Briareus_PT.docx) (Português)

This README is a quick-start summary; see the manual for complete parameter references.

## Pipeline overview

```mermaid
flowchart TD
    S1["1. SRA list<br/>briareus_ncbi_genres_runinfo_v2.py"] --> S1a["1α. Manual filtering (optional)"]
    S1a --> S2["2. SRA sizes<br/>sra_sizes_to_csv.py"]
    S2 --> S3["3. Download (prefetch)<br/>sra_prefetch_only_email_live_fixed.py"]
    S3 --> S4["4. Size classification<br/>classify_missing_sras_by_size.py"]
    S4 --> S5orc["5. BRIAREUS Core — orchestrator<br/>bria_orchestrator.sh"]
    S5orc --> S5run["5b. tBLASTn by size class<br/>run_tblastn_multibait_{mini,medium,large,giant}.sh"]
    S5run --> S6a["6a. tBLASTn summary<br/>analyze_tblastn_multibait_corrected.py"]
    S5run --> S6b["6b. Coverage filter<br/>filter_by_coverage_multibait.py"]
    S6b --> S6b1["6b1. BioSample metadata<br/>RUNNING.sh"]
    S6b --> S6c["6c. Coverage plot<br/>plot_coverage_multibait_summary.py"]
    S6b1 --> S7a["7a. Prepare assembly folders<br/>STAGE_0_prepare_assembly_by_bait_v2.sh"]
    S6b --> S7a
    S7a --> S7b["7b. Guided assembly<br/>briareus_assemble_tblastn_guided_v2A.py"]
    S7b --> S7c["7c. Allelic refinement (IUPAC)<br/>briareus_refine_allelic_from_outputs.py"]
    S7c --> S7d["7d. Renaming + allelic variants<br/>briareus_single_site_possible_allelic_variants_v4_biosample.py"]
    S7d --> S7e["7e. Final aggregation + stats<br/>briareus_collect_fastas_stats_v2.py"]
```

| Stage | Name | What it does |
|---|---|---|
| 1 | SRA list | Discovers which SRA runs exist for the taxa of interest. |
| 1α | Manual filtering *(optional)* | Manually removes unwanted runs from the list. |
| 2 | SRA sizes | Estimates the total size in GB of the list, before downloading anything. |
| 3 | Download (fetch) | Downloads the `.sra` files. |
| 4 | Size classification | Separates the SRAs into mini/medium/large/giant. |
| 5 | BRIAREUS Core | Extracts FASTQ, runs tBLASTn, and recovers the hit reads for each bait. |
| 6 | Post-tBLASTn analyses | Summarizes hits, filters by coverage, resolves metadata, plots. |
| 7 | Guided assembly | Assembles a consensus per SRA/bait, refines heterozygosity, and organizes the final FASTAs. |

## Requirements

- Python 3, with the `requests` package
- [NCBI SRA Toolkit](https://github.com/ncbi/sra-tools) (`prefetch`, `fasterq-dump`) — stages 3 and 5
- [NCBI BLAST+](https://blast.ncbi.nlm.nih.gov/doc/blast-help/downloadblastdata.html) (`tblastn`, `makeblastdb`) — stage 5
- `bgzip` / `tabix` (htslib) — optional, used to compress/index the VCFs from stage 7
- A valid email address for NCBI E-utilities requests (and, optionally, an NCBI API key to raise the rate limit)
- Fast local disk (SSD) recommended for stage 5 processing; larger-capacity disk for storing raw `.sra` files

```bash
pip install requests
```

## Quick start

```bash
# 1. Discover SRA runs for your taxa of interest
python briareus_ncbi_genres_runinfo_v2.py -i taxa.list -o . --email you@example.com

# 2. Estimate total download size
python sra_sizes_to_csv.py --list taxa_SRAs.list --gib --email you@example.com -o sizes.csv

# 3. Download the .sra files
python sra_prefetch_only_email_live_fixed.py --list taxa_SRAs.list \
  -o ./reports_prefetch --sracache ./sracache --jobs 8 --email you@example.com

# 4. Classify by size (edit BASE_DIRS at the top of the script first)
python classify_missing_sras_by_size.py

# 5. Run BRIAREUS Core (tBLASTn mining) — edit paths at the top of each script first
./bria_orchestrator.sh
# if interrupted:
./bria_orchestrator_recovery_fixed.sh

# 6. Post-tBLASTn analyses (can run in parallel with stage 5)
python analyze_tblastn_multibait_corrected.py
python filter_by_coverage_multibait.py
./RUNNING.sh                               # BioSample metadata (6b1)
python plot_coverage_multibait_summary.py  # coverage plots (6c)

# 7. Reference-guided assembly, per bait
./STAGE_0_prepare_assembly_by_bait_v2.sh
./STAGE_1_assembly_RUN.sh
./STAGE_2_RUN_refine_allelic.sh
./STAGE_3_RUN_allelic_var_generation_with_RENAME.sh
./STAGE_4_RUN_gather_FASTAs_statistics.sh
```

Several scripts (stages 4, 5, 6a, 6b, 7a) take no command-line arguments: their configuration (paths, thresholds, parallelism) is set in variables at the top of the file itself and must be edited before running. This is called out in each script's section of the manual.

## Script inventory

| Stage | Script | Function |
|---|---|---|
| 1 | `briareus_ncbi_genres_runinfo_v2.py` | Queries NCBI E-utilities by taxon/keyword; builds raw + BioSample-enriched RunInfo and an Experiment/SRX-level summary. |
| 2 | `sra_sizes_to_csv.py` | For a list of runs, fetches RunInfo and outputs a Run→size_GB (or GiB) CSV with a total. |
| 3 | `sra_prefetch_only_email_live_fixed.py` | Downloads `.sra` via `prefetch`, expanding SRP/SRX/SRS to runs, in parallel with per-run logs. |
| 3 | `check_prefetch_3_lists.py` | Audits stage-3 downloads: cross-references the run list with prefetch logs and the `.sra` cache to list ready / failed / incomplete runs. |
| 4 | `classify_missing_sras_by_size.py` | Scans `.sra` files, estimates FASTQ size (×3 factor), classifies into MINI/MEDIUM/LARGE/GIANT. |
| 5 | `bria_orchestrator.sh` | Global orchestrator: cross-references the pending-work list with the four size lists and dispatches the per-class tBLASTn scripts. |
| 5 | `bria_orchestrator_recovery_fixed.sh` | Recovery variant: cleans up partial artifacts, seals NO_HITS cases, recalculates pending work, then resumes. |
| 5 | `run_tblastn_multibait_mini.sh` / `_medium.sh` / `_large.sh` / `_giant.sh` | Per size-class worker: copies `.sra` to SSD, extracts FASTQ, builds a BLAST DB, runs `tblastn` per bait, extracts hit reads, cleans up. |
| 6a | `analyze_tblastn_multibait_corrected.py` | Per-bait per-SRA hit summary and a global, bitscore-sorted hit summary. |
| 6b | `filter_by_coverage_multibait.py` | Computes bait-protein coverage per SRA/bait; classifies OK/LOW_COV/NO_HITS at a configurable threshold (default 70%). |
| 6b1 | `fetch_sra_metadata_full_retry.py` | Fetches full per-Run SRA metadata (BioSample, BioProject, platform, etc.) via `efetch`, with retries. |
| 6b1 | `fetch_biosample_details_retry_verbose.py` | Resolves detailed BioSample metadata (host, geo_loc_name, lat_lon, etc.) per run, with retries. |
| 6b1 | `briareus_build_names_and_biosample_tables.py` | Builds the final `names_versao1.csv`, `bio_ssample_infos.csv`, and `metagenomes_info.csv` tables. |
| 6b1 | `RUNNING.sh` | Chains the three scripts above in sequence. |
| 6c | `plot_coverage_multibait_summary.py` | Plots per-SRA/bait coverage along the bait length (line-by-line up to 250 hits, density summary above that). |
| 7a | `STAGE_0_prepare_assembly_by_bait_v2.sh` | Builds the per-bait local folder structure (one subfolder per SRA) with the files needed for assembly. |
| 7b | `briareus_assemble_tblastn_guided_v2A.py` | Core assembler: builds a tBLASTn-traceback-guided consensus (nucleotide + protein) at DP1/DP3/DP7 from a reference MSA and anchor CDS. |
| 7b | `STAGE_1_assembly_RUN.sh` | Loops the assembler over every SRA for a bait. |
| 7c | `briareus_refine_allelic_from_outputs.py` | Refines the majority consensus into IUPAC ambiguity codes only at sites with real, balanced heterozygosity support. |
| 7c | `STAGE_2_RUN_refine_allelic.sh` | Loops the allelic refiner over every SRA for a bait. |
| 7d | `briareus_single_site_possible_allelic_variants_v4_biosample.py` | Renames sequences (species/host/BioSample) and generates one isolated FASTA per plausible single-site allelic variant. |
| 7d | `STAGE_3_RUN_allelic_var_generation_with_RENAME.sh` | Loops the renamer/variant generator over every SRA for a bait. |
| 7e | `briareus_collect_fastas_stats_v2.py` | Aggregates all per-SRA FASTAs (base + allelic variants) per depth and produces summary statistics. |
| 7e | `STAGE_4_RUN_gather_FASTAs_statistics.sh` | Runs the final aggregation/statistics step for a bait. |

## Glossary

- **Bait** — reference protein sequence used as the tBLASTn query to recruit homologous reads for a gene of interest.
- **Run / SRA run** — basic unit of raw sequencing data in the NCBI SRA (`SRRxxxxxxx`, `ERRxxxxxxx`, `DRRxxxxxxx`).
- **DP (depth)** — minimum number of reads that must agree at a position for it to enter the consensus; the pipeline generates DP1, DP3, and DP7 by default.
- **"Major" consensus** — always uses the most frequent base observed at each position.
- **"IUPAC" consensus** — uses an ambiguity code at positions with real evidence of balanced heterozygosity.
- **Coverage** — fraction of the bait protein's length covered by tBLASTn hits for a given SRA.

## Known limitations

- Several scripts (stages 4, 5, 6a, 6b, 7a) take no command-line parameters; their configuration lives in variables at the top of the file and must be edited before each run.
- The stage-7 execution wrapper scripts reference the Python files by name, with no numeric prefix — confirm the file names in your environment match what is written inside each wrapper.
- Default numeric thresholds (size classes in stage 4, minimum coverage in stage 6b, allelic balance in stages 7c/7d) reflect defaults set in the code; adjust as your study requires, and always confirm current values directly in the script before running.

## Troubleshooting

| Situation | What to do |
|---|---|
| Download interrupted (stage 3) | Re-run the same command pointing `--list` to the generated `failed_runs.txt`; completed runs are not redone. |
| Processing interrupted in stage 5 | Use `bria_orchestrator_recovery_fixed.sh` instead of restarting from scratch. |
| Few/no SRAs pass the coverage filter (stage 6b) | Review `COVERAGE_MIN` — 70% may be too strict for divergent genes or low-depth runs. |
| NCBI rate-limit errors (HTTP 429 / empty responses) | Always provide `--email` (and, if possible, `--api-key`) on the stages that query NCBI. |

## Citation

If you use Briareus, please cite:

> Medeiros, P., Paulino, L. C., & Braz, A. S. K. *Briareus (Bait-guided Read Identification and Assembly for REcovery of Uncharacterized Sequences): a protein-guided tool for gene recovery from taxonomically underrepresented sequencing datasets.* Center for Natural Sciences and Humanities, Federal University of ABC, Santo André, SP, Brazil.

## Full documentation

For the complete, script-by-script manual — objective, input, output, exact command, and the full parameter table for every stage — see [`Manual_Briareus_EN.docx`](./Manual_Briareus_EN.docx) / [`Manual_Briareus_PT.docx`](./Manual_Briareus_PT.docx).
