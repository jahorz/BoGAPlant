# GeMoMa annotation wrapper with BUSCO-guided filter optimization
[![DOI](https://zenodo.org/badge/github/1453101152.svg)](https://doi.org/10.5281/zenodo.24688291)


A Python pipeline that runs homology-based structural gene annotation with [GeMoMa](https://www.jstacs.de/index.php/GeMoMa) ([Keilwagen et al., 2016](#references); [Keilwagen et al., 2018](#references)) on one or many genome sequences (assemblies). For each assembly it picks the GeMoMa Annotation Filter (GAF) thresholds automatically. A grid search (`optimize_filter.py`) finds the strictest filter that keeps the loss of complete [BUSCO](https://busco.ezlab.org)s ([Manni et al., 2021](#references); [Tegenfeldt et al., 2024](#references)) below a set limit.

One run produces the final files: an annotation GFF, CDS and protein FASTA files, a machine-readable record of the run and a summary README per assembly.

The pipeline was written for angiosperm assemblies with references grouped by plant order, but any taxonomic grouping works (see [Reference configuration](#2-reference-configuration)).

Version 2 (`gemoma_wrapper_v2.py`) replaces the Bash wrapper of version 1 (`gemoma_wrapper.sh`), which was used for the GeMoMa annotations in BoGAPlant and is available in the releases v1.0 and v1.1.

---

## Contents

| File | Description |
|---|---|
| `gemoma_wrapper_v2.py` | Main pipeline script (Python) |
| `optimize_filter.py` | Grid search for GAF filter thresholds (Python + NumPy) |
| `gemoma_wrapper.yml` | Conda environment |

---

## Pipeline overview

For each assembly:

1. **Genome sequence.** Provided as `<Taxon>__<ACCESSION>.genomic.fna.gz`, as a compressed copy or, with `--in-place`, by renaming the input. If any sequence line is longer than 80 characters, the file is rewrapped with SeqKit ([Shen et al., 2024](#references)), because BUSCO runs out of heap space on long unwrapped sequence lines. The sequences themselves stay unchanged.
2. **seqkit stats** (optional, `--assembly-stats`).
3. **GeMoMaPipeline.** Runs with all references of the assembly's group, using a basic filter (`start=='M' and stop=='*' and aa>=20`). `AnnotationFinalizer` is skipped at this stage.
4. **BUSCO, first run.** Runs in protein mode in a Docker container on the unfiltered predicted proteins.
5. **`optimize_filter.py`.** Tests every combination of minimum thresholds for `score/aa`, `iAA`, `pAA` and `lpm`, and returns the combination that removes the most genes while losing at most `max_busco_loss` % of complete single-copy BUSCOs. It is tried with `max_busco_loss` 0.5, 1, 2 and 5 %, in this order, until it returns thresholds.
6. **GeMoMa GAF.** Runs again on the unfiltered per-reference predictions with the optimized thresholds plus fixed criteria (`score>=100`, start/stop codon, `aa>=20`), and with an alternative-transcript filter (`atf=sumWeight>=…`).
7. **AnnotationFinalizer.** Renames genes and transcripts with the prefix `<Taxon>__<Initials>` (see [Gene IDs](#gene-ids)).
8. **Exon features.** Added to the GFF using gffread ([Pertea & Pertea, 2020](#references)) with the flags `-F`, `--keep-genes` and `--force-exons`. The numbers of `gene`, `mRNA` and `CDS` features are checked to be unchanged.
9. **CDS.** The coding sequences are extracted from the genome sequence and the annotation with `get_cds_from_assembly.py` ([Genomic_file_wrangler](#references)).
10. **Proteins.** The protein sequences are translated from these CDSs with `transeq.py` ([PBBtools](#references)).
11. **BUSCO, final run.** Runs in protein mode on the final protein set.
12. **BUSCO, genome mode** (optional, `--genome-busco`).
13. **Documentation.** The final files are moved into the output directory, and a JSON record and a README are written per assembly.
14. **Archive.** The working directory is archived as `<ACCESSION>_GeMoMa.zip`.

---

## Requirements

- **Conda** (or mamba) for the environment in `gemoma_wrapper.yml`
- **GeMoMa JAR** (developed with GeMoMa 1.9), downloaded from http://www.jstacs.de/download.php?which=GeMoMa
- **`get_cds_from_assembly.py`** (https://github.com/ShakNat/Genomic_file_wrangler) and **`transeq.py`** (https://github.com/bpucker/PBBtools/tree/main/transeq)
- **Docker**, accessible via passwordless `sudo`. BUSCO is started with `sudo -n docker`, which must work without a password prompt (`NOPASSWD`).
- A **BUSCO lineage dataset** downloaded locally from [OrthoDB](https://www.orthodb.org) (ODB) v12 ([Tegenfeldt et al., 2024](#references)). Because the pipeline runs BUSCO with `--offline`
- Enough memory: the default Java heap is `-Xms32G -Xmx220G`; adjust it to your machine and to the size of the genome sequence.

---

## Installation

```
git clone https://github.com/PuckerLab/BoGAPlant
cd BoGAPlant

conda env create -f gemoma_wrapper.yml
conda activate gemoma_wrapper
```

The conda environment only provides the dependencies. The `gemoma` conda package it contains was used only to pull these in; the pipeline does **not** use it.

Download the GeMoMa JAR (developed with version 1.9) separately from:

http://www.jstacs.de/download.php?which=GeMoMa

Unpack it and pass the path of `GeMoMa-<version>.jar` with `--gemoma-jar`.

---

## Configuration

All settings are given as command-line options. Only the fixed filter values are set in the section `Constants` at the top of `gemoma_wrapper_v2.py` (see [Filter settings](#4-filter-settings)).

### 1. Target assemblies

Give either one assembly with `--assembly` and `--order`, or many with `--mapping`. The mapping file is tab-separated, with one assembly per line:

```
<full path to assembly FASTA><TAB><group, e.g. plant order>[<TAB><taxon><TAB><accession><TAB><annotation version>]
```

Example:

```
/vol/data/<path/to>/<assembly_dir_1>/<Taxon>__<ACCESSION>.genomic.fna.gz	<group_A>
/vol/data/<path/to>/<assembly_dir_2>/<other_name>.fna	<group_B>	<Taxon>	<ACCESSION>
```

The last three columns are optional and may be empty. Lines starting with `#` are ignored. A version in the mapping overrides `--annotation-version`. The FASTA files may be gzipped or not.

**File naming convention.** Taxon and accession are parsed from file names of this pattern (`.fa` and `.fasta` are accepted too):

```
<Taxon>__<ACCESSION>.genomic.fna[.gz]
e.g. Arabidopsis_thaliana__GCA_000001735.2.genomic.fna.gz
     → taxon:     Arabidopsis_thaliana
     → accession: GCA_000001735.2
     → ID prefix: Arabidopsis_thaliana__AT
```


For any other file name, give taxon and accession with `--taxon` and `--accession`, or in the mapping columns. They are checked against the same patterns:

- **Taxon:** a capitalized genus followed by name parts separated by single underscores (letters, digits, hyphens). `__` separates taxon, accession and annotation version in the output file names, so it is not allowed within the taxon.
- **Accession:** three capital letters, an underscore, nine digits, a dot and a version number, e.g. `GCA_000001735.2`.

**One assembly per directory.** By default, all outputs (including the temporary `gemoma_tmp/` directory) are written next to the assembly FASTA, so every assembly must sit in its own directory. The wrapper stops if two assemblies would share one. Alternatively, `--alternative_output_dir <dir>` writes the results to `<dir>/<ACCESSION>`.

### 2. Reference configuration

`--references-mapping` points to a tab-separated file that assigns reference annotations to groups (default: `<references-dir>/references_mapping.tsv`). Add one line per reference; a group with several references gets several lines:

```
<group><TAB><reference basename>
```

Example:

```
<group_A>	<reference_basename_1>
<group_A>	<reference_basename_2>
<group_A>	<reference_basename_3>
<group_A>	<reference_basename_4>
<group_B>	<reference_basename_5>
...
```

The basename is **relative to `--references-dir`** (default `./references`), unless it is an absolute path. For every basename, two files must exist:

```
<references-dir>/<basename>.fna.gz   # reference genome sequence
<references-dir>/<basename>.gff.gz   # reference annotation
```

The order of the lines sets the reference IDs (`R0`, `R1`, …). The group names in this file must match the group column of the input exactly (they are case-sensitive).

**Number of references.** Configure **at least four references per group, preferably more.** The alternative-transcript filter requires a prediction to be supported by `floor(n_refs × SUMWEIGHT_PERCENT / 100)` references (30 % by default). With fewer than four references this rounds down to `0`, and the filter then keeps every prediction. More references also improve the homology evidence for each gene model.

### 3. Paths and tools

| Option | Meaning |
|---|---|
| `--run-log` | Run-wide log file (default `./gemoma_run_<timestamp>.log`; an existing file given here is appended to) |
| `--references-dir` | Directory containing the reference `.fna.gz` / `.gff.gz` files |
| `--references-mapping` | Group-to-reference mapping |
| `--gemoma-jar` | Path to the GeMoMa JAR |
| `--optimizer` | Path to `optimize_filter.py` |
| `--get-cds` | Path to `get_cds_from_assembly.py` |
| `--transeq` | Path to `transeq.py` |
| `--busco-lineage` | Path to the local BUSCO lineage directory |
| `--busco-image` | BUSCO Docker image (default `ezlabgva/busco:v6.1.0_cv2`) |
| `--docker-mount` | Directory mounted into the BUSCO container (default `/vol/data`) |
| `--python` | Python for the optimizer and the extraction tools (default `python`; needs NumPy) |
| `--gffread`, `--seqkit`, `--pigz`, `--zip` | Programs, if not on `PATH` |
| `--threads` | Threads for GeMoMa, BUSCO, seqkit and pigz (default `28`) |
| `--min-heap` / `--max-heap` | Java heap size for all GeMoMa calls (default `32G` / `220G`) |

The built-in defaults of `--gemoma-jar`, `--optimizer`, `--get-cds`, `--transeq` and `--busco-lineage` point to the original installation; set them to your own paths.

Only the output directories and `--busco-lineage` have to be below `--docker-mount`, because BUSCO reads them inside the container (see below). The other files are read on the host and can be anywhere.

> [!IMPORTANT]
> **Docker volume mount.** BUSCO runs in a container started with `-v <docker-mount>:<docker-mount>` (default `/vol/data`), so the container can only see files below that directory. All output directories and the BUSCO lineage directory must be **inside `--docker-mount`**; with `--genome-busco --in-place`, the directory of the input assembly too. The wrapper checks this before each assembly starts.
>
> Host and container paths are identical, because the wrapper passes host paths to BUSCO unchanged. If your data is somewhere else, set `--docker-mount` to your data root.

### 4. Filter settings

Set in the section `Constants` at the top of `gemoma_wrapper_v2.py`:

| Constant | Default | Meaning |
|---|---|---|
| `FIXED_FILTER["score"]` | `100` | Minimum GeMoMa score (final GAF only) |
| `FIXED_FILTER["aa"]` | `20` | Minimum protein length in amino acids |
| `FIXED_FILTER["start"]` | `M` | Required start amino acid |
| `FIXED_FILTER["stop"]` | `*` | Required stop codon |
| `SUMWEIGHT_PERCENT` | `30` | Percentage of references that must support a prediction for it to be kept as an alternative transcript. Converted to `GAF.atf sumWeight>=floor(n_refs × SUMWEIGHT_PERCENT / 100)` |
| `BUSCO_LOSS_LEVELS` | `(0.5, 1, 2, 5)` | `max_busco_loss` values tried by the optimizer, in this order |

The thresholds for `score/aa`, `iAA`, `pAA` and `lpm` are set per assembly by the optimizer.

---

## Running

Check the inputs first with a dry run. It validates everything and shows what would run, without changing any files:

```
conda activate gemoma_wrapper

python /<path/to>/gemoma_wrapper_v2.py \
    --mapping /<path/to>/target_assemblies.tsv \
    --annotation-version v1 \
    --references-dir /<path/to>/<reference_dir> \
    --gemoma-jar /<path/to>/GeMoMa-<version>.jar \
    --optimizer /<path/to>/optimize_filter.py \
    --get-cds /<path/to>/get_cds_from_assembly.py \
    --transeq /<path/to>/transeq.py \
    --busco-lineage /vol/data/<path/to>/<lineage>_odb<version> \
    --docker-mount /vol/data \
    --dry-run
```

Then run the same command without `--dry-run`. For a single assembly, replace `--mapping …` with:

```
    --assembly /vol/data/<path/to>/<assembly_dir>/<Taxon>__<ACCESSION>.genomic.fna.gz \
    --order <group>
```

Further options:

| Option | Meaning |
|---|---|
| `--annotation-version` | Annotation version, e.g. `v1` (required) |
| `--alternative_output_dir` | Write results to `<dir>/<ACCESSION>` instead of the assembly's directory |
| `--in-place` | Rename (and compress or rewrap) the input assembly itself instead of copying it |
| `--fasta-line-width` | Rewrap the genome sequence if any sequence line is longer (default `80`) |
| `--assembly-stats` | Run `seqkit stats` on the genome sequence |
| `--genome-busco` | Also run BUSCO in genome mode |
| `--min-free-gb` | Skip an assembly if less disk space is free where its output goes (default `0`, no check) |
| `--spa-start` … `--lpm-step` | Optimizer search grid (see [Filter optimizer](#filter-optimizer-optimize_filterpy)) |

Run `python gemoma_wrapper_v2.py --help` for the full list.

Assemblies are processed one after another. If a step fails, the assembly is marked as failed and the run continues with the next one. An assembly whose JSON record says `"status": "success"` is skipped, so an interrupted run can be restarted with the same command. A `gemoma_tmp/` left by a failed run is moved aside to `gemoma_tmp.previous_<timestamp>` before the new attempt.

**Exit status:** `0` if every assembly succeeded or was skipped, `1` if any failed, `2` on usage or setup errors, `130` if the run was interrupted.

---

## Output

For an assembly with taxon `<Taxon>`, accession `<ACC>` and annotation version `<vN>`, the following files are written to its output directory:

| File | Content |
|---|---|
| `<Taxon>__<ACC>.genomic.fna.gz` | Genome sequence (compressed copy, or the renamed input with `--in-place`) |
| `<Taxon>__<ACC>__<vN>.genomic.gff.gz` | Final annotation with exon features |
| `<Taxon>__<ACC>__<vN>.cds.fasta` | Coding sequences |
| `<Taxon>__<ACC>__<vN>.pep.fasta` | Peptide sequences |
| `<Taxon>__<ACC>__<vN>.annotation.json` | Machine-readable record: status, references, thresholds, BUSCO results, counts, file checksums, tool versions and every tool call |
| `README.md` | Summary generated from the JSON record |
| `<ACC>_GeMoMa.zip` | Archived working directory (see below) |

Existing files are never overwritten: if the output directory already contains one of these files, a `README.md` or a `<ACC>_GeMoMa` archive, the assembly is skipped as failed.

### Gene IDs

Gene IDs have the form `<Taxon>__<Initials><number>`, with transcripts numbered `.1`, `.2`, …, e.g. `Arabidopsis_thaliana__AT00010.1`. The initials are the first letters of the first two parts of the taxon name, in upper case (`Arabidopsis_thaliana` → `AT`).

### Working directory

During a run, the intermediate files are in `gemoma_tmp/` inside the output directory:

| Path | Content |
|---|---|
| `GeMoMa.log` | Command line, output and exit code of all GeMoMa, BUSCO, optimizer, gffread and seqkit calls for this assembly |
| `filter_max_busco_loss_<level>.log` | Optimizer summary for each `max_busco_loss` level tried |
| `get_pep.log` | Output of the CDS extraction and translation |
| `final_annotation.gff`, `predicted_proteins.fasta`, `unfiltered_predictions_from_species_*.gff` | Output of the initial GeMoMaPipeline run |
| `filtered/filtered_predictions.gff` | Output of the optimized GAF run |
| `finalized/final_annotation.gff` | Output of AnnotationFinalizer |
| `exons/final_annotation.gff` | Annotation with exon features |
| `busco/<ACC>/` | BUSCO results before filtering |
| `busco/<ACC>_final/` | BUSCO results of the final protein set |
| `busco/<ACC>_genome/` | BUSCO results in genome mode (with `--genome-busco`) |

After a successful run, `gemoma_tmp/` is renamed to `<ACC>_GeMoMa/`, its GFF files are compressed with `pigz`, the BUSCO output is packed into `busco.tar.gz`, and the directory is archived as `<ACC>_GeMoMa.zip`. The zip is verified before the directory is deleted. If archiving fails, the run still counts as a success, and the files stay in `<ACC>_GeMoMa/`. After a failure, `gemoma_tmp/` is kept for inspection.

GeMoMa's own temporary directory (`GeMoMa_temp`) is always deleted, also after a failure, because it can fill the disk.

---

## Filter optimizer (`optimize_filter.py`)

The optimizer can also be run on its own:

```
python /<path/to>/optimize_filter.py \
    --gff <output_dir>/gemoma_tmp/final_annotation.gff \
    --busco <output_dir>/gemoma_tmp/busco/<ACC>/run_<lineage>/full_table.tsv \
    --log <output_dir>/gemoma_tmp/filter.log \
    --max_busco_loss 0.5 \
    --verbose
```

**Method.** A transcript is removed if it falls below at least one of the four thresholds. A gene is removed only when all of its transcripts are removed. A complete BUSCO counts as lost only when all transcripts that hit it are removed. Combinations above `--max_busco_loss` are discarded. Of the rest, the combination removing the most genes is selected; ties are broken by the lower BUSCO loss.

Only BUSCOs with status `Complete` (single-copy) are used. The sequence IDs in the BUSCO table must match the transcript IDs in the GFF, which is the case for GeMoMa's `predicted_proteins.fasta`.

**Output.** One line on stdout: `score/aa iAA pAA lpm` (rounded to two decimals), or `null` if no combination stays within the allowed BUSCO loss. On `null`, the wrapper tries the next `max_busco_loss` level; if none returns thresholds, the assembly fails.

**Search grid (defaults).** The wrapper passes the grid to the optimizer explicitly; change it with the wrapper options.

| Parameter | Optimizer options | Wrapper options | Default range | Step |
|---|---|---|---|---|
| score/aa | `--spa_start/stop/step` | `--spa-start/stop/step` | 0.2 – 5.0 | 0.2 |
| iAA | `--iaa_start/stop/step` | `--iaa-start/stop/step` | 0.10 – 0.90 | 0.05 |
| pAA | `--paa_start/stop/step` | `--paa-start/stop/step` | 0.10 – 0.90 | 0.05 |
| lpm | `--lpm_start/stop/step` | `--lpm-start/stop/step` | 0 – 100 | 5 |

With the defaults this is roughly 150,000 combinations. The search runs in parallel with one job per `score/aa` value, using all available CPU cores (independent of `--threads`).

---

## Notes and limitations

- With fewer than four references per group, `sumWeight` is rounded down to `0` (at the default 30 %), so the alternative-transcript filter keeps every prediction. Use at least four references, preferably more (see [Reference configuration](#2-reference-configuration)).
- BUSCO can only access data below `--docker-mount` (see [Paths and tools](#3-paths-and-tools)).
- Accessions must consist of three capital letters, an underscore, nine digits and a version (e.g. `GCA_000001735.2`).
- Transcripts in the GFF that lack one of the attributes `score`, `aa`, `iAA`, `pAA` or `lpm` are ignored by the optimizer and can never be filtered out there.
- The optimizer measures BUSCO loss on the output of the initial GeMoMaPipeline run, while the final GAF run additionally applies `score>=100` and the `atf` filter. The final BUSCO completeness can therefore differ slightly from the optimizer's estimate; check it in the JSON record or README.


---

## References

If you use this pipeline, please cite this repository as well as the underlying tools:

- Keilwagen J, Wenk M, Erickson JL, Schattat MH, Grau J, Hartung F (2016). Using intron position conservation for homology-based gene prediction. *Nucleic Acids Research* 44(9):e89. https://doi.org/10.1093/nar/gkw092
- Keilwagen J, Hartung F, Paulini M, Twardziok SO, Grau J (2018). Combining RNA-seq data and homology-based gene prediction for plants, animals and fungi. *BMC Bioinformatics* 19:189. https://doi.org/10.1186/s12859-018-2203-5
- Manni M, Berkeley MR, Seppey M, Simão FA, Zdobnov EM (2021). BUSCO Update: Novel and Streamlined Workflows along with Broader and Deeper Phylogenetic Coverage for Scoring of Eukaryotic, Prokaryotic, and Viral Genomes. *Molecular Biology and Evolution* 38(10):4647–4654. https://doi.org/10.1093/molbev/msab199
- Pertea G, Pertea M (2020). GFF Utilities: GffRead and GffCompare. *F1000Research* 9:304. https://doi.org/10.12688/f1000research.23297.2
- Shen W, Sipos B, Zhao L (2024). SeqKit2: A Swiss army knife for sequence and alignment processing. *iMeta* 3(3):e191. https://doi.org/10.1002/imt2.191
- Tegenfeldt F, Kuznetsov D, Manni M, Berkeley M, Zdobnov EM, Kriventseva EV (2024). OrthoDB and BUSCO update: annotation of orthologs with wider sampling of genomes. *Nucleic Acids Research*. https://doi.org/10.1093/nar/gkae987
- Shakunthala Natarajan. Genomic_file_wrangler (`get_cds_from_assembly.py`). GitHub. https://github.com/ShakNat/Genomic_file_wrangler
- Boas Pucker. PBBtools (`transeq.py`). GitHub. https://github.com/bpucker/PBBtools/tree/main/transeq
