# nf-Multiome_ATAC
Nextflow pipeline for 10x Multiome ATAC-seq data. It runs after
[nf-scrnaseq](https://github.com/carolanqiwu/nf-scrnaseq/tree/multiome-fix) (with `atac: true`), which provides the RNA inputs.

Steps on the ArchR path (`snapatac2: false`):
`ATAC_QC`, `ATAC_PREPROCESS` → `ATAC_INSILICOCHIP` → `ATAC_CHROMVAR` → `ATAC_PEAK2GENE` → `ATAC_GETMARKERS` (optional)

## Usage

1. Prepare a samplesheet. Columns are read **by position**, so keep this order:

   | Column | Content |
   |---|---|
   | `name` | Sample name |
   | `rna_h5` | `extract_rna/<name>_filtered_RNA.h5` from nf-scrnaseq |
   | `rna_h5ad` | `rna_postprocessing/*_postprocessing.h5ad` from nf-scrnaseq |
   | `rna_seacells_h5ad` | `rna_seacells/*_seacells.h5ad` from nf-scrnaseq |
   | `rna_seacells_dir` | `rna_seacells/*_seacells_assignments` from nf-scrnaseq |
   | `atac_h5ad` | `extract_rna/<name>_filtered_ATAC.h5ad` from nf-scrnaseq |
   | `fragment_path` | Cell Ranger ARC `atac_fragments.tsv.gz` |
   | `fragment_index_path` | Cell Ranger ARC `atac_fragments.tsv.gz.tbi` |

2. Copy [`conf/params_example.yml`](conf/params_example.yml) and edit it.

3. Run:

   ```bash
   nextflow run main.nf -profile iris -c conf/iris_cpu.config \
       -params-file params.yml -w ./work -resume
   ```

   Leave out `-c conf/iris_cpu.config` if you can submit to the `chanj3` partition, but then set the two
   environment variables in that file yourself (see fix 1 below).

## Changes on the `multiome-fix` branch

Based on joechanlab/nf-Multiome_ATAC `1180dfa`.

| # | Fix | Symptom | Cause | Where |
|---|---|---|---|---|
| 1 | Python environment | `ATAC_PREPROCESS` fails: no module `anndata` | R `reticulate` did not use the ArchR environment's Python. Packages in `~/.local` can also leak in, which broke the RNA stage | `conf/iris_cpu.config` sets `RETICULATE_PYTHON` and `PYTHONNOUSERSITE` |
| 2 | ChromVAR Python path | `Cannot get property 'python_path' on null object` | `params.chromvar.python_path` was used but never defined | default added in `nextflow.config` |
| 3 | Peak2Gene gene positions | `'names' attribute [3] must be the same length as the vector [0]` | the RNA `.h5` from nf-scrnaseq had no `interval` field | fixed at the source in nf-scrnaseq `multiome-fix`; `peak2gene_rna_h5` override here |
| 4 | Optional marker step | `ATAC_GETMARKERS` runs for hours and can hit its 8 h limit | it tests every ordered pair of clusters, for peaks, TFs and genes | `skip_getmarkers` |
| 5 | Peak2Gene gene names | No error: gene names in `peak2genes.csv` and the ArchR `GeneExpressionMatrix` are swapped between neighbouring genes | ArchR's `addGeneExpressionMatrix` saves rows in input order but numbers gene names by genomic position, and the genes were not sorted | genes are sorted by position in `bin/atac_Peak2Genes.R` |

> [!WARNING]
> **Fix 5 affects earlier results.** In seven samples run without it, 21-24% of expressed genes had the wrong name, and
> about 19% of rows in `peak2genes.csv` involved those genes. Rerun `ATAC_PEAK2GENE` for any
> results made before this fix; the other steps do not use this matrix. With the fix, a test sample had no wrongly named genes.

### Added parameters

| Parameter | Default | Meaning |
|---|---|---|
| `chromvar.python_path` | `/usersoftware/chanj3/ArchR/bin/python` | Python used by `reticulate` in `ATAC_CHROMVAR`; must have pandas |
| `peak2gene_rna_h5` | `null` | 10x `.h5` with gene intervals, used by `ATAC_PEAK2GENE` in place of the samplesheet's `rna_h5` |
| `skip_getmarkers` | `false` | Skip `ATAC_GETMARKERS`; no marker tables are written |

### Filtering ATAC independently of RNA

By default only cells that are also in the RNA h5ad are kept. For samples with good ATAC but poor RNA, set
`intersect_rna: false` and pair the cells at the end. Defaults keep the original behavior.

| Parameter | Default | Meaning |
|---|---|---|
| `min_tss` | `9` | Minimum ArchR TSS enrichment |
| `min_frags` | `null` | Minimum fragments; `null` = 2,000 (5,000 for `RU581_LN`) |
| `max_nucleosome_signal` | `null` | Keep cells with `nDiFrags / nMonoFrags` below this (Signac definition) |
| `remove_doublets` | `false` | Run `addDoubletScores` and `filterDoublets` |
| `intersect_rna` | `true` | Keep only cells in the RNA h5ad. `false` requires `skip_peak2gene: true` |
| `skip_insilicochip` | `false` | Skip in silico ChIP. ChromVAR then needs `chromvar_cisbp: true` |
| `chromvar_cisbp` | `false` | Also score CIS-BP motif matches, which need no RNA (`tf_score.ChromVAR.CISBP.tsv`) |
| `skip_peak2gene` | `false` | Skip `ATAC_PEAK2GENE` and `ATAC_GETMARKERS` |
| `pair_cells` | `false` | Last step: label cells `paired`, `RNA-only` or `ATAC-only` and write raw-count h5ads to `pair_cells/` |

`cell_qc.csv` and `filter_summary.csv` in the ArchR project list the QC values and the cells left after each filter.

### Which Peak2Gene input to use

- **RNA outputs from nf-scrnaseq `multiome-fix`:** nothing to set. `rna_h5` already has gene intervals, and
  samplesheets with several samples work.
- **Older RNA outputs:** set `peak2gene_rna_h5` to the sample's Cell Ranger ARC `filtered_feature_bc_matrix.h5`. This
  avoids rerunning the RNA stage and keeps the earlier ATAC steps cached. It is one path for the whole run, so use it
  **only when running one sample at a time**.

Peak2Gene takes only gene names and positions from this file. Expression values come from `rna_h5ad`. The two options give
nearly the same result: Cell Ranger lists a few gene names twice, and only the nf-scrnaseq file keeps the second copies (as `NAME-1`).

### Marker step runtime

With *k* clusters of at least 20 cells, `ATAC_GETMARKERS` runs *k* × (*k* − 1) comparisons for each of three matrices. At
about 25 s per peak comparison, 14 clusters (182 comparisons) take about 75 minutes for peaks alone, and 34 clusters
(1,122) take over 7 hours.

### Using `-resume`

Task commands contain the pipeline's full path. Running from a different folder, even with the same code, starts every
step again.

`-resume` may also miss edits to files in `bin/`, because they are called by full path. After updating a script, rename or
delete that step's old work folder to make it run again.
