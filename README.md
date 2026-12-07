# Nextflow pipeline for texture descriptor-based image segmentation

## Key points
The pipeline supports the following modes:
- **GridSearch** which allows you to specify lists of parameters for each step to run the pipeline using all possible combinations.
- **SingleImage** to process a single image.
- **MultiImage** to process a set of images.
- **Spatial** (`--mode spatial`): image-to-expression learning on spatial transcriptomics (Visium-like
  AnnDatas with or without full-resolution H&E images): supervised prediction of genes / gene panels /
  cell-state abundances / histology classes from per-spot texture features, feature- and pixel-level
  interpretation, unsupervised LBP morphology pseudotime with trajectory genes, GSEA, ORA and REVIGO.
- **SpatialPredict** (`--mode spatial_predict`): apply trained models to new slides (evaluation on
  slides with expression data, whole-slide expression maps from H&E only).

fastLBP is the default feature extractor; any other classical or deep-learning extractor can be
plugged in (see [Feature extractors](#feature-extractors)).

## Requirements
- [Nextflow](https://www.nextflow.io/) >= 24.04
- conda/mamba (the `conda` and `mamba` profiles create the environment from `envs/environment.yaml`;
  the spatial processes use `envs/spatial.yaml`, deep-learning extractors `envs/deep_features.yaml`
  via `-profile mamba,deep`)

> [!NOTE]
> The pipeline is written in the legacy Nextflow DSL2 syntax. Starting from Nextflow 25.10 the strict
> syntax parser is enabled by default, so on newer versions run the pipeline with the legacy parser:
> ```bash
> export NXF_SYNTAX_PARSER=v1
> ```

## How to use

The `templates/` folder provides config file templates to run the workflow in different modes. Combined with the `--mode` flag, it automatically determines the execution mode based on the template structure.

## Examples

### Grid mode

![grid_search_workflow_example](assets/grid_search_workflow.png)
Image and annotation from the [IVY GAP dataset](https://glioblastoma.alleninstitute.org/).

```bash
nextflow run main.nf -profile conda --mode grid -params-file templates/grid_search_template.yaml
```

### Process a single image

```bash
nextflow run main.nf -profile conda --mode normal -params-file templates/single_image.yaml
```

### Process multiple images

![multi_image_workflow_example](assets/multi_image_workflow.png)
Images from the [IVY GAP dataset](https://glioblastoma.alleninstitute.org/).

```bash
nextflow run main.nf -profile conda --mode normal -params-file templates/multiple_images.yaml
```

### fastLBP Only

You can run only `fastLBP` instead of the full analysis pipeline in both Single and Multi Image modes:

```bash
nextflow run main.nf -profile conda --mode lbp_only -params-file templates/multiple_images.yaml
```

```bash
nextflow run main.nf -profile conda --mode lbp_only -params-file templates/single_image.yaml
```

Alternatively, if you want a more flexible option than using the same set of LBP parameters provided in a YAML file to process all images of interest, you can opt for the `lbp_tsv` mode, which accepts a `TSV` with each run's info on a new line.

```bash
nextflow run main.nf -profile conda --mode lbp_tsv --lbp_runs_tsv modules/feature_extraction/lbp_only_template.tsv --outdir /path/to/outdir
```


### LSF
Use LSF configuration file to run pipeline on an LSF cluster.
```bash
nextflow run main.nf -profile conda -params-file templates/multiple_images.yaml -c lsf_config.config --mode lbp_only
```

## Spatial transcriptomics

```bash
nextflow run main.nf -profile mamba -params-file templates/spatial.yaml
nextflow run main.nf -profile mamba -params-file templates/spatial_predict.yaml
```

### Samplesheet

CSV/TSV, one row per slide (relative paths are resolved against the samplesheet folder):

| column | meaning |
|---|---|
| `sample` | unique id |
| `adata` | `.h5ad` with counts/expression in `X`, spot centres in `obsm['spatial']` (full-resolution pixels) and, ideally, Space Ranger `uns['spatial']` (images + scale factors) |
| `image` | optional full-resolution image (tif/svs/png/npy). Without it the embedded `hires` image is used |
| `role` | `train` (fit + cross-validate), `test` (held-out evaluation), `predict` (image only: whole-slide maps) |
| `group` | patient / tumour: `scope: per_group` models, `cv_group: group` |
| `mpp` | microns per pixel (full-resolution coordinates for `train`/`test`, the image for `predict`); used to match the training resolution. Estimated from the 55 µm Visium spot otherwise |
| `image_scale` | factor mapping `obsm['spatial']` to `image` pixels (default 1) |
| `image_transform` | orientation fix: `transpose`, `rot90`, `rot180`, `rot270`, `fliplr`, `flipud` |
| `reference_image`, `reference_target` | optional stain image of the same section (e.g. ISH) to validate the predicted map of `reference_target` |

### What it does

1. **Feature extraction** – a patch (default: the spot diameter) is centred on every spot and turned
   into a feature vector; `*.spots_qc.png` shows patch placement to check orientation and scale.
2. **Supervised models** (`tasks: supervised`) – target sets (`targets`):
   * `hvg` – highly variable genes, global (batch-aware) or per group as in HEST-1k, optional kurtosis
     filter of per-sample detection rates (`kurtosis_filter: lowest` = published models);
   * `genes` – a custom panel (`genes:` list or `file:`);
   * `obs` / `feature_type` – numeric abundances (cell states, niches);
   * `classification` – a categorical column or the dominant of several abundances.

   Mitochondrial and ribosomal genes are excluded, counts are CP10k + log1p normalised. Each
   target set × model (`ridge`, `ridgecv`, `hest`, `pls`, `random_forest`, `mlp`, `logistic`) is
   cross-validated with grouped folds (slides, patients or spatial blocks; never the same slide in
   train and validation), refitted on all spots and saved as a portable `*.model.joblib` bundle
   (model + feature transform + extractor + resolution metadata).
3. **Held-out evaluation and image-to-expression maps** – `test` slides are predicted and scored;
   `predict` images are tiled at the training resolution into whole-slide target maps
   (`*.predictions.h5ad`, `*.maps.png`), optionally validated against a reference stain.
4. **Interpretation** (`tasks: interpretation`) – importances by channel, radius and LBP pattern;
   for the most extreme spots the raw LBP code maps are recomputed (`run_patch_fastlbp(...,
   return_raw_features=True)`) and the pixels carrying the most predictive codes are highlighted.
   For linear models, a pixel attribution map splits every feature's contribution
   (`w·(T(x) − E[T(x)])`) over the pixels with its code – an exact decomposition of the prediction.
   Occlusion maps cover non-linear models and non-LBP extractors.
5. **Morphology pseudotime** (`tasks: pseudotime`) – Hellinger LBP → PCA fused with coordinates →
   kNN → Leiden → PAGA → diffusion pseudotime; confounders (e.g. cell states) selected by a mutual
   information permutation test and regressed out; spline trends of every gene (mito/ribo removed),
   prerank GSEA; across samples: BH-corrected trajectory genes, ORA (local GMT or Enrichr library),
   REVIGO reduction (`local` offline gene-overlap reduction, `online` web service, or a REVIGO `table`).
6. **Report** – `spatial_report.html`, a self-contained page with all metrics, maps and explanations.

`templates/spatial_paper_gbmspace.yaml` mirrors the settings of the fastLBP paper analyses.

### Feature extractors

| `extractor.name` | description |
|---|---|
| `fastlbp` | multi-radius multi-channel uniform LBP histograms (default; `radii`: `default`, `linear_a1_b5`, `power_a1_b1_c2`, `exp_a1.499_b1.327` or a list; `dense_backend: cpu\|chunked\|cuda`) |
| `skimage_lbp` | the same histograms with scikit-image |
| `glcm`, `color_stats` | classical texture / colour baselines |
| `timm` | any timm / Hugging Face model, e.g. `{name: timm, model: resnet50}` or `hf-hub:` pathology foundation models (needs `-profile ...,deep`) |
| `custom` | `{name: custom, function: my_features.py:extract}`, `extract(patches_nhwc_uint8, **params) -> (n, d)` |
| `precomputed` | embeddings already stored in `adata.obsm[key]` |

Transforms (`transform`): `hellinger` (default for LBP), `clr`, `per_hist_normalised`, `log1p`,
`none`. `legacy_last_subhist: true` reproduces the published normalisation, which left the last
sub-histogram un-normalised.

## Testing

Unit tests for the Python scripts in `bin/` use `pytest` and run in the pipeline environment:

```bash
conda env create -f envs/environment.yaml   # creates `workflow_environment`
conda activate workflow_environment
pip install pytest
pytest
```

`tests/generate_test_data.py` creates a small synthetic dataset (textured image, integer and RGB
annotations) that can be used to quickly run the pipeline end to end in every mode, e.g.:

```bash
python tests/generate_test_data.py /tmp/flbp_test --n_images 2
nextflow run main.nf -profile conda --mode normal \
    --img_path /tmp/flbp_test/images/img_0.png --mask auto --background_color light \
    --args.lbp.patchsize 10 --outdir /tmp/flbp_test/outdir
```

The spatial modules are tested in the spatial environment (`envs/spatial.yaml`).
`tests/generate_spatial_test_data.py <outdir>` writes a synthetic Visium-like dataset (textured
tissue, raw counts with texture- and gradient-driven genes, mito/ribo genes, abundances, a held-out
and an image-only slide, a GMT file and `samplesheet.csv`) to run the spatial modes end to end.
