# Nextflow pipeline for texture descriptor-based image segmentation

## Key points
The pipeline supports the following modes:
- **GridSearch** which allows you to specify lists of parameters for each step to run the pipeline using all possible combinations.
- **SingleImage** to process a single image.
- **MultiImage** to process a set of images.

## Requirements
- [Nextflow](https://www.nextflow.io/) >= 24.04
- conda/mamba (the `conda` and `mamba` profiles create the environment from `envs/environment.yaml`)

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
