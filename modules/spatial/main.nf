#!/usr/bin/env nextflow

// Processes of the spatial workflows (`spatial`, `spatial_predict` modes).
// All of them run in the spatial conda environment (label 'spatial').
// `meta` is a map with the samplesheet columns of one sample.

def shq(s) {
    // single-quote a string for bash (JSON specs, free text)
    return "'" + s.toString().replace("'", "'\\''") + "'"
}

def json(obj) {
    return groovy.json.JsonOutput.toJson(obj)
}

def optArg(flag, value) {
    return (value != null && value.toString() != '') ? "${flag} ${shq(value)}" : ''
}

def isPlaceholder(f) {
    // staged as '<dir>/NO_FILE' (assets/NO_FILE marks an absent optional file)
    return f == null || f.toString() == '' || f.toString().tokenize('/').last() == 'NO_FILE'
}


process SPATIAL_EXTRACT_FEATURES {
    tag "${meta.id}"
    label 'spatial'
    cpus { params.ncpus as int }
    publishDir "${params.outdir}/spatial/features", mode: 'copy', pattern: '*.{png,h5ad}'

    input:
    tuple val(meta), path(adata, stageAs: 'adata/*'), path(image, stageAs: 'image/*'), path(model, stageAs: 'model/*')
    val(cfg)

    output:
    tuple val(meta), path("${meta.id}.features.h5ad"), emit: features
    path("${meta.id}.spots_qc.png"), optional: true, emit: qc

    script:
    def image_arg = isPlaceholder(image) ? '' : "--image ${image}"
    def model_arg = isPlaceholder(model) ? '' : "--model ${model}"
    """
    spatial_extract_features.py \\
        --adata ${adata} \\
        --sample ${shq(meta.sample)} \\
        --group ${shq(meta.group ?: meta.sample)} \\
        --role ${meta.role} \\
        ${image_arg} ${model_arg} \\
        ${optArg('--image_scale', meta.image_scale)} \\
        ${optArg('--mpp', meta.mpp)} \\
        --image_transform ${meta.image_transform ?: 'none'} \\
        --extractor ${shq(json(cfg.extractor))} \\
        --patchsize ${cfg.patchsize} \\
        --tissue_filter ${cfg.tissue_filter} \\
        --ncpus ${task.cpus} \\
        --out ${meta.id}.features.h5ad
    """
}


process SPATIAL_BUILD_TRAINING_SET {
    tag "${target.name} (${scope})"
    label 'spatial'
    publishDir "${params.outdir}/spatial/training_sets", mode: 'copy'

    input:
    tuple val(target), val(scope), val(samples), path(adatas, stageAs: 'adata??/*'), path(features, stageAs: 'feat??/*')
    val(cfg)

    output:
    path('*.training.h5ad')

    script:
    def rows = [samples, adatas.collect { it.toString() }, features.collect { it.toString() }].transpose()
        .collect { it.join('\t') }.join('\n')
    """
    cat > samples.tsv <<'TSV_EOF'
sample	adata	features
${rows}
TSV_EOF
    spatial_targets.py \\
        --samples samples.tsv \\
        --target_spec ${shq(json(target))} \\
        --scope ${scope} \\
        --min_samples ${cfg.min_samples}
    """
}


process SPATIAL_TRAIN {
    tag "${training.simpleName} · ${model.name}"
    label 'spatial'
    cpus { (model.name in ['random_forest', 'mlp']) ? (params.ncpus as int) : 1 }
    publishDir "${params.outdir}/spatial/models", mode: 'copy'

    input:
    tuple path(training), val(model)
    val(cfg)

    output:
    tuple path('*.model.joblib'), path(training), optional: true, emit: model
    path('*.{tsv,json,h5ad}'), optional: true, emit: results

    script:
    def spec = model.name in ['random_forest'] ? (model + [n_jobs: task.cpus]) : model
    """
    spatial_train.py \\
        --training ${training} \\
        --model_spec ${shq(json(spec))} \\
        --transform ${cfg.transform} \\
        ${cfg.legacy_last_subhist ? '--legacy_last_subhist' : ''} \\
        ${optArg('--max_radius', cfg.max_radius)} \\
        --cv_group ${cfg.cv_group} \\
        --cv_folds ${cfg.cv_folds}
    """
}


process SPATIAL_PREDICT_SPOTS {
    tag "${meta.sample} · ${model.simpleName}"
    label 'spatial'
    publishDir "${params.outdir}/spatial/heldout", mode: 'copy'

    input:
    tuple val(meta), path(features), path(adata, stageAs: 'adata/*'), path(model)

    output:
    path('*.{h5ad,tsv,json}')

    script:
    """
    spatial_predict.py \\
        --model ${model} --mode spots \\
        --sample ${shq(meta.sample)} \\
        --features ${features} \\
        --adata ${adata}
    """
}


process SPATIAL_PREDICT_IMAGE {
    tag "${meta.sample} · ${model.simpleName}"
    label 'spatial'
    cpus { params.ncpus as int }
    publishDir "${params.outdir}/spatial/predictions", mode: 'copy'

    input:
    tuple val(meta), path(image, stageAs: 'image/*'), path(adata, stageAs: 'adata/*'),
          path(reference, stageAs: 'reference/*'), path(model)
    val(cfg_all)

    output:
    path('*.{h5ad,tsv,json,png}')

    script:
    def cfg = cfg_all.prediction
    def image_arg = isPlaceholder(image) ? "--adata ${adata}" : "--image ${image}"
    def ref_arg = isPlaceholder(reference) ? '' : "--reference_image ${reference} ${optArg('--reference_target', meta.reference_target)}"
    """
    spatial_predict.py \\
        --model ${model} --mode image \\
        --sample ${shq(meta.sample)} \\
        ${image_arg} ${ref_arg} \\
        ${optArg('--mpp', meta.mpp)} \\
        --image_transform ${meta.image_transform ?: 'none'} \\
        --min_tissue_frac ${cfg.min_tissue_frac} \\
        ${optArg('--max_pixels', cfg.max_pixels)} \\
        --ncpus ${task.cpus}
    """
}


process SPATIAL_INTERPRET {
    tag "${model.simpleName}"
    label 'spatial'
    cpus { params.ncpus as int }
    publishDir "${params.outdir}/spatial/interpretation", mode: 'copy'

    input:
    tuple path(model), path(training), val(metas), path(adatas, stageAs: 'adata??/*'), path(images, stageAs: 'image??/*')
    val(cfg_all)

    output:
    path("${model.name.replace('.model.joblib', '')}.*")

    script:
    def cfg = cfg_all.interpretation
    def rows = [metas, adatas.collect { it.toString() }, images.collect { it.toString() }].transpose().collect { m, a, i ->
        [m.sample, a, i.contains('NO_FILE') ? '' : i, m.image_scale ?: '', m.image_transform ?: 'none'].join('\t')
    }.join('\n')
    """
    cat > images.tsv <<'TSV_EOF'
sample	adata	image	image_scale	image_transform
${rows}
TSV_EOF
    spatial_interpret.py \\
        --model ${model} \\
        --training ${training} \\
        --samplesheet images.tsv \\
        ${optArg('--targets', cfg.targets instanceof List ? cfg.targets.join(',') : cfg.targets)} \\
        --n_targets ${cfg.n_targets} \\
        --n_spots ${cfg.n_spots} \\
        --n_low_spots ${cfg.n_low_spots} \\
        --top_features ${cfg.top_features} \\
        --occlusion ${cfg.occlusion} \\
        --ncpus ${task.cpus}
    """
}


process SPATIAL_PSEUDOTIME {
    tag "${meta.sample}"
    label 'spatial'
    cpus { params.ncpus as int }
    publishDir "${params.outdir}/spatial/pseudotime", mode: 'copy'

    input:
    tuple val(meta), path(features), path(adata, stageAs: 'adata/*')
    val(cfg_all)

    output:
    path("${meta.sample}.trajectory_genes.tsv"), emit: genes
    path("${meta.sample}.gsea_prerank.tsv"), optional: true, emit: gsea
    path("${meta.sample}.*"), emit: all

    script:
    def cfg = cfg_all.pseudotime
    def confounders = cfg.confounders instanceof Map ? json(cfg.confounders) : (cfg.confounders ?: '')
    """
    spatial_pseudotime.py \\
        --features ${features} \\
        --adata ${adata} \\
        --sample ${shq(meta.sample)} \\
        --transform ${cfg_all.transform} \\
        ${cfg_all.legacy_last_subhist ? '--legacy_last_subhist' : ''} \\
        --n_pcs ${cfg.n_pcs} \\
        --spatial_weight ${cfg.spatial_weight} \\
        --n_neighbors ${cfg.n_neighbors} \\
        --resolution ${cfg.resolution} \\
        --otsu_filter ${cfg.otsu_filter} \\
        --root ${shq(cfg.root)} \\
        ${optArg('--confounders', confounders)} \\
        --mi_permutations ${cfg.mi_permutations} \\
        --spline_df ${cfg.spline_df} \\
        --min_spots_frac ${cfg.min_spots_frac} \\
        ${optArg('--gene_sets', cfg.gene_sets)} \\
        --gsea_permutations ${cfg.gsea_permutations} \\
        --ncpus ${task.cpus}
    """
}


process SPATIAL_ENRICHMENT {
    tag "all samples"
    label 'spatial'
    publishDir "${params.outdir}/spatial", mode: 'copy'

    input:
    path(genes, stageAs: 'genes/*')
    path(gsea, stageAs: 'gsea/*')
    val(cfg_all)

    output:
    path('enrichment'), emit: dir

    script:
    def cfg = cfg_all.enrichment
    def gsea_arg = gsea ? "--gsea gsea/*.gsea_prerank.tsv" : ''
    """
    spatial_enrichment.py \\
        --trajectory_genes genes/*.trajectory_genes.tsv \\
        ${gsea_arg} \\
        --libraries ${shq(json(cfg.libraries))} \\
        --fdr ${cfg.fdr} --r2 ${cfg.r2} --min_genes ${cfg.min_genes} \\
        --revigo ${cfg.revigo} ${optArg('--revigo_table', cfg.revigo_table)} \\
        --revigo_n_terms ${cfg.revigo_n_terms} \\
        --revigo_similarity ${cfg.revigo_similarity} \\
        --outdir enrichment
    """
}


process SPATIAL_REPORT {
    tag "report"
    label 'spatial'
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path(results, stageAs: 'results/*')
    path(samplesheet, stageAs: 'samplesheet/*')
    val(run_params)
    val(cfg)

    output:
    path('spatial_report.html')

    script:
    """
    cat > params.json <<'PARAMS_EOF'
${groovy.json.JsonOutput.prettyPrint(json(run_params))}
PARAMS_EOF
    spatial_report.py \\
        --inputs results \\
        --samplesheet ${samplesheet} \\
        --params params.json \\
        --title ${shq(cfg.report_title)} \\
        --out spatial_report.html
    """
}
