#!/usr/bin/env nextflow

// Spatial transcriptomics workflows
//
//   mode: spatial          feature extraction -> supervised image-to-expression models (+ held-out
//                          evaluation, whole-slide prediction, interpretation) and/or unsupervised
//                          morphology pseudotime -> GSEA/ORA/REVIGO -> HTML report
//   mode: spatial_predict  apply trained model bundles (params.models) to new samples / images

include {
    SPATIAL_EXTRACT_FEATURES;
    SPATIAL_EXTRACT_FEATURES as SPATIAL_EXTRACT_FEATURES_FOR_MODEL;
    SPATIAL_BUILD_TRAINING_SET;
    SPATIAL_TRAIN;
    SPATIAL_PREDICT_SPOTS;
    SPATIAL_PREDICT_IMAGE;
    SPATIAL_INTERPRET;
    SPATIAL_PSEUDOTIME;
    SPATIAL_ENRICHMENT;
    SPATIAL_REPORT
} from '../../modules/spatial'


// --- configuration --- //

def spatialDefaults() {
    return [
        // feature extraction (any extractor of bin/feature_extractors.py)
        extractor            : [name: 'fastlbp', radii: 'default'],
        patchsize            : 'spot',      // full-resolution pixels or 'spot' (= spot diameter)
        tissue_filter        : 'auto',      // auto | none | in_tissue | otsu | both
        // what to run
        tasks                : ['supervised', 'interpretation', 'pseudotime'],
        // supervised learning
        targets              : [[name: 'hvg', type: 'hvg', n_top_genes: 50]],
        models               : [[name: 'ridge', alpha: 1.0]],
        scope                : ['pooled'],  // pooled and/or per_group
        min_samples          : 2,
        transform            : 'auto',      // auto (hellinger for LBP) | none | clr | per_hist_normalised | hellinger | log1p
        legacy_last_subhist  : false,
        max_radius           : null,
        cv_group             : 'sample',    // sample | group | spatial_blocks
        cv_folds             : 5,
        prediction           : [min_tissue_frac: 0.5, max_pixels: null],
        interpretation       : [targets: '', n_targets: 3, n_spots: 4, n_low_spots: 2, top_features: 3, occlusion: 'auto'],
        // unsupervised
        pseudotime           : [roles: ['train', 'test'], root: 'auto', confounders: '', n_pcs: 30, spatial_weight: 0.3,
                                n_neighbors: 15, resolution: 0.5, otsu_filter: 'true', mi_permutations: 50, spline_df: 3,
                                min_spots_frac: 0.0, gene_sets: '', gsea_permutations: 1000],
        enrichment           : [libraries: [], fdr: 0.05, r2: 0.1, min_genes: 5, revigo: 'local', revigo_table: '',
                                revigo_n_terms: 1500, revigo_similarity: 0.5],
        report_title         : 'fastLBP spatial analysis report',
    ]
}

def deepMerge(Map base, Map override) {
    def out = [:] + base
    override?.each { k, v ->
        out[k] = (v instanceof Map && out[k] instanceof Map) ? deepMerge(out[k] as Map, v as Map) : v
    }
    return out
}

def spatialConfig() {
    def cfg = deepMerge(spatialDefaults(), (params.spatial ?: [:]) as Map)
    ['tasks', 'scope', 'targets', 'models'].each { k -> if (!(cfg[k] instanceof List)) { cfg[k] = [cfg[k]] } }
    def known = ['supervised', 'interpretation', 'pseudotime']
    def bad = cfg.tasks.findAll { !(it in known) }
    if (bad) { error "Unknown spatial tasks ${bad}; choose from ${known}" }
    cfg.targets.each { t -> if (!t.name || !t.type) { error "Every spatial target set needs `name` and `type`: ${t}" } }
    return cfg
}

def safeName(s) {
    def out = s.toString().replaceAll(/[^A-Za-z0-9._-]+/, '_').replaceAll(/^_+|_+$/, '')
    return out ?: 'x'
}

def noFile() {
    return file("${projectDir}/assets/NO_FILE")
}

def resolvePath(String p, base) {
    if (!p) { return null }
    def f = p.startsWith('/') || p.contains('://') ? file(p) : base.resolve(p)
    if (!f.exists()) { error "File not found: ${p} (relative paths are resolved against the samplesheet folder)" }
    return f
}

// samplesheet columns: sample, adata, image, role (train|test|predict), group, mpp, image_scale,
//                      image_transform, reference_image, reference_target
def parseSamplesheet(String path) {
    if (!path) { error "`--samplesheet` is required for the spatial modes" }
    def sheet = file(path)
    if (!sheet.exists()) { error "Samplesheet not found: ${path}" }
    def sep = path.endsWith('.tsv') || path.endsWith('.txt') ? '\t' : ','
    def lines = sheet.readLines().findAll { it.trim() }
    def header = lines[0].split(sep, -1)*.trim()
    if (!('sample' in header)) { error "The samplesheet needs a `sample` column" }
    def rows = lines.drop(1).collect { line ->
        def vals = line.split(sep, -1)*.trim()
        def m = [:]
        header.eachWithIndex { h, i -> m[h] = i < vals.size() ? vals[i] : '' }
        m.role = (m.role ?: 'train').toLowerCase()
        if (!(m.role in ['train', 'test', 'predict'])) { error "Sample ${m.sample}: unknown role `${m.role}` (train|test|predict)" }
        m.adata_file = resolvePath(m.adata ?: '', sheet.parent)
        m.image_file = resolvePath(m.image ?: '', sheet.parent)
        m.reference_file = resolvePath(m.reference_image ?: '', sheet.parent)
        if (!m.adata_file && !m.image_file) { error "Sample ${m.sample}: needs an `adata` and/or an `image`" }
        if (m.role in ['train', 'test'] && !m.adata_file) { error "Sample ${m.sample}: role ${m.role} needs an `adata`" }
        m.group = m.group ?: m.sample
        m.id = m.sample
        return m
    }
    def dup = rows.countBy { it.sample }.findAll { it.value > 1 }
    if (dup) { error "Duplicated sample ids in the samplesheet: ${dup.keySet()}" }
    return rows
}

// meta without file objects (lighter, serialisable)
def slim(Map m) {
    return m.findAll { k, v -> !(k in ['adata_file', 'image_file', 'reference_file']) }
}

// model bundle '<target>__<dataset>__<model>.model.joblib' applies to a sample if pooled or same group
def modelMatches(model, meta) {
    def parts = model.name.replace('.model.joblib', '').split('__')
    def dataset = parts.size() >= 3 ? parts[1] : 'all'
    return dataset == 'all' || dataset == safeName(meta.group)
}


// --- workflows --- //

workflow Spatial {
    main:
    def cfg = spatialConfig()
    def rows = parseSamplesheet(params.samplesheet)
    def no_file = noFile()
    def cfg_ch = Channel.value(cfg)
    log.info "spatial: ${rows.countBy { it.role }} | tasks ${cfg.tasks} | extractor ${cfg.extractor}"

    ch_rows = Channel.fromList(rows)
    spot_rows = ch_rows.filter { it.role in ['train', 'test'] }

    SPATIAL_EXTRACT_FEATURES(
        spot_rows.map { m -> [slim(m) + [adata_path: m.adata_file.toString()], m.adata_file, m.image_file ?: no_file, no_file] },
        cfg_ch)
    feats = SPATIAL_EXTRACT_FEATURES.out.features
    report_files = SPATIAL_EXTRACT_FEATURES.out.qc

    if ('supervised' in cfg.tasks || 'interpretation' in cfg.tasks) {
        train_list = feats.filter { m, f -> m.role == 'train' }
            .map { m, f -> [m.sample, file(m.adata_path), f] }
            .toSortedList { a, b -> a[0] <=> b[0] }
            .map { [it] }

        build_in = Channel.fromList(cfg.targets)
            .combine(Channel.fromList(cfg.scope))
            .combine(train_list)
            .map { target, scope, lst -> [target, scope, lst.collect { it[0] }, lst.collect { it[1] }, lst.collect { it[2] }] }
        SPATIAL_BUILD_TRAINING_SET(build_in, cfg_ch)

        SPATIAL_TRAIN(SPATIAL_BUILD_TRAINING_SET.out.flatten().combine(Channel.fromList(cfg.models)), cfg_ch)
        models = SPATIAL_TRAIN.out.model        // [model, training]
        report_files = report_files.mix(SPATIAL_TRAIN.out.results.flatten())

        // held-out samples with expression data
        test_in = feats.filter { m, f -> m.role == 'test' }
            .combine(models.map { m, t -> m })
            .filter { meta, f, model -> modelMatches(model, meta) }
            .map { meta, f, model -> [meta, f, file(meta.adata_path), model] }
        SPATIAL_PREDICT_SPOTS(test_in)
        report_files = report_files.mix(SPATIAL_PREDICT_SPOTS.out.flatten())

        // images without expression data: whole-slide maps
        pred_in = ch_rows.filter { it.role == 'predict' }
            .combine(models.map { m, t -> m })
            .filter { m, model -> modelMatches(model, m) }
            .map { m, model -> [slim(m), m.image_file ?: no_file, m.adata_file ?: no_file, m.reference_file ?: no_file, model] }
        SPATIAL_PREDICT_IMAGE(pred_in, cfg_ch)
        report_files = report_files.mix(SPATIAL_PREDICT_IMAGE.out.flatten())

        if ('interpretation' in cfg.tasks) {
            train_imgs = ch_rows.filter { it.role == 'train' }
                .toSortedList { a, b -> a.sample <=> b.sample }
                .map { lst -> [lst.collect { slim(it) }, lst.collect { it.adata_file }, lst.collect { it.image_file ?: no_file }] }
            SPATIAL_INTERPRET(models.combine(train_imgs), cfg_ch)
            report_files = report_files.mix(SPATIAL_INTERPRET.out.flatten())
        }
    }

    if ('pseudotime' in cfg.tasks) {
        roles = cfg.pseudotime.roles instanceof List ? cfg.pseudotime.roles : [cfg.pseudotime.roles]
        pt_in = feats.filter { m, f -> m.role in roles }.map { m, f -> [m, f, file(m.adata_path)] }
        SPATIAL_PSEUDOTIME(pt_in, cfg_ch)
        SPATIAL_ENRICHMENT(SPATIAL_PSEUDOTIME.out.genes.collect(), SPATIAL_PSEUDOTIME.out.gsea.collect().ifEmpty([]), cfg_ch)
        report_files = report_files.mix(SPATIAL_PSEUDOTIME.out.all.flatten(), SPATIAL_ENRICHMENT.out.dir)
    }

    run_params = [mode: params.mode, samplesheet: params.samplesheet, outdir: params.outdir, spatial: cfg]
    SPATIAL_REPORT(report_files.collect(), file(params.samplesheet), run_params, cfg_ch)

    emit:
    report = SPATIAL_REPORT.out
}


workflow SpatialPredict {
    main:
    def cfg = spatialConfig()
    def rows = parseSamplesheet(params.samplesheet)
    def no_file = noFile()
    def cfg_ch = Channel.value(cfg)
    if (!params.models) { error "`--models` (trained *.model.joblib bundles, glob or comma-separated list) is required in spatial_predict mode" }
    def model_list = (params.models instanceof List ? params.models : params.models.toString().split(',') as List)
        .collectMany { p -> file(p.trim(), checkIfExists: true).with { it instanceof List ? it : [it] } }
    if (!model_list) { error "No model bundles found for `--models ${params.models}`" }
    log.info "spatial_predict: ${model_list.size()} model(s) x ${rows.size()} sample(s)"

    ch_rows = Channel.fromList(rows)
    ch_models = Channel.fromList(model_list)

    // samples with expression data: features with the model's own extractor, then evaluation
    spot_in = ch_rows.filter { it.role in ['train', 'test'] }
        .combine(ch_models)
        .filter { m, model -> modelMatches(model, m) }
        .map { m, model -> [slim(m) + [id: "${m.sample}__${model.name.replace('.model.joblib', '')}".toString(),
                                       adata_path: m.adata_file.toString(), model_path: model.toString()],
                            m.adata_file, m.image_file ?: no_file, model] }
    SPATIAL_EXTRACT_FEATURES_FOR_MODEL(spot_in, cfg_ch)
    SPATIAL_PREDICT_SPOTS(SPATIAL_EXTRACT_FEATURES_FOR_MODEL.out.features
        .map { meta, f -> [meta, f, file(meta.adata_path), file(meta.model_path)] })

    img_in = ch_rows.filter { it.role == 'predict' }
        .combine(ch_models)
        .filter { m, model -> modelMatches(model, m) }
        .map { m, model -> [slim(m), m.image_file ?: no_file, m.adata_file ?: no_file, m.reference_file ?: no_file, model] }
    SPATIAL_PREDICT_IMAGE(img_in, cfg_ch)

    report_files = SPATIAL_EXTRACT_FEATURES_FOR_MODEL.out.qc
        .mix(SPATIAL_PREDICT_SPOTS.out.flatten(), SPATIAL_PREDICT_IMAGE.out.flatten())
    run_params = [mode: params.mode, samplesheet: params.samplesheet, models: model_list*.toString(), outdir: params.outdir,
                  spatial: cfg]
    SPATIAL_REPORT(report_files.collect(), file(params.samplesheet), run_params, cfg_ch)

    emit:
    report = SPATIAL_REPORT.out
}
