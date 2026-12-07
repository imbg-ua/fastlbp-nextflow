#!/usr/bin/env nextflow


// TODO: add script-specific default params

pipeline_version = "0.0.3"
nextflow.enable.dsl = 2

params.debug_flag = true

include { infoLog;
          checkNextflowVersion } from '../../lib/nf/utils'


checkNextflowVersion()


include { RunFastLBPAndPrepareForNextStep } from '../../modules/feature_extraction'

include { RunDimRedAndPrepareForNextStep } from '../../modules/dimensionality_reduction'

include { RunClustering } from '../../modules/clustering'

include { GetTissuePatchMask;
          GetTissuePatchMaskFromAnnnotations } from '../../modules/mask_utils'

include { calculate_unsupervised_clustering_score } from '../../modules/metrics'
include { generate_report } from '../../modules/reporting'

include { LabelsToPatchImage;
          copy_files_to_target_dir;
          combinations_metadata_to_tsv;
          GetParameterCombinations;
          ParameterCombinationsToMap; 
          AllCombinationsToHashes } from '../../modules/utils'

// Grid search over all parameter combinations for a single image.
// The masking mode is selected with `params.mask`: none, `auto` (Otsu) or a path to annotations.
workflow GridSearch {

    take:
    lbp_combinations_hash_outdir
    umap_combinations_hash_outdir
    hdbscan_combinations_hash_outdir

    main:
    def all_downscale_outputs = null
    def mask_for_report = null // channel with the mask to display in the report (Otsu mode)
    def annot_for_report = []  // static annotations path to display in the report

    if ( !params.mask ) {
        infoLog("No mask mode")

        lbp_combinations_hash_outdir
            .map { lbp_params_str, lbp_params ->
            tuple(lbp_params_str, params.img_path, [], [], lbp_params) }
            .set { feed_me_into_lbp }

    } else if ( params.mask == "auto" ) {
        infoLog("Otsu mask mode")

        GetTissuePatchMask(Channel.of(tuple(params.img_path, params.background_color)),
                           lbp_combinations_hash_outdir)
        feed_me_into_lbp = GetTissuePatchMask.out.feed_me_into_lbp
        all_downscale_outputs = GetTissuePatchMask.out.all_downscale_outputs
        mask_for_report = GetTissuePatchMask.out.mask_for_report

    } else {
        infoLog("Mask/annotations mode")

        GetTissuePatchMaskFromAnnnotations(Channel.of([params.img_path, params.mask, params.background_color]),
                                           lbp_combinations_hash_outdir)
        feed_me_into_lbp = GetTissuePatchMaskFromAnnnotations.out.feed_me_into_lbp
        all_downscale_outputs = GetTissuePatchMaskFromAnnnotations.out.all_downscale_outputs
        annot_for_report = params.mask
    }

    RunFastLBPAndPrepareForNextStep(feed_me_into_lbp, umap_combinations_hash_outdir)
    all_lbp_outputs = RunFastLBPAndPrepareForNextStep.out.all_lbp_outputs
    feed_me_into_umap = RunFastLBPAndPrepareForNextStep.out.next_step_inputs_channel
    lbp_img = RunFastLBPAndPrepareForNextStep.out.lbp_result_img

    RunDimRedAndPrepareForNextStep(feed_me_into_umap, hdbscan_combinations_hash_outdir)
    all_umap_outputs = RunDimRedAndPrepareForNextStep.out.all_dimred_outputs
    feed_me_into_hdbscan = RunDimRedAndPrepareForNextStep.out.next_step_inputs_channel

    RunClustering(feed_me_into_hdbscan)
    all_hdbscan_outputs = RunClustering.out.all_clustering_outputs

    // connect LBP outputs to corresponding masks used
    lbp_img
        .join(feed_me_into_lbp)
        .set { lbp_and_masks }

    // connect clustering result to the LBP result and the mask used for the same LBP run
    all_hdbscan_outputs
        .combine(lbp_and_masks)
        .filter { it[0].toString().contains(it[2].toString()) } // clustering_outdir, clustering_labels_path, lbp_outdir, lbp_img_path, img_path, pixelmask_path, patchmask_path, lbp_params
        .map { clustering_outdir, clustering_labels_path, lbp_outdir, lbp_img_path, img_path, pixelmask_path, patchmask_path, lbp_params ->
        tuple(clustering_outdir, clustering_labels_path, patchmask_path, lbp_img_path) }
        .set { convert_me_back_to_image }

    LabelsToPatchImage(convert_me_back_to_image)
    all_deconvolved_images_outputs = LabelsToPatchImage.out.all_deconvolved_images_outputs

    // outputs of every step to be saved in the run (parameter combination hash) directory
    def all_step_outputs = [all_lbp_outputs, all_umap_outputs, all_hdbscan_outputs, all_deconvolved_images_outputs]
    if ( all_downscale_outputs != null )
        all_step_outputs = [all_downscale_outputs] + all_step_outputs

    // if integer annotations are provided, calculate Jaccard scores for runs with
    // respect to annotations and do cluster matching in a greedy fashion
    if ( params.mask && params.mask != "auto" && params.integer_annot ) {
        all_deconvolved_images_outputs
            .map { patch_img_outdir, patch_img ->
            tuple(patch_img_outdir, params.integer_annot, patch_img) }
            .set { runs_to_calculate_eval_metric }

        calculate_unsupervised_clustering_score(runs_to_calculate_eval_metric)

        calculate_unsupervised_clustering_score.out
            .map { metrics_outdir, all_pairs_csv, pairs_max_csv ->
            tuple(metrics_outdir, [all_pairs_csv, pairs_max_csv]) }
            .set { calculated_metrics_outputs }

        all_step_outputs = all_step_outputs + [calculated_metrics_outputs]
    }

    AllCombinationsToHashes(all_step_outputs)
    data_to_save = AllCombinationsToHashes.out.data_to_save
    dir_and_hash = AllCombinationsToHashes.out.dir_and_hash

    // one item per output file; steps with several outputs (e.g. metrics) are given as lists
    data_to_save
        .flatMap { params_hash, all_outputs ->
        all_outputs
            .collectMany { step_output -> step_output instanceof List ? step_output : [step_output] }
            .collect { step_dataa -> tuple("${params.outdir}/${params_hash}", step_dataa) } }
        .set { dirs_and_data_to_save }

    copy_files_to_target_dir(dirs_and_data_to_save)

    dir_and_hash
        .toList()
        .set { combinations_metadata }

    combinations_metadata_to_tsv(combinations_metadata)

    // wait until all processes finish before generating the report
    combinations_metadata_to_tsv.out.collect()
        .map { tuple(params.img_path, params.outdir) }
        .set { data_for_report }

    if ( mask_for_report != null ) {
        data_for_report
            .combine(mask_for_report)
            .map { imgg, outdirr, maskk -> tuple(imgg, maskk, outdirr) }
            .set { report_inputs }
    } else {
        data_for_report
            .map { imgg, outdirr -> tuple(imgg, annot_for_report, outdirr) }
            .set { report_inputs }
    }

    generate_report(report_inputs)
}


workflow SingleImage {

    GetParameterCombinations()

    lbp_combinations = GetParameterCombinations.out.lbp_combinations
    umap_combinations = GetParameterCombinations.out.umap_combinations
    hdbscan_combinations = GetParameterCombinations.out.hdbscan_combinations

    // generate output dir names for each combination of parameters
    
    lbp_combinations_hash_outdir = ParameterCombinationsToMap(lbp_combinations)
    umap_combinations_hash_outdir = ParameterCombinationsToMap(umap_combinations)
    hdbscan_combinations_hash_outdir = ParameterCombinationsToMap(hdbscan_combinations)

    GridSearch(lbp_combinations_hash_outdir,
               umap_combinations_hash_outdir,
               hdbscan_combinations_hash_outdir)
}

// workflow entry point
workflow Pipeline {
    if ( params.img_path && !params.imgs_dir )    
        SingleImage()
    else {
        error """
        Parameter search is available only in SingleImage mode.
        Make sure you provided correct path to the image (`img_path`) and did not set `imgs_dir`.
        """.stripIndent()
    }
}
