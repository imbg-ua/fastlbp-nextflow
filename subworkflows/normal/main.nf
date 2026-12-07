#!/usr/bin/env nextflow


// fair execution is needed for the LBP-only mode
params.fair = false
if ( params.mode == 'lbp_tsv' ) {
    params.fair = true
}

// TODO refactor and set default values for all required params
// params.args.lbp.ncpus = 10

// TODO: BUG: why these parameters have higher priority than those specified in the yaml file?
// it contradicts the docs: https://www.nextflow.io/docs/latest/config.html#configuration-file
if ( !params.args )
    params.args = [:]
if ( !params.args.lbp )
    params.args.lbp = [:]
if ( !params.args.dimred )
    params.args.dimred = [:]
if ( !params.args.clustering )
    params.args.clustering = [:]


// if ( !params.args.lbp_outfile_name )
//     params.args.lbp.outfile_name = 'lbp_module_result.npy'
// if ( !params.args.lbp.img_name )
//     params.args.lbp.img_name = 'lbp_module_result_img_name'
// if ( !params.args.lbp.ncpus )
//     params.args.lbp.ncpus = 10

params.ncpus = 10
params.outfile_name = 'lbp_result.npy'
params.img_name = 'lbp_result'

// params.args.lbp.img_name = 'lbp_module_result'

// TODO: update to new config format (as used in grid_search.nf)
params_args_list = params.args.collect { k, v -> [k, v] }

lbp_params = params.args.lbp.collect { k, v -> [k, v] }
umap_params = params.args.dimred.collect { k, v -> [k, v] }
hdbscan_params = params.args.clustering.collect { k, v -> [k, v] }

include { infoLog;
          checkNextflowVersion;
          getFileBaseName;
          getValueFromParamList } from '../../lib/nf/utils'

nextflow.enable.dsl = 2
pipeline_version = "0.0.3"

checkNextflowVersion()

params.annot_suffix = "_annotation"
params.annot_extension = ""
params.img_extensions = []


process convert_annotations_to_binmask {
    tag "mask preprocessing"
    debug params.debug_flag
    fair params.fair
    publishDir "${params.outdir}/${img_id}", mode: "copy"

    input:
    tuple path(img), path(mask), val(background_val_str)

    output:
    tuple path(img), path(binmask)

    script:
    img_id = img.getBaseName()
    binmask = "binmask.npy"
    background_val = background_val_str ? "--background_val_str \"${background_val_str}\"" : ""
    """
    get_mask.py check_annotations \
        --annotations ${mask} \
        ${background_val} \
        --savefile ${binmask}
    """
} 

process get_tissue_mask {
    tag "${img_id}"
    debug params.debug_flag
    fair params.fair
    publishDir "${params.outdir}/${img_id}", mode: "copy"

    input:
    tuple path(img), val(background_type)

    output:
    tuple path(img), path('pixelmask.npy')

    script:
    img_id = img.getBaseName()
    background_type_param = background_type ? "--background ${background_type}" : ""
    """
    get_mask.py get_mask \
        --img_path ${img} \
        ${background_type_param}
    """
}

process downscale_mask {
    tag "${img_id}"
    debug params.debug_flag
    fair params.fair
    publishDir "${params.outdir}/${img_id}", mode: "copy"

    input:
    tuple path(img), path(pixelmask), val(patchsize)

    output:
    tuple path(img), path(pixelmask), path(savefile)

    script:
    img_id = img.getBaseName()
    savefile = "patchmask.npy"
    """
    get_mask.py downscale_using_patchsize \
        --img_path ${pixelmask} \
        --patchsize ${patchsize} \
        --savefile ${savefile}
    """
}

process fastlbp {
    tag "${img_id}"
    fair params.fair
    debug params.debug_flag
    publishDir "${publish_dir}", mode: "copy"

    input:
    tuple path(img), path(mask), path(patchmask), val(params_str)

    output:
    path("data/tmp/*"), optional: true
    tuple val(img_id), path("data/out/${file(outfile_name_id).getBaseName()}_flattened.npy"), emit: lbp_result_file_flattened, optional: true
    tuple val(img_id), path("data/out/${file(outfile_name_id).getBaseName()}.npy"), emit: lbp_result_file_img

    script:
    img_id = img.getBaseName()
    mask_path = mask ? "--img_mask ${mask}" : ""
    patchmask_path = patchmask ? "--patch_mask ${patchmask}" : ""
    flatten_result = params.mode == 'lbp_only' ? 'False' : 'True'
    save_intermediate_results = params.cache_lbp_results ? 'True' : 'False'

    // with id in the outdir name
    publish_dir = params.mode == 'lbp_only' ? "${params.outdir}" : "${params.outdir}/${img_id}"

    // with id in the filename or not
    outfile_name_id = params.mode == 'lbp_only' ? "${img_id}_${params.outfile_name}" : "${params.outfile_name}"

    // with id in the filename or noe
    img_name_id = params.mode == 'lbp_only' ? "${img_id}_${params.img_name}" : "${params.img_name}"

    """
    run_lbp.py main \
        --img_path ${img} \
        --params_str "${params_str}" \
        --ncpus ${params.ncpus} \
        --outfile_name ${outfile_name_id} \
        ${mask_path} \
        ${patchmask_path} \
        --img_name ${img_name_id} \
        --save_intermediate_results ${save_intermediate_results} \
        --flatten_result ${flatten_result}
    """
}

process dimred {
    tag "${img_id}"
    debug params.debug_flag
    fair params.fair
    publishDir "${params.outdir}/${img_id}", mode: "copy"

    input:
    tuple val(img_id), path(lbp_result_flattened), val(params_str)

    output:
    tuple val(img_id), path("embeddings.npy")

    script:
    """
    run_dimensionality_reduction.py \
        --np_data_path ${lbp_result_flattened} \
        --params_str "${params_str}"
    """
}

process clustering {
    tag "${img_id}"
    debug params.debug_flag
    fair params.fair
    publishDir "${params.outdir}/${img_id}", mode: "copy"

    input:
    tuple val(img_id), path(data), val(params_str)

    output:
    tuple val(img_id), path("clustering_labels.npy")

    script:
    """
    run_clustering.py \
        --np_data_path ${data} \
        --params_str "${params_str}"
    """
}

process labels_to_patch_img {
    tag "${img_id}"
    debug params.debug_flag
    fair params.fair
    publishDir "${params.outdir}/${img_id}", mode: "copy"

    input:
    tuple val(img_id), path(labels_data), path(patchmask), path(lbp_output)

    output:
    tuple val(img_id), path(savefile)

    script:
    savefile = "patch_labels.npy"
    command = patchmask ? "masked_labels_to_patch_img --np_mask_path ${patchmask}" : \
    "labels_to_patch_img --lbp_output_path ${lbp_output}"
    """
    deconvolve_masked_labels.py ${command} \
        --np_labels_path ${labels_data} \
        --savefile ${savefile}
    """
}

// ------------------------------------------------------------------ //
// Preprocessing: build fastLBP inputs for every supported masking mode //
// ------------------------------------------------------------------ //

// Combine images processed with different masking modes into a single channel of
// fastLBP inputs: tuple(img, pixel_mask | [], patch_mask | [], lbp_params)
workflow PrepareLBPInputs {
    take:
    no_mask_imgs    // channel: img
    otsu_imgs       // channel: tuple(img, background_type)
    annotated_imgs  // channel: tuple(img, annotations, background_val_str)

    main:
    def patchsize = getValueFromParamList(lbp_params, 'patchsize')

    get_tissue_mask(otsu_imgs)
    convert_annotations_to_binmask(annotated_imgs)

    get_tissue_mask.out
        .mix(convert_annotations_to_binmask.out)
        .map { img, pixelmask -> tuple(img, pixelmask, patchsize) }
        .set { downscale_me }

    downscale_mask(downscale_me)

    no_mask_imgs
        .map { img -> tuple(img, [], [], lbp_params) }
        .mix(downscale_mask.out.map { img, pixelmask, patchmask -> tuple(img, pixelmask, patchmask, lbp_params) })
        .set { feed_me_into_lbp }

    emit:
    feed_me_into_lbp
}

// ---------------------------------------------------------------------- //
// fastLBP followed (unless in `lbp_only` mode) by dimensionality reduction, //
// clustering and conversion of the cluster labels back to a patch image   //
// ---------------------------------------------------------------------- //
workflow LBPAndDownstream {
    take:
    feed_me_into_lbp // channel: tuple(img, pixel_mask | [], patch_mask | [], lbp_params)

    main:
    fastlbp(feed_me_into_lbp)

    if ( params.mode != 'lbp_only' ) {
        fastlbp.out.lbp_result_file_flattened
            .map { img_id, lbp_result_flattened -> tuple(img_id, lbp_result_flattened, umap_params) }
            .set { feed_me_into_umap }

        dimred(feed_me_into_umap)

        dimred.out
            .map { img_id, embeddings -> tuple(img_id, embeddings, hdbscan_params) }
            .set { feed_me_into_hdbscan }

        clustering(feed_me_into_hdbscan)

        // patch mask (or [] when no mask is used) for each image, keyed by the image id
        feed_me_into_lbp
            .map { img, pixelmask, patchmask, lbp_params_cur -> tuple(getFileBaseName(img), patchmask) }
            .set { image_and_patchmask_ch }

        clustering.out
            .join(image_and_patchmask_ch)
            .join(fastlbp.out.lbp_result_file_img)
            .set { convert_my_labels_to_img }

        labels_to_patch_img(convert_my_labels_to_img)
    }
}

workflow SingleImage {
    def no_mask_imgs = Channel.empty()
    def otsu_imgs = Channel.empty()
    def annotated_imgs = Channel.empty()

    if ( !params.mask ) {
        infoLog("No mask mode")
        no_mask_imgs = Channel.of(params.img_path)
    } else if ( params.mask == "auto" ) {
        infoLog("Otsu mask mode")
        otsu_imgs = Channel.of(tuple(params.img_path, params.background_color))
    } else {
        infoLog("Provided mask mode")
        annotated_imgs = Channel.of(tuple(params.img_path, file(params.mask), params.background_color))
    }

    PrepareLBPInputs(no_mask_imgs, otsu_imgs, annotated_imgs)
    LBPAndDownstream(PrepareLBPInputs.out.feed_me_into_lbp)
}

workflow MultiImage {
    def no_mask_imgs = Channel.empty()
    def otsu_imgs = Channel.empty()
    def annotated_imgs = Channel.empty()

    if ( params.imgs_and_masks_tsv ) {
        // tsv structure: image - mask (path | auto | no | empty) - background_color
        Channel.fromPath(params.imgs_and_masks_tsv)
            .splitCsv(header:true, sep:'\t')
            .map { row ->
            tuple(row.image, row.mask, row.background_color ? row.background_color : "") }
            .branch { img, mask, background_color ->
                without_mask: (mask == "" || mask == null || mask == "no")
                    return img
                otsu_mask: mask == "auto"
                    return tuple(img, background_color)
                with_mask: true
                    return tuple(img, mask, background_color)
            }
            .set { imgs_and_masks_ch_split }

        no_mask_imgs = imgs_and_masks_ch_split.without_mask
        otsu_imgs = imgs_and_masks_ch_split.otsu_mask
        annotated_imgs = imgs_and_masks_ch_split.with_mask

    } else {
        def imgs_pattern
        if ( !params.img_extensions ) {
            imgs_pattern = "${params.imgs_dir}/*"
        } else if ( params.img_extensions.size() > 1 ) {
            imgs_pattern = "${params.imgs_dir}/*.{${params.img_extensions.join(',')}}"
        } else {
            imgs_pattern = "${params.imgs_dir}/*.${params.img_extensions[0]}"
        }
        def imgs_ch = Channel.fromList(files(imgs_pattern))

        if ( !params.masks ) {
            infoLog("No mask mode")
            no_mask_imgs = imgs_ch
        } else if ( params.masks == "auto" ) {
            infoLog("Otsu mask mode")
            otsu_imgs = imgs_ch.map { img -> tuple(img, params.background_color) }
        } else {
            infoLog("Masks directory mode")
            annotated_imgs = imgs_ch.map { img ->
                // use image extension if not provided
                def maskExt = params.annot_extension ? params.annot_extension : img.extension
                def maskFile = file(params.masks) / img.getBaseName() + "${params.annot_suffix}." + maskExt
                tuple(img, maskFile, params.background_color)
            }
        }
    }

    PrepareLBPInputs(no_mask_imgs, otsu_imgs, annotated_imgs)
    LBPAndDownstream(PrepareLBPInputs.out.feed_me_into_lbp)
}

workflow Pipeline {
    if ( params.img_path && !params.imgs_dir )
        SingleImage()
    else
        MultiImage()
}
