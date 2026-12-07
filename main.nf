#!/usr/bin/env nextflow

// TODO: nested arguments are not correctly overriden by the parameters file?
// params.args.clustering.method = 'k_means' // default clustering method
params.debug_flag = true
params.mode = 'normal' // [normal, lbp_only, lbp_tsv, grid, spatial, spatial_predict]
params.fair = false
if ( params.mode == 'lbp_tsv' ) {
    params.fair = true // for lbp_tsv fair directive is needed. TODO: optimise this
}

include { checkNextflowVersion } from './lib/nf/utils'

// TODO: change module file names
include { Pipeline as GridPipeline } from './subworkflows/grid_search'
include { Pipeline as NormalPipeline} from './subworkflows/normal'
include { MultiImageLBPTSV } from './subworkflows/other'
include { Spatial; SpatialPredict } from './subworkflows/spatial'

nextflow.enable.dsl = 2

pipeline_version = "0.0.3"

// params.constargs = ''

checkNextflowVersion()

// entry point for the whole tool
workflow {
    // TODO: choose better mode selection condition
    if ( params.mode == 'grid' ) {
        GridPipeline()
    } else if ( params.mode == 'lbp_tsv' ) {
        // TODO: this is more like MultiImage Grid mode
        MultiImageLBPTSV()
    } else if ( params.mode == 'normal' || params.mode == 'lbp_only' ) {
        NormalPipeline()
    } else if ( params.mode == 'spatial' ) {
        Spatial()
    } else if ( params.mode == 'spatial_predict' ) {
        SpatialPredict()
    } else {
        error "Unknown or unsupported mode: `${params.mode}`. Available execution modes are: lbp_only, lbp_tsv, normal, grid, spatial, spatial_predict"
    }
}