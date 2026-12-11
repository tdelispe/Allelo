#!/usr/bin/env nextflow

include { validateParameters; paramsSummaryLog } from 'plugin/nf-schema'
include { CALL    } from './workflows/call'
include { IMPUTE  } from './workflows/impute'

workflow {
    // Validate parameters against nextflow_schema.json before any process starts.
    validateParameters()
    log.info paramsSummaryLog(workflow)

    if( params.mode == 'call' ) {
        CALL()
    }
    else if( params.mode == 'impute' ) {
        IMPUTE()
    }
    else {
        error "Unknown --mode '${params.mode}': use 'call' or 'impute'"
    }
}
