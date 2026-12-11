include { samplesheetToList } from 'plugin/nf-schema'

include { BCFTOOLS_FETCH_REGION } from '../modules/bcftools/fetch_region/main'
include { PLINK2_QC             } from '../modules/plink2/qc/main'

workflow IMPUTE {
    main:
    // One entry per locus; every downstream step runs in parallel per locus.
    ch_regions = channel
        .fromList( samplesheetToList(params.regions, "${projectDir}/assets/schema_regions.json") )
        .map { id, chr, start, end, locus ->
            def meta = [ id: id, chr: chr, start: start, end: end, locus: locus ]
            [ meta, params.panel_url.replace('{chr}', chr) ]
        }

    ch_sample_metadata = channel.value( file(params.sample_metadata, checkIfExists: true) )

    BCFTOOLS_FETCH_REGION( ch_regions )
    PLINK2_QC( BCFTOOLS_FETCH_REGION.out.vcf, ch_sample_metadata )
}
