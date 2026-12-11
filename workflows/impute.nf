include { samplesheetToList } from 'plugin/nf-schema'

include { BCFTOOLS_FETCH_REGION   } from '../modules/bcftools/fetch_region/main'
include { PLINK2_QC               } from '../modules/plink2/qc/main'
include { SPLIT_SAMPLES           } from '../modules/allelo/split_samples/main'
include { BCFTOOLS_SUBSET         } from '../modules/bcftools/subset/main'
include { EXTRACT_GENETIC_MAP     } from '../modules/allelo/extract_genetic_map/main'
include { MASK_GENOTYPES          } from '../modules/allelo/mask_genotypes/main'
include { BEAGLE                  } from '../modules/beagle/main'
include { PLINK_FILL_MISSING_A2   } from '../modules/plink/fill_missing_a2/main'
include { EVALUATE_IMPUTATION     } from '../modules/allelo/evaluate_imputation/main'
include { BUILD_REPORT            } from '../modules/allelo/build_report/main'
include { BUILD_CLIENT_REPORT     } from '../modules/allelo/build_client_report/main'

workflow IMPUTE {
    main:
    // One entry per locus; every step below runs in parallel across loci.
    ch_regions = channel
        .fromList( samplesheetToList(params.regions, "${projectDir}/assets/schema_regions.json") )
        .map { id, chr, start, end, locus ->
            def meta = [ id: id, chr: chr, start: start, end: end, locus: locus ]
            [ meta, params.panel_url.replace('{chr}', chr) ]
        }

    ch_sample_metadata = channel.value( file(params.sample_metadata, checkIfExists: true) )
    ch_genetic_map_zip = channel.value( file(params.genetic_map, checkIfExists: true) )
    ch_scenarios       = channel.of( 'random', 'array' )

    BCFTOOLS_FETCH_REGION( ch_regions )
    PLINK2_QC( BCFTOOLS_FETCH_REGION.out.vcf, ch_sample_metadata )
    SPLIT_SAMPLES( PLINK2_QC.out.vcf, ch_sample_metadata )
    EXTRACT_GENETIC_MAP( ch_regions.map { meta, url -> meta }, ch_genetic_map_zip )

    // Reference panel and target set, both cut from the QC-filtered VCF.
    ch_qc = PLINK2_QC.out.vcf.map { meta, vcf -> [ meta.id, meta, vcf ] }
    ch_lists = SPLIT_SAMPLES.out.lists.map { meta, reference, target -> [ meta.id, reference, target ] }
    ch_subset_in = ch_qc
        .join( ch_lists )
        .flatMap { id, meta, vcf, reference, target ->
            [ [ meta + [ set: 'reference' ], vcf, reference ], [ meta + [ set: 'target' ], vcf, target ] ]
        }
    BCFTOOLS_SUBSET( ch_subset_in )

    ch_subsets = BCFTOOLS_SUBSET.out.vcf.branch { meta, vcf ->
        reference: meta.set == 'reference'
        target   : meta.set == 'target'
    }
    ch_ref_vcf    = ch_subsets.reference.map { meta, vcf -> [ meta.id, vcf ] }
    ch_target_vcf = ch_subsets.target.map    { meta, vcf -> [ meta.id, vcf ] }

    // Validation experiment: hide genotypes in the target set under two scenarios.
    ch_mask_in = ch_qc
        .map { id, meta, vcf -> [ id, meta ] }
        .join( ch_target_vcf )
        .combine( ch_scenarios )
        .map { id, meta, vcf, scenario -> [ meta + [ scenario: scenario ], vcf ] }
    MASK_GENOTYPES( ch_mask_in )

    ch_map = EXTRACT_GENETIC_MAP.out.map.map { meta, genetic_map -> [ meta.id, genetic_map ] }
    ch_beagle_in = MASK_GENOTYPES.out.typed
        .map { meta, typed -> [ meta.id, meta, typed ] }
        .combine( ch_ref_vcf, by: 0 )
        .combine( ch_map, by: 0 )
        .map { id, meta, typed, reference, genetic_map -> [ meta, reference, typed, genetic_map ] }
    BEAGLE( ch_beagle_in )

    PLINK_FILL_MISSING_A2( MASK_GENOTYPES.out.masked )

    ch_beagle_vcf = BEAGLE.out.vcf.map { meta, vcf -> [ "${meta.id}.${meta.scenario}", vcf ] }
    ch_naive_vcf  = PLINK_FILL_MISSING_A2.out.vcf.map { meta, vcf -> [ "${meta.id}.${meta.scenario}", vcf ] }
    ch_groups     = SPLIT_SAMPLES.out.groups.map { meta, groups -> [ meta.id, groups ] }

    ch_eval_in = MASK_GENOTYPES.out.masked
        .map { meta, masked -> [ meta.id, meta, masked ] }
        .combine( ch_target_vcf, by: 0 )
        .combine( ch_ref_vcf, by: 0 )
        .combine( ch_groups, by: 0 )
        .map { id, meta, masked, truth, reference, groups -> [ "${id}.${meta.scenario}", meta, truth, masked, reference, groups ] }
        .join( ch_beagle_vcf )
        .join( ch_naive_vcf )
        .map { key, meta, truth, masked, reference, groups, beagle, naive -> [ meta, truth, masked, beagle, naive, reference, groups ] }
    EVALUATE_IMPUTATION( ch_eval_in )

    ch_versions = channel.empty().mix(
        BCFTOOLS_FETCH_REGION.out.versions, PLINK2_QC.out.versions, SPLIT_SAMPLES.out.versions,
        BCFTOOLS_SUBSET.out.versions, EXTRACT_GENETIC_MAP.out.versions, MASK_GENOTYPES.out.versions,
        BEAGLE.out.versions, PLINK_FILL_MISSING_A2.out.versions, EVALUATE_IMPUTATION.out.versions
    )

    // Everything the report reads, staged together; file names carry the locus and scenario.
    ch_report_inputs = channel.empty().mix(
        EVALUATE_IMPUTATION.out.by_maf, EVALUATE_IMPUTATION.out.by_population, EVALUATE_IMPUTATION.out.overall,
        EVALUATE_IMPUTATION.out.sites, EVALUATE_IMPUTATION.out.matrix,
        PLINK2_QC.out.summary, SPLIT_SAMPLES.out.summary, MASK_GENOTYPES.out.summary
    ).map { meta, f -> f }.collect()

    BUILD_REPORT(
        ch_report_inputs,
        ch_versions.collectFile(name: 'versions.yml', newLine: true).collect(),
        file(params.regions, checkIfExists: true),
        file(params.trait_associations, checkIfExists: true)
    )

    BUILD_CLIENT_REPORT(
        ch_report_inputs,
        file(params.regions, checkIfExists: true),
        file(params.trait_associations, checkIfExists: true)
    )

    emit:
    report  = BUILD_REPORT.out.report
    summary = BUILD_REPORT.out.summary
}
