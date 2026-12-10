include { samplesheetToList } from 'plugin/nf-schema'

include { FASTP                 } from '../modules/fastp/main'
include { BWAMEM2_INDEX         } from '../modules/bwamem2/index/main'
include { BWAMEM2_MEM           } from '../modules/bwamem2/mem/main'
include { SAMTOOLS_SORT         } from '../modules/samtools/sort/main'
include { SAMTOOLS_MARKDUP      } from '../modules/samtools/markdup/main'
include { SAMTOOLS_INDEX        } from '../modules/samtools/index/main'
include { SAMTOOLS_FLAGSTAT     } from '../modules/samtools/flagstat/main'
include { BCFTOOLS_MPILEUP_CALL } from '../modules/bcftools/mpileup_call/main'
include { BCFTOOLS_NORM         } from '../modules/bcftools/norm/main'
include { BCFTOOLS_FILTER       } from '../modules/bcftools/filter/main'
include { BCFTOOLS_STATS        } from '../modules/bcftools/stats/main'
include { MULTIQC               } from '../modules/multiqc/main'

// Turn all versions.yml files (one block per process) into a MultiQC custom-content table.
def versionsToMultiqcYaml(String text) {
    def rows = []
    def proc = null
    text.readLines().each { line ->
        def header = line =~ /^"(.+)":\s*$/
        def entry  = line =~ /^\s+([^:\s]+):\s*(.+)$/
        if( header ) {
            proc = header[0][1]
        }
        else if( entry && proc ) {
            rows << "<tr><td>${proc}</td><td>${entry[0][1]}</td><td>${entry[0][2]}</td></tr>"
        }
    }
    return """\
id: 'software_versions'
section_name: 'Software versions'
plot_type: 'html'
data: |
  <table class="table table-sm">
  <thead><tr><th>Process</th><th>Tool</th><th>Version</th></tr></thead>
  <tbody>
  ${rows.unique().sort().join('\n  ')}
  </tbody></table>
"""
}

workflow CALL {
    main:
    // 1. samplesheet -> channel of [meta, reads]. In Nextflow the sample identity travels in
    //    `meta` next to the files; Snakemake would use the {sample} wildcard instead.
    ch_reads = channel
        .fromList( samplesheetToList(params.input, "${projectDir}/assets/schema_input.json") )
        .map { sample, fastq_1, fastq_2 ->
            def meta = [ id: sample, single_end: !fastq_2 ]
            [ meta, fastq_2 ? [ fastq_1, fastq_2 ] : [ fastq_1 ] ]
        }

    // 2. reference: a single item, wrapped as a value channel so every sample can reuse it
    ch_fasta = channel.value( [ [ id: 'genome' ], file(params.fasta, checkIfExists: true) ] )

    ch_versions = channel.empty()

    FASTP( ch_reads )
    BWAMEM2_INDEX( ch_fasta )
    BWAMEM2_MEM( FASTP.out.reads, BWAMEM2_INDEX.out.index.first() )
    SAMTOOLS_SORT( BWAMEM2_MEM.out.sam )
    SAMTOOLS_MARKDUP( SAMTOOLS_SORT.out.bam )
    SAMTOOLS_INDEX( SAMTOOLS_MARKDUP.out.bam )
    SAMTOOLS_FLAGSTAT( SAMTOOLS_INDEX.out.bam_bai )
    BCFTOOLS_MPILEUP_CALL( SAMTOOLS_INDEX.out.bam_bai, ch_fasta )
    BCFTOOLS_NORM( BCFTOOLS_MPILEUP_CALL.out.vcf, ch_fasta )
    BCFTOOLS_FILTER( BCFTOOLS_NORM.out.vcf )
    BCFTOOLS_STATS( BCFTOOLS_FILTER.out.vcf )

    ch_versions = ch_versions.mix(
        FASTP.out.versions, BWAMEM2_INDEX.out.versions, BWAMEM2_MEM.out.versions,
        SAMTOOLS_SORT.out.versions, SAMTOOLS_MARKDUP.out.versions, SAMTOOLS_INDEX.out.versions,
        SAMTOOLS_FLAGSTAT.out.versions, BCFTOOLS_MPILEUP_CALL.out.versions, BCFTOOLS_NORM.out.versions,
        BCFTOOLS_FILTER.out.versions, BCFTOOLS_STATS.out.versions
    )

    ch_versions_mqc = ch_versions
        .collectFile( name: 'all_versions.yml', newLine: false, sort: true )
        .map { f -> versionsToMultiqcYaml( f.text ) }
        .collectFile( name: 'software_versions_mqc.yml' )

    // 3. one MultiQC report for all samples: mix every QC file, then collect into one list
    ch_multiqc_files = channel.empty().mix(
        FASTP.out.json.map { meta, f -> f },
        SAMTOOLS_FLAGSTAT.out.flagstat.map { meta, f -> f },
        BCFTOOLS_STATS.out.stats.map { meta, f -> f },
        ch_versions_mqc
    )
    MULTIQC( ch_multiqc_files.collect() )
}
