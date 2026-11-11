/*
 * Prepares the raw or compressed data holding spectra information for the subsequent database search.
 */

//
// MODULE: Loaded from modules/local/
//

include { MS2RESCORE                                                  } from '../../../modules/local/ms2rescore'
include { PYOPENMS_DENOVOFEATURES                                     } from '../../../modules/local/pyopenms/denovo_features'
include { OPENMS_PSMFEATUREEXTRACTOR                                  } from '../../../modules/nf-core/openms/psmfeatureextractor/main'
include {
    OPENMS_PERCOLATORADAPTER ;
    OPENMS_PERCOLATORADAPTER as OPENMS_PERCOLATORADAPTER_GLOBAL
} from '../../../modules/local/openmsthirdparty/percolatoradapter'
include { OPENMS_TEXTEXPORTER as OPENMS_TEXTEXPORTER_GLOBAL           } from '../../../modules/nf-core/openms/textexporter/main'
//
// MODULE: Installed directly from nf-core/modules
//

include { OPENMS_IDMERGER as OPENMS_IDMERGER_GLOBAL                   } from '../../../modules/nf-core/openms/idmerger/main'
include { OPENMS_IDSCORESWITCHER                                      } from '../../../modules/nf-core/openms/idscoreswitcher/main.nf'
include {
    OPENMS_IDFILTER as OPENMS_IDFILTER_Q_VALUE ;
    OPENMS_IDFILTER as OPENMS_IDFILTER_Q_VALUE_GLOBAL ;
    OPENMS_IDFILTER as OPENMS_IDFILTER_GLOBAL
} from '../../../modules/nf-core/openms/idfilter/main'

workflow RESCORE {
    take:
    ch_merged_runs
    ch_denovo_mztabs // channel: [ group id, [ mztab ] ], empty without --denovo
    ch_multiqc_files

    main:
    // Compute features via ms2rescore
    MS2RESCORE(ch_merged_runs)

    if (params.rescoring_engine == 'mokapot') {
        log.warn("The rescoring engine is set to mokapot. This rescoring engine currently only supports psm-level-fdr via ms2rescore.")
        if (params.denovo) {
            log.warn("De novo features are only used with --rescoring_engine percolator. Casanovo results are written to the denovo folder only.")
        }
        if (params.global_fdr) {
            log.warn("Global FDR is currently not supported by mokapot. The global_fdr parameter will be ignored.")
        }
        // Switch comet e-value to mokapot q-value
        OPENMS_IDSCORESWITCHER(MS2RESCORE.out.idxml)
        ch_rescored_runs = OPENMS_IDSCORESWITCHER.out.idxml

        // Filter by mokapot q-value
        OPENMS_IDFILTER_Q_VALUE(ch_rescored_runs.map { group_meta, idxml -> [group_meta, idxml, []] })
        ch_filter_q_value = OPENMS_IDFILTER_Q_VALUE.out.filtered
    }
    else {
        // Add Casanovo agreement features to the MS2Rescore features
        if (params.denovo) {
            MS2RESCORE.out.idxml
                .join(MS2RESCORE.out.feature_names)
                .map { meta, idxml, feature_names -> [meta.id, meta, idxml, feature_names] }
                .join(ch_denovo_mztabs)
                .map { _id, meta, idxml, feature_names, mztabs -> [meta, idxml, feature_names, mztabs] }
                .set { ch_denovo_features_input }
            PYOPENMS_DENOVOFEATURES(ch_denovo_features_input)
            // With --skip_denovo_rescoring the PSMs keep the de novo annotations, but Percolator gets the MS2Rescore features only
            ch_featured_runs = PYOPENMS_DENOVOFEATURES.out.idxml.join(
                params.skip_denovo_rescoring ? MS2RESCORE.out.feature_names : PYOPENMS_DENOVOFEATURES.out.feature_names
            )
        } else {
            ch_featured_runs = MS2RESCORE.out.idxml.join(MS2RESCORE.out.feature_names)
        }

        // Extract PSM features for Percolator
        // Read the feature names into meta so the nf-core module stays generic; -extra is set via ext.args
        ch_featured_runs
            .map { meta, idxml, feature_names ->
                def extra = feature_names.readLines().drop(1).findAll { it.contains('\t') }.collect { it.split('\t', -1) }.findAll { !it[0].contains('psm_file') }.collect { it[1] }
                [meta + [extra_features: extra.join(' ')], idxml]
            }
            .set { ch_psmfeatureextractor_input }

        OPENMS_PSMFEATUREEXTRACTOR(ch_psmfeatureextractor_input)

        // Run Percolator with local FDR
        OPENMS_PERCOLATORADAPTER(OPENMS_PSMFEATUREEXTRACTOR.out.idxml)
        ch_multiqc_files = ch_multiqc_files.mix(OPENMS_PERCOLATORADAPTER.out.feature_weights.map { meta, feature_weights -> feature_weights })
        ch_pout = OPENMS_PERCOLATORADAPTER.out.idxml

        if (params.global_fdr) {
            // Group by search_preset for global FDR. Samples without a preset all share
            // the same params (CLI or defaults), so they correctly group under 'global'.
            OPENMS_IDMERGER_GLOBAL(
                OPENMS_PSMFEATUREEXTRACTOR.out.idxml.map { group_meta, idxml -> [group_meta.findAll { k, _v -> k != 'extra_features' } + [id: group_meta.search_preset ?: 'global'], idxml] }.groupTuple()
            )
            // Run Percolator with global FDR (one per preset group)
            OPENMS_PERCOLATORADAPTER_GLOBAL(OPENMS_IDMERGER_GLOBAL.out.idxml)
            ch_rescored_runs = OPENMS_PERCOLATORADAPTER_GLOBAL.out.idxml
            // Filter by global percolator q-value
            OPENMS_IDFILTER_Q_VALUE_GLOBAL(ch_rescored_runs.map { id, idxml -> [id, idxml, []] })
            // Backfilter: match each local file with its corresponding preset's global FDR file
            OPENMS_IDFILTER_GLOBAL(
                ch_pout.map { group_meta, idxml ->
                    [group_meta.search_preset ?: 'global', group_meta, idxml]
                }.combine(
                    OPENMS_IDFILTER_Q_VALUE_GLOBAL.out.filtered.map { global_meta, idxml -> [global_meta.id, idxml] },
                    by: 0
                ).map { preset, group_meta, local_idxml, global_filtered_idxml ->
                    [group_meta, local_idxml, global_filtered_idxml]
                }
            )
            ch_filter_q_value = OPENMS_IDFILTER_GLOBAL.out.filtered
            // Save globally merged runs in tsv (one per preset group)
            OPENMS_TEXTEXPORTER_GLOBAL(OPENMS_IDFILTER_Q_VALUE_GLOBAL.out.filtered)
        }
        else {
            ch_rescored_runs = ch_pout
            // Filter by percolator q-value
            OPENMS_IDFILTER_Q_VALUE(ch_rescored_runs.map { group_meta, idxml -> [group_meta, idxml, []] })
            ch_filter_q_value = OPENMS_IDFILTER_Q_VALUE.out.filtered
        }
    }

    ch_filter_q_value
        .map { meta, file -> [[id: meta.id], file] }
        .branch { _meta, idxml ->
            non_empty: hasPeptideIdentification(idxml)
            empty:     true
        }
        .set { ch_fdr_branched }

    emit:
    rescored_runs      = ch_rescored_runs.map { meta, file -> [[id: meta.id], file] }
    fdr_filtered       = ch_fdr_branched.non_empty
    fdr_filtered_empty = ch_fdr_branched.empty
    multiqc_files      = ch_multiqc_files
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// True if the idXML holds at least one PSM; stops reading at the first one
def hasPeptideIdentification(idxml) {
    idxml.withReader { reader ->
        reader.lines().anyMatch { line -> line.contains('<PeptideIdentification ') }
    }
}
