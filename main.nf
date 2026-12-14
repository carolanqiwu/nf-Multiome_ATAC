#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { ATAC_QC } from './modules/atac_qc'
include { ATAC_PREPROCESS } from './modules/atac_preprocess'
include { ATAC_INSILICOCHIP } from './modules/atac_insilicochip'
include { ATAC_CHROMVAR } from './modules/atac_chromvar'
include { ATAC_PEAK2GENE } from './modules/atac_peak2gene'
include { PAIR_CELLS } from './modules/pair_cells'
include { ATAC_GETMARKERS } from './modules/atac_getmarkers'
include { ATAC_PREPROCESS_SNAPATAC2 } from './modules/atac_preprocess_SnapATAC2'
include { ATAC_JOINT_EMBEDDING } from './modules/atac_joint_embedding'
include { ATAC_NETWORK_ANALYSIS } from './modules/atac_network_analysis'
include { ATAC_REPORT } from './modules/atac_report'

workflow {
    // Access the samplesheet
    sample_sheet = file(params.samplesheet)

    // Read the sample sheet as a CSV
    sample_sheet_data = sample_sheet.text.readLines().drop(1).collect { it.split(',') }

    // Create a channel from the paths
    ch_input = Channel.from(sample_sheet_data).map { row ->
        def (name, rna_h5, rna_h5ad, rna_seacells_h5ad, rna_seacells_dir, atac_h5ad, fragment_path, fragment_index_path) = row
        return tuple(name, rna_h5, rna_h5ad, rna_seacells_h5ad, rna_seacells_dir, atac_h5ad, fragment_path, fragment_index_path)
    }

    // Run SnapATAC2 instead for preprocessing
    if (params.snapatac2) {
        // Run SnapATAC2 preprocessing
        ATAC_PREPROCESS_SNAPATAC2(ch_input)

        // Run joint embedding
        ATAC_JOINT_EMBEDDING(ATAC_PREPROCESS_SNAPATAC2.out.name, ATAC_PREPROCESS_SNAPATAC2.out.output_dir, ATAC_PREPROCESS_SNAPATAC2.out.rna_h5ad)

        // Run network analysis
        ATAC_NETWORK_ANALYSIS(ATAC_JOINT_EMBEDDING.out.name, ATAC_JOINT_EMBEDDING.out.output_dir)

        // Run report
        ATAC_REPORT(ATAC_NETWORK_ANALYSIS.out.name, ATAC_NETWORK_ANALYSIS.out.output_dir)

    } else {
        if (!params.intersect_rna && !params.skip_peak2gene) {
            error "peak2gene needs RNA for every ATAC cell: set skip_peak2gene = true or intersect_rna = true"
        }

        // Run ATAC QC
        ATAC_QC(ch_input)

        // Run ATAC preprocessing
        ATAC_PREPROCESS(ch_input)

        // Run In Silico CHIP (learned from cells with RNA metacells only)
        if (params.skip_insilicochip) {
            ischip_pkl = Channel.value([])
        } else {
            ATAC_INSILICOCHIP(ATAC_PREPROCESS.out.name, ATAC_PREPROCESS.out.output_dir, ATAC_PREPROCESS.out.rna_seacells_h5ad, ATAC_PREPROCESS.out.rna_seacells_dir, ATAC_PREPROCESS.out.rna_h5, ATAC_PREPROCESS.out.rna_h5ad)
            ischip_pkl = ATAC_INSILICOCHIP.out.output_pkl
        }
        atac = params.skip_insilicochip ? ATAC_PREPROCESS.out : ATAC_INSILICOCHIP.out
        atac_dir = params.skip_insilicochip ? ATAC_PREPROCESS.out.output_dir : ATAC_INSILICOCHIP.out.arrow_dir

        // Run ChromVAR
        ATAC_CHROMVAR(atac.name, atac_dir, ischip_pkl, atac.rna_h5, atac.rna_h5ad)

        // Run Peak2Gene
        if (!params.skip_peak2gene) {
            // rna_h5 must contain gene intervals; params.peak2gene_rna_h5 overrides the samplesheet file (single-sample runs)
            p2g_rna_h5 = params.peak2gene_rna_h5 ? Channel.value(params.peak2gene_rna_h5) : ATAC_CHROMVAR.out.rna_h5
            ATAC_PEAK2GENE(ATAC_CHROMVAR.out.name, ATAC_CHROMVAR.out.out_dir, p2g_rna_h5, ATAC_CHROMVAR.out.rna_h5ad)
        }

        // Last step: pair RNA and ATAC cells by barcode
        if (params.pair_cells) {
            PAIR_CELLS(ATAC_CHROMVAR.out.name, ATAC_CHROMVAR.out.out_dir, ATAC_CHROMVAR.out.rna_h5ad)
        }

        // ATAC_GETMARKERS
        if (!params.skip_getmarkers && !params.skip_peak2gene) {
            ATAC_GETMARKERS(ATAC_PEAK2GENE.out.name, ATAC_PEAK2GENE.out.out_dir, ATAC_PEAK2GENE.out.rna_h5ad)
        }
    }
}
