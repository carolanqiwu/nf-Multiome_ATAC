process PAIR_CELLS {
    label 'process_medium'
    container 'library://mamie_wang/nf-scrnaseq/postprocessing.sif:latest'
    containerOptions "--bind ${params.mount}"
    publishDir "${params.outdir}/pair_cells/", mode: 'copy'
    cache 'lenient'

    input:
    val name
    path atac_dir
    val rna_h5ad

    output:
    val name, emit: name
    path "${name}_cell_pairing.csv", emit: pairing_csv
    path "${name}_pairing_summary.csv", emit: summary_csv
    path "${name}_rna.h5ad", emit: rna_h5ad
    path "${name}_atac.h5ad", emit: atac_h5ad

    script:
    """
    export NUMBA_CACHE_DIR=\$PWD
    export MPLCONFIGDIR=\$PWD
    python ${baseDir}/bin/pair_cells.py ${name} ${rna_h5ad} ${atac_dir}
    """
}
