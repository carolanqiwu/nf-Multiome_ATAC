process ATAC_PREPROCESS {
    label 'process_medium'
    conda '/usersoftware/chanj3/ArchR'
    publishDir "${params.outdir}/atac_preprocess/", mode: 'copy'
    cache 'lenient'

    input:
    tuple val(name), val(rna_h5), val(rna_h5ad), val(rna_seacells_h5ad), val(rna_seacells_dir), val(atac_h5ad), val(fragment_path), val(fragment_index_path)

    output:
    val name, emit: name
    path "${name}_atac_archr", emit: output_dir
    val rna_seacells_h5ad, emit: rna_seacells_h5ad
    val rna_seacells_dir, emit: rna_seacells_dir
    val rna_h5, emit: rna_h5
    val rna_h5ad, emit: rna_h5ad

    script:
    def min_frags = params.min_frags ? "--min_frags ${params.min_frags}" : ""
    def max_ns = params.max_nucleosome_signal ? "--max_nucleosome_signal ${params.max_nucleosome_signal}" : ""
    """
    Rscript ${baseDir}/bin/atac_preprocessing.R \
        -f ${fragment_path} \
        -a ${rna_h5ad} \
        -s ${name} \
        -o ${name}_atac_archr \
        -m ${params.macs3} \
        --min_tss ${params.min_tss} \
        --remove_doublets ${params.remove_doublets.toString().toUpperCase()} \
        --intersect_rna ${params.intersect_rna.toString().toUpperCase()} \
        --cellranger_atac_h5ad ${atac_h5ad} \
        ${min_frags} ${max_ns}
    """
}
