process ATAC_CHROMVAR {
    label 'process_medium'
    conda '/usersoftware/chanj3/ArchR'
    publishDir "${params.outdir}/atac_chromvar/", mode: 'copy'
    cache 'lenient'

    input:
    val name
    path arrow_dir
    path ischip_pkl
    val rna_h5
    val rna_h5ad

    output:
    val name, emit: name
    path "${name}_chromvar", emit: out_dir
    val rna_h5, emit: rna_h5
    val rna_h5ad, emit: rna_h5ad

    script:
    // ischip_pkl is an empty list when in silico ChIP is skipped
    def ischip_arg = ischip_pkl ? "-i ${ischip_pkl} -p ${params.chromvar.python_path}" : ""
    """
    Rscript ${baseDir}/bin/atac_ChromVAR.R \
        -a ${arrow_dir} \
        -o ${name}_chromvar \
        --cisbp ${params.chromvar_cisbp.toString().toUpperCase()} \
        ${ischip_arg}
    """
}
