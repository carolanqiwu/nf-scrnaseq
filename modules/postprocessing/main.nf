process POSTPROCESSING {
    label 'process_medium'
    container "library://mamie_wang/nf-scrnaseq/postprocessing.sif:latest"
    publishDir "${params.outdir}/rna_postprocessing/", mode: 'copy', enabled: !params.final_filter
    publishDir "${params.outdir}/", mode: 'copy', enabled: params.final_filter,
        saveAs: { fn -> fn.replace('_final_filtered_postprocessing', '_final') }
    cache 'lenient'

    input:
    val name
    path scvi_h5ad

    output:
    val "${name}", emit: name
    path "*_postprocessing.h5ad", emit: postprocessing_h5ad
    path "*_postprocessing_scvi.h5ad", emit: postprocessing_scvi_h5ad, optional: true

    script:
    def full  = scvi_h5ad.baseName
    def base = full.contains("__") ? full.split("__", 2)[1] : full
    def scvi_cmd = params.scvi.skip ? "" :
        "python ${baseDir}/bin/postprocessing.py ${scvi_h5ad} ${base}_postprocessing_scvi.h5ad --use_scvi --leiden_res ${params.postprocessing.leiden_res}"
    """
    export NUMBA_CACHE_DIR=\$PWD
    export MPLCONFIGDIR=\$PWD
    python ${baseDir}/bin/postprocessing.py \
        ${scvi_h5ad} \
        ${base}_postprocessing.h5ad \
        --n_pca_components ${params.postprocessing.n_pca_components} \
        --leiden_res ${params.postprocessing.leiden_res}
    ${scvi_cmd}
    """
}
