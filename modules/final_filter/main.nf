process FINAL_FILTER {
    label 'process_medium'
    container 'library://mamie_wang/nf-scrnaseq/postprocessing.sif:latest'
    containerOptions "--bind ${params.mount}"
    publishDir "${params.outdir}/rna_final_filter/", mode: 'copy', pattern: '*.csv'
    cache 'lenient'

    input:
    val name
    path scran_h5ad

    output:
    val "${name}", emit: name
    path "${name}_final_filtered.h5ad", emit: filtered_h5ad
    path "${name}_final_filter_summary.csv", emit: summary

    script:
    """
    export NUMBA_CACHE_DIR=\$PWD
    export MPLCONFIGDIR=\$PWD
    python ${baseDir}/bin/final_filter.py \
        ${scran_h5ad} \
        ${name}_final_filtered.h5ad \
        ${name}_final_filter_summary.csv \
        --name ${name} \
        --min_genes ${params.final_filter_min_genes} \
        --min_cells ${params.final_filter_min_cells} \
        --mito_nmads ${params.final_filter_mito_nmads} \
        --mito_min_pct ${params.final_filter_mito_min_pct}
    """
}
