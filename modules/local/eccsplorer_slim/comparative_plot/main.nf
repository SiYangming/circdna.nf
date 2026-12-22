process ECCSPLORER_COMPARATIVE_PLOT {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/eccsplorer_slim:1.0.0--0' :
        'quay.io/bioinfortools/eccsplorer_slim:1.0.0' }"

    input:
    tuple val(meta), path(blast_m6)
    tuple val(meta2), path(norm_csv)

    output:
    tuple val(meta), path("${prefix}_comparative_scatter.png"), emit: scatter
    tuple val(meta), path("${prefix}_eccComp_summary.html"), emit: html
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    # scatter plot via base R (container has no pandas/matplotlib)
    Rscript - <<'REOF'
    norm <- "${norm_csv}"
    prefix <- "${prefix}"
    png(paste0(prefix, "_comparative_scatter.png"), width = 900, height = 700, res = 110)
    ok <- FALSE
    d <- tryCatch(read.delim(norm, check.names = FALSE), error = function(e) NULL)
    if (!is.null(d) && nrow(d) > 0) {
      ci_tr <- min(5, ncol(d))
      ci_co <- if (ncol(d) >= 7) 7 else min(5, ncol(d))
      tr <- suppressWarnings(as.numeric(d[[ci_tr]]))
      co <- suppressWarnings(as.numeric(d[[ci_co]]))
      tr[is.na(tr)] <- 0
      co[is.na(co)] <- 0
      plot(co + 1, tr + 1, log = "xy", pch = 19, col = rgb(0, 0, 0, 0.5),
           xlab = "CO cluster size + 1", ylab = "TR cluster size + 1",
           main = "Comparative cluster scatter")
      ok <- TRUE
    }
    if (!ok) {
      plot.new()
      text(0.5, 0.5, "no candidates / no data")
    }
    dev.off()
    REOF

    hits=0
    if [ -f "${blast_m6}" ]; then hits=\$(grep -c . "${blast_m6}" || true); fi
    printf '<html><body><h1>eccComp summary</h1><p>cluster-candidate blast hits: %s</p><img src="%s" style="max-width:700px"></body></html>\\n' "\${hits}" "${prefix}_comparative_scatter.png" > "${prefix}_eccComp_summary.html"

    echo "'${task.process}':" > versions.yml
    echo "    eccsplorer_slim: 1.0.0" >> versions.yml
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_comparative_scatter.png
    touch ${prefix}_eccComp_summary.html
    echo "'${task.process}':" > versions.yml
    echo "    eccsplorer_slim: 1.0.0" >> versions.yml
    """
}
