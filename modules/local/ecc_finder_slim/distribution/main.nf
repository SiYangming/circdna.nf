process ECC_FINDER_DISTRIBUTION {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container 'quay.io/bioinfortools/ecc_finder_slim:1.0.0'

    input:
    tuple val(meta), path(csv)

    output:
    tuple val(meta), path("${prefix}.distribution.png"), emit: distribution
    path "versions.yml"                                , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    python <<PYEOF
    import pandas as pd
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    # Layouts: 4-col (refID,start,end,read_count) legacy;
    #          6-col official (refID,start,end,read_number,repeat_unit,ecc_len);
    #          7-col black-box (chr,start,end,num_s,num_d,len,coverage).
    try:
        df = pd.read_csv('${csv}', sep='\\t', header=None)
    except pd.errors.EmptyDataError:
        df = pd.DataFrame()

    if df.empty:
        lengths = pd.Series(dtype=float)
    else:
        ncol = df.shape[1]
        lengths = pd.to_numeric(df.iloc[:, 5], errors='coerce') if ncol >= 6 \\
            else pd.to_numeric(df.iloc[:, 2], errors='coerce') - pd.to_numeric(df.iloc[:, 1], errors='coerce')
        lengths = lengths[lengths.notna() & (lengths > 0)]

    fig, ax = plt.subplots(figsize=(8, 5))
    if len(lengths):
        ax.hist(lengths, bins=50, color='steelblue', edgecolor='white')
        ax.set_xlabel('eccDNA length (bp)')
        ax.set_ylabel('count')
        ax.set_title('eccDNA size distribution (n = {})'.format(len(lengths)))
    else:
        ax.text(0.5, 0.5, 'no candidates', ha='center', va='center')
        ax.set_axis_off()
    fig.tight_layout()
    fig.savefig('${prefix}.distribution.png', dpi=150)
    PYEOF

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ecc_finder_slim: 1.0.0
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.distribution.png
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ecc_finder_slim: 1.0.0
    END_VERSIONS
    """
}
