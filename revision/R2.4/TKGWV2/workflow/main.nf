nextflow.enable.dsl=2
params.inputs=null
params.outdir=null

process TKG_PANEL_JACKKNIFE {
    tag 'R2.4 | TKGWV2 native, shared and shared transversions'
    cpus 12
    memory '24 GB'
    publishDir params.outdir, mode: 'copy', overwrite: false
    input:
    path manifest
    output:
    path 'review'
    script:
    """
    umask 077
    exec python3 -B -u "${projectDir}/bin/driver.py" '${manifest}'
    """
}
workflow {
    if (!params.inputs || !params.outdir) error 'manifest and destination required'
    TKG_PANEL_JACKKNIFE(file(params.inputs, checkIfExists: true))
}
