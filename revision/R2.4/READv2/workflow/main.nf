nextflow.enable.dsl=2
params.inputs=null
params.outdir=null

process READV2_CORRECTED {
    tag 'R2.4 | READv2 22 autosomes and five medians'
    cpus 4
    memory '8 GB'
    publishDir params.outdir, mode: 'copy', overwrite: false
    input:
    path manifest
    output:
    path 'review'
    path 'corrected'
    script:
    """
    umask 077
    exec python3 -B -u "${projectDir}/bin/driver.py" '${manifest}'
    """
}
workflow {
    if (!params.inputs || !params.outdir) error 'manifest and destination required'
    READV2_CORRECTED(file(params.inputs, checkIfExists: true))
}
