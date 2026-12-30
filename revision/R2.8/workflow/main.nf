nextflow.enable.dsl=2
params.inputs=null
params.outdir=null
process CONTROL_COUNTS {
    tag 'R2.8 four MiSeq controls, per-control deduplication'
    cpus 4
    memory '10 GB'
    publishDir params.outdir, mode: 'copy', overwrite: false
    input:
    path manifest
    output:
    path 'counts'
    script:
    """
    umask 077
    exec python3 -B "${projectDir}/bin/control_counts.py" '${manifest}'
    """
}
workflow {
    if (!params.inputs || !params.outdir) error 'manifest and destination required'
    CONTROL_COUNTS(file(params.inputs, checkIfExists: true))
}
