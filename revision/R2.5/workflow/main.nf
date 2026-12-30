nextflow.enable.dsl = 2
params.inputs = null
params.outdir = null

process END_SPECIFIC_IBD {
    tag 'R2.5 | ancIBD 0.7: ORT15 and ORT16, two end trims, three directions'
    cpus 4
    memory '18 GB'
    publishDir params.outdir, mode: 'copy', overwrite: false
    input:
    path ledger
    output:
    path 'ibd'
    path 'review'
    script:
    """
    umask 077
    exec python3 -B -u "${projectDir}/bin/ends.py" "${ledger}"
    """
}
workflow {
    if (!params.outdir || !params.inputs) error 'Need input ledger and output folder'
    END_SPECIFIC_IBD(file(params.inputs, checkIfExists:true))
}
