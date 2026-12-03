process CASANOVO_SEQUENCE {
    tag "${meta.id}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/casanovo:5.2.1--pyhdfd78af_0'
        : 'biocontainers/casanovo:5.2.1--pyhdfd78af_0'}"

    input:
    tuple val(meta), path(spectra), path(model), path(config)

    output:
    tuple val(meta), path("${prefix}.mztab"), emit: mztab
    tuple val(meta), path("${prefix}.log"), emit: log
    tuple val("${task.process}"), val('casanovo'), eval("HOME=\$PWD casanovo version 2>&1 | sed -nE 's/.*Casanovo Version: ([0-9.]+).*/\\1/p'"), emit: versions_casanovo, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def model_arg = model ? "--model ${model}" : ''
    def config_arg = config ? "--config ${config}" : ''
    """
    export HOME=\$PWD
    export OMP_NUM_THREADS=${task.cpus}
    export MKL_NUM_THREADS=${task.cpus}

    casanovo sequence \\
        ${model_arg} \\
        ${config_arg} \\
        --output_dir . \\
        --output_root ${prefix} \\
        ${args} \\
        ${spectra}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.mztab
    touch ${prefix}.log
    """
}
