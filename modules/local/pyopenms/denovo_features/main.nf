process PYOPENMS_DENOVOFEATURES {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/pyopenms:3.6.0--py312hb2d0698_0'
        : 'biocontainers/pyopenms:3.6.0--py312hb2d0698_0'}"

    input:
    tuple val(meta), path(idxml), path(feature_names), path(mztabs)

    output:
    tuple val(meta), path("${prefix}.idXML"), emit: idxml
    tuple val(meta), path("${prefix}_feature_names.tsv"), emit: feature_names
    tuple val("${task.process}"), val('pyopenms'), eval("pip show pyopenms | grep Version | sed 's/Version: //'"), emit: versions_pyopenms, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}_denovo"
    """
    denovo_features.py \\
        --idxml ${idxml} \\
        --mztab ${mztabs} \\
        --feature_names ${feature_names} \\
        --output ${prefix}.idXML \\
        --feature_names_output ${prefix}_feature_names.tsv
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_denovo"
    """
    touch ${prefix}.idXML
    touch ${prefix}_feature_names.tsv
    """
}
