rule software_versions:
    """Record the versions of the main tools used by the run."""
    output:
        versions="software.versions",
    log:
        "logs/software_versions.log",
    script:
        "../scripts/write_software_versions.py"
