"""
check_dependencies.py

Check the software and databases BAQLaVa needs before a run starts,
so a missing dependency fails with a message naming it and how to install it,
instead of a traceback or an error part way through the workflow.
"""

import os
import re
import shutil
import subprocess
import sys

CONDA_INSTALL = "conda install -c conda-forge -c bioconda -c biobakery "
DOWNLOAD_DATABASES = "baqlava_database --download database baqlava-db <FOLDER>"
DOWNLOAD_DEMO = "baqlava_database --download database demo <FOLDER>"

def check_anadama2():
    """
    Import AnADAMA2, the workflow manager BAQLaVa runs on, or exit with
    the package that is missing and how to install it.
    """

    try:
        from anadama2 import Workflow
    except ImportError as error:
        missing = (getattr(error, "name", None) or "").split(".")[0]
        if missing == "anadama2":
            sys.exit("ERROR: AnADAMA2 is not installed in this Python environment (" + sys.executable + ").\n" +
                "BAQLaVa runs on AnADAMA2>=0.10.0. Install it with:\n" +
                "  " + CONDA_INSTALL + "anadama2 python-leveldb\n" +
                "or: pip install anadama2")
        if missing == "leveldb":
            sys.exit("ERROR: AnADAMA2 is installed but the leveldb Python module it needs is missing.\n" +
                "Install it with:\n" +
                "  conda install -c conda-forge python-leveldb\n" +
                "(the conda package 'leveldb' is only the C library, without the Python module)")
        sys.exit("ERROR: Unable to load AnADAMA2 because the Python module '" + (missing or "unknown") +
            "' is missing: " + str(error) + "\nInstall that module in this Python environment (" +
            sys.executable + ") and run BAQLaVa again.")

def tool_version(command):
    """
    Run the version option of a tool and return its output,
    or None and the error if it does not run.
    """

    try:
        process = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
            universal_newlines=True)
    except OSError as error:
        return None, str(error)
    output = ((process.stdout or "") + (process.stderr or "")).strip()
    if process.returncode != 0:
        return None, output
    return output, None

def check_humann_version(required_version):
    """
    Return an error if the HUMAnN on the PATH is not the version BAQLaVa needs (e.g. "3.9"),
    else None. A different minor version of the same major version only prints a warning.
    """

    output, error = tool_version(["humann", "--version"])
    if output is None:
        return ("HUMAnN is on the PATH but 'humann --version' fails, so the HUMAnN install is broken:\n    " +
            (error or "no output").replace("\n", "\n    ") +
            "\n    Reinstall it with: " + CONDA_INSTALL + "humann=" + required_version)

    match = re.search(r"v?(\d+)\.(\d+)", output)
    if not match:
        print("WARNING: Unable to read the HUMAnN version from 'humann --version' (" + output +
            "). BAQLaVa needs HUMAnN " + required_version + ".")
        return None

    found_version = match.group(1) + "." + match.group(2)
    required_major = required_version.split(".")[0]
    if match.group(1) != required_major:
        return ("This BAQLaVa version needs HUMAnN " + required_version + ", but the HUMAnN on the PATH is " +
            found_version + " (" + output + ").\n    Install it with: " + CONDA_INSTALL + "humann=" + required_version)
    if found_version != required_version:
        print("WARNING: This BAQLaVa version is tested with HUMAnN " + required_version +
            ", but the HUMAnN on the PATH is " + found_version + ".")
    return None

def has_files(folder, extensions):
    """ Return True if the folder holds a file ending with one of the extensions """

    if not os.path.isdir(folder):
        return False
    return any(name.endswith(extensions) for name in os.listdir(folder))

def check_dependencies(run_depletion, run_metaphlan, run_nucleotide, run_translated,
    nucleotide_db, translated_db, humann_version=None, humann_install=None):
    """
    Check the tools and databases this run needs and exit with one message
    listing everything missing, with how to install each one.
    run_depletion: the bacterial depletion step runs (HUMAnN with bowtie2)
    run_metaphlan: HUMAnN runs MetaPhlAn in the bacterial depletion step (no --taxonomic-profile)
    run_nucleotide / run_translated: the BAQLaVa nucleotide (bowtie2) / translated (DIAMOND) searches run
    humann_version: the HUMAnN version this BAQLaVa version needs (None: do not check it)
    humann_install: how to install HUMAnN (default: conda install of humann_version)
    """

    problems = []

    # tools: (executable, needed for, how to install, flag to skip the step instead)
    tools = [("humann", True, "all BAQLaVa searches, which run through HUMAnN",
                humann_install or CONDA_INSTALL + "humann" + ("=" + humann_version if humann_version else ""), None),
             ("bowtie2", run_nucleotide or run_depletion,
                " and ".join(step for step, run in [("nucleotide search", run_nucleotide),
                    ("bacterial depletion", run_depletion)] if run),
                CONDA_INSTALL + "bowtie2",
                " ".join(flag for flag, run in [("--bypass-nucleotide-search", run_nucleotide),
                    ("--bypass-bacterial-depletion", run_depletion)] if run)),
             ("diamond", run_translated, "translated search",
                CONDA_INSTALL + "diamond", "--bypass-translated-search"),
             ("metaphlan", run_metaphlan, "bacterial depletion, where HUMAnN runs MetaPhlAn",
                CONDA_INSTALL + "metaphlan", "--bypass-bacterial-depletion")]

    for executable, needed, purpose, install, bypass in tools:
        if needed and not shutil.which(executable):
            message = executable + " was not found on the PATH (needed for " + purpose + ").\n    Install: " + install
            if bypass:
                message += "\n    or skip this step with: " + bypass
            problems.append(message)

    if humann_version and shutil.which("humann"):
        problem = check_humann_version(humann_version)
        if problem:
            problems.append(problem)

    # BAQLaVa databases
    databases = [(run_nucleotide, nucleotide_db, (".bt2", ".bt2l"), "nucleotide", "bowtie2 index files (.bt2)", "--nucdb"),
                 (run_translated, translated_db, (".dmnd",), "translated", "DIAMOND database files (.dmnd)", "--protdb")]
    for needed, folder, extensions, name, files, option in databases:
        if needed and not has_files(folder, extensions):
            problems.append("The BAQLaVa " + name + " database folder " + folder +
                (" has no " + files if os.path.isdir(folder) else " does not exist") +
                ".\n    Download the BAQLaVa databases (this also updates the config) with: " + DOWNLOAD_DATABASES +
                "\n    or, to test the install, the demo input and demo databases with: " + DOWNLOAD_DEMO +
                "\n    or give the folder with: " + option + " <FOLDER>")

    if problems:
        sys.exit("ERROR: BAQLaVa cannot run because of " + str(len(problems)) + " missing " +
            ("dependency" if len(problems) == 1 else "dependencies") + ":\n" +
            "\n".join("  - " + problem for problem in problems) +
            "\nFix these in the environment you run BAQLaVa from (Python: " + sys.executable + ") and run BAQLaVa again.")
