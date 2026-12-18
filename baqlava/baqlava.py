#!/usr/bin/env python
"""
BAQLaVa: run module
Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:
The above copyright notice and this permission notice shall be included in
all copies or substantial portions of the Software.
THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
THE SOFTWARE.
"""

import os
import sys
from glob import glob

# exit with a targeted message if AnADAMA2 (or a module it needs) is missing
from baqlava import check_dependencies
check_dependencies.check_anadama2()

from anadama2 import Workflow
from anadama2.tracked import TrackedExecutable
import tempfile
import logging

# name global logging instance
logger=logging.getLogger(__name__)

# Config Parsers
# try to import the python2 ConfigParser
# if unable to import, then try to import the python3 configparser

try:
    from baqlava import utility_scripts
except ImportError:
    sys.exit("ERROR: Unable to find the baqlava python package." +
        " Please check your install.")

# Config Parsers
# try to import the python2 ConfigParser
# if unable to import, then try to import the python3 configparser
try:
    import ConfigParser as configparser
except ImportError:
    import configparser

class AbsolutePathConfigParser(configparser.ConfigParser):
    def get(self, section, option, **kwargs):
        # Get the raw value from the configuration file.
        value = super().get(section, option, **kwargs)
        # If the value is not absolute, prepend the library directory.
        if os.path.isabs(value):
            return value
        # If the value contains "//", assume it’s a URL and return it as is.
        if '//' in value:
            return value
        # If the value does not contain a slash at all, return it.
        if '/' not in value:
            return value
        # Otherwise, join the value with lib_dir to create an absolute path.
        return os.path.join(lib_dir, value)

lib_dir = os.path.dirname(os.path.abspath(__file__))
config_file=os.path.join(lib_dir,"configs/baqlava.cfg")
config = AbsolutePathConfigParser()
config.read(config_file)
# Setting the version of the workflow and short description

workflow = Workflow(
    version=config.get('metadata','version'),                    #Update the version as needed
    description="Viral Profiling"     #Update the description as needed
    )

###############
# custom args #
###############
workflow.add_argument(
    name = "nucdb",
    desc = "nucleotide database folder to use",
    default = config.get('database','nucleotide_db'))

#workflow.add_argument(
#    name = "nucindex",
#    desc = "nucleotide annotation index to use",
#    default = config.get('utility','idmap_nucl'))

#workflow.add_argument(
#    name = "protindex",
#    desc = "protein annotation index to use",
#    default = config.get('utility','idmap_prot'))

workflow.add_argument(
    name = "threads",
    desc="number of threads for each process to use",
    default=config.get('computation','threads'))

workflow.add_argument(
    name = "protdb",
    desc = "protein database folder to use",
    default = config.get('database','translated_db'))

workflow.add_argument(
    name = "lengthadjust",
    desc = "location of python script used to adjust HUMAnN temp file",
    default = config.get('features','humann_length_adjust'))

workflow.add_argument(
    name = "reconcile-mapped-script",
    desc = "location of python script used to run final reconciliation",
    default = config.get('code','reconcile_mapped_script'))

workflow.add_argument(
    name = "bypass-bacterial-depletion",
    desc = "Using this flag turns OFF bactieral depletion. Input file will be immediately profiled by BAQLaVa.",
    action = 'store_true',
    default = config.get('features','bypass_bacterial_depletion'))

workflow.add_argument(
    name = "bypass-nucleotide-search",
    desc = "Using this flag turns OFF nucleotide search. BAQLaVa will only use protein search in viral profiling.",
    action = 'store_true',
    default = config.get('features','bypass_nucleotide_search'))

workflow.add_argument(
    name = "bypass-translated-search",
    desc = "Using this flag turns OFF translated search. BAQLaVa will only use nucleotide search in viral profiling.",
    action = 'store_true',
    default = config.get('features','bypass_translated_search'))

workflow.add_argument(
    name = "taxonomic-profile",
    desc = "Using this flag supplies a metaphlan generated bacterial species profile to baqlava to deplete bacterial reads rather than running the full metaphlan search.",
    default = config.get('features','taxonomic_profile'))

workflow.add_argument(
    name = "proteome-length",
    desc = "Minimum length of proteome mapped to report in BAQLaVa output.",
    default = config.get('features','proteome_length'))

workflow.add_argument(
    name = "keep-tempfiles",
    desc = "Keep temporary mapping files. This is memory intensive.",
    action = 'store_true',
    default = config.get('features','keep_tempfiles'))

workflow.add_argument(
    name="genome-filtering",
    desc="Level of genome filtering to allow genomes to be represented in a VGB (genomes removed based on probability of plasmid). Options: no-filtering, default, conservative",
    default="default"
)

workflow.add_argument(
    name = "chocophlan-db",
    desc = "ChocoPhlAn nucleotide database folder for HUMAnN to use in the bacterial depletion step. [default: the database HUMAnN is configured with]",
    default = config.get('features','chocophlan_db'))

workflow.add_argument(
    name = "remove-intermediate-output",
    desc = "Remove intermediate output files (bacterially depleted FASTA and tempfile_markers/proteins tables), keeping only the BAQLaVa profile.",
    action = 'store_true',
    default = config.get('features','remove_intermediate_output'))

workflow.add_argument(
    name = "metaphlan-index",
    desc = "MetaPhlAn database (index) for HUMAnN to use in the bacterial depletion step, e.g. mpa_vJun23_CHOCOPhlAnSGB_202403. [default: MetaPhlAn's default database]",
    default = config.get('features','metaphlan_index'))

workflow.add_argument(
    name = "metaphlan-db",
    desc = "Folder holding the MetaPhlAn database (MetaPhlAn --bowtie2db) for the bacterial depletion step. [default: the MetaPhlAn default folder]",
    default = config.get('features','metaphlan_db'))

args = workflow.parse_args()

def resolve_install_path(path):
    """
    Return a relative path that does not exist in the current folder
    from the BAQLaVa install folder if it exists there (e.g. examples/demo.fq)
    """
    if path and not os.path.isabs(path) and not os.path.exists(path):
        install_path = os.path.join(lib_dir, path)
        if os.path.exists(install_path):
            return install_path
    return path

args.input = resolve_install_path(args.input)
args.nucdb = resolve_install_path(args.nucdb)
args.protdb = resolve_install_path(args.protdb)


############ settings based on provided args:

GENOME_FILTERS = {
    "no-filtering": {
        "nucleotide": config.get('utility','idmap_nucl_NF'),
        "translated": config.get('utility','idmap_prot_NF'),
    },
    "default": {
        "nucleotide": config.get('utility','idmap_nucl_D'),
        "translated": config.get('utility','idmap_prot_D'),
    },
    "conservative": {
        "nucleotide": config.get('utility','idmap_nucl_C'),
        "translated": config.get('utility','idmap_prot_C'),
    },
}

nucleotide_idmapping = GENOME_FILTERS[args.genome_filtering]["nucleotide"]
translated_idmapping = GENOME_FILTERS[args.genome_filtering]["translated"]

############################# MAIN

def is_set(value):
    """ Return True for a flag set on the command line or set to True in the config file """
    return value is True or str(value).strip().lower() == "true"

def main():
    ############################
    # function to run workflow #
    ############################

    # exit with a targeted message if a tool or database this run needs is missing
    run_depletion = not is_set(args.bypass_bacterial_depletion)
    check_dependencies.check_dependencies(
        run_depletion = run_depletion,
        run_metaphlan = run_depletion and args.taxonomic_profile == 'False',
        run_nucleotide = not is_set(args.bypass_nucleotide_search),
        run_translated = not is_set(args.bypass_translated_search),
        nucleotide_db = args.nucdb,
        translated_db = args.protdb,
        humann_version = "3.9")

    file_base = args.input.split("/")[-1].split(".")[0]
    output_dir = args.output + "/"
    tempdir = args.output + "/" + file_base + "_temp/"
    baq_dir = args.output + "/" + file_base + "_baqlava/"

    logger.info("Output files will be written to: " + output_dir)
    message="Writing temp files to directory: " + tempdir
    print("\n"+message+"\n")

    # create directories
    os.system("mkdir " + args.output)
    os.system("mkdir " + tempdir)
    os.system("mkdir " + baq_dir)

    log_file = os.path.join(output_dir, file_base + "_baqlava.log")
    logging.basicConfig(
     filename=log_file,
     level=logging.INFO,
     format= '[%(asctime)s] {%(pathname)s:%(lineno)d} %(levelname)s - %(message)s',
     datefmt='%H:%M:%S',
     force=True)

    # set the name of the log file
    #log_file=os.path.join(output_dir,config.file_basename+"_0.log")

    # change file name if set
    #if args.o_log:
    #    log_file=args.o_log

    # configure the logger
    #logging.basicConfig(filename=log_file,format='%(asctime)s - %(name)s - %(levelname)s: %(message)s',
    #    level=getattr(logging,args.log_level), filemode='w', datefmt='%m/%d/%Y %I:%M:%S %p')


    # warn if the demo databases installed with BAQLaVa are being used
    demo_db_folder = os.path.join(lib_dir, "examples")
    demo_dbs = [db for db in [args.nucdb, args.protdb]
        if os.path.abspath(db).startswith(demo_db_folder + os.sep)]
    if demo_dbs:
        message = ("WARNING: Using the BAQLaVa demo databases (" + ", ".join(demo_dbs) + "). " +
            "These are for testing the install only. To profile samples, download the full databases with: " +
            "baqlava_database --download database baqlava-db <FOLDER>")
        logger.warning(message)
        print("\n" + message + "\n")

    # MetaPhlAn database for HUMAnN to use in the bacterial depletion step
    # (default: MetaPhlAn's own default database; see the readme for the databases each HUMAnN version accepts)
    metaphlan_options = "-t rel_ab"
    if args.metaphlan_index != 'False':
        metaphlan_options += " --index " + args.metaphlan_index
    if args.metaphlan_db != 'False':
        metaphlan_options += " --bowtie2db " + os.path.abspath(args.metaphlan_db)
    metaphlan_option = "--metaphlan-options '" + metaphlan_options + "' "

    # use a custom ChocoPhlAn database for bacterial depletion if provided
    if args.chocophlan_db != 'False':
        chocophlan_option = "--nucleotide-database " + os.path.abspath(args.chocophlan_db)
    else:
        chocophlan_option = ""

    if args.bypass_bacterial_depletion == True:
        # NO UPSTREAM BACTERIAL DEPLETION

        if args.bypass_nucleotide_search == True:
            # BYPASSING NUCLEOTIDE SEARCH
            pass
        else:

            # NUCLEOTIDE SEARCH:
            # FIRST RUN & CALCULATE AT 25% COVERAGE:
            workflow.add_task(
                "humann --input [depends[0]] --output [args[0]] --bypass-nucleotide-index --nucleotide-database [n_db] --id-mapping [idx] --threads [threads] --bypass-translated-search --output-basename [args[1]] --nucleotide-subject-coverage-threshold 25",
                depends = [args.input],
                args = [baq_dir, file_base + "_nucleotide"],
                targets = [baq_dir + file_base + "_nucleotide_genefamilies.tsv"],
                n_db = os.path.abspath(args.nucdb),
                idx = os.path.abspath(nucleotide_idmapping),
                threads = args.threads,
                name = "Running BAQLaVa Nucleotide Search")

            workflow.add_task(
                "mv [depends[0]] [targets[0]]",
                depends = [baq_dir + file_base + "_nucleotide_genefamilies.tsv"],
                targets = [baq_dir + file_base + "_nucleotide_25_genefamilies.tsv"])

            # USE FIRST RUN TO CALCULATE AT 50% COVERAGE:
            workflow.add_task(
                "humann --input [depends[0]] --output [args[0]] --bypass-nucleotide-index --nucleotide-database [n_db] --id-mapping [idx] --threads [threads] --bypass-translated-search --output-basename [args[1]] --nucleotide-subject-coverage-threshold 50 --resume",
                depends = [args.input, baq_dir + file_base + "_nucleotide_25_genefamilies.tsv"],
                args = [baq_dir, file_base + "_nucleotide"],
                targets = [baq_dir + file_base + "_nucleotide_genefamilies.tsv"],
                n_db = os.path.abspath(args.nucdb),
                idx = os.path.abspath(nucleotide_idmapping),
                threads = args.threads,
                name = "Calculating Marker Coverage & Abundance")

            workflow.add_task(
                "mv [depends[0]] [targets[0]]",
                depends = [baq_dir + file_base + "_nucleotide_genefamilies.tsv", baq_dir + file_base + "_nucleotide_25_genefamilies.tsv"],
                targets = [baq_dir + file_base + "_nucleotide_50_genefamilies.tsv"])

        if args.bypass_translated_search == True:
       	    # BYPASSING TRANSLATED SEARCH
            pass
       	else:
            # TRANSLATED SEARCH:
            workflow.add_task(
                "humann --input [depends[0]] --output [args[0]] --id-mapping [idx] --protein-database [p_db] --threads [threads] --bypass-nucleotide-search --output-basename [args[1]] --translated-subject-coverage-threshold 50",
                depends = [args.input],
                args = [baq_dir, file_base + "_translated"],
                targets = [baq_dir + file_base + "_translated_genefamilies.tsv"],
                p_db = os.path.abspath(args.protdb),
                idx = os.path.abspath(translated_idmapping),
                threads = args.threads,
                name = "Running BAQLaVa Translated Search")

        # NOW RECONCILE GENEFAMILIES.TSV FILES BASED ON PROCESESS RUN:
        if args.bypass_nucleotide_search == 'False' and args.bypass_translated_search == True:

            workflow.add_task("python [script] [mode] [depends[0]] [depends[1]] [args[0]] [depends[2]] [proteomelen] [targets[0]] [targets[1]] [args[0]]",
            script = args.reconcile_mapped_script,
            mode = "1",
            proteomelen = args.proteome_length,
            args = ["NA"],
            depends = [baq_dir + file_base + "_nucleotide_25_genefamilies.tsv", baq_dir + file_base + "_nucleotide_50_genefamilies.tsv", args.input],
            targets = [output_dir + file_base + "_BAQLaVa_profile.txt", output_dir + file_base + "_tempfile_markers.txt"],
            name = "Making BAQLaVa Viral Profile")

        elif args.bypass_nucleotide_search == True and args.bypass_translated_search == 'False':

            workflow.add_task("python [script] [mode] [args[0]] [args[0]] [depends[0]] [args[0]] [proteomelen] [targets[0]] [args[0]] [targets[1]]",
            script = args.reconcile_mapped_script,
            mode = "2",
            proteomelen = args.proteome_length,
            args = ["NA"],
            depends = [baq_dir + file_base + "_translated_genefamilies.tsv"],
            targets = [output_dir + file_base + "_BAQLaVa_profile.txt", output_dir + file_base + "_tempfile_proteins.txt"],
            name = "Making BAQLaVa Viral Profile")

        elif args.bypass_nucleotide_search == 'False' and args.bypass_translated_search == 'False':

            workflow.add_task("python [script] [mode] [depends[0]] [depends[1]] [depends[2]] [depends[3]] [proteomelen] [targets[0]] [targets[1]] [targets[2]]",
            script = args.reconcile_mapped_script,
            mode = "3",
            proteomelen = args.proteome_length,
            depends = [baq_dir + file_base + "_nucleotide_25_genefamilies.tsv", baq_dir + file_base + "_nucleotide_50_genefamilies.tsv", baq_dir + file_base + "_translated_genefamilies.tsv", args.input],
            targets = [output_dir + file_base + "_BAQLaVa_profile.txt", output_dir + file_base + "_tempfile_markers.txt", output_dir + file_base + "_tempfile_proteins.txt"],
            name = "Making BAQLaVa Viral Profile")

        else:
            print("ERROR: Incorrect reconciliation task prompted")

    elif args.bypass_bacterial_depletion == 'False':
    # UPSTREAM BACTERIAL DEPLETION

        if args.taxonomic_profile == 'False':
        # PROCEED WITHOUT METAPHLAN TAXONOMIC PROFILE

            workflow.add_task(
                "humann --input [depends[0]] --output [args[0]] --bypass-translated-search --threads [threads] " + metaphlan_option + chocophlan_option,
                depends = [args.input],
                args = [tempdir],
                targets = [tempdir + "/" + file_base + "_humann_temp/" + file_base + "_bowtie2_unaligned.fa"],
                threads = args.threads,
                name = "Running HUMAnN to depete bacterial reads from file")

        else:
        # USE A METAPHLAN TAXONOMIC PROFILE TO AID BACTERIAL DEPLETION

            workflow.add_task(
                "humann --input [depends[0]] --output [args[0]] --bypass-translated-search --threads [threads] --taxonomic-profile [depends[1]] " + metaphlan_option + chocophlan_option,
                depends = [args.input, args.taxonomic_profile],
                args = [tempdir],
                targets = [tempdir + "/" + file_base + "_humann_temp/" + file_base + "_bowtie2_unaligned.fa"],
                threads = args.threads,
                name = "Running HUMAnN to depete bacterial reads from file")

        workflow.add_task(
            "python [len_adj] [depends[0]] [args[0]]",
            depends = [tempdir + "/" + file_base + "_humann_temp/" + file_base + "_bowtie2_unaligned.fa"],
            args = [output_dir],
            targets = [output_dir + file_base + "_bacterial_depleted.fa.gz"],
            len_adj = os.path.abspath(args.lengthadjust),
            name = "Formatting bacterially depleted FASTA file")

        # BAQLAVA VIRAL PROFILING:
        if args.bypass_nucleotide_search == True:
            # BYPASS NUCLEOTIDE SEARCH:
            pass
        else:

            # NUCLEOTIDE SEARCH:
            # FIRST RUN & CALCULATE AT 25% COVERAGE:
            workflow.add_task(
                "humann --input [depends[0]] --output [args[0]] --bypass-nucleotide-index --nucleotide-database [n_db] --id-mapping [idx] --threads [threads] --bypass-translated-search --output-basename [args[1]] --nucleotide-subject-coverage-threshold 25",
                depends = [output_dir + file_base + "_bacterial_depleted.fa.gz"],
                args = [baq_dir, file_base + "_bacterial_depleted_nucleotide"],
                targets = [baq_dir + file_base + "_bacterial_depleted_nucleotide_genefamilies.tsv"],
                n_db = os.path.abspath(args.nucdb),
                idx = os.path.abspath(nucleotide_idmapping),
                threads = args.threads,
                name = "Running BAQLaVa Nucleotide Search")

            workflow.add_task(
                "mv [depends[0]] [targets[0]]",
                depends = [baq_dir + file_base + "_bacterial_depleted_nucleotide_genefamilies.tsv"],
                targets = [baq_dir + file_base + "_bacterial_depleted_nucleotide_25_genefamilies.tsv"])

            # USE FIRST RUN TO CALCULATE AT 50% COVERAGE:
            workflow.add_task(
                "humann --input [depends[0]] --output [args[0]] --bypass-nucleotide-index --nucleotide-database [n_db] --id-mapping [idx] --threads [threads] --bypass-translated-search --output-basename [args[1]] --nucleotide-subject-coverage-threshold 50 --resume",
                depends = [output_dir + file_base + "_bacterial_depleted.fa.gz", baq_dir + file_base + "_bacterial_depleted_nucleotide_25_genefamilies.tsv"],
                args = [baq_dir, file_base + "_bacterial_depleted_nucleotide"],
                targets = [baq_dir + file_base + "_bacterial_depleted_nucleotide_genefamilies.tsv"],
                n_db = os.path.abspath(args.nucdb),
                idx = os.path.abspath(nucleotide_idmapping),
                threads = args.threads,
                name = "Calculating Marker Coverage & Abundance")

            workflow.add_task(
                "mv [depends[0]] [targets[0]]",
                depends = [baq_dir + file_base + "_bacterial_depleted_nucleotide_genefamilies.tsv", baq_dir + file_base + "_bacterial_depleted_nucleotide_25_genefamilies.tsv"],
                targets = [baq_dir + file_base + "_bacterial_depleted_nucleotide_50_genefamilies.tsv"])

        if args.bypass_translated_search == True:
            # BYPASS TRANSLATED SEARCH
            pass
        else:
            # TRANSLATED SEARCH:
            workflow.add_task(
                "humann --input [depends[0]] --output [args[0]] --id-mapping [idx] --protein-database [p_db] --threads [threads] --bypass-nucleotide-search --output-basename [args[1]] --translated-subject-coverage-threshold 50",
                depends = [output_dir + file_base + "_bacterial_depleted.fa.gz"],
                args = [baq_dir, file_base + "_bacterial_depleted_translated"],
                targets = [baq_dir + file_base + "_bacterial_depleted_translated_genefamilies.tsv"],
                p_db = os.path.abspath(args.protdb),
                idx = os.path.abspath(translated_idmapping),
                threads = args.threads,
                name = "Running BAQLaVa Translated Search")

        # NOW RECONCILE GENEFAMILIES.TSV FILES BASED ON PROCESESS RUN:

        if args.bypass_nucleotide_search == 'False' and args.bypass_translated_search == True:

            workflow.add_task("python [script] [mode] [depends[0]] [depends[1]] [args[0]] [depends[2]] [proteomelen] [targets[0]] [targets[1]] [args[0]]",
            script = args.reconcile_mapped_script,
            mode = "1",
            proteomelen = args.proteome_length,
            args = ["NA"],
            depends = [baq_dir + file_base + "_bacterial_depleted_nucleotide_25_genefamilies.tsv", baq_dir + file_base + "_bacterial_depleted_nucleotide_50_genefamilies.tsv", args.input],
            targets = [output_dir + file_base + "_BAQLaVa_profile.txt", output_dir + file_base + "_tempfile_markers.txt"],
            name = "Making BAQLaVa Viral Profile")

        elif args.bypass_nucleotide_search == True and args.bypass_translated_search == 'False':

            workflow.add_task("python [script] [mode] [args[0]] [args[0]] [depends[0]] [args[0]] [proteomelen] [targets[0]] [args[0]] [targets[1]]",
            script = args.reconcile_mapped_script,
            mode = "2",
            proteomelen = args.proteome_length,
            args = ["NA"],
            depends = [baq_dir + file_base + "_bacterial_depleted_translated_genefamilies.tsv"],
            targets = [output_dir + file_base + "_BAQLaVa_profile.txt", output_dir + file_base + "_tempfile_proteins.txt"],
            name = "Making BAQLaVa Viral Profile")

        elif args.bypass_nucleotide_search == 'False' and args.bypass_translated_search == 'False':

            workflow.add_task("python [script] [mode] [depends[0]] [depends[1]] [depends[2]] [depends[3]] [proteomelen] [targets[0]] [targets[1]] [targets[2]]",
            script = args.reconcile_mapped_script,
            mode = "3",
            proteomelen = args.proteome_length,
            depends = [baq_dir + file_base + "_bacterial_depleted_nucleotide_25_genefamilies.tsv", baq_dir + file_base + "_bacterial_depleted_nucleotide_50_genefamilies.tsv", baq_dir + file_base + "_bacterial_depleted_translated_genefamilies.tsv", args.input],
            targets = [output_dir + file_base + "_BAQLaVa_profile.txt", output_dir + file_base + "_tempfile_markers.txt", output_dir + file_base + "_tempfile_proteins.txt"],
            name = "Making BAQLaVa Viral Profile")


        else:
            print("ERROR: Incorrect reconciliation task prompted")

    else:
        print('ERROR')


    if args.keep_tempfiles == True:
        pass
    else:
        workflow.add_task(
        "rm -r [args[0]]",
        depends = [output_dir + file_base + "_BAQLaVa_profile.txt"],
        args = [baq_dir])

    workflow.add_task(
    "rm -r [args[0]]",
    depends = [output_dir + file_base + "_BAQLaVa_profile.txt"],
    args = [tempdir])

    if args.remove_intermediate_output == True:
        workflow.add_task(
        "rm -f [args[0]] [args[1]] [args[2]]",
        depends = [output_dir + file_base + "_BAQLaVa_profile.txt"],
        args = [output_dir + file_base + "_bacterial_depleted.fa.gz", output_dir + file_base + "_tempfile_markers.txt", output_dir + file_base + "_tempfile_proteins.txt"])

    workflow.go()


if __name__ == '__main__':
    main()
