#!/usr/bin/env python

"""
download_db.py

Helper script to download databases for BAQLaVa
Requires an internet connection and Python v3.10+.
"""

import sys
    
# Try to load argparse to check for python v3.10+
try:
    import argparse
except ImportError:
    sys.exit("Please upgrade to Python version v3.10")
    
import os
import shutil
import tarfile
import time
import difflib

# try to import urllib.request.urlretrieve for python3
try:
    from urllib.request import urlretrieve
except ImportError:
    from urllib import urlretrieve

# the locations of the current databases to download
current_downloads={
    # genome/database
    "database" : {
        # database build type
        "baqlava-db" : "https://huttenhower.sph.harvard.edu/baqlava-db/databases.V0.5.tar.gz",
        # demo input and demo databases, to test an install (not installed with BAQLaVa to keep the package small)
        "demo" : "https://raw.githubusercontent.com/biobakery/baqlava/ec0755a7166fffdd90100019c2f97d2c50e3c713/examples/",
    },
}

# the demo files (the "demo" build), from the examples folder of the BAQLaVa repository
DEMO_INPUT = "demo.fq"
DEMO_FILES = [
    DEMO_INPUT,
    "BAQLaVa.V0.5.nucleotide/BAQLaVa_demo_nucleotide_201901b.1.bt2",
    "BAQLaVa.V0.5.nucleotide/BAQLaVa_demo_nucleotide_201901b.2.bt2",
    "BAQLaVa.V0.5.nucleotide/BAQLaVa_demo_nucleotide_201901b.3.bt2",
    "BAQLaVa.V0.5.nucleotide/BAQLaVa_demo_nucleotide_201901b.4.bt2",
    "BAQLaVa.V0.5.nucleotide/BAQLaVa_demo_nucleotide_201901b.rev.1.bt2",
    "BAQLaVa.V0.5.nucleotide/BAQLaVa_demo_nucleotide_201901b.rev.2.bt2",
    "BAQLaVa.V0.5.protein/BAQLaVa_demo_translated_2019_06.dmnd",
]

class ReportHook():
    def __init__(self):
        self.start_time=time.time()
        
    def report(self, blocknum, block_size, total_size):
        """
        Print download progress message
        """
        
        if blocknum == 0:
            self.start_time=time.time()
            if total_size > 0:
                print("Downloading file of size: " + "{:.2f}".format(total_size / (1024.0**3)) + " GB\n")
        else:
            total_downloaded=blocknum*block_size
            status = "{:3.2f} GB ".format(total_downloaded / (1024.0**3))
                    
            if total_size > 0:
                percent_downloaded=total_downloaded * 100.0 / total_size
                # use carriage return plus sys.stdout to overwrite stdout
                download_rate=total_downloaded/(time.time()-self.start_time)
                estimated_time=(total_size-total_downloaded)/download_rate
                estimated_minutes=int(estimated_time/60.0)
                estimated_seconds=estimated_time-estimated_minutes*60.0
                status +="{:3.2f}".format(percent_downloaded) + " %  " + \
                    "{:5.2f}".format(download_rate / (1024.0**2)) + " MB/sec " + \
                    "{:2.0f}".format(estimated_minutes) + " min " + \
                    "{:2.0f}".format(estimated_seconds) + " sec "
            status+="        \r"
            sys.stdout.write(status)
            

def download_tar_and_extract_with_progress_messages(url, filename, folder):
    """
    Download the file at the url
    """
    # check for local file
    local_file = False
    if os.path.isfile(url):
        local_file = True   
 
    if not local_file:
        print("Download URL: " + url) 

    try:
        if not local_file:
            url_handle = urlretrieve(url, filename, reporthook=ReportHook().report)
        else:
            filename = url    
        print("\nExtracting: " + filename)
        tarfile_handle=tarfile.open(filename)
        tarfile_handle.extractall(path=folder)
    except (EnvironmentError, tarfile.ReadError):
        if local_file:
            sys.exit("CRITICAL ERROR: Unable to extract from local file: " + url)
        else:
            sys.exit("CRITICAL ERROR: Unable to download and extract from URL: " + url)

def check_user_database(original, user):
    """ Check that the user database is of the expected version """

    if original.split("/")[-1] == user.split("/")[-1]:
        return True
    else:
        sys.exit("The user database selected does not match that expected: "+original.split("/")[-1])

def download_demo(url, location, database_location=None):
    """
    Download the demo input and demo databases to location
    (or copy them from database_location, e.g. the examples folder of a BAQLaVa git clone)
    """

    for name in DEMO_FILES:
        target = os.path.join(location, name)
        try:
            os.makedirs(os.path.dirname(target), exist_ok=True)
            if database_location:
                source = os.path.join(database_location, name)
                if not os.path.isfile(source):
                    sys.exit("CRITICAL ERROR: Unable to find the demo file: " + source)
                shutil.copyfile(source, target)
            else:
                print("Download URL: " + url + name)
                urlretrieve(url + name, target, reporthook=ReportHook().report)
                print("")
        except EnvironmentError as error:
            sys.exit("CRITICAL ERROR: Unable to install the demo file " + target + " (" + str(error) + ")")

    print("Demo input and demo databases installed: " + location + "\n")
    return location

def download_database(database, build, location, database_location):
    """
    Download and decompress the selected database
    """
    
    if build == "demo" and database in current_downloads and build in current_downloads[database]:
        return download_demo(current_downloads[database][build], location, database_location)

    if database in current_downloads:
        if build in current_downloads[database]:
            # download the database
            downloaded_file=os.path.join(location,current_downloads[database][build].split('/')[-1])
            if database_location:
                check_user_database(current_downloads[database][build],database_location)
                download_tar_and_extract_with_progress_messages(database_location,
                    downloaded_file, location)
            else:
                download_tar_and_extract_with_progress_messages(current_downloads[database][build], 
                    downloaded_file, location)
            
            # remove the download (if not a local file provided by the user)
            if not database_location or (database_location and not os.path.isfile(database_location)):
                try:
                    os.unlink(downloaded_file)
                except EnvironmentError:
                    print("Unable to remove file: " + downloaded_file)
            
            print("Database installed: " + location + "\n")
        else:
            sys.exit("ERROR: Please select an available build.")
    else:
        sys.exit("ERROR: Please select an available database.")
        
    return location

def find_database_folder(location, extensions):
    """
    Return the folder under location holding files with one of the extensions
    (the first one found, searching top-down), or None.
    """

    for root, dirs, files in os.walk(location):
        dirs.sort()
        if any(name.endswith(extensions) for name in files):
            return root
    return None

def update_config(config_file, section, settings, write=True):
    """
    Set the keys in one section of the config file to new values,
    keeping all other lines (including comments) as they are.
    Return the lines before and after the change (written only if write is True).
    """

    with open(config_file) as file_handle:
        lines = file_handle.readlines()
    original_lines = list(lines)

    current_section = None
    updated = set()
    for index, line in enumerate(lines):
        stripped = line.strip()
        if stripped.startswith("[") and stripped.endswith("]"):
            current_section = stripped[1:-1]
        elif current_section == section and "=" in stripped and not stripped.startswith(("#",";")):
            key = stripped.split("=",1)[0].strip()
            if key in settings:
                lines[index] = key + " = " + settings[key] + "\n"
                updated.add(key)

    missing = set(settings) - updated
    if missing:
        raise ValueError("Unable to find " + ", ".join(sorted(missing)) +
            " in section [" + section + "] of " + config_file)

    if write:
        with open(config_file, "w") as file_handle:
            file_handle.writelines(lines)

    return original_lines, lines

# written in the installed package by setup.py when installed from a git clone
SOURCE_FOLDER_RECORD = "source_folder.txt"
# marks the note added to the config file in the git clone
SOURCE_NOTE = "# NOTE: this is the config file in the BAQLaVa git clone, not the one BAQLaVa reads."

def find_source_config(config_file):
    """
    Return the config file in the git clone BAQLaVa was installed from
    (recorded by setup.py), or None if not installed from a git clone,
    the clone was moved or removed, or it is the installed config itself (pip install -e).
    """

    try:
        with open(os.path.join(os.path.dirname(config_file), SOURCE_FOLDER_RECORD)) as file_handle:
            source_folder = file_handle.read().strip()
    except EnvironmentError:
        return None

    source_config = os.path.join(source_folder, "baqlava", "configs", "baqlava.cfg")
    if (not source_folder or not os.path.exists(os.path.join(source_folder, ".git"))
        or not os.path.isfile(source_config)
        or os.path.realpath(source_config) == os.path.realpath(config_file)):
        return None
    return source_config

def add_source_note(lines, config_file):
    """
    Add (or refresh) the note at the top of the config file in the git clone
    saying that BAQLaVa reads the installed config file instead.
    """

    note = [SOURCE_NOTE + "\n",
        "# BAQLaVa reads the installed copy: " + config_file + "\n",
        "# baqlava_database updates both copies; edit the installed copy to change other settings.\n"]
    if lines and lines[0].startswith(SOURCE_NOTE):
        lines = lines[len(note):]
    return note + lines

def write_config_changes(config_file, settings, source_of=None):
    """
    Point the [database] section of the config file at the new databases and print the changes.
    If source_of is set, config_file is the copy in the git clone of the installed config source_of.
    """

    original_lines, new_lines = update_config(config_file, "database", settings, write=False)
    if source_of:
        new_lines = add_source_note(new_lines, source_of)

    if new_lines == original_lines:
        print("The BAQLaVa config file already uses these databases, no changes made: " + config_file)
        return

    with open(config_file, "w") as file_handle:
        file_handle.writelines(new_lines)

    if source_of:
        print("Config file in the BAQLaVa git clone also updated (BAQLaVa does not read this copy): " + config_file)
    else:
        print("BAQLaVa config file updated: " + config_file)
    print("Changes to the config file:")
    diff = list(difflib.unified_diff(original_lines, new_lines,
        fromfile=config_file + " (before)", tofile=config_file + " (after)"))
    sys.stdout.writelines(diff)
    if diff and not diff[-1].endswith("\n"):
        print()

def ask_yes_no(question, default=True):
    """
    Ask a yes/no question on the terminal and return the answer.
    Without a terminal (e.g. a batch job) return the default without asking.
    """

    if not sys.stdin.isatty():
        return default
    prompt = " [Y/n] " if default else " [y/N] "
    while True:
        try:
            answer = input(question + prompt).strip().lower()
        except EOFError:
            return default
        if not answer:
            return default
        if answer in ("y", "yes"):
            return True
        if answer in ("n", "no"):
            return False
        print("Please answer yes or no.")

def update_database_config(location, ask=False):
    """
    Point the BAQLaVa config at the nucleotide (bowtie2) and
    translated (DIAMOND) databases installed in location.
    If ask is set, ask on the terminal before changing the config file.
    Print the changes made to the config file as a diff.
    """

    config_file = os.path.join(os.path.dirname(os.path.abspath(__file__)), "configs", "baqlava.cfg")

    nucleotide_db = find_database_folder(location, (".bt2", ".bt2l"))
    translated_db = find_database_folder(location, (".dmnd",))
    if not nucleotide_db or not translated_db:
        sys.exit("CRITICAL ERROR: Unable to find the nucleotide (.bt2) and translated (.dmnd)" +
            " databases in " + location + " to update the config file.")

    settings = {"nucleotide_db" : nucleotide_db, "translated_db" : translated_db}
    use_options = ("To use these databases, run baqlava with:\n  --nucdb " +
        nucleotide_db + " --protdb " + translated_db)

    if ask:
        print("\nThe BAQLaVa config file sets the databases BAQLaVa uses by default: " + config_file)
        source_config = find_source_config(config_file)
        if source_config:
            print("The copy in the BAQLaVa git clone you installed from will be updated too: " + source_config)
        print("Downloaded databases:\n  nucleotide_db = " + nucleotide_db + "\n  translated_db = " + translated_db)
        if not ask_yes_no("Update the BAQLaVa config file to use these databases?"):
            print("BAQLaVa config file not changed.\n" + use_options)
            return False

    try:
        write_config_changes(config_file, settings)
    except (EnvironmentError, ValueError) as error:
        print("WARNING: Unable to update the BAQLaVa config file " + config_file + " (" + str(error) + ")")
        print(use_options)
        return False

    # keep the config file in the git clone BAQLaVa was installed from (if any) the same
    source_config = find_source_config(config_file)
    if source_config:
        try:
            write_config_changes(source_config, settings, source_of=config_file)
        except (EnvironmentError, ValueError) as error:
            print("WARNING: Unable to update the config file in the BAQLaVa git clone " +
                source_config + " (" + str(error) + ")")

    return True

def parse_arguments(args):
    """
    Parse the arguments from the user
    """
    parser = argparse.ArgumentParser(
        description= "BAQLaVa Databases\n",
        formatter_class=argparse.RawTextHelpFormatter)
    parser.add_argument(
        "--available", 
        action="store_true",
        help="print the available databases\n")
    parser.add_argument(
        "--download", 
        nargs=3,
        metavar=("<database>","<build>","<install_location>"),
        help="download the selected database to the install location\n")
    parser.add_argument(
        "--database-location",
        help="location (local or remote) to pull the database\n" +
            "(for the demo build: a local folder holding the demo files, e.g. examples/ in a BAQLaVa git clone)")
    parser.add_argument(
        "--update-config",
        default="ask",
        choices=["ask","yes","no"],
        help="update the BAQLaVa config file to use the downloaded databases\n" +
            "ask: ask after the download (without a terminal, e.g. in a batch job, update it)\n[DEFAULT: ask]")

    return parser.parse_args()

def main():
    # Parse arguments from the command line
    args=parse_arguments(sys.argv)
    
    if args.download:
        # download the database
        database=args.download[0]
        build=args.download[1]
        location=os.path.abspath(args.download[2])
        
        # create the install location if it does not already exist
        if not os.path.isdir(location):
            try:
                print("Creating directory to install database: " + location)
                os.mkdir(location)
            except EnvironmentError:
                sys.exit("CRITICAL ERROR: Unable to create directory: " + location)
        
        install_location=download_database(database,build,location,args.database_location)

        config_updated = False
        if args.update_config != "no":
            config_updated = update_database_config(install_location, ask=(args.update_config == "ask"))

        if build == "demo":
            demo_command = "baqlava -i " + os.path.join(install_location, DEMO_INPUT) + " -o demo_output --bypass-bacterial-depletion"
            if not config_updated:
                demo_command += (" --nucdb " + find_database_folder(install_location, (".bt2", ".bt2l")) +
                    " --protdb " + find_database_folder(install_location, (".dmnd",)))
            print("\nTest the install with:\n  " + demo_command)

    if args.available or not args.download:
        # print the available databases
        print("BAQLaVa Databases ( database : build = location )")
        for database in current_downloads:
            for build, location in current_downloads[database].items():
                print(database+" : "+build+" = "+location)
                
if __name__ == '__main__':
    main()