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
    },
}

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

def download_database(database, build, location, database_location):
    """
    Download and decompress the selected database
    """
    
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
        print("Downloaded databases:\n  nucleotide_db = " + nucleotide_db + "\n  translated_db = " + translated_db)
        if not ask_yes_no("Update the BAQLaVa config file to use these databases?"):
            print("BAQLaVa config file not changed.\n" + use_options)
            return

    try:
        original_lines, new_lines = update_config(config_file, "database", settings)
    except (EnvironmentError, ValueError) as error:
        print("WARNING: Unable to update the BAQLaVa config file " + config_file + " (" + str(error) + ")")
        print(use_options)
        return

    diff = list(difflib.unified_diff(original_lines, new_lines,
        fromfile=config_file + " (before)", tofile=config_file + " (after)"))
    if diff:
        print("BAQLaVa config file updated: " + config_file)
        print("Changes to the config file:")
        sys.stdout.writelines(diff)
        if not diff[-1].endswith("\n"):
            print()
    else:
        print("The BAQLaVa config file already uses these databases, no changes made: " + config_file)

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
        help="location (local or remote) to pull the database")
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

        if args.update_config != "no":
            update_database_config(install_location, ask=(args.update_config == "ask"))

    if args.available or not args.download:
        # print the available databases
        print("BAQLaVa Databases ( database : build = location )")
        for database in current_downloads:
            for build, location in current_downloads[database].items():
                print(database+" : "+build+" = "+location)
                
if __name__ == '__main__':
    main()