
# History #
## v1.2.0-devel TBD
* Installability fixes (also in v1.0.1 and v1.1.2): `baqlava_database --download database demo <FOLDER>` downloads the demo input and demo databases (~52MB, not installed with BAQLaVa to keep the package under the PyPI file size limit) and sets the config file to the demo databases, so `baqlava -i <FOLDER>/demo.fq -o demo_output --bypass-bacterial-depletion` tests an install (a warning is printed when the demo databases are used), and after `baqlava_database --download` BAQLaVa asks whether to update the config file to the downloaded databases and shows the config changes as a diff (`--update-config ask/yes/no`, default ask; without a terminal the config file is updated).
* Added `--metaphlan-index` and `--metaphlan-db` to choose the MetaPhlAn database (and its folder) HUMAnN uses in the bacterial depletion step. By default MetaPhlAn's own default database is used. HUMAnN 4 needs the MetaPhlAn vOct22 database (`mpa_vOct22_CHOCOPhlAnSGB_202403`), see the readme.
* Readme install steps reorganized: install, demo test, full databases (BAQLaVa required; ChocoPhlAn + MetaPhlAn only for bacterial depletion), run.
* When BAQLaVa is installed from a git clone (`pip install .`), `baqlava_database` also updates the config file in the clone, with a note that BAQLaVa reads the installed copy.
* Added targeted error messages for missing dependencies (AnADAMA2, python-leveldb, HUMAnN, MetaPhlAn, bowtie2, DIAMOND, BAQLaVa databases), each with how to install it or the option to skip the step.
* Updated BAQLaVa to compatibility with HUMAnN 4.0-alpha.
* Refactored core BAQLaVa code (baqlava.py) for a more streamlined and maintainable workflow.
* Nucleotide and translated search now run in parallel when both are enabled, reducing wall-clock runtime on multi-core systems.
* Bacterial depletion now fails gracefully: if HUMAnN depletion does not complete, BAQLaVa automatically falls back to the original (non-depleted) input and continues to viral profiling rather than aborting the run.
* Added version and database logging at startup: BAQLaVa, HUMAnN, MetaPhlAn, MPA database, HUMAnN databases, and BAQLaVa databases are now recorded in a per-run log file (`<output>/<sample>_baqlava.log`).
* Added HUMAnN passthrough parameters (`--humann-passthrough-parameters-nucleotide` and `--humann-passthrough-parameters-translated`) to explicitly fix validated search settings (Bowtie2/DIAMOND options, identity/coverage thresholds) independent of HUMAnN version changes.
* Fixed translated search to use the processed (bacterial-depleted) input file rather than the raw input.
* Fixed the pip/PyPI package version not being read from the config file (setup.py looked for it in the wrong folder).
* Added a project description to the PyPI page.
* The bacterially depleted reads are now saved gzipped (`<sample>_bacterial_depleted.fa.gz`) to save space.
* Added `--remove-intermediate-output` to delete everything except the final BAQLaVa profile and run log.
* Added `--chocophlan-db` to use your own ChocoPhlAn database in the bacterial depletion step.

## v1.1.0 06-26-2026
* Added --genome-filtering options to remove contaminant genomes from BAQLaVa VGBs in reponse to users identifying a small number of poorly performing VGBs (suspected plasmid contamination).
* Added a genome_comparison_utility to allow visualization of differences between VGBs at different levels of filtering.

## v1.0.0 03-01-2026
* This version is the same as v0.5.0, but was updated to v1.0 status with the release of the BAQLaVa preprint.

## v0.5.0 01-21-2025
* Automatically installed baqlava databases before the setup
* Added baqlava_databases executable script to download baqlava DB
* Added --keep-tempfiles flag
* Adjusted low abundance coverage estimate to account for sample read length

## v0.4.9 05-31-2024

* Updated protein search to target VGB-specific proteins only
* Updated taxonomy naming (bug fix)
* Added marker & ORF coverage parameters
* Added marker & ORF percent of sites covered parameters
* Changed abundance calculation for segmented genomes

## v0.3.0 03-23-2024

* Final pre-publication of BAQLaVa
* Markerized nucleotide search
* UniClust90 protein families
* Taxonomy addded to all VGBs

## v0.2.0 09-18-2023 ##

* Updated to use of markerized database for nucleotide and protein search.

## v0.1.0 07-20-2023 ##

* Expanded nucleotide database & ICTV genomes only used in protein search.
