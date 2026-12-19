  

# ***ATTENTION***  

Before opening a new issue here, please check the appropriate help channel on the [bioBakery Support Forum](https://forum.biobakery.org) and consider opening or commenting on a thread there. 

For more in depth guidance on use, check out the BAQLaVa tutorial [here](https://github.com/biobakery/biobakery/wiki/BAQLaVa)! 

## BAQLaVa User Manual v1.1.2

Bioinformatic Application of Quantification and Labeling of Viral Taxonomy (BAQLaVa)

## Contents ##
- [Requirements](#requirements)
- [Installation](#installation)
- [How to Run](#Running-BAQLaVa)
- [Options](#Options-for-BAQLaVa-runs)
- [Output Data](#BAQLaVa-Output)
- [Creating a Merged Output from Individual Profiles](#Merging-BAQLaVa-Profiles)
- [Processing Paired Metagenomes + Metatranscriptomes](#Paired-MGX---MTX-Data)
- [BAQLaVa Viral Genomes](#BAQLaVa-Full-Length-Genomes)
- [Contributions](#Contributions)
- [Option List](#option-list)


## Requirements:

- HUMAnN 3.9 ([User manual for installation instructions](https://github.com/biobakery/humann))
- MetaPhlAn 4 with a database your HUMAnN version accepts (only for bacterial depletion, see Step 2b). **HUMAnN 3.9 accepts only the vJun23 MetaPhlAn database (`mpa_vJun23_CHOCOPhlAnSGB_202403`)**; it stops with "The MetaPhlAn taxonomic profile provided was not generated with the database version v3 or vJun23" for any other database, e.g. vOct22 or MetaPhlAn's current default vJan26.
- AnADAMA2>=0.10.0 ([User manual for installation instructions](https://github.com/biobakery/anadama2))
- Python>=3.10

The conda install below (Step 1, Option 1) installs all of these.

## Installation:

Installing BAQLaVa takes three steps, plus an optional one:

1. Install the software
2. Install databases  
   a. Demo input and demo databases, to test the install (one small download, `~52MB`)  
   b. Full databases, to profile samples (and, optionally, for bacterial depletion)
3. Run BAQLaVa

### Step 1: Install the software

#### Option 1: Install using conda (recommended)
This installs BAQLaVa together with HUMAnN, MetaPhlAn and AnADAMA2:
```
conda create -n baqlava -c conda-forge -c bioconda -c biobakery baqlava
conda activate baqlava
```

#### Option 2: Install using PyPI
Make sure AnADAMA2, HUMAnN 3.9 and Python>=3.10 are installed and working first.
```
pip install baqlava
```
Please use `--user` flag if you do not have permission to install the tools as a root user.

#### Option 3: Install from GitHub
Make sure AnADAMA2, HUMAnN 3.9 and Python>=3.10 are installed and working first.
```
git clone https://github.com/biobakery/baqlava.git
cd baqlava/
pip install .
```

### Step 2a: Test the install with the demo databases

The demo input and the small demo databases are not installed with BAQLaVa (to keep the package small). Download them (`~52MB`) and test that the install works with these two commands:
```
baqlava_database --download database demo baqlava_demo
baqlava -i baqlava_demo/demo.fq -o demo_output --bypass-bacterial-depletion
```
The first command downloads `demo.fq` and the demo databases into the folder `baqlava_demo` (any folder name works) and then asks whether to update the BAQLaVa config file to use the demo databases: press Enter (yes), and the config changes are shown as a diff. BAQLaVa then uses the demo databases by default until the full databases are downloaded (Step 2b). Use `--update-config yes` to skip the question (e.g. in scripts); without a terminal (e.g. in a batch job) the config file is updated. If you answer no, or the config file is not writable (e.g. a shared install), the second command is printed with the `--nucdb` / `--protdb` options it needs.

Bacterial depletion is skipped, so no MetaPhlAn or ChocoPhlAn database is needed. The test should take no longer than a couple of minutes. In a BAQLaVa git clone the demo files are already in the `examples` folder: `baqlava_database --download database demo baqlava_demo --database-location examples` copies them instead of downloading them.

> **Note:** BAQLaVa runs bacterial depletion by default. Until the bacterial depletion databases are installed (Step 2b: the ChocoPhlAn database and, for HUMAnN 3.9, the MetaPhlAn `mpa_vJun23_CHOCOPhlAnSGB_202403` database, ~42GB together, which take a while to download and install), every run needs `--bypass-bacterial-depletion`.

After the full databases are downloaded (Step 2b), the demo databases can still be used to test the install by naming them:
```
baqlava -i baqlava_demo/demo.fq -o demo_output --nucdb baqlava_demo/BAQLaVa.V0.5.nucleotide/ --protdb baqlava_demo/BAQLaVa.V0.5.protein/ --bypass-bacterial-depletion
```
BAQLaVa prints a warning whenever it runs with the demo databases. They are for testing the install only, not for profiling samples.

### Step 2b: Download the full databases

#### BAQLaVa databases (required)

BAQLaVa requires two databases (`Total size ~1.9GB`):

1) a bowtie2-formatted nucleotide sequence database (`~1.6GB`) and
2) a DIAMOND-formatted protein sequence database (`~0.3GB`).

Download and install them with:
```
baqlava_database --download database baqlava-db /path/to/install_database
```
After the download, `baqlava_database` asks whether to update the BAQLaVa config file (`baqlava/configs/baqlava.cfg` in the install) so that `nucleotide_db` and `translated_db` point to the downloaded databases and BAQLaVa uses them by default (instead of the demo databases, if those were set in Step 2a). If you answer yes, the changes made to the config file are shown as a diff; if you answer no, the `--nucdb` / `--protdb` options to use the downloaded databases are printed instead. Use `--update-config yes` or `--update-config no` to skip the question (e.g. in scripts); without a terminal (e.g. in a batch job) the config file is updated. If the config file is not writable (e.g. a shared install), the download still completes and the `--nucdb` / `--protdb` options are printed.

#### Bacterial depletion databases (optional, needed unless running with `--bypass-bacterial-depletion`)

By default BAQLaVa first removes bacterial reads with HUMAnN, which runs MetaPhlAn and then maps reads to the ChocoPhlAn pangenomes. This needs (`Total size ~42GB`; the downloads take a while):

> **HUMAnN 3.9 requires the MetaPhlAn vJun23 database (`mpa_vJun23_CHOCOPhlAnSGB_202403`).** Install it (2 below) before running BAQLaVa without `--bypass-bacterial-depletion`; with any other MetaPhlAn database HUMAnN 3.9 stops in the bacterial depletion step.

1) the full HUMAnN ChocoPhlAn nucleotide database (`v201901_v31`, `~16GB`):
```
humann_databases --download chocophlan full /path/to/humann_databases
```
2) a MetaPhlAn database that your HUMAnN version accepts. HUMAnN checks the database name in the MetaPhlAn profile, and each HUMAnN release accepts one MetaPhlAn 4 database:

| HUMAnN | MetaPhlAn 4 database accepted |
|---|---|
| 3.6 | `mpa_vJan21_CHOCOPhlAnSGB_202103` |
| 3.7, 3.8 | `mpa_vOct22_CHOCOPhlAnSGB_*` |
| 3.9 | `mpa_vJun23_CHOCOPhlAnSGB_*` |

MetaPhlAn 3 (`v3*`) databases are also accepted by all of these. For HUMAnN 3.9 install the vJun23 database (`~26GB` once installed):
```
metaphlan --install --index mpa_vJun23_CHOCOPhlAnSGB_202403 --bowtie2db /path/to/metaphlan_databases
```
The MetaPhlAn databases are also available at http://cmprod1.cibio.unitn.it/biobakery4/metaphlan_databases .

HUMAnN's UniRef protein database is not needed by BAQLaVa.

`humann_databases` updates the HUMAnN config to the ChocoPhlAn database. By default MetaPhlAn runs with its own default database: the one named in the `mpa_latest` file of its database folder, which `metaphlan --install --index ...` sets to the installed database. If MetaPhlAn's default database is not one your HUMAnN version accepts (with HUMAnN 3.9, anything but vJun23, such as the newest MetaPhlAn database on the server), HUMAnN stops in the bacterial depletion step. To choose the database, give `--metaphlan-index` (e.g. `--metaphlan-index mpa_vJun23_CHOCOPhlAnSGB_202403`) or set it once in the BAQLaVa config (`metaphlan_index` in `[features]`). If the MetaPhlAn database is not in MetaPhlAn's default folder, give the folder with `--metaphlan-db /path/to/metaphlan_databases`, or set it once in the BAQLaVa config (`metaphlan_db` in `[features]`). A ChocoPhlAn database other than the one HUMAnN is configured with can be given with `--chocophlan-db`.

### Step 3: Run BAQLaVa

With the BAQLaVa databases installed you are ready to process samples, see [Running BAQLaVa](#Running-BAQLaVa) below:

- with bacterial depletion (default; needs the ChocoPhlAn and MetaPhlAn vJun23 databases from Step 2b):
```
baqlava -i <FILE> -o <OUTPUT_DIRECTORY>
```
- without bacterial depletion (needs only the BAQLaVa databases):
```
baqlava -i <FILE> -o <OUTPUT_DIRECTORY> --bypass-bacterial-depletion
```

## Running BAQLaVa

  

To run, your reads should be in a single fastq or fasta file. If you have paired end reads, we reccomend using ```cat``` to join paired end reads together into one file. To run, you only need to supply BAQLaVa the input file and the name of an output location for it to save outputs to. It will create this directory in the location specified if it does not already exist.

Filenames must not contain periods besides those used in file extensions. 

```
baqlava -i <FILE> -o <OUTPUT_DIRECTORY>
```

Running BAQLaVa creates four output products:
```
<FILENAME>_BAQLaVa_profile.txt
<FILENAME>_bacterial_depleted.fa
<FILENAME>_tempfile_markers.txt
<FILENAME>_tempfile_proteins.txt
```

The main output is ```<FILENAME>_BAQLaVa_profile.txt``` which contains the viral profile. We will examine this in depth below. The other three files produced are not required for any further viral analysis but are produced to aid in future research. If you do not plan to utilize them, they can be discarded to save space.

```<FILENAME>_bacterial_depleted.fa``` is a copy of the input file, with any reads that mapped to a bacterial database having been removed, cutting down the number of reads within the file drastically. If you want to just look at possible viral reads for subsequent analysis in the future, this is a nice (much smaller!) file to work with.

```<FILENAME>_tempfile_markers.txt``` is a file that contains all markers that were mapped to in the nucleotide search step of BAQLaVa, the Viral Genome Bin (VGB) to which they belong, and their observed abundance.

```<FILENAME>_tempfile_proteins.txt``` is a file that contains all ORFs that were mapped to in the translated search step of BAQLaVa, the Viral Genome Bin (VGB) to which they belong, and their observed abundance.

## Options for BAQLaVa runs
When running BAQLaVa, you have the following options to modify the standard run:


```
--bypass-bacterial-depletion
```
 
Using the ```--bypass-bacterial-depletion``` flag will skip the first step of BAQLaVa which removes any bacterial reads from the input sample before proceeding to viral profiling. The bacterial depletion step is aimed at reducing false positive predictions. However, samples with particularly low abundance, along with metatranscriptomic samples, may require this mode if no bacterial reads are detected in the file. (Samples running through bacterial depletion but finding no bacterial reads will automatically fail. Rescue by rerunning with ```--bypass-bacterial-depletion```). 

```
--taxonomic-profile /PATH/TO/MetaPhlAn_profile
```

If a sample has already been profiled with MetaPhlAn previously and the bacteria present in a sample are therefore known, this flag can be used to speed up the bacterial depletion step. It will allow BAQLaVa to use the known profile to deplete bacterial reads rather than remapping entirely. Use the flag along with the path to a MetaPhlAn taxonomic profile. 


```
--metaphlan-index mpa_vJun23_CHOCOPhlAnSGB_202403
--metaphlan-db /PATH/TO/metaphlan_databases
--chocophlan-db /PATH/TO/chocophlan
```

These set the databases used in the bacterial depletion step (see Step 2b). `--metaphlan-index` is the MetaPhlAn database HUMAnN runs MetaPhlAn with (default: MetaPhlAn's default database; HUMAnN 3.9 needs `mpa_vJun23_CHOCOPhlAnSGB_202403`, see Step 2b), `--metaphlan-db` is the folder it is installed in (default: MetaPhlAn's own default folder), and `--chocophlan-db` is the ChocoPhlAn database folder (default: the one HUMAnN is configured with).


```
--bypass-nucleotide-search
--bypass-translated-search
```
These flags can be used to bypass either of the individual search steps of BAQLaVa if desired. We do not reccomend this as standard practice but may be useful for targeted research questions. You can always use the standard output stratified to the desired subset of information to obtain the same information.    

### Genome Filtering (v1.1.0)

The original BAQLaVa V1.0 database did not have any plasmid or genome filtering beyond the methods employed by each source database in the QC of included genomes/MAGs. In the use of BAQLaVa V1.0, users noted a small number of VGBs were found to contain plasmid genomes, which caused poor profiling behavior. To remedy this, V1.0 offered a set of VGBs which could be dropped after profiling - these VGBs were identified via PPR-meta prediction scores, specifically examining the behavior of the markers & proteins originating from genomes with high PPR-meta plasmid probability scores. Importantly, this behavior was examined on the HMP2 dataset, and may not generalize to new virome environments. For that reason, v1.1.0 offers new filtering options.

In v1.1.0, three options for filtering our plasmid genomes are now available:
- **No filtering**: No filtering will reflect BAQLaVa V1.0 and the manuscript data directly. You may optionally remove the identified plasmid-contaminated VGB set after profiling.
- **Default Filtering** (default setting): Default filtering is based on geNomad's default settings (https://portal.nersc.gov/genomad/post_classification_filtering.html#default-parameters-and-presets). Any genomes assigned to the identity of plasmid by GeNomad were removed from the marker & protein databases. 
- **Conservative Filtering**: Conservative filtering is also based on geNomad predictions, however the conservative filter is applied to any genome where the probability of being plasmid exceeds the probability of being viral. These genomes are removed from the BAQLaVa databases.  

To apply one of the alternative filters, use the flag ```--genome-filtering```, followed by one of the three options (```no-filtering```, ```default```, ```conservative```)

## BAQLaVa Output

The standard BAQLaVa profile output (```<FILENAME>_BAQLaVa_profile.txt```) looks like this for the demo data run above:
```
BAQLaVa VGB           BAQLaVa_demo_Abundance-RPKs    Reference Species      Taxonomy	                                                                                                                                                                  Other ICTV Genomes in VGB
VGB_1593              43.5046709396                  VGB_1593               r__duplodnaviria;k__heunggongvirae;p__uroviricota;c__caudoviricetes;o__crassvirales;f__crassvirales_unclassified;g__crassvirales_unclassified	
VGB_1593|nucleotide   13.115436783358199             VGB_1593               r__duplodnaviria;k__heunggongvirae;p__uroviricota;c__caudoviricetes;o__crassvirales;f__crassvirales_unclassified;g__crassvirales_unclassified	
VGB_1593|translated   43.5046709396                  VGB_1593               r__duplodnaviria;k__heunggongvirae;p__uroviricota;c__caudoviricetes;o__crassvirales;f__crassvirales_unclassified;g__crassvirales_unclassified	
VGB_49585             17.80983498312581              VGB_49585              r__duplodnaviria;k__heunggongvirae;p__uroviricota;c__caudoviricetes;o__caudoviricetes_unclassified;f__caudoviricetes_unclassified;g__caudoviricetes_unclassified	
VGB_49585|nucleotide  12.143775140111783             VGB_49585              r__duplodnaviria;k__heunggongvirae;p__uroviricota;c__caudoviricetes;o__caudoviricetes_unclassified;f__caudoviricetes_unclassified;g__caudoviricetes_unclassified	
VGB_49585|translated  17.80983498312581              VGB_49585              r__duplodnaviria;k__heunggongvirae;p__uroviricota;c__caudoviricetes;o__caudoviricetes_unclassified;f__caudoviricetes_unclassified;g__caudoviricetes_unclassified	
VGB_6438              39.447859546400004             VGB_6438               r__viruses_unclassified;k__viruses_unclassified;p__viruses_unclassified;c__viruses_unclassified;o__viruses_unclassified;f__viruses_unclassified;g__viruses_unclassified	
VGB_6438|translated   39.447859546400004             VGB_6438               r__viruses_unclassified;k__viruses_unclassified;p__viruses_unclassified;c__viruses_unclassified;o__viruses_unclassified;f__viruses_unclassified;g__viruses_unclassified

```


The BAQLaVa column ```BAQLaVa VGB``` names which Viral Genome Bin (VGB) was detected. Each VGB will have 2 or 3 lines. The first line will be the total BAQLaVa viral abundance of the VGB. The lines following the total abundance will show the abundance detected from each mapping step (```|nucleotide```, ```|translated```, or both). The total abundance is the max of the two individual abundances observed. The second column shows the individual or total abundance.
When Segment_Group is shown rather than a VGB, this indicates the viral species has a segmented genome, and as such represents a group of VGBs observed, but a single species bin.

The third column gives a reference species when the VGB contains any species formally recognized by ICTV. When the VGB does not contain a formally recognized species, the VGB name is given as the reference species. Here, no VGBs were identified which have an ICTV name.

The fourth column gives the full taxonomic lineage for the VGB. All lineages are ICTV-resolved and based on the known or predicted taxonomy of all genomes in the VGB. 

The final column will only have text when VGBs containing ICTV species genomes are identified (see column three for more info). When a VGB contains any ICTV species, the names of all ICTV-recognized species which are found in that VGB will be given in the fifth column.

## BAQLaVa Nuleotide & Translated Search: When to use individual vs. total abundances
We've tuned each of the individual seach steps (nucleotide & translated) to each serve a purpose, with nucleotide search being more specific, and translated search being more sensitive in the face of the growing amount of phage genomes being found that as a field we are far from having comprehensively captured or characterized. So, if the research question you have is something very focused, you may want to just look at the nucleotide subset lines. For general profiling, we recommend using the total viral abundance. You can read more about the difference in performance and desired viral subset to target in the [manuscript](https://www.biorxiv.org/content/10.64898/2026.02.11.705346v1), particularly Figure 2c.  



## Merging BAQLaVa Profiles

BAQLaVa contains an accessory utility which can be used when mutliple samples have been profiled at a time. All individual sample BAQLaVa profiles should be located within a single directory, and then they can be merged with:
```
baqlava_join_tables /PATH/TO/DIRECTORY/ <FILE_PREFIX>
```

This utility will make a merged BAQLaVa profile of the total viral abundances across all samples, which will be named ```<FILE_PREFIX>_BAQLaVa_VGB_table.tsv```.


## Paired MGX - MTX Data

Because BAQLaVa works with both metagenomic and metatranscriptomic data, you may want to profile paired MGX-MTX data. To do so, we suggest the following workflow: 
1. QC both samples, making sure to remove rRNA reads from the MTX sample
2. Run MetaPhlan to carry out bacterial profiling on the MGX sample
3. Provide BAQLaVa the produced bacterial taxonomic profile for both the MTX and MGX sample (```--taxonomic-profile``` (see section above)). Doing this will deplete the same set of bacteria from both MGX and MTX samples.  


## BAQLaVa Full Length Genomes

The databases BAQLaVa uses in profiling are comprised of only VGB-specific genetic regions (markers) and ORFs. If you'd like to use the full genomes for the viruses within VGBs for further analysis, you can download them here:

https://g-227ca.190ebd.75bc.data.globus.org/baqlava-db/BAQLaVa.V0.5.raw_databases.tar.gz

This file contains two versions of the database:
- **BAQLaVa_nucleotidedb.fasta** contains **all** genomes input to the BAQLaVa database (Step 1 in [Figure 1a](https://www.biorxiv.org/content/10.64898/2026.02.11.705346v1))
- **BAQLaVa_nucleotidedb_dereplicated.fasta** contains the representative genomes that emerge after Cluster Stage 1 of Step 2 in [Figure 1a](https://www.biorxiv.org/content/10.64898/2026.02.11.705346v1). It is most likely that this is the version of the database you will find useful - these genomes are the source of all markers & proteins in the BAQLaVa search databases. 


If you'd like to use the markers or ORFs individually, you can download them here:

https://huttenhower.sph.harvard.edu/baqlava-db/BAQLaVa_markers_ORFs.tar.gz
  

## Contributions ##

  

Thanks go to these wonderful people:

Jordan S. L. Jensen, Sagun Maharjan, Philipp C. Münch, Jiaxian Shen, Bailey Bowcutt, Jack T. Sumner, Moreno Zolfo, Claudia Mengoni, Xochitl C. Morgan, Kelsey N. Thompson, Nicola Segata, Long H. Nguyen, Eric A. Franzosa, Curtis Huttenhower
  

## Options List ##

  

All options can be accessed with `$ baqlava --help`.

  

```
usage: baqlava [-h] [--version] [--nucdb NUCDB] [--threads THREADS] [--protdb PROTDB] [--lengthadjust LENGTHADJUST]
               [--reconcile-mapped-script RECONCILE_MAPPED_SCRIPT] [--bypass-bacterial-depletion] [--bypass-nucleotide-search] [--bypass-translated-search]
               [--taxonomic-profile TAXONOMIC_PROFILE] [--proteome-length PROTEOME_LENGTH] [--keep-tempfiles] [--genome-filtering GENOME_FILTERING] -o OUTPUT
               [-i INPUT] [--config CONFIG] [--scripts SCRIPTS] [--tmp TMP] [--local-jobs JOBS] [--grid-jobs GRID_JOBS] [--grid-tasks GRID_TASKS] [--grid GRID]
               [--grid-partition GRID_PARTITION] [--grid-benchmark {on,off}] [--grid-options GRID_OPTIONS] [--grid-submit-sleep GRID_SUBMIT_SLEEP]
               [--grid-environment GRID_ENVIRONMENT] [--grid-image GRID_IMAGE] [--grid-scratch GRID_SCRATCH] [--grid-time-max GRID_TIME_MAX]
               [--grid-mem-max GRID_MEM_MAX] [--dry-run] [--skip-nothing] [--quit-early] [--until-task UNTIL_TASK] [--exclude-task EXCLUDE_TASK]
               [--target TARGET] [--exclude-target EXCLUDE_TARGET] [--log-level {DEBUG,INFO,WARNING,ERROR,CRITICAL}]

```

