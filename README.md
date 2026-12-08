# DFAST - DDBJ Fast Annotation and Submission Tool
DFAST is a flexible and customizable pipeline for prokaryotic genome annotation as well as data submission to the INSDC. It is originally developed as the background engine for the [DFAST web service](https://dfast.nig.ac.jp) and is also available as a stand-alone command-line tool.
The stand-alone version of DFAST is also refered to as DFAST-core to differentiate it from its on-line version.  
For inquiry and request, please contact us at `dfast @ nig.ac.jp`.

> **Note on Ver 1.5 and 1.6:** Up to Ver 1.4, DFAST came with the external programs for the default workflow. **From Ver 1.5, they are no longer bundled**: install BLAST+, rpsbproc, HMMER, LAST, Aragorn and GHOSTX from Bioconda or apt (see [Installation](#installation)). Ver 1.5 keeps the results compatible with earlier versions as far as possible, while some reference data are updated; when updating from Ver 1.4, run `dfast_file_downloader.py --rrna barrnap --cdd Cog --hmm NCBIfam`. **Ver 1.6 completes the switch**: MGA is replaced by Prodigal for CDS prediction (MGA is still available with `--use_mga`) and CRT by Diced for CRISPR detection. DFAST no longer bundles any executables and no longer needs Java. **CDS predictions change from Ver 1.5**, because Prodigal is the default CDS predictor. The default rRNA models are now built from Rfam; run `dfast_file_downloader.py --rrna rfam` when updating. To get results close to Ver 1.5, use `--use_mga --rrna_model barrnap --rrna_kingdom bac` (with the models from `dfast_file_downloader.py --rrna barrnap`). See [docs/history.txt](docs/history.txt) for details.


---

#### Contents
* [Overview](#overview)
* [Installation](#installation)
* [Installation via conda](#installation-via-conda)
* [How to run](#howto)
* [Default workflow](#workflow)
* [Options](#options)
* [Software distribution](#distribution)
* [Trouble shoot](#trouble_shoot)
* [How to run within a Docker container](#howtorundocker)
* [Citation](#citation)
* [FAQ](docs/FAQ.md)

#### Advanced contents
* [Workflow details](docs/workflow.md)
* [INSDC submission](docs/insdc_submission.md)
* [Cookbook](docs/cookbook.md)


## Overview

* **Easy install**  
DFAST is implemented in Python and runs on Mac and Linux. The external programs for the default workflow are installed from Bioconda or apt (they were bundled up to Ver 1.4).  
Bioconda package and Docker image are also available.

* **Flexible and customizable**  
You can customize the pipeline as you like by specifying parameters, gene prediction tools, and reference databases in the configuraition file.
Each of annotation processes is defined as a Python module with common interfaces,
which facilitates future development and incorporation of new tools.

* **Fast and rich annotation**  
DFAST can annotate a typical-sized bacterial genome within several minutes. In addition to the conventional homology search, it features unique functions such as orthologous gene assignment between reference genomes, pseudo/frameshifted gene prediction, and conserved domain search.
* **INSDC submission**  
As its name suggested, DFAST is intended to support rapid genome submission to the INSDC through DDBJ. DFAST generates submission files for DDBJ Mass Submission System (MSS).

## Installation
If you use Anaconda/Miniconda, see [here](#condainstallation) to install using `conda`.

### Prerequisites
* **Python (3.10-)**  
  DFAST requires Python 3.10 or later. Python 2 is no longer supported.
* **BioPython package**  
  You can install this with the Python package management tool `pip`:  
  ```
  (sudo) pip install biopython
  ```
  If `pip` is not available, please follow the [instruction](http://biopython.org/wiki/Download) of BioPython.  

* **External programs (not bundled)**  
  The following programs must be in your `PATH`:
  * BLAST+ 2.13 or later (`blastp`, `blastn`, `makeblastdb`, `blastdbcmd`, `rpsblast`)
  * `rpsbproc` 0.5 or later (CDDsearch, i.e. COG assignment)
  * HMMER 3 (`hmmscan`, `hmmsearch`, `hmmpress`, and `nhmmer` and `hmmbuild` for rRNA prediction)
  * LAST 1180 or later (`lastdb`, `lastal`; PseudoGeneDetection)
  * Prodigal 2.6.3 (CDS prediction). Use the Bioconda or Debian trixie build. On Ubuntu 24.04, the apt package (2.6.3-6) writes the GFF without the `partial` attribute, which DFAST needs; DFAST stops with an error when the attribute is missing.
  * Aragorn 1.2.x (tRNA/tmRNA prediction)
  * GHOSTX (the default protein aligner)
  * Diced 0.1.4 or later (CRISPR prediction; Python package)
  * DIAMOND (optional; only for `--aligner diamond`)
  * MGA (MetaGeneAnnotator; optional, only for `--use_mga`; Bioconda `metagene_annotator`, linux-64 only)

  Optional programs for the accessory annotations (`--modules`, see [Experimental work](#experimental-work)); `--modules all` skips the ones that are not installed:
  * PlasmidFinder 3.x (`plasmid`; PyPI `plasmidfinder`, Bioconda has only 2.x)
  * MobileElementFinder (`mge`; installed by `dfast_file_downloader.py --modules mge`)
  * IntegronFinder 2.0.6 or later (`integron`; Bioconda `integron_finder`). Specify the version, `conda install -c bioconda "integron_finder>=2.0.6"`: without it, conda may choose 2.0rc6, which does not work with current Biopython. IntegronFinder 2.0.6 requires HMMER 3.3.2 or earlier, so conda downgrades HMMER in that environment, and it cannot be installed from Bioconda on linux-aarch64 and osx-arm64
  * DefenseFinder 3.x (`defense`; Bioconda `defense-finder`). Its models are under CC BY-NC-SA 4.0 (non-commercial use) and are not distributed with DFAST; see [Defense systems](#defense-systems).
  * `amr` and `vf` need only BLAST+ and the CARD/VFDB data (`dfast_file_downloader.py --modules amr vf`).
  * Git, to download the PlasmidFinder data and to install MobileElementFinder with `dfast_file_downloader.py --modules plasmid mge` (MobileElementFinder is installed from its repository together with `setuptools<81`).

  The easiest way is to create a conda environment from Bioconda. Diced 0.1.4 is not on Bioconda yet (0.1.3 only), so install it from PyPI (add `metagene_annotator` for `--use_mga`):
  ```
  conda create -n dfast -c conda-forge -c bioconda python=3.12 biopython blast rpsbproc hmmer last aragorn prodigal ghostx diamond
  conda activate dfast
  pip install "diced>=0.1.4"
  ```
  They are also available from apt on Debian/Ubuntu (`ncbi-blast+ hmmer last-align aragorn prodigal`; `rpsblast` is installed as `rpsblast+`, so link it as `rpsblast`, e.g. `ln -s /usr/bin/rpsblast+ /usr/local/bin/rpsblast`, and the NCBI `rpsbproc` binary needs `libdw.so.1`, e.g. apt `libdw1t64`), from NCBI ([BLAST+](https://ftp.ncbi.nlm.nih.gov/blast/executables/LATEST/), [rpsbproc](https://ftp.ncbi.nlm.nih.gov/pub/mmdb/cdd/rpsbproc/current/)), and from the developers ([Prodigal](https://github.com/hyattpd/Prodigal), [HMMER](http://hmmer.org/), [LAST](https://gitlab.com/mcfrith/last), [Aragorn](https://www.trna.se/ARAGORN/), [GHOSTX](http://www.bi.cs.titech.ac.jp/ghostx/), [DIAMOND](https://github.com/bbuchfink/diamond)) and PyPI ([Diced](https://pypi.org/project/diced/)). See the [Dockerfile](Dockerfile) for an example.  
  BLAST+ creates databases in the BLAST database version 5 format, which the BLAST+ 2.6.0 bundled up to Ver 1.4 cannot read. Databases in version 4 created by older DFAST can still be used.

* **Java and Perl**  
Neither is required for the default workflow. Java was needed for CRT up to Ver 1.5; CRISPR prediction now uses Diced. Optional tools such as tRNAscan-SE need Perl.

### Source code
Available from the GitHub repository [nigyta/dfast_core](https://github.com/nigyta/dfast_core).

* **Via git command** (recommended)  
  ```
  git clone https://github.com/nigyta/dfast_core.git
  cd dfast_core    # Hereafter, we call this directory $DFAST_APP_ROOT
  ```


* **Download the distribution**  
Download the latest DFAST distribution from [GitHub Tags](https://github.com/nigyta/dfast_core/tags), then unarchive it.
  ```
  wget https://github.com/nigyta/dfast_core/archive/refs/tags/x.x.x.tar.gz  
  tar xvfz x.x.x.tar.gz  # Files will be uncompressed into dfast_core-x.x.x direcotory   
  cd dfast_core-x.x.x    # Hereafter, we call this directory $DFAST_APP_ROOT
  ```

For your convenience, create links to DFAST executables in a directory specified by the `PATH` environment variable. For example,
```
ln -s $DFAST_APP_ROOT/dfast /usr/local/bin/
ln -s $DFAST_APP_ROOT/scripts/dfast_file_downloader.py /usr/local/bin/
```

### Reference databases
  After downloading the source code, prepare reference databases using the bundled utility script.  
  By default, database files will be generated into the directory under $DFAST_APP_ROOT/db/. You can also change the location of the directory by specifying either `--dbroot` option or `DFAST_DB_ROOT` environmental variable.
1. **Default protein database and rRNA models**
    ```
    dfast_file_downloader.py --protein dfast --rrna rfam
    ```
    File downloading and database indexing for GHOSTX and BLASTP will be performed. 
    `--rrna rfam` builds the rRNA profile HMMs (bacteria, archaea and eukaryotes) from [Rfam](https://rfam.org/) 15.1 seed alignments with `hmmbuild`. DFAST searches them with `nhmmer` by the method of [Barrnap](https://github.com/tseemann/barrnap). They are the default models from Ver 1.6; run `--rrna rfam` when you update DFAST from an earlier version. `--rrna barrnap` downloads the models of Barrnap 0.9, used with `dfast --rrna_model barrnap` (the default up to Ver 1.5; add `--rrna_kingdom bac` to search only the bacterial models, as Ver 1.5 did).
2. **HMMer and RPS-BLAST databases (this may take time)**
    ```
    dfast_file_downloader.py --cdd Cog --hmm NCBIfam
    ```
    DFAST default workflow requires the COG database for RPS-BLAST (CDDsearch) and the TIGR models of the NCBI HMM collection for HMMscan.
    `--hmm NCBIfam` downloads the [NCBI HMM collection](https://ftp.ncbi.nlm.nih.gov/hmm/) (release 20.0; TIGR models maintained by NCBI, NCBIFAM and models derived from PRK clusters) with its attribute table, and makes a TIGR-only subset used by default. `--hmm TIGR` (TIGRFAMs 15.0) is kept for older configurations.
    `--cdd` downloads the database from [NCBI CDD](https://ftp.ncbi.nlm.nih.gov/pub/mmdb/cdd/) (COG v2.0 in CDD 3.21) together with the annotation data for `rpsbproc` from the same CDD release (`cdd/rpsbproc_data`). Run it again when you update DFAST from version 1.4.3 or earlier.
* **See help for more information.**
    ```
    dfast_file_downloader.py -h
    ```
* **Checking for updates.**
    ```
    dfast_file_downloader.py --check_update
    ```
    Compares the external reference data in DB_ROOT (CDD, NCBIfam, Rfam, CARD, VFDB, PlasmidFinder, MobileElementFinder and the DefenseFinder/CasFinder models) with their sources and prints, for each, the local version, the latest version, the status and the command that updates it. Nothing is downloaded or changed. The status is `up-to-date`, `outdated`, `new release` (a newer release that this DFAST version cannot download yet), `not installed`, `unknown` (no comparable version) or `unreachable` (the source could not be queried). The exit status is 1 when a DB is `outdated` or has a `new release`, so the command can be run from cron.

The `dfast_file_downloader.py` script downloads the protein databases from our web service (https://dfast.ddbj.nig.ac.jp), and the other reference data from their original sources (NCBI, Rfam and the Barrnap repository). When the web service cannot be reached (for example during maintenance of our supercomputer), the protein databases are downloaded from the mirror on GitHub ([nigyta/dfast_core_db](https://github.com/nigyta/dfast_core_db/releases)) and checked against its checksums.

## Installation via conda
DFAST is also available from [Bioconda](https://bioconda.github.io/recipes/dfast/README.html). Install with:
```
conda install -c bioconda -c conda-forge dfast
```
We recommend specifying the latest version. See available versions from [here](https://github.com/nigyta/dfast_core/tags).
```
conda install -c bioconda -c conda-forge dfast=1.X.XX
```
If this does not work, please try to install DFAST into the fresh conda environment.
The external programs listed in [Prerequisites](#prerequisites) (required ones) are installed as dependencies of the Bioconda package (from Ver 1.5; Diced from Ver 1.6). If your environment does not have Diced 0.1.4 or later, install it with `pip install "diced>=0.1.4"`. DefenseFinder (`--modules defense`) is also a dependency of the package; the other optional programs for `--modules` are not, so install the ones you need.

DFAST executables are added to the `PATH` environmental variable, and the software package is installed in the `opt` directory under the Anaconda/Miniconda root directory. (e.g. /home/USER/miniconda3/opt/dfast-X.X.X/)  

After installing DFAST, download the reference databases:
```
dfast_file_downloader.py --protein dfast --rrna rfam --cdd Cog --hmm NCBIfam
```

## <a id="howto"></a>How to run
1. **Help**  
    ```
    dfast -h
    ```
    or by specifying the Python interpreter,
    ```
    python $DFAST_APP_ROOT/dfast -h
    ```

2. **Test run**  
    ```
    dfast --config $DFAST_APP_ROOT/example/test_config.py
    ```
    This minimum workflow includes CDS prediction and database search against the default protein database using the GHOSTX aligner. The result will be generated in `RESULT_TEST` dierctory.  
    If not working properly, please check if the default database is installed. Normally, it finishes within a minute.

3.  **Basic usage**  
    ```
    dfast --genome path/to/your_genome.fna(.gz)
    ```
    This invokes the DFAST pipeline with the default workflow defined in $DFAST_APP_ROOT/dfc/default_config.py. DFAST accepts a FASTA-formatted genome sequence file as a query.  

4. **Advanced usage**  
    By providing command line options, you can override the default settings described in the configuration file.
    ```
    dfast --genome your_genome.fna(.gz) --organism "Escherichia coli" --strain "str. xxx" \
    --locus_tag_prefix ECXXX --minimum_length 200 --references EC_ref_genome.gbk \
    --aligner blastp --out OUT_ECXXX
    ```
    'locus tag prefix' is required if you want your genome to be submitted to the INSDC (use `--locus_tag_prefix` option). DFAST generates DDBJ submission files. For more information, please refer to [INSDC submission](docs/insdc_submission.md).
     If you set `--references` option, OrthoSearch (orthologous gene assignment) is enabled, which conducts all-against-all protein alignments between given reference genomes to infer orthologous genes.  
     `--aligner blastp` will let DFAST use BLASTP for protein alignments instead of default GHOSTX.

     These optional values can be specified in a configuration file, saving you from providing them as command line options. See the following step. 

5. **More advanced usage: Creating your own workflow**  
An easy way to do this is to copy and edit the default configuration file, which is located in $DFAST_APP_ROOT/dfc/default_config.py.
The configuration file is a self-explanatory Python script, in which the workflow is defined using basic Python objects like lists and dictionaries.

    You can call your original configuration file with the `--config` option.
    ```
    dfast --genome your_genome.fna(.gz) --config your_config.py
    ```

## <a id="workflow"></a>Default workflow
DFAST default annotation workflow accepts a genomic FASTA file (draft or complete) as an input and includes following processes. Read [Workflow](docs/workflow.md) to learn more.

### Structural annotation
The following tools are run in parallel to predict biological features (e.g. CDSs and RNAs). After that, partial and overlapping features will be cleaned up.
Partial rRNAs (hits aligned to less than 80% of the expected length) are reported as `misc_feature` ("putative rRNA"). rRNAs overlapping an assembly gap are trimmed at the gap and shown as partial (`<`/`>`). Eukaryotic rRNA models are always searched as a contamination check: they compete with the bacterial and archaeal models and the best-scoring one is kept; eukaryotic 18S/28S rRNAs (e.g. host contamination in MAGs) become `misc_feature` ("eukaryotic 18S ribosomal RNA-like sequence, possible contamination") and hypothetical CDSs overlapping them on either strand are removed. Same-strand overlaps rejected by the DDBJ validator (rRNA vs CDS/rRNA, tRNA inside CDS) are resolved by removing the hypothetical CDS, or the RNA when the CDS has a functional product.
* CDS prediction (Prodigal; MetaGeneAnnotator with `--use_mga`)
* rRNA prediction (Barrnap method with nhmmer; Rfam or Barrnap models)
* tRNA/tmRNA prediction (Aragorn)
* CRISPR prediction (Diced, run with the CRT parameters)
* Assembly gaps within sequences

__Prodigal and Diced (Ver 1.6)__  
In Ver 1.6, CDS prediction moved from MetaGeneAnnotator (MGA) to [Prodigal](https://github.com/hyattpd/Prodigal), and CRISPR prediction from CRT to [Diced](https://github.com/althonos/diced) (a reimplementation of [MinCED](https://github.com/ctSkennerton/minced), run with the CRT parameters), in consideration of long-term maintainability. MGA is still available with `--use_mga` (Bioconda `metagene_annotator`, linux-64 only, genetic code 11 only).

Optionally, you can choose MGA/GeneMarkS2 and tRNAscan-SE to predict CDS and tRNA, respectively. See [FAQ](docs/FAQ.md). (You need to install them manually.)

### Functional annotation
1. OrthoSearch (Optional. Set `--references` option to enable this.)
2. DBsearch using the Ghostx aligner against the DFAST default database
3. PseudoGeneDetection (internal stop codons and frameshifts)
4. HMMscan against TIGR models of the NCBI HMM collection with trusted cutoffs. CDSs without a hit in step 2 are named by HMMs marked for naming by NCBI (product, gene and EC number). `--hmm_db ncbifam` searches the whole collection instead.
5. CDDsearch against COG database from NCBI Conserved Domain Database

By default, GHOSTX is used to align protein sequences. DIAMOND (`--very-sensitive` mode) or BLASTP can be used optionally with `--aligner diamond` or `--aligner blastp`. See [FAQ](docs/FAQ.md). 

### Output
* Sequence and annotation data in GFF3 and GenBank format
* Sequence data in FASTA format
* Statistics for genome sequences and annotated features
* Summary of the accessory annotations with `--modules` (`accessory_summary.tsv`)
* DDBJ submission files

## Options

```
Basic usage:
  usage: dfast -g your_genome.fna [options]
  
Basic options:
  -g PATH, --genome PATH
                        Genomic FASTA file for input. Can be gzipped.
  -o PATH, --out PATH   Output directory (default:OUT)
  -c PATH, --config PATH
                        Configuration file (default config will be used if not specified)
  --organism STR        Organism name
  --strain STR          Strain name
  --isolate STR         Isolate name (for MAG/MAG-WGS; mutually exclusive with --strain)

Genome settings:
  --complete BOOL       Treat the query as a complete genome. Not required unless you need INSDC submission files. [t|f(=default)]
  --use_original_name BOOL
                        Use original sequence names in a query FASTA file [t|f(=default)]
  --sort_sequence BOOL  Sort sequences by length [t(=default)|f]
  --minimum_length INT  Minimum sequence length (default:1000)
  --fix_origin          Rotate/flip the chromosome so that the dnaA gene comes first. (ONLY FOR A FINISHED GENOME)
  --offset INT          Offset from the start codon of the dnaA gene. (for --fix_origin option, default=0)

Locus_tag settings:
  --locus_tag_prefix STR
                        Locus tag prefix (defaut:LOCUS)
  --step INT            Increment step of locus tag (default:10)
  --use_separate_tags BOOL
                        Use separate tags according to feature types [t(=default)|f]

Workflow options:
  --threshold STR       Thresholds for default database search (format: "pident,q_cov,s_cov,e_value", default: "0,75,75,1e-6")
  --database PATH       Additional reference database to be searched against prior to the default database. (format:
                        db_path[,db_name[,pident,q_cov,s_cov,e_value]])
  --references PATH     Reference file(s) for OrthoSearch. Use semicolons for multiple files, e.g. 'genome1.faa;genome2.gbk'
  --aligner STR         Aligner to use [ghostx(=default)|blastp|diamond]
  --use_prodigal        [Deprecated] Prodigal is the default CDS predictor since Ver 1.6; this option is no longer needed
  --use_genemarks2 STR  Use GeneMarkS2 to predict CDS instead of Prodigal. [auto|bact|arch]
  --use_mga             Use MGA (MetaGeneAnnotator, from Bioconda metagene_annotator) to predict CDS instead of Prodigal
  --use_trnascan STR    Use tRNAscan-SE to predict tRNA instead of Aragorn. [bact|arch]
  --rrna_model STR      rRNA profile HMMs for Barrnap [rfam(=default)|barrnap]. 'rfam' uses models built from Rfam seed alignments, 'barrnap' the Barrnap 0.9 models
  --rrna_kingdom STR [STR ...]
                        Prokaryotic rRNA models for Barrnap [bac arc(=default)]. With both, the best-scoring model wins. e.g. --rrna_kingdom bac
  --gcode INT           Genetic code [11(=default),4(=Mycoplasma),25(=Gracilibacteria)]. Supported by Prodigal; MGA and --metagenome support 11 only
  --no_func_anno        Disable all functional annotation steps
  --hmm_db STR          HMM database for HMMscan [tigr(=default)|ncbifam]. 'ncbifam' searches the whole NCBI HMM collection (TIGR, NCBIFAM and PRK-
                        derived models)
  --no_hmm              Disable HMMscan
  --no_cdd              Disable CDDsearch
  --no_cds              Disable CDS prediction
  --no_rrna             Disable rRNA prediction
  --no_trna             Disable tRNA prediction
  --no_crispr           Disable CRISPR prediction
  --metagenome          Set options of Prodigal/MGA for metagenome contigs
  --modules NAME [NAME ...]
                        [Preliminary implementation] Enable accessory annotations: amr (CARD), vf (VFDB), plasmid (PlasmidFinder), mge
                        (MobileElementFinder), integron (IntegronFinder), defense (DefenseFinder). 'all' enables all of them and skips unavailable
                        modules with a warning; a module named explicitly stops DFAST if it is unavailable
  --amr                 [Removed in Ver 1.6] use --modules amr vf plasmid defense
  --mge                 [Removed in Ver 1.6] use --modules mge integron
  --gff GFF             [Preliminary implementation] Read GFF to import structural annotation. Ignores --use_original_name, --sort_sequence,
                        --fix_origin.

Genome source modifiers and metadata [advanced]:
  These values are only used to create INSDC submission files and do not affect the annotation result. See documents for more detail.

  --seq_names STR       Sequence names for each sequence (for complete genome)
  --seq_types STR       Sequence types for each sequence (chromosome/plasmid, for complete genome)
  --seq_topologies STR  Sequence topologies for each sequence (linear/circular, for complete genome)
  --additional_modifiers STR
                        Additional modifiers for source features
  --metadata_file PATH  Path to a metadata file (optional for DDBJ submission file)
  --mag                 Enable MAG submission mode (project_type=mag-wgs). Combine with --complete t for project_type=mag.

Run options:
  --cpu INT             Number of CPUs to use
  --use_locustag_as_gene_id
                        Use locustag as gene ID for FASTA and GFF. (Useful when providing DFAST results to other tools such as Roary)
  --dbroot PATH         DB root directory (default:APP_ROOT/db
  --force               Force overwriting output
  --debug               Run in debug mode (Extra logging and retaining temporary files)
  --show_config         Show pipeline configuration and exit
  --version             Show program version
  -h, --help            Show this help message
```

## Software distribution
DFAST is freely available as open-source under the GPLv3 license (See [LICENSE](docs/LICENSE)).

Up to Ver 1.4, this distribution contained the external programs for the default workflow. From Ver 1.5, it contained only MGA and CRT. From Ver 1.6, **this distribution contains no external programs**: all of them are installed from Bioconda, apt or PyPI (see [Installation](#installation)).

rRNA prediction reimplements [Barrnap](https://github.com/tseemann/barrnap) by Torsten Seemann (GPL-3.0) in Python, written with reference to its source code, and can use its rRNA models (`--rrna_model barrnap`, downloaded with `dfast_file_downloader.py --rrna barrnap`). We are grateful to the author.

## Trouble shoot
* DBsearch is slow  
The default aligner GHOSTX is fast but requires about 1.8 Gbyte of memory. From Ver 1.6, GHOSTX and DIAMOND run as one process with `--cpu` threads, so the memory does not grow with the number of CPUs. This requires a GHOSTX built with OpenMP (Bioconda `ghostx` 1.3.7 build 3 or later); older builds ignore the thread option and run slower.  
If your machine does not have enough memory, use DIAMOND (`--aligner diamond`, about 1.2 Gbyte) or BLASTP (`--aligner blastp`). 
* GLIBCXX not found error on Linux system  
If your system is old, DFAST will abort with the message "/usr/lib64/libstdc++.so.6: version 'GLIBCXX_3.4.15' not found".  
In this case, you need to update "libstdc++.so.6". (You might need to install a newer version of GCC.)  
Please check the file as following: `strings /usr/lib64/libstdc++.so.6 | grep GLIBCXX`

## How to run DFAST within a Docker container.
The Docker container image is available from [Dockerhub:nigyta/dtast_core](https://hub.docker.com/r/nigyta/dfast_core/tags) and [quay.io:biocontainers/dfast](https://quay.io/repository/biocontainers/dfast?tab=tags). The Dockerhub image includes all the external programs (Prodigal, Diced and MGA for `--use_mga`; also DIAMOND for `--aligner diamond`) and the optional programs for `--modules` (PlasmidFinder, MobileElementFinder, IntegronFinder and DefenseFinder), but no reference data: the DefenseFinder models in particular are not included (see [Defense systems](#defense-systems)). The quay.io image is built from the Bioconda package and includes the programs that the package depends on (not the optional ones for `--modules`).  
Use `--dbroot` to specity the location of the reference data.
Download the reference data:
```
docker run --rm -v PATH/TO/DB:/dfast_db nigyta/dfast_core:latest dfast_file_downloader.py --protein dfast --rrna rfam --cdd Cog --hmm NCBIfam --dbroot /dfast_db
```

Invoke DFAST:
```
docker run --rm -v PATH/TO/DB:/dfast_db -v PATH/TO/YOUR/DATA:/data nigyta/dfast_core:latest dfast --genome /data/your_genome.fa --out /data/your_result --dbroot /dfast_db
```

### Building the Docker image
The `Dockerfile` is located at the repository root and uses the local source tree (copied via `COPY`, so your local changes are reflected). A `.dockerignore` keeps the build context small by excluding reference data and development files.
```
git clone https://github.com/nigyta/dfast_core
cd dfast_core
docker build -t nigyta/dfast_core .
```
The image is pinned to `linux/amd64` because the MGA binary (taken from the Bioconda `metagene_annotator` package, linux-64 only) is x86_64. The external programs are installed with apt, except for Diced (pip), MGA (Bioconda package), rpsbproc (NCBI), GHOSTX (built from source) and DIAMOND (official binary). Java is not needed.

Images on Docker Hub are built automatically: pushing a version tag (e.g. `1.4.0`) to the repository triggers a GitHub Actions workflow ([.github/workflows/docker-publish.yml](.github/workflows/docker-publish.yml)) that builds the image and pushes both `nigyta/dfast_core:<tag>` and `nigyta/dfast_core:latest`.

## Experimental work
### Annotation for antibiotic registance genes and virulence fators  
`blastn` (BLAST+) is required. PlasmidFinder 3.x is required only for `--modules plasmid`. It is not available from Bioconda (which has 2.x), so install it from PyPI into the Python environment of DFAST:
```
pip install plasmidfinder
```
DFAST runs it as `python -m plasmidfinder`, or uses a `plasmidfinder.py` command if one is on `PATH` (as in the Docker image).  
__Usage__
1. Prepare [CARD](https://card.mcmaster.ca), [VFDB](http://www.mgc.ac.cn/VFs/), and [PlasmidFinder](https://bitbucket.org/genomicepidemiology/plasmidfinder_db/src/master/) reference data.
```
scripts/dfast_file_downloader.py --modules amr vf plasmid
```
This runs `scripts/reference_util_for_nucl.py --card --vfdb` (CARD and VFDB) and `scripts/dfast_file_downloader.py --plasmidfinder` (PlasmidFinder) for you; the latter two can still be run directly.
The script automatically fetches the latest CARD version from [card.mcmaster.ca](https://card.mcmaster.ca/download).
To pin a CARD version or set the VFDB timestamp (defaults to today's date), run `reference_util_for_nucl.py` directly:
```
scripts/reference_util_for_nucl.py --card --card_version 4.0.1 --vfdb --vfdb_update_date 2024-05-03
```
The VFDB site may answer a script with a web page (a browser check) instead of the files; the download then stops with an error and an existing VFDB is kept. In that case, download `VFDB_setB_nt.fas.gz` and `VFDB_setB_pro.fas.gz` with a web browser from the [VFDB download page](http://www.mgc.ac.cn/VFs/download.htm) and build the database from them with `--vfdb_files`, which implies `--modules vf` and can be combined with the other options (`reference_util_for_nucl.py --vfdb --vfdb_files ...` also works):
```
scripts/dfast_file_downloader.py --modules all --vfdb_files VFDB_setB_nt.fas.gz VFDB_setB_pro.fas.gz
```

DFAST performs PlasmidFinder-based searches against the following reference databases: [PlasmidFinderDB](https://bitbucket.org/genomicepidemiology/plasmidfinder_db/src/master/), [AcinetobacterPlasmidTyping v3.0](https://figshare.com/articles/dataset/AcinetobacterPlasmidTyping_database_v3_0/30426412), [PseudomonasRepDB v1.1](https://doi.org/10.6084/m9.figshare.26778175), and [WHRepDB v1.1](https://doi.org/10.6084/m9.figshare.31883887). When reporting results obtained with these tools in a publication, please cite the papers associated with each tool and reference database.  
2. Run
Select the accessory annotations with `--modules`. Each module is one of:

| module | annotation | needs |
|---|---|---|
| `amr` | CARD, mapped onto the genome (`NuclMapping`) | CARD data |
| `vf` | VFDB, mapped onto the genome (`NuclMapping`) | VFDB data |
| `plasmid` | plasmid-derived contigs (PlasmidFinder) | PlasmidFinder 3.x and its data |
| `mge` | mobile genetic elements (MobileElementFinder) | `mefinder` and its data |
| `integron` | integrons (IntegronFinder 2) | `integron_finder` (no data) |
| `defense` | anti-phage defense and anti-defense systems (DefenseFinder) | `defense-finder` and its models |

```
dfast -g example/pOXA-48.fa --modules amr vf plasmid
dfast -g example/pOXA-48.fa --modules all
```
`--modules all` enables all six modules and skips a module that is not available (not installed, or its data is missing) with a warning. A module that you name explicitly stops DFAST with an error that says what is missing and how to get it (also when `all` is given together with it).
`--amr` and `--mge` of earlier versions were removed in Ver 1.6 and stop DFAST with an error: use `--modules amr vf plasmid defense` (or `--modules all`) instead of `--amr`, and `--modules mge integron` (or `--modules all`) instead of `--mge`.

__Mapping of CARD/VFDB references (`NuclMapping`)__  
With `--modules amr` and `--modules vf`, the CARD and VFDB nucleotide references are mapped directly onto the genome with `blastn` (`NuclMapping`). Only references that are correct genes (length a multiple of 3, a start codon, no internal stop codon, no ambiguous bases) change the annotation; the hits of other references are only attached to a predicted CDS (the one of the same gene, otherwise the same-strand CDS overlapping the mapped gene in the same reading frame), and no CDS is removed. Only full-length mappings (the whole reference aligned at 90% identity or more) are used; partial mappings are ignored. A full-length mapping:
- adds a CDS for a gene that CDS prediction missed (rescue),
- moves the start codon of a predicted CDS of the same gene to that of the reference (start correction; recorded in `/note`),
- reports a gene with a frameshift, an internal stop codon or no stop codon within 100 bp of the reference's stop as one CDS with `/pseudogene="unknown"`, with the reason and position in `/note` (e.g. "frameshift at around 1234"); a missing start codon gives a pseudogene only when no predicted CDS of the same gene exists (otherwise that CDS is kept),
- but when the open reading frame from the reference's start codon to the first stop codon still covers 70% or more of the reference (option `truncated_fraction`) and the reference is mapped at 95% identity or more, annotates that truncated CDS instead of a pseudogene, with its length relative to the reference and the reason in `/note` (e.g. "72% of the reference length; frameshift at around 1544766") and "truncated (72% of the reference)" in `amr_summary.tsv`; a reference that maps as an intact gene at the same locus is preferred to it,
- when it adds or moves a CDS or calls a pseudogene, removes the predicted CDSs on the same strand that it replaces: those overlapping the mapped gene by more than `overlap_tolerance` (30 bp) and by at least `overlap_fraction` (20%) of their own length, except CDSs of genes mapped by other references (e.g. operon neighbours). A mapping that only confirms a predicted CDS removes nothing, and CDSs on the opposite strand are never removed.

A lost stop codon extended to the next in-frame stop (up to 100 bp) and a stop codon in the last 2 codons of the reference (the CDS is then up to 2 codons shorter than the reference) are tolerated and recorded in `/note`. When several references map to the same locus, the most identical one that maps as an intact gene is used. A pseudogene is called only from a reference mapped at 95% identity or more (option `pseudogene_pident_cutoff`); below that, the mapping only attaches its hit to a predicted CDS, as for references that are not correct genes.

These changes are listed in `amr_summary.tsv`, and pseudogenes also in `pseudogene_summary.tsv`. The options of the `NuclMapping` entries in the config include `pident_cutoff` (minimum identity, default 90), `overlap_tolerance` (default 30 bp) and `overlap_fraction` (default 0.2) for the removal of replaced CDSs, and `truncated_fraction` (default 0.7). A custom nucleotide reference in the PLASMID_DB format of `reference_util_for_nucl.py` can also be mapped by enabling the `PLASMID_DB` entry of `NuclMapping` in the config.

The previous method of `--modules amr vf`, which searched the nucleotide sequences of the predicted CDSs against CARD/VFDB (`NuclSearch`; a CDS is annotated at 90% identity and 90% coverage of both sequences, and no CDS is added, moved or removed), is still available: set `"enabled": True` for the CARD and/or VFDB `NuclSearch` entries in a config file (`--config`). `--modules amr` / `vf` then uses `NuclSearch` instead of `NuclMapping` for those databases.

### Defense systems
With `--modules defense`, [DefenseFinder](https://github.com/mdmparis/defense-finder) (with AntiDefenseFinder, `-a`) searches the predicted proteins
for anti-phage defense and anti-defense systems. Each gene in a system gets a `/note` such as
`DefenseFinder: MazE of MazEF defense system`, and `amr_summary.tsv` lists one `##` line per system.
Install DefenseFinder and download its models into `DB_ROOT/defense_finder_models`:
```
conda install -c bioconda defense-finder
scripts/dfast_file_downloader.py --modules defense
```
**License of the DefenseFinder models.** The models used by DefenseFinder (defense-finder-models and CasFinder, by Institut Pasteur and CNRS) are distributed under [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/). The DefenseFinder program itself is GPL-3.0.
* DFAST does not redistribute the models: they are not part of DFAST, its Docker image or its Bioconda package. `dfast_file_downloader.py --modules defense` (or `--defensefinder`) downloads them from their developers with `defense-finder update`.
* When you run `--modules defense` (also via `--modules all`), you use the models under their license. Commercial use requires permission from the developers of DefenseFinder.
* The developers of DefenseFinder have confirmed that the use of the models in DFAST and its web service is in agreement with their license.
* Please cite DefenseFinder (Tesson et al., *Nat Commun* 2022; 13:2561, doi:10.1038/s41467-022-30269-9) and, for anti-defense systems, AntiDefenseFinder (Tesson et al., *Nucleic Acids Res* 2024, doi:10.1093/nar/gkae1171) when you publish results.

When DefenseFinder or its models are not found, `--modules all` skips it with a warning and `--modules defense` stops with an error.

### Mobile genetic element (MGE) detection
Invoke DFAST with `--modules mge` to detect mobile genetic elements using
[MobileElementFinder](https://bitbucket.org/mhkj/mge_finder) (`mefinder`).
Detected MGEs are annotated as `mobile_element` features (with
`/mobile_element_type`, e.g. `transposon:Tn1999`) when the element type maps to
an INSDC controlled vocabulary, or as `misc_feature` otherwise (ICE/IME/CIME and
putative composite transposons). The default coverage threshold is stricter than
MobileElementFinder's (`--min-coverage 0.95`); adjust it via the `cmd_options` of
the `MobileElementFinder` entry in `CONTIG_ANNOTATION`.

First, install MobileElementFinder and build its reference (MGEdb) BLAST index
into `DB_ROOT/mefinder_db`:
```
scripts/dfast_file_downloader.py --modules mge
```
(This installs MobileElementFinder into the current Python environment, so run it
where DFAST's Python can `pip install`. The MGEdb sequences ship with the pip
package; only the BLAST index is written to `DB_ROOT`.)

`--modules integron` runs [IntegronFinder 2](https://github.com/gem-pasteur/Integron_Finder) (included in `--modules all`), because MGEdb has no integrons.
Each integron (complete, In0 or CALIN) is annotated as `mobile_element` with `/mobile_element_type="integron"`,
and each attC site as `misc_recomb`. Install it with `conda install -c bioconda "integron_finder>=2.0.6"` (no reference data is needed, so `dfast_file_downloader.py --modules integron` only logs that); without it, `--modules all` skips it with a warning and `--modules integron` stops with an error.
Add `--local-max` to the `cmd_options` of the `IntegronFinder` entry in `CONTIG_ANNOTATION` for a more sensitive (slower) search.

Then run DFAST with `--modules mge integron`:
```
dfast -g example/pOXA-48.fa --modules mge integron
```

### Summary of the accessory annotations (`accessory_summary.tsv`)
With `--modules`, `accessory_summary.tsv` lists the results of all the accessory annotations in one table,
one row per gene, region or system, sorted by module, sequence and position:

| column | content |
|---|---|
| `module` | `amr` (CARD), `vf` (VFDB), `plasmid` (PlasmidFinder), `mge` (MobileElementFinder), `integron` (IntegronFinder) or `defense` (DefenseFinder); a custom reference mapped with `NuclMapping` gets its database name in lower case |
| `sequence` | sequence name |
| `location` | location on the sequence, e.g. `complement(5445..6242)` |
| `locus_tag` | locus_tag of the CDS (comma-separated for a defense system); empty for a region |
| `gene/system` | gene name, or the name of the element or system |
| `identity` | identity (%) to the reference; empty when not applicable |
| `note` | details, e.g. the product and how the CDS was annotated (`rescued`, `pseudogene`, `truncated`, ...) |

`amr_summary.tsv` is still written in its previous format.

### DFAST Record JSON  
DFAST Record JSON is a JSON-formatted file that contains annotation results of DFAST, and will be used for DDBJ data submission in the future. It is written in version 3 of the DDBJ Record format (`"schema_version": "v3"`); versions up to 1.5.4 wrote version 2. To generate this, Python>=3.10 is required and [DR_tools](https://github.com/ddbj/dr_tools) must be installed. 
```
pip install "git+https://github.com/ddbj/dr_tools.git"
```


## <a id="citation"></a>Citation
* on-line version of DFAST  
    DFAST and DAGA: web-based integrated genome annotation tools and resources  
    *Biosci Microbiota Food Health*. 2016; 35(4): 173–184.  
    Yasuhiro TANIZAWA, Takatomo FUJISAWA, Eli KAMINUMA, Yasukazu NAKAMURA, and Masanori ARITA  
* stand-alone version (DFAST-core)  
    DFAST: a flexible prokaryotic genome annotation pipeline for faster genome publication.  
    *Bioinformatics*; 2018; 34(6): 1037–1039.  
    Yasuhiro TANIZAWA, Takatomo FUJISAWA, Yasukazu NAKAMURA  
    https://academic.oup.com/bioinformatics/article/34/6/1037/4587587


