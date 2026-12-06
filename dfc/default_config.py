#! /usr/bin/env python
# coding:utf8

from dfc.utils.cpu_util import default_cpus


class Config:

    # This is a configuration file for the default workflow.
    # Some of the values specified in this file can be overridden by command line options.
    # You can customize the pipeine by defining your own configuration file, which can be called by -c or --config option.

    GENOME_FASTA = None  # Normally this value is left None, can be specified by -g or --genome option
    WORK_DIR = "OUT"  # Overridden by --out or -o option 

    CPU = default_cpus()  # Number of CPUs to use. Default: half of the CPUs available to this process (Slurm/taskset aware), 1 to 4.
    # Note that this is the global setting of CPU. You can also set different numbers of CPUs to each functional annotation processes. 

    FORCE_OVERWRITE = False  # Overridden to True by specifying --force option. 
    DEBUG = False  # OVerridden to True by specifying --debug option.

    GENOME_CONFIG = {
        # Set 'complete' to True to annotate a complete genome.
        # If 'use_original_name' is set to True, the leading non-space letters in the Fasta header line will be used as a sequence name.
        # Otherwise, sequences will be renamed as 'Sequence001, Sequence002, ...'.
        # If 'sort_by_length' is set to True, sequences will be sorted so that longer sequences come first.
        # In a draft genome, sequences shorter than 'minimum_length' will be eliminated.

        "complete": False,
        "use_original_name": False, # If set to True, the first word in the Fasta header line will be used as a sequence name.
        "sort_by_length": True,
        "minimum_length": 1000
    }

    GENOME_SOURCE_INFORMATION = {
        # These attributes are reflected in the source feature,
        # and do not affect the annotation results.

        "organism": "",
        "strain": "",
        
        "seq_names": "",  # FOR COMPLETE GENOME. Use colons or semicolons to separate values. e.g. Chromosome,pXXX,pYYY

        "seq_types": "",  # c or chromosome for chromosomal sequences (default), p or plasmid for plasmidal sequences.
        # FOR COMPLETE GENOME. Use colons or semicolons to separate values. e.g. c,p,p

        "seq_topologies": "",  # l or linear for linear sequences (default), c or circular for circular sequences
        # FOR COMPLETE GENOME. Use colons or semicolons to separate values. e.g. c,c,l

        "additional_modifiers": "",
    }

    LOCUS_TAG_SETTINGS = {
        "locus_tag_prefix": "LOCUS",
        "step": 10,
        "use_separate_tags": True,  # If set to `True`, locus_tags are assigned separately according to feature type. 
        "symbols": {"CDS": "", "rRNA": "r", "tRNA": "t", "tmRNA": "tm"}
        # "symbols": {"CDS": "", "rRNA": "r", "tRNA": "t", "tmRNA": "tm", "nc_rna": "nc", "misc_rna": "misc"}
    }

    FEATURE_ADJUSTMENT = {
        "remove_partial_features": True,  # True: enabled, False: disabled

        "remove_overlapping_features": True,  # True: enabled, False: disabled
        "feature_type_priority": ["assembly_gap", "CRISPR", ("tmRNA", "tRNA", "rRNA"), "CDS"],

        "merge_cds": False,  # True: enabled, False: disabled
        "tool_type_priority": {"MGA": 0, "Prodigal": 1},
    }

    OUTPUT_RESULT = {
        # output verbosity level for .gff and .gbk
        "verbosity": 3,  # 1: minimum, 2: standard, 3: rich
        "use_locustag_as_gene_id": False
    }

    DDBJ_SUBMISSION = {
        "enabled": True,
        "output_verbosity": 1,
        "metadata_file": None,
        # Whether to write MobileElementFinder putative composite transposons (misc_feature)
        # to the DDBJ submission file (.ann). Excluded by default because they often overlap
        # or duplicate each other and are hard to curate. They are always written to gbk/gff.
        "include_putative_composite": False,
    }

    GENBANK_SUBMISSION = {
        "enabled": True,
        "center_name": "",  # Genome Center tag for GenBank submission
        "output_verbosity": 1,
    }


    STRUCTURAL_ANNOTATION = [
        {
            # Preliminary implementation.
            "tool_name": "GFF_import",
            "enabled": False,
            "options": {
                # "targets": ["CDS", "tRNA", "rRNA"],
                "targets": ["CDS"],  # feature types to be imported
                "gff_file_name": None,
            },
        },
        {
            # GAP is a Gap Annotation Process that identifies gap regions (N's or n's runs) in the sequence.
            "tool_name": "GAP",
            "target": "assembly_gap",
            "enabled": True,
            "options": {
                "len_cutoff": 5,  # Gaps shorter than len_cutoff are ignored.
                "linkage_evidence": "paired-ends",  # You can change this as you like.
                "gap_type": "within scaffold"  # You can change this as you like.
            },
        },
        {
            # MetaGeneAnnotator for CDS prediction
            "tool_name": "MGA",
            "target": "CDS",
            "enabled": False,
            "options": {"cmd_options": "-s", "transl_table": 11},  # -s for single species, -m for multiple species
        },
        {
            # Aragorn for tRNA and tmRNA prediction
            "tool_name": "Aragorn",
            "target": "tRNA",
            "enabled": True,
            "options": {
                "gcode": "-gcbact",  # -gcbact for Bacterial/Plant Chloroplast genetic code, "-gcstd" for standard genetic code.
                "cmd_options": "-l",  # DFAST assumes linear sequences as input.
                "transl_table": 11,
            },
        },
        {
            # tRNAscan-SE for tRNA prediction. By default, this is disabled.
            # Please insall tRNAscan-SE and put it in your PATH to enable this.
            "tool_name": "tRNAscan",
            "target": "tRNA",
            "enabled": False,
            "options": {
                "model": "-B",  # --bact or -B, --arch or -A, --organ, --general
                "cmd_options": ""
            },
        },
        {
            # Barrnap for rRNA prediction
            "tool_name": "Barrnap",
            "target": "rRNA",
            "enabled": True,
             "options": {
                 # nhmmer searches rRNA profile HMMs in db_dir with the Barrnap method (dfast_file_downloader.py --rrna).
                 # model: "rfam" (built from Rfam seed alignments, default) or "barrnap" (Barrnap 0.9 models).
                 "model": "rfam",
                 # kingdoms: prokaryotic models to search, "bac" and/or "arc" (--rrna_kingdom). With both,
                 # overlapping hits compete by bit score.
                 "kingdoms": ["bac", "arc"],
                 # check_eukaryotic: also search the euk models as a contamination check. 18S/28S hits that
                 # outscore the prokaryotic models become misc_feature ("possible contamination").
                 "check_eukaryotic": True,
                 "db_dir": "@@DB_ROOT@@/rrna",  # dfast_file_downloader.py --rrna rfam (--rrna barrnap for --rrna_model barrnap)
                 # Rejects hits shorter than 50% of the expected length unless --reject is given in cmd_options.
                 # You can set --reject, --lencutoff and --evalue to cmd_options.
                 # "cmd_options": "--reject 0.4 --lencutoff 0.6"
             },
        },
        {
            # Diced for CRISPR detection (Python package, run in-process; pip install 'diced>=0.1.4')
            # The default parameters are those of CRT, which Diced replaced.
            "tool_name": "Diced",
            "target": "CRISPR",
            "enabled": True,
            "options": {
                "min_repeat_length": 19,
                "max_repeat_length": 38,
                "min_spacer_length": 19,
                "max_spacer_length": 48,
            },
        },
        {
            # Prodigal for CDS prediction
            "tool_name": "Prodigal",
            "target": "CDS",
            "enabled": True,
            "options": {
                "transl_table": 11,
                "cmd_options": "",  # -p meta for metagenome contigs
            },
        },
        {
            # GeneMarkS2 for CDS prediction
            # By default GeneMarkS2 is disabled. To enable this, also set MGA disabled or enable merge_cds in FEATURE_ADJUSTMENT.
            "tool_name": "GeneMarkS2",
            "target": "CDS",
            "enabled": False,
            "options": {
                "transl_table": 11,
                "genome_type": "bacteria",
                "format": "gff",
                "cmd_options": "",
            },
        },
    ]

    FUNCTIONAL_ANNOTATION = [
        # Fucntional annotation steps will be conducted in the order specified in this list.
        # You can switch enabled/disabled, change the order, or add new steps.

        {
            # OrthoSearch (All-vs-all pairwise alignment between each reference genome to assign orthologous genes)
            # Normally, this should be run before other annotation steps.
            # In the default workflow, it is disabled. You can enable this by using the "--references" option. 
            "component_name": "OrthoSearch",
            "enabled": False,
            "options": {
                # "cpu": 2,  # Uncomment this to set the component-specific number of CPUs, or the global setting is used.
                "skipAnnotatedFeatures": False,
                "evalue_cutoff": 1e-6,
                "qcov_cutoff": 75,
                "scov_cutoff": 75,
                "aligner": "ghostx",  # ghostx, blastp or diamond
                "aligner_options": {},  # Normally, leave this empty. (Current version does not use this option.)
                "references": [
                ]
            },
        },
        {
            # preliminary implementation
            # Maps full-length CARD/VFDB references onto the genome. Enabled by '--modules amr' (or 'all') (unless the NuclSearch entry of the same database below is enabled).
            "component_name": "NuclMapping",
            "enabled": False,
            "options": {
                "database": "@@DB_ROOT@@/card/CARD",  # dfast_file_downloader.py --modules amr
                "db_name": "CARD",
                "pident_cutoff": 90,
                "evalue_cutoff": 1e-10,
                "overlap_tolerance": 30,
                "transl_table": 11,
                "blast_task": "dc-megablast",
                "pseudogene_pident_cutoff": 95,  # identity (%) a reference needs to call a pseudogene; below it the mapping only annotates
                "overlap_fraction": 0.2,  # a same-strand predicted CDS is removed only if the overlap is >= this fraction of its length
                "truncated_fraction": 0.7,  # a late frameshift/stop leaving an ORF of >= this fraction of the reference gives a truncated CDS
                "aligner_options": "",
            },
        },
        {
            # preliminary implementation
            # Maps full-length CARD/VFDB references onto the genome. Enabled by '--modules vf' (or 'all') (unless the NuclSearch entry of the same database below is enabled).
            "component_name": "NuclMapping",
            "enabled": False,
            "options": {
                "database": "@@DB_ROOT@@/vfdb/VFDB",  # dfast_file_downloader.py --modules vf
                "db_name": "VFDB",
                "pident_cutoff": 90,
                "evalue_cutoff": 1e-10,
                "overlap_tolerance": 30,
                "transl_table": 11,
                "blast_task": "dc-megablast",
                "pseudogene_pident_cutoff": 95,  # identity (%) a reference needs to call a pseudogene; below it the mapping only annotates
                "overlap_fraction": 0.2,  # a same-strand predicted CDS is removed only if the overlap is >= this fraction of its length
                "truncated_fraction": 0.7,  # a late frameshift/stop leaving an ORF of >= this fraction of the reference gives a truncated CDS
                "aligner_options": "",
            },
        },
        {
            # preliminary implementation
            # Maps a custom nucleotide reference (prepared in the PLASMID_DB format of reference_util_for_nucl.py) onto the genome.
            "component_name": "NuclMapping",
            "enabled": False,
            "options": {
                "database": "/work/db/PLASMID_DB",
                "db_name": "PLASMID_DB",
                "pident_cutoff": 90,
                "evalue_cutoff": 1e-10,
                "overlap_tolerance": 30,
                "transl_table": 11,
                "blast_task": "dc-megablast",
                "pseudogene_pident_cutoff": 95,  # identity (%) a reference needs to call a pseudogene; below it the mapping only annotates
                "overlap_fraction": 0.2,  # a same-strand predicted CDS is removed only if the overlap is >= this fraction of its length
                "truncated_fraction": 0.7,  # a late frameshift/stop leaving an ORF of >= this fraction of the reference gives a truncated CDS
                "aligner_options": "",
            },
        },
        {
            # Searches the nucleotide sequences of the predicted CDSs (the previous method of '--modules amr vf'). Not used by default;
            # set 'enabled' to True here to use it instead of the NuclMapping entry of the same database.
            "component_name": "NuclSearch",
            "enabled": False,
            "options": {
                "skipAnnotatedFeatures": False,
                "evalue_cutoff": 1e-6,
                "qcov_cutoff": 90,
                "scov_cutoff": 90,
                "pident_cutoff": 90,
                "aligner": "blastn",
                "aligner_options": {},  # Normally, leave this empty. (Current version does not use this option.)
                "database": "@@DB_ROOT@@/card/CARD",  # dfast_file_downloader.py --modules amr
                "db_name": "CARD",
                "db_type": "auto",  # Must be either of auto/card/vfdb
            },
        },
        {
            # Searches the nucleotide sequences of the predicted CDSs (the previous method of '--modules amr vf'). Not used by default;
            # set 'enabled' to True here to use it instead of the NuclMapping entry of the same database.
            "component_name": "NuclSearch",
            "enabled": False,
            "options": {
                "skipAnnotatedFeatures": False,
                "evalue_cutoff": 1e-6,
                "qcov_cutoff": 90,
                "scov_cutoff": 90,
                "pident_cutoff": 90,
                "aligner": "blastn",
                "aligner_options": {},  # Normally, leave this empty. (Current version does not use this option.)
                "database": "@@DB_ROOT@@/vfdb/VFDB",  # dfast_file_downloader.py --modules vf
                "db_name": "VFDB",
                "db_type": "auto",  # Must be either of auto/card/vfdb
            },
        },
        {
            # By default, this is disabled. 
            # If you want to add your original databases to be searched prior to default DB,
            # set 'enabled' to True and specify 'database', which you can do with '--database' option.
            # The database file must be in a DFAST reference format,
            # and DB indexing must be done using the 'reference_util.py' script.
            "component_name": "DBsearch",
            "enabled": False,
            "options": {
                # "cpu": 2,  # Uncomment this to set the component-specific number of CPUs, or the global setting is used.
                "skipAnnotatedFeatures": True,
                "evalue_cutoff": 1e-6,
                "qcov_cutoff": 75,
                "scov_cutoff": 75,
                "pident_cutoff": 0,
                "aligner": "ghostx",  # ghostx, blastp or diamond
                "aligner_options": {},  # Normally, leave this empty. (Current version does not use this option.)
                "database": "",
                "db_name": "",
            },
        },
        {
            # Sequence homology search against the default DB.
            "component_name": "DBsearch",
            "enabled": True,
            "default": True,
            "options": {
                # "cpu": 2,  # Uncomment this to set the component-specific number of CPUs, or the global setting is used.
                "skipAnnotatedFeatures": True,
                "evalue_cutoff": 1e-6,
                "qcov_cutoff": 75,
                "scov_cutoff": 75,
                "pident_cutoff": 0,
                "aligner": "ghostx",  # ghostx, blastp or diamond
                "aligner_options": {},  # Normally, leave this empty. (Current version does not use this option.)
                "database": "@@DB_ROOT@@/protein/DFAST-default.ref",  # dfast_file_downloader.py --protein dfast
                "db_name": "",
            },
        },
        {
            # This is for homology search against a large-sized reference database,
            # such as pre-formatted Blast databases like RefSeq Protein.
            "component_name": "BlastSearch",
            "enabled": False,
            "options": {
                # "cpu": 2,  # Uncomment this to set the component-specific number of CPUs, or the global setting is used.
                "skipAnnotatedFeatures": False,
                "evalue_cutoff": 1e-6,
                "qcov_cutoff": 75,
                "scov_cutoff": 75,
                "pident_cutoff": 0,
                "aligner": "blastp",  # must be blastp
                "aligner_options": {},  # Normally, leave this empty. (Current version does not use this option.)
                "db_type": "auto",  # Must be either of auto/ncbi/uniprot/plain
                "database": "",
                "db_name": "",
            },
        },
        {
            # Pseudo/frame-shifted genes detection based on the upstream homology search results.
            # This also detects translation exceptions to selenocystein/pyrrolysine.
            "component_name": "PseudoGeneDetection",
            "enabled": True,
            "options": {
                "cpu": 1,  # Current version uses only 1 cpu, not supporting multi threading/processing.
                "skipAnnotatedFeatures": False,
                "extension": 300,
                "scov_cutoff": 85,
                "transl_table": 11,
            },
        },
        {
            # Search against a profile-HMM database using hmmscan.
            # TIGR models of the NCBI HMM collection (release 20.0), with trusted cutoffs.
            # Hits marked for naming in "attributes" (hmm_PGAP.tsv) give product, gene and EC_number to CDSs without a database hit.
            # Use "--hmm_db ncbifam" to search the whole collection (the next entry) instead.
            "component_name": "HMMscan",
            "enabled": True,
            "options": {
                # "cpu": 2,  # Uncomment this to set the component-specific number of CPUs, or the global setting is used.
                "skipAnnotatedFeatures": True,
                "database": "@@DB_ROOT@@/hmm/NCBIfam_20.0_TIGR.LIB",  # dfast_file_downloader.py --hmm NCBIfam
                "attributes": "@@DB_ROOT@@/hmm/NCBIfam_20.0.tsv",
                "db_name": "TIGR",
                "cmd_options": "--cut_tc"  # evalue_cutoff is ignored when cmd_options is set
            },
        },
        {
            # Whole NCBI HMM collection (TIGR, NCBIFAM, and models derived from PRK clusters). Enabled by "--hmm_db ncbifam".
            "component_name": "HMMscan",
            "enabled": False,
            "options": {
                "skipAnnotatedFeatures": True,
                "database": "@@DB_ROOT@@/hmm/NCBIfam_20.0.LIB",  # dfast_file_downloader.py --hmm NCBIfam
                "attributes": "@@DB_ROOT@@/hmm/NCBIfam_20.0.tsv",
                "db_name": "NCBIfam",
                "cmd_options": "--cut_tc"
            },
        },
        {
            # You can add another HMMscan, if you want.
            "component_name": "HMMscan",
            "enabled": False,
            "options": {
                # "cpu": 2,  # Uncomment this to set the component-specific number of CPUs, or the global setting is used.
                "skipAnnotatedFeatures": False,
                # "evalue_cutoff": 1e-6, Ignored when "--cut_ga" is specified as cmd_options
                "db_name": "",  # eg 'Pfam',
                "database": "",  # eg '@@DB_ROOT@@/hmm/Pfam-A.hmm' (dfast_file_downloader.py --hmm Pfam)
                "cmd_options": "--cut_ga" # default search parameter used by Pfam database. "--cut_ga" is recommended when gathering thresholds are available.
            },
        },
        {
            # Search against Conserved Domain Database (CDD) using RPS-BLAST
            # In the standard workflow, COG functional categories will be assigned by this step.
            "component_name": "CDDsearch",
            "enabled": True,
            "options": {
                # "cpu": 2,  # Uncomment this to set the component-specific number of CPUs, or the global setting is used.
                "skipAnnotatedFeatures": False,
                "evalue_cutoff": 1e-6,
                "database": "@@DB_ROOT@@/cdd/Cog",  # dfast_file_downloader.py --cdd Cog
                "rpsbproc_data": "@@DB_ROOT@@/cdd/rpsbproc_data",  # Annotation data from the same CDD release as the database.
            },
        },
        {
            # You can add another CDDsearch, if you want.
            "component_name": "CDDsearch",
            "enabled": False,
            "options": {
                # "cpu": 2,  # Uncomment this to set the component-specific number of CPUs, or the global setting is used.
                "skipAnnotatedFeatures": False,
                "evalue_cutoff": 1e-6,
                "database": "",  # eg @@DB_ROOT@@/cdd/Prk (dfast_file_downloader.py --cdd Prk)
                "rpsbproc_data": "@@DB_ROOT@@/cdd/rpsbproc_data",  # Annotation data from the same CDD release as the database.
            },
        },
        {
            # DefenseFinder to detect anti-phage defense systems (and anti-defense systems with "-a"). Enabled by "--modules defense" (or "all").
            # Models are downloaded by `dfast_file_downloader.py --modules defense` (license: CC BY-NC-SA 4.0).
            "component_name": "DefenseFinder",
            "enabled": False,
            "options": {
                # "cpu": 2,  # Uncomment this to set the component-specific number of CPUs, or the global setting is used.
                "models_dir": "@@DB_ROOT@@/defense_finder_models",
                "cmd_options": "-a",
            },
        },

    ]

    CONTIG_ANNOTATION = [
        {
            # Plasmidfinder to infer sequences derived from plasmid
            "tool_name": "Plasmidfinder",
            "target": "source",
            "enabled": False,
            "options": {
                "db_path": "@@DB_ROOT@@/plasmidfinder_db",  # dfast_file_downloader.py --modules plasmid
                "cmd_options": "",
            },
        },
        {
            # MobileElementFinder to detect mobile genetic elements
            "tool_name": "MobileElementFinder",
            "target": "feature",
            "enabled": False,
            "options": {
                # BLAST index built by `dfast_file_downloader.py --modules mge`
                "db_path": "@@DB_ROOT@@/mefinder_db",
                # DFAST default is stricter than MEF default (coverage=0.9).
                # NOTE: --min-coverage is a fraction 0-1 (0.95 = 95%);
                # passing 95 rejects all hits.
                "cmd_options": "--min-coverage 0.95",
            },
        },
        {
            # IntegronFinder to detect integrons (MGEdb used by MobileElementFinder has no integrons). Enabled by "--modules integron" (or "all").
            "tool_name": "IntegronFinder",
            "target": "feature",
            "enabled": False,
            "options": {
                # "--local-max" finds more attC sites (e.g. superintegrons) but is slower.
                "cmd_options": "",
            },
        },
    ]
