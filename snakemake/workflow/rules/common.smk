import sys
import re
import os
from pathlib import Path
import math
import shutil
import pandas as pd
import yaml


def read_species(config):
    """
    read config.yaml for species
    read species.yaml for genome, gtf, anno_tab, gsea_db_path
    assume 'workflow/resources/configs/species.yaml'
    update config with genome, gtf, anno_tab, gsea_db_path, salmon_index in species.yaml, ONLY if not specified in config.yaml
    return updated config
    """
    if 'SPECIES_YAML_FILE' in config:
        fname = config['SPECIES_YAML_FILE']
    else:
        fname = 'workflow/resources/configs/species.yaml'

    with open(fname,'r') as file:
        species_config = yaml.safe_load(file)

    if config['SPECIES'] in species_config:
        SPECIES = config['SPECIES']
        if 'GSEA_DB_PATH' not in config or not config['GSEA_DB_PATH']:
            config['GSEA_DB_PATH'] = species_config[SPECIES]['GSEA_DB_PATH']
        if 'GENOME' not in config or not config['GENOME']:
            config['GENOME'] = species_config[SPECIES]['GENOME']
        if 'GTF' not in config or not config['GTF']:
            config['GTF'] = species_config[SPECIES]['GTF']
        if 'ANNO_TAB' not in config or not config['ANNO_TAB']:
            config['ANNO_TAB'] = species_config[SPECIES]['ANNO_TAB']
        if 'SALMON_INDEX' not in config or not config['SALMON_INDEX']:
            config['SALMON_INDEX'] = species_config[SPECIES]['SALMON_INDEX_PATH']
    else:
        sys.exit("species not found in " + fname)

    if 'CleanUpRNAseqQC' in species_config[SPECIES]:
        config['CleanUpRNAseqQC'] = species_config[SPECIES]['CleanUpRNAseqQC']

    if 'CleanUpRNAseqCorrection' in species_config[SPECIES]:
        config['CleanUpRNAseqCorrection'] = species_config[SPECIES]['CleanUpRNAseqCorrection']

    return config


def check_and_update_config(config):
    """
    Check conflicts in config.yaml,
    call this in main snakefile
    sys.exit if not compatible

    Also updates: config['INDEX'] and config['RNKS']
    """
    config = read_species(config)


    if config["START"] != 'RNK':
        check_CONTRAST_and_META(config)

    if config['START'] != 'RNK':
        SAMPLES = read_table(config['META']).iloc[:, 0].tolist()
    else:
        SAMPLES = ['placeholder']

    # INTRON and gDNA correction are incompatible
    if config['START'] == 'FASTQ' and config["INTRON"] and config["CleanUpRNAseqCorrection"]:
        message = "INTRON mode and CleanUpRNAseqCorrection is incompatible.\n" + \
                  "gDNA correction is only possible for exon level rnaseq quantification"
        sys.exit(message)

    if config['ALIGNER'] != 'STAR' and config['ALIGNER'] != 'HISAT2':
        sys.exit("config['ALIGNER'] not STAR nor HISAT2")

    config = uncompress_gzip_genome_files(config)  # genome, vcf, gtf
    config['INDEX'] = config['GENOME'] + '.star_idx'

    if config['START'] == 'FASTQ' and 'MAX_FASTQ_SIZE' in config:  # skip check if config ignored this
        check_fastq_size(config,SAMPLES)

    if (config['DESEQ2_ANALYSIS'] or config.get('DREAM_ANALYSIS', False)) and config['START'] in ["FASTQ", "BAM", "COUNT"]:
        DE_CONTRAST_NAMES = get_contrast_fnames(config['CONTRAST_DE'])
        DE_CONTRAST_NAMES = [x.replace("-",'.') for x in DE_CONTRAST_NAMES]
    else:
        DE_CONTRAST_NAMES = ["placeholder"]

    # for DEXSeq
    if config['DEXSEQ_ANALYSIS'] and config["START"] in ["FASTQ", "BAM"]:
        AS_CONTRAST_NAMES = get_contrast_fnames(config['CONTRAST_AS'])
    else:
        AS_CONTRAST_NAMES = ["placeholder"]
    AS_CONTRAST_NAMES = [l.replace('.','_') for l in DE_CONTRAST_NAMES]

    # For MSHEET RNK START GSEA, split RNK files before DAG is built
    if config['GSEA_DB_PATH'] == 'None':
        config['GSEA_ANALYSIS'] = False

    if config['START'] == "RNK" and 'MSHEET' in config and config['MSHEET']:
        rnk_file_names = split_msheet_rnk_file(config)
        config['RNKS'] = rnk_file_names  # only basename of rnk files

    if config["GSEA_ANALYSIS"]:
        gsea_dbs = []
        for f in os.listdir(config['GSEA_DB_PATH']):
            if f.endswith('.gmt'):
                gsea_dbs.append(f)
        gsea_dbs = [os.path.basename(x) for x in gsea_dbs]
        if len(gsea_dbs) < 1:
            sys.exit("No gsea databases found in " + config['GSEA_DB_PATH'])
        config["GSEA_DB_NAMES"] = gsea_dbs

    config["GSEA_TOPNS"] = [20, 100, 1000]

    return config, SAMPLES, DE_CONTRAST_NAMES, AS_CONTRAST_NAMES


def checkFileInput(wildcards):
    check = "fastqc/CheckFile/CheckFile.{sample}.txt" if config['START'] == 'FASTQ' else 'workflow_full_DAG.pdf'
    return check


def uncompress_gzip_genome_files(config):
    """
    # umcompress files (todo: make it a rule with checkpoints)
    """
    if config["GENOME"].endswith(".gz"):
        gunzip(config["GENOME"])
        config["GENOME"] = re.sub(".gz$","",config["GENOME"])

    if config["GTF"].endswith(".gz"):
        gunzip(config["GTF"])
        config["GTF"] = re.sub(".gz$","",config["GTF"])

    if config["VCF"].endswith(".gz"):
        gunzip(config["VCF"])
        config["VCF"] = re.sub(".gz$","",config["VCF"])

    return config


def check_fastq_size(config, SAMPLES):
    '''
    check size of all fastq files
    MAX_FILE_SIZE specified in config.yaml, unit GB
    if larger than MAX_FILE_SIZE, stop the workflow(mainly designed for website maintenance)
    '''
    if config['PAIR_END']:
        r1s = ["fastq/" + s + ".R1.fastq.gz" for s in SAMPLES]
        r2s = ["fastq/" + s + ".R2.fastq.gz" for s in SAMPLES]
        fastq_files = r1s + r2s
    else:
        fastq_files = ["fastq/" + s + ".fastq.gz" for s in SAMPLES]

    size = 0
    for f in fastq_files:
        size += os.path.getsize(f)  # will get true size even for softlinks

    if size / 1e9 > config['MAX_FASTQ_SIZE']:
        print('too large:',size / 1e9,'G detected')
        print('only',config['MAX_FASTQ_SIZE'],'G allowed')
        print(fastq_files)
        sys.exit('files too large')


def read_table(fname='meta/contrast.de.xlsx'):
    try:
        if fname.endswith(".txt"):
            df = pd.read_table(fname)
        elif fname.endswith(".csv"):
            df = pd.read_csv(fname)
        elif fname.endswith(".xlsx"):
            df = pd.read_excel(fname,engine='openpyxl')
        else:
            sys.exit("fname not xlsx nor txt")
    except:
        sys.exit(">>> Fatal Error: " + fname + " format error, it can't be read correctly." +
                 "\nPlease check if you saved txt file as xlsx or vice versa\n\n")
    return df


def gunzip(fname):
    import gzip
    outname = re.sub(".gz$","",fname)
    if outname == fname:
        sys.exit("config error: " + fname + " does not end with .gz")
    # todo: skip if uncompressed file exists (but how to check for previous uncompress integrity
    # todo: use bash gunzip to keep system timestamp of gz file
    with gzip.open(fname,'rb') as f_in:
        with open(outname,'wb') as f_out:
            shutil.copyfileobj(f_in,f_out)


### get CONTRASTS from meta/contrast.xlsx  ###
def get_contrast_fnames(fname):
    '''Get contrast name for DESeq2'''
    df = read_table(fname)
    CONTRASTS = []
    for j in range(df.shape[1]):
        c1 = df.iloc[0, j]
        c2 = df.iloc[1, j]
        # Skip if either c1 or c2 is empty
        if pd.isna(c1) or pd.isna(c2):
            continue
        c1 = c1.replace(" ","")
        c2 = c2.replace(" ","")
        c1 = re.sub(";$","",c1)  # remove extra ;
        c2 = re.sub(";$","",c2)
        c1 = re.sub(";",".",c1)  # remove extra ;
        c2 = re.sub(";",".",c2)
        name = c1 + "_vs_" + c2
        if len(name) > 100:
            CONTRASTS.append("contrast" + str(j + 1))
        else:
            CONTRASTS.append(c1 + "_vs_" + c2)
    # CONTRATS = ['KO_D8_vs_KO_D0', 'WT_D8.KO_D8_vs_WT_D0.KO_D0', 'KO_D0.KO_D2.KO_D8_vs_WT_D0.WT_D2.WT_D8']
    CONTRASTS = [x.replace("-",'.') for x in CONTRASTS]
    return CONTRASTS


def get_contrast_groups(fname):
    df2 = read_table(fname)
    C1S = [];
    C2S = []
    for j in range(df2.shape[1]):
        c1 = df2.iloc[0, j].strip()
        c2 = df2.iloc[1, j].strip()
        c1 = c1.replace(" ","")
        c2 = c2.replace(" ","")
        c1 = re.sub(";$","",c1)  # remove extra ;
        c2 = re.sub(";$","",c2)
        c1s = c1.split(";")
        c2s = c2.split(";")
        C1S.append(c1s)
        C2S.append(c2s)
    return [C1S, C2S]


def get_dict_from_meta(fname):
    df = read_table(fname)
    d = {}
    for i in range(df.shape[0]):
        sample = df.iloc[i, 0]
        group = df.iloc[i, 1]
        if group in d:
            d[group].append(sample)
        else:
            d[group] = []
            d[group].append(sample)
    return d


def swap_list_element(l, d):
    '''internal'''
    return [swap_list_element(x,d) if isinstance(x,list) else d.get(x,x) for x in l]


def flatten(l):
    '''internal'''
    flat_list = [item for sublist in l for item in sublist]
    return flat_list


def collapseL2(L3):
    '''internal'''
    L2 = []
    for l in L3:
        L2.append(flatten(l))
    return L2


def s2b(S):
    '''internal'''
    K = flatten(S)
    V = ["sorted_reads/" + x + ".bam" for x in K]
    return dict(zip(K,V))


def G2B_workflow(G, g2s):
    S = swap_list_element(G,g2s)
    S = collapseL2(S)
    s2b_dict = s2b(S)
    BS = swap_list_element(S,s2b_dict)
    B = [",".join(x) for x in BS]
    return BS, B


###  Input functions (functions to create input fnames for rules)  ###
def Merge_TE_and_Gene_input(config):
    if config['MODE'] == 'strict' and config['INTRON']:
        return "feature_count_gene_level/counts.strict.txt"
    if config['MODE'] == 'strict':
        return "feature_count/counts.strict.txt"
    if config['MODE'] == 'liberal' and config['INTRON']:
        return "feature_count_gene_level/counts.liberal.txt"
    if config['MODE'] == 'liberal':
        return "feature_count/counts.liberal.txt"
    raise Exception('config error')


def DESeq2_input(config):
    if config['START'] in ['COUNT']:
        return config['COUNT_FILE']

    if config['TE_ANALYSIS']:
        if config['INTRON']:
            return "feature_count_gene_level/TE_included.txt"
        else:
            return "feature_count/TE_included.txt"
    else:
        if config['INTRON']:
            folder = 'feature_count_gene_level'
        else:
            folder = 'feature_count'
        return folder + '/counts.' + config['MODE'] + '.txt'


RMATS_STRANDNESS = {0: 'fr-unstranded', 1: 'fr-firststrand', 2: 'fr-secondstrand'}


def get_strandness(strandFile="meta/strandness.detected.txt", config="config_dict"):
    try:
        with open(strandFile,"r") as file:
            txt = file.readline()
        p = re.compile("counts.s(.)\.[liberal|strict]")
        res = p.search(txt)
        if res.group(1) is None:
            sys.exit("strandness detection wrong")
        strand = (RMATS_STRANDNESS[int(res.group(1))])
        return strand
    except FileNotFoundError:
        sys.stderr.write(strandFile + "will be found in real run, not in dry run\n")
        return None


def get_strandness_for_dexseq(strandFile="meta/strandness.detected.txt"):
    book = {0: '-s no', 1: '-s yes', 2: '-s reverse'}
    try:
        with open(strandFile,"r") as file:
            txt = file.readline()
        p = re.compile("counts.s(.)\.[liberal|strict]")
        res = p.search(txt)
        if res.group(1) is None:
            sys.exit("strandness detection wrong")
        strand = book[int(res.group(1))]
        return strand
    except FileNotFoundError:
        sys.stderr.write(strandFile + "will be found in real run, not in dry run\n")
        return "Strand File not found"


def get_strandness_for_hisat2_PE(strandFile="meta/strandness.detected.txt"):
    book = {0: ' ', 1: '--rna-strandness FR', 2: '--rna-strandness RF'}
    try:
        with open(strandFile,"r") as file:
            txt = file.readline()
        p = re.compile("counts.s(.)\.[liberal|strict]")
        res = p.search(txt)
        if res.group(1) is None:
            sys.exit("strandness detection wrong")
        strand = book[int(res.group(1))]
        return strand
    except FileNotFoundError:
        sys.stderr.write(strandFile + "will be found in real run, not in dry run\n")
        return "Strand File not found"


def get_strandness_for_hisat2_SE(strandFile="meta/strandness.detected.txt"):
    book = {0: ' ', 1: '--rna-strandness F', 2: '--rna-strandness R'}
    try:
        with open(strandFile,"r") as file:
            txt = file.readline()
        p = re.compile("counts.s(.)\.[liberal|strict]")
        res = p.search(txt)
        if res.group(1) is None:
            sys.exit("strandness detection wrong")
        strand = book[int(res.group(1))]
        return strand
    except FileNotFoundError:
        sys.stderr.write(strandFile + "will be found in real run, not in dry run\n")
        return "Strand File not found"


def get_strandness_for_stringtie(strandFile="meta/strandness.detected.txt"):
    book = {0: ' ', 1: '--fr', 2: '--rf'}
    try:
        with open(strandFile,"r") as file:
            txt = file.readline()
        p = re.compile("counts.s(.)\.[liberal|strict]")
        res = p.search(txt)
        if res.group(1) is None:
            sys.exit("strandness detection wrong")
        strand = book[int(res.group(1))]
        return (strand)
    except FileNotFoundError:
        sys.stderr.write("meta/strandness.detected.txt will be found in real run, not in dry run\n")
        return "Strand File not found"


def get_read_length(lengthFile="meta/read_length.txt"):
    try:
        with open(lengthFile,'r') as file:
            txt = file.readline()
            length = int(float(txt))
        return (length)
    except FileNotFoundError:
        sys.stderr.write(lengthFile + "not found in dry run, will be found in real run\n")
        return None


def strand_detection_input(config):
    folder = 'feature_count_gene_level/' \
        if config['INTRON'] \
        else 'feature_count/'
    mode = config["MODE"]
    return ([folder + 'counts.s' + str(s) + '.' + config['MODE'] + '.txt.summary' \
             for s in config['STRAND']])


def mapped_bam_inputs(config, SAMPLES):
    if config['ALIGNER'] == 'STAR':
        return (["mapped_reads/{}.bam".format(s) for s in SAMPLES])
    elif config['ALIGNER'] == 'HISAT2':
        return (["hisat2/{}.bam".format(s) for s in SAMPLES])
    else:
        sys.exit("config['ALIGNER'] not recognized")


def mapped_bam_single_input(config):
    if config['ALIGNER'] == 'STAR':
        return "mapped_reads/{sample}.bam"
    elif config['ALIGNER'] == 'HISAT2':
        return "hisat2/{sample}.bam"
    else:
        sys.exit("config['ALIGNER'] not recognized")


def check_contrast_file(fname="meta/contrast.de.txt"):
    df = read_table(fname)
    if df.transpose().duplicated().any():
        raise ValueError(fname + " has duplicated contrasts, please fix and re-run")
    if df.shape[0] != 2:
        raise ValueError(
            fname +
            " does not have three rows:\n" +
            "1. contrast-name, e.g. KO_D8_vs_WT\n" +
            "2. A group names, e.g. KO_D8 \n" +
            "3. B group names, e.g. WT_D0; WT_D2; WT_D8\n" +
            "group names can be separated by `;` to combine GROUP_LABELS\n\n")


def _meta_text(series):
    text = series.where(series.notna(), "")
    text = text.astype(str).str.strip()
    text = text.str.replace(r"\.0$", "", regex=True)
    return text


def _bad_dream_labels(values):
    bad = []
    for value in values:
        if (value == "" or value == "NA" or len(value) > 30 or value[0].isdigit()
                or re.fullmatch(r"[A-Za-z0-9_]+", value) is None):
            bad.append(value if value != "" else "(blank)")
    return bad


def check_dream_meta(df, fname):
    """Dream sheet: SAMPLE_LABEL, GROUP_LABEL, BATCH, SUBJECT, TIME."""
    needed = ["SAMPLE_LABEL", "GROUP_LABEL", "BATCH", "SUBJECT", "TIME"]
    missing = [col for col in needed if col not in list(df.columns)]
    if missing:
        raise ValueError(
            fname + " Dream metadata needs columns SAMPLE_LABEL, GROUP_LABEL, BATCH, SUBJECT, TIME. Missing: "
            + ", ".join(missing) + "\n")
    for col in needed:
        df[col] = _meta_text(df[col])

    for col in ["SAMPLE_LABEL", "GROUP_LABEL", "SUBJECT", "TIME"]:
        bad = _bad_dream_labels(df[col].tolist())
        if bad:
            raise ValueError(
                fname + " column " + col +
                " must contain only letters, numbers, or underscore, must not start with a number, "
                "must not be NA, and must be at most 30 characters. Problem values: "
                + ", ".join(bad) + "\n")
    bad_batch = [v if v != "" else "(blank)" for v in df["BATCH"].tolist() if not str(v).isdigit()]
    if bad_batch:
        raise ValueError(fname + " BATCH must contain only digits. Problem values: " + ", ".join(bad_batch) + "\n")
    if df["SAMPLE_LABEL"].duplicated().any():
        raise ValueError(fname + " has duplicated SAMPLE_LABEL values\n")
    if df["GROUP_LABEL"].nunique() < 2:
        raise ValueError(fname + " must have at least two GROUP_LABEL values\n")
    small_groups = df["GROUP_LABEL"].value_counts()
    small_groups = small_groups[small_groups < 2]
    if len(small_groups):
        raise ValueError(
            fname + " each group must have at least two samples. Groups with one sample: "
            + ", ".join(small_groups.index.astype(str)) + "\n")
    all_batches = set(df["BATCH"])
    for group, part in df.groupby("GROUP_LABEL"):
        absent = sorted(all_batches - set(part["BATCH"]))
        if absent:
            raise ValueError(fname + " group " + str(group) + " lacks batch " + ", ".join(absent) + "\n")
    subject_n = df["SUBJECT"].value_counts()
    once = subject_n[subject_n < 2]
    if len(once):
        raise ValueError(
            fname + " each subject must be measured more than once. These subjects appear once: "
            + ", ".join(once.index.astype(str)) + "\n")
    if df["TIME"].nunique() < 2:
        raise ValueError(fname + " TIME must have at least two levels\n")
    pair = df["SUBJECT"] + "|" + df["TIME"]
    if pair.duplicated().any():
        raise ValueError(
            fname + " a subject cannot have the same time point twice: "
            + ", ".join(pair[pair.duplicated()].unique().astype(str)) + "\n")
    groups_per_subject = df.groupby("SUBJECT")["GROUP_LABEL"].nunique()
    switched = groups_per_subject[groups_per_subject > 1]
    if len(switched):
        raise ValueError(
            fname + " each subject must belong to one group. These subjects have more than one GROUP_LABEL: "
            + ", ".join(switched.index.astype(str)) + "\n")


def check_meta_file(fname="meta/meta.txt", dream=False):
    df = read_table(fname)
    if df.duplicated().any():
        raise ValueError(fname + " has duplicated rows, please fix and re-run")
    if dream:
        check_dream_meta(df, fname)
    elif df.shape[1] != 3:
        raise ValueError(fname + " does not have three columns: SAMPLE_LABEL\tGROUP_LABEL\tBATCH\n\n")


def check_CONTRAST_and_META(config):
    dream = bool(config.get('DREAM_ANALYSIS', False))
    if config['DESEQ2_ANALYSIS'] or dream:
        check_contrast_file(config['CONTRAST_DE'])
    if config['RMATS_ANALYSIS'] or config['DEXSEQ_ANALYSIS']:
        check_contrast_file(config['CONTRAST_AS'])
    if config['DESEQ2_ANALYSIS'] or config['RMATS_ANALYSIS'] or config['DEXSEQ_ANALYSIS'] or dream:
        check_meta_file(config['META'], dream=dream)


MSHEET_GENE_HEADERS = {
    "gene_id",
    "geneid",
    "gene_name",
    "genename",
    "gene_symbol",
    "genesymbol",
    "symbol",
    "gene",
    "name",
    "id",
    "ensembl",
    "ensembl_id",
    "ensembl_gene_id",
    "hgnc_symbol",
    "mgi_symbol",
    "external_gene_name",
}
MSHEET_SYMBOL_HEADERS = [
    "gene_symbol",
    "genesymbol",
    "symbol",
    "hgnc_symbol",
    "mgi_symbol",
    "external_gene_name",
    "gene_name",
    "genename",
    "gene",
    "name",
]
MSHEET_ID_HEADERS = [
    "gene_id",
    "geneid",
    "ensembl",
    "ensembl_id",
    "ensembl_gene_id",
    "id",
]
MSHEET_NON_GENE_HEADERS = {
    "gene_type",
    "genetype",
    "description",
    "chromosome",
    "chr",
    "strand",
    "start",
    "end",
    "length",
    "biotype",
    "gene_biotype",
}
MSHEET_LFC_HEADERS = [
    "log2foldchange_shrunken",
    "log2foldchange_shrinked",
    "log2foldchange",
    "log2_fold_change",
    "log2fc",
    "logfc",
    "log2_fc",
    "lfc",
    "foldchange",
    "fold_change",
]
MSHEET_STAT_HEADERS = [
    "stat",
    "wald_stat",
    "waldstat",
    "wald",
    "t",
    "score",
    "rank",
    "ranking_metric",
    "metric",
]
MSHEET_PVALUE_RE = re.compile(
    r"(^|_)(p_?values?|p_?vals?|padj|p_adj|adj_p|fdr|q_?values?|q_?vals?)(_|$)"
)
MSHEET_ENSEMBL_RE = re.compile(r"^ENS[A-Z]*G[0-9]+(\.[0-9]+)?$", re.IGNORECASE)


def _msheet_normalize_colname(name):
    name = str(name).strip().lstrip("#").strip().lower()
    name = re.sub(r"[\s\.\-]+", "_", name)
    name = re.sub(r"_+", "_", name).strip("_")
    return name


def _msheet_as_numeric(series):
    return pd.to_numeric(series, errors="coerce")


def _msheet_numeric_fraction(series):
    values = _msheet_as_numeric(series)
    if len(values) == 0:
        return 0.0
    return float(values.notna().mean())


def _msheet_looks_like_ensembl(series):
    sample = series.dropna().astype(str).str.strip()
    sample = sample[sample != ""]
    if sample.empty:
        return False
    return float(sample.map(lambda x: bool(MSHEET_ENSEMBL_RE.match(x))).mean()) >= 0.5


def _msheet_sanitize_comparison_name(name):
    name = str(name).replace("#", "").strip()
    name = re.sub(r"[^\w]+", "_", name).strip("_")
    if not name:
        raise ValueError("MSHEET comparison name is empty after sanitizing")
    return name


def _msheet_comparison_name(sheet_name, columns):
    """
    Classic MSHEET files put the comparison name in the first header cell.
    DEG-style sheets often start with GeneID/GeneName, so fall back to the sheet name.
    """
    first_header = _msheet_normalize_colname(columns[0])
    if first_header in MSHEET_GENE_HEADERS or first_header == "":
        return _msheet_sanitize_comparison_name(sheet_name)
    return _msheet_sanitize_comparison_name(columns[0])


def _msheet_pick_named_column(norm_names, candidates, skip=None):
    skip = skip or set()
    for candidate in candidates:
        for idx, norm in enumerate(norm_names):
            if idx in skip:
                continue
            if norm == candidate:
                return idx
    return None


def _msheet_pick_gene_column(df, norm_names):
    # Classic 2-column MSHEET: first column is gene, second is rank.
    if df.shape[1] == 2 and _msheet_numeric_fraction(df.iloc[:, 1]) >= 0.8:
        return 0

    first_header = norm_names[0]
    first_is_gene_header = first_header in MSHEET_GENE_HEADERS
    # Wide MSHEET sheets still follow the convention that column 1 holds gene symbols,
    # even when the header is a comparison name such as Comparison1.
    if (
        not first_is_gene_header
        and first_header not in MSHEET_NON_GENE_HEADERS
        and _msheet_numeric_fraction(df.iloc[:, 0]) < 0.5
        and not _msheet_looks_like_ensembl(df.iloc[:, 0])
    ):
        return 0

    symbol_idx = _msheet_pick_named_column(norm_names, MSHEET_SYMBOL_HEADERS)
    if symbol_idx is not None and _msheet_numeric_fraction(df.iloc[:, symbol_idx]) < 0.5:
        return symbol_idx

    id_idx = _msheet_pick_named_column(norm_names, MSHEET_ID_HEADERS)
    if id_idx is not None and _msheet_numeric_fraction(df.iloc[:, id_idx]) < 0.5:
        if _msheet_looks_like_ensembl(df.iloc[:, id_idx]):
            for idx, norm in enumerate(norm_names):
                if idx == id_idx or norm in MSHEET_NON_GENE_HEADERS:
                    continue
                if (
                    _msheet_numeric_fraction(df.iloc[:, idx]) < 0.5
                    and not _msheet_looks_like_ensembl(df.iloc[:, idx])
                ):
                    return idx
        return id_idx

    for idx, norm in enumerate(norm_names):
        if norm in MSHEET_NON_GENE_HEADERS:
            continue
        if _msheet_numeric_fraction(df.iloc[:, idx]) < 0.5:
            return idx

    raise ValueError("Could not detect a gene ID/symbol column in MSHEET sheet")


def _msheet_rank_column_score(series, norm_name):
    values = _msheet_as_numeric(series).dropna()
    if values.empty:
        return None
    n_pos = int((values > 0).sum())
    n_neg = int((values < 0).sum())
    signed = n_pos > 0 and n_neg > 0
    max_abs = float(values.abs().max())
    value_range = float(values.max() - values.min())
    in_unit_interval = bool(((values >= 0) & (values <= 1)).all())
    pvalue_like = bool(MSHEET_PVALUE_RE.search(norm_name)) or (
        in_unit_interval and not signed and max_abs <= 1
    )
    return {
        "signed": signed,
        "max_abs": max_abs,
        "range": value_range,
        "pvalue_like": pvalue_like,
    }


def _msheet_pick_rank_column(df, norm_names, gene_idx):
    if df.shape[1] == 2 and _msheet_numeric_fraction(df.iloc[:, 1]) >= 0.8:
        return 1

    skip = {gene_idx}
    lfc_idx = _msheet_pick_named_column(norm_names, MSHEET_LFC_HEADERS, skip=skip)
    if lfc_idx is not None and _msheet_numeric_fraction(df.iloc[:, lfc_idx]) >= 0.8:
        return lfc_idx

    stat_idx = _msheet_pick_named_column(norm_names, MSHEET_STAT_HEADERS, skip=skip)
    if stat_idx is not None and _msheet_numeric_fraction(df.iloc[:, stat_idx]) >= 0.8:
        return stat_idx

    candidates = []
    for idx, norm in enumerate(norm_names):
        if idx == gene_idx:
            continue
        if _msheet_numeric_fraction(df.iloc[:, idx]) < 0.8:
            continue
        score = _msheet_rank_column_score(df.iloc[:, idx], norm)
        if score is None:
            continue
        candidates.append((idx, score))

    if not candidates:
        raise ValueError("Could not detect a numeric ranking column in MSHEET sheet")

    non_p = [c for c in candidates if not c[1]["pvalue_like"]]
    pool = non_p if non_p else candidates

    def sort_key(item):
        idx, score = item
        return (
            1 if score["signed"] else 0,
            1 if score["max_abs"] > 1 else 0,
            score["range"],
            -idx,
        )

    pool = sorted(pool, key=sort_key, reverse=True)
    return pool[0][0]


def _standardize_msheet_sheet(sheet_df, comparison_name):
    """
    Convert one MSHEET sheet into a 2-column RNK table.
    """
    if sheet_df.shape[1] < 2:
        raise ValueError(
            "MSHEET sheet '{}' must contain at least 2 columns".format(comparison_name)
        )

    sheet_df = sheet_df.copy()
    sheet_df.columns = [str(c).replace("#", "").strip() for c in sheet_df.columns]
    norm_names = [_msheet_normalize_colname(c) for c in sheet_df.columns]
    gene_idx = _msheet_pick_gene_column(sheet_df, norm_names)
    rank_idx = _msheet_pick_rank_column(sheet_df, norm_names, gene_idx)

    out = pd.DataFrame(
        {
            "# " + comparison_name: sheet_df.iloc[:, gene_idx].astype(str).str.strip(),
            str(sheet_df.columns[rank_idx]): _msheet_as_numeric(sheet_df.iloc[:, rank_idx]),
        }
    )
    out = out.replace({"# " + comparison_name: {"": pd.NA, "nan": pd.NA, "None": pd.NA}})
    out = out.dropna()
    if out.empty:
        raise ValueError(
            "MSHEET sheet '{}' has no usable gene/rank rows".format(comparison_name)
        )
    return out


def _msheet_rnk_unchanged(new_df, saved_path):
    if not Path(saved_path).exists():
        return False
    saved = pd.read_table(saved_path)
    if saved.shape[1] < 2 or new_df.shape[1] < 2:
        return False

    new_cmp = pd.DataFrame(
        {
            "gene": new_df.iloc[:, 0].astype(str).str.strip().str.upper(),
            "rank": _msheet_as_numeric(new_df.iloc[:, 1]),
        }
    ).dropna()
    saved_cmp = pd.DataFrame(
        {
            "gene": saved.iloc[:, 0].astype(str).str.strip().str.upper(),
            "rank": _msheet_as_numeric(saved.iloc[:, 1]),
        }
    ).dropna()
    if len(new_cmp) != len(saved_cmp):
        return False

    new_cmp = new_cmp.sort_values(["gene", "rank"]).reset_index(drop=True)
    saved_cmp = saved_cmp.sort_values(["gene", "rank"]).reset_index(drop=True)
    if not new_cmp["gene"].equals(saved_cmp["gene"]):
        return False
    return bool(((new_cmp["rank"] - saved_cmp["rank"]).abs() < 1e-10).all())


def split_msheet_rnk_file(config):
    """
    split MSHEET into multiple rnk files, and change config['RNKS'] to the new list
    only active if config['MSHEET'] is True and config['START'] is 'RNK'
    caveat: you can't run this function more than once, the second run will fail because the updated config['RNKS']
            is not MSHEET
    """
    rnk_file_names = []
    if config['START'] == "RNK" and 'MSHEET' in config and config['MSHEET']:
        if len(config['RNKS']) > 1:
            raise ValueError("If MSHEET is True, only one RNK file is allowed")

        msheet_fname = os.path.join('meta/',
            config['RNKS'][0])  # convention, always put rnk under meta/,and skip meta/ in config
        if not msheet_fname.endswith(".xlsx"):
            raise ValueError("If MSHEET is True, the RNK file must be xlsx")

        #split sheets
        dfs = pd.read_excel(msheet_fname,sheet_name=None)
        seen_names = set()
        for sheet_name, sheet_df in dfs.items():
            comparison_name = _msheet_comparison_name(sheet_name, sheet_df.columns)
            if comparison_name in seen_names:
                raise ValueError(
                    "MSHEET comparison name '{}' is duplicated. "
                    "Use unique first-header comparison names or unique sheet names.".format(
                        comparison_name
                    )
                )
            seen_names.add(comparison_name)

            rnk_df = _standardize_msheet_sheet(sheet_df, comparison_name)
            config_RNKS_ = f"{comparison_name}.rnk.txt"  # to replace config['RNKS']
            rnk_file_names.append(config_RNKS_)

            single_sheet_fname = 'meta/' + config_RNKS_
            if _msheet_rnk_unchanged(rnk_df, single_sheet_fname):
                continue  # skip if the same to avoid re-run rule GSEA
            rnk_df.to_csv(single_sheet_fname,sep="\t",index=False)

    return rnk_file_names


def input_rnk_fname1(wildcards, config):
    if config['START'] == 'RNK' and 'MSHEET' in config and config['MSHEET']:
        fname1 = 'meta/' + wildcards['fname']  # meta/test1.rnk.txt
    elif config['START'] == 'RNK':  # not MSHEET
        fname1 = 'meta/' + wildcards['fname']  # meta/test1.rnk.txt
    elif config.get('DREAM_ANALYSIS', False):
        fname1 = "Dream/rnk/" + wildcards['fname'] + ".rnk"
    elif config['START'] == 'FASTQ' and config['CleanUpRNAseqCorrection']:
        fname1 = "CleanUpRNAseqDE/rnk/" + wildcards['fname'] + ".rnk"
    else:
        fname1 = "DESeq2/rnk/" + wildcards['fname'] + ".rnk"
    return fname1


def rnk_fname1_to_fname2(fname1):
    '''
    xxx.rnk -> xxx.rnk.txt
    xxx.rnk.xlsx -> xxx.rnk.txt
    xxx.rnk.txt -> xxx.rnk.txt
    internal
    '''
    if fname1.endswith('.rnk.xlsx'):
        return re.sub('.rnk.xlsx$','.rnk.txt',fname1)
    elif fname1.endswith('.rnk'):
        return fname1 + ".txt"
    elif fname1.endswith('.rnk.txt'):
        return fname1
    else:
        sys.stderr.write(fname1)
        sys.exit('rnk file type not rnk, rnk.txt, or rnk.xlsx')
        return None


def input_rnk_fname2(wildcards, config):
    '''
    the corresponding flat rnk.txt file name (fname1) for corresponding fname1
    '''
    fname1 = input_rnk_fname1(wildcards,config)
    return rnk_fname1_to_fname2(fname1)


def ALL_GSEA_OUTPUT(config):
    """
    ALL_GSEA_OUTPUT: smart to get all possible output files for GSEA
    """
    L = []
    if config["GSEA_ANALYSIS"]:
        gsea_dbs = config["GSEA_DB_NAMES"]
        if len(config["GSEA_DB_NAMES"]) < 1:
            sys.exit("No gsea databases found in " + config['GSEA_DB_PATH'])
        if config["START"] in ["FASTQ", "BAM", "COUNT"]:
            L = expand("gsea/{contrast}/{db}.GseaPreranked/index.html",
                contrast=DE_CONTRAST_NAMES,
                db=config["GSEA_DB_NAMES"])
        elif config["START"] == "RNK":
            L = expand("gsea/{contrast}/{db}.GseaPreranked/index.html",
                contrast=config["RNKS"],
                db=config["GSEA_DB_NAMES"])
        else:
            sys.exit("config['START'] not recognized")
    else:
        L = ["workflow_full_DAG.pdf"]
    return L


def GSEACOMPRESS_OUTPUT(config):
    L = []
    if config["GSEA_ANALYSIS"]:
        if config["START"] in ["FASTQ", "BAM", "COUNT"]:
            L = expand("gsea/{contrast}.tar.gz",contrast=DE_CONTRAST_NAMES)
        elif config["START"] == "RNK":
            L = expand("gsea/{contrast}.tar.gz",contrast=config["RNKS"])
        else:
            raise Exception("config['START'] not recognized")
    else:
        L = ["workflow_full_DAG.pdf"]
    return L


def GSEA_SINGLEBUBBLE_OUTPUT(config):
    L = []
    if config["GSEA_ANALYSIS"]:
        if config["START"] in ["FASTQ", "BAM", "COUNT"]:
            L = expand("gsea/gsea_bubble/log/{contrast}.SingleBubblePlot.done",contrast=DE_CONTRAST_NAMES)
        else:
            L = expand("gsea/gsea_bubble/log/{contrast}.SingleBubblePlot.done",contrast=config["RNKS"])
    else:
        L = ["workflow_full_DAG.pdf"]
    return L
