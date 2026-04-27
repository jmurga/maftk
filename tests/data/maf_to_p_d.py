import os

# Force libraries to single thread
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["VECLIB_MAXIMUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"
os.environ["NUMEXPR_MAX_THREADS"] = "1"
os.environ["NUMBA_NUM_THREADS"] = "1"
os.environ["NUMBA_THREADING_LAYER"] = "workqueue"
os.environ["POLARS_MAX_THREADS"] = "1"
os.environ["JOBLIB_TEMP_FOLDER"] = "/tmp"

import glob
import io
import json
import os
import re
import shutil
import subprocess
from collections import OrderedDict, defaultdict

import numpy as np
import polars as pl
import polars_bio as pb
import pysam
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from ete3 import Tree
from joblib import Parallel, delayed

# from pybedtools import BedTool
from tqdm import tqdm

chr_to_cm = {
    "chr1": "CM000663",
    "chr2": "CM000664",
    "chr3": "CM000665",
    "chr4": "CM000666",
    "chr5": "CM000667",
    "chr6": "CM000668",
    "chr7": "CM000669",
    "chr8": "CM000670",
    "chr9": "CM000671",
    "chr10": "CM000672",
    "chr11": "CM000673",
    "chr12": "CM000674",
    "chr13": "CM000675",
    "chr14": "CM000676",
    "chr15": "CM000677",
    "chr16": "CM000678",
    "chr17": "CM000679",
    "chr18": "CM000680",
    "chr19": "CM000681",
    "chr20": "CM000682",
    "chr21": "CM000683",
    "chr22": "CM000684",
    "chrX": "CM000685",
    "chrY": "CM000686",
}

cm_to_chr = {
    "CM000663": "chr1",
    "CM000664": "chr2",
    "CM000665": "chr3",
    "CM000666": "chr4",
    "CM000667": "chr5",
    "CM000668": "chr6",
    "CM000669": "chr7",
    "CM000670": "chr8",
    "CM000671": "chr9",
    "CM000672": "chr10",
    "CM000673": "chr11",
    "CM000674": "chr12",
    "CM000675": "chr13",
    "CM000676": "chr14",
    "CM000677": "chr15",
    "CM000678": "chr16",
    "CM000679": "chr17",
    "CM000680": "chr18",
    "CM000681": "chr19",
    "CM000682": "chr20",
    "CM000683": "chr21",
    "CM000684": "chr22",
    "CM000685": "chrX",
    "CM000686": "chrY",
}


# def run_alignment(
#     input_file,
#     macse_path=shutil.which("macse"),
#     # muscle_path=shutil.which("muscle"),
#     # mafft_path=shutil.which("mafft"),
#     nthreads=1,
# ):
#     output_file = input_file.replace(".fa.gz", ".fa")
#     input_rev = input_file.replace(".fa.gz", ".fa.gz")

#     fa = pysam.FastaFile(input_file)

#     for r in fa.references:
#         if "Homosapiens" in r:
#             ref = r

#     fasta_records = []
#     # Define standard stop codons
#     STOP_CODONS = ["TAA", "TAG", "TGA"]

#     fasta_records = []
#     seq_str = str(fa[ref])
#     seq_upper = seq_str.upper()

#     no_start = not seq_upper.startswith("ATG")
#     has_stop = any(stop in seq_upper for stop in STOP_CODONS)

#     if no_start or has_stop:
#         # Reverse complement all records if the reference meets the criteria
#         for r in fa.references:
#             seq = Seq(fa[r]).reverse_complement()
#             fasta_records.append(SeqRecord(seq, id=r, description=""))

#         with open(input_rev, "w") as f:
#             SeqIO.write(fasta_records, f, "fasta-2line")
#     else:
#         # Sequence is already in the correct orientation
#         subprocess.run(
#             f"{shutil.which('bgzip')} -d {input_file}",
#             shell=True,
#             capture_output=True,
#             text=True,
#         )

#     cmd_align = f"{macse_path} -Xms8g -Xmx8g  -prog alignSequences -seq {input_rev} -out_NT {output_file}"

#     macse_output = subprocess.run(cmd_align, shell=True, capture_output=True, text=True)
#     return output_file


def run_alignment(
    input_file,
    macse_path=shutil.which("macse"),
    reference="Homosapiens",
    nthreads=1,
):
    base_name = os.path.basename(input_file).replace(".fa.gz", "")

    output_dir = os.path.join(os.path.dirname(input_file), "cleaned")
    os.makedirs(output_dir, exist_ok=True)

    output_file = os.path.join(output_dir, f"{base_name}.fa")
    input_ready = os.path.join(output_dir, f"{base_name}_temp.fa")

    fa = pysam.FastaFile(input_file)
    ref = next((r for r in fa.references if reference in r), None)

    if not ref:
        return None

    REV_STOP_CODONS = ["TTA", "CTA", "TCA"]
    STOP_CODONS = ["TAA", "TAG", "TGA"]

    seq_start = str(fa[ref][:3]).upper()
    seq_end = str(fa[ref][-3:]).upper()

    if seq_start == "ATG" and seq_end in STOP_CODONS:
        do_reverse = False
    elif seq_start in REV_STOP_CODONS and seq_end == "CAT":
        do_reverse = True
    else:
        # Neither a start nor a reverse stop codon found at the beginning
        return None

    # Write the records to a temporary unzipped file for MACSE
    fasta_records = []
    for r in fa.references:
        seq = Seq(fa[r])
        if do_reverse:
            seq = seq.reverse_complement()
        fasta_records.append(SeqRecord(seq, id=r, description=""))

    with open(input_ready, "w") as f:
        SeqIO.write(fasta_records, f, "fasta-2line")

    # Run MACSE
    jvm_flags = f"-Xms8g -Xmx8g -XX:ActiveProcessorCount={nthreads} -XX:ParallelGCThreads={nthreads}"
    # jvm_flags = f"-Xms8g -Xmx8g"
    cmd_align = f"{macse_path} {jvm_flags} -prog alignSequences -seq {input_ready} -out_NT {output_file}"
    subprocess.run(cmd_align, shell=True, capture_output=True, text=True)

    if os.path.exists(input_ready):
        os.remove(input_ready)
        temp_aa_file = input_ready.replace(".fa", "_AA.fa")
        if os.path.exists(temp_aa_file):
            os.remove(temp_aa_file)

    return output_file


primates_tree = (
    "((((Homosapiens,Pantroglodytes),Gorillagorilla),Pongopygmaeus),Macacamulatta);"
)


def get_closest_ancestral_node(tree_input):
    tree_pattern = (
        r"^(?P<specie>[^.]+)\."
        r"(?P<chrom>[^_]+)_"
        r"(?P<start>\d+)-"
        r"(?P<end>\d+)_"
        r"(?P<strand>[_-])"
    )
    tree = Tree(tree_input, format=1)

    closest_ancestral_node = {}

    # Iterate over all leaf nodes
    for leaf in tree.get_leaves():
        # 'up' refers to the parent node
        parent = leaf.up
        # If parent exists
        if parent:
            k = re.search(tree_pattern, leaf.name).group("specie")
            if "Node" in parent.name:
                v = parent.name
            else:
                print("here")
                v = re.search(tree_pattern, parent.name).group("specie")

            closest_ancestral_node[k] = v

    return closest_ancestral_node


def update_tree_names(tree, identifiers):
    """
    Update species names in a Newick string with their corresponding full identifiers.

    Args:
        newick_string (str): The original Newick string
        identifiers (list): List of full identifiers to replace the original names

    Returns:
        str: Updated tree string
    """
    # Create a mapping from original names to full identifiers
    name_map = {}
    for identifier in identifiers:
        # Extract the species name (part before the first period)
        species_name = identifier.split("-")[0]
        name_map[species_name] = identifier

    # Replace each name in the Newick string
    new_tree = tree
    for original_name, full_identifier in name_map.items():
        new_tree = new_tree.replace(original_name, full_identifier)

    return new_tree


def maf_gap_coordinates(seq, coordinates):
    d = {}
    _iter = 0
    for i in range(len(seq)):
        if seq[i] != "-":
            d[i] = coordinates[_iter]
            _iter += 1
        else:
            d[i] = -1
    return np.array(list(d.values()))


def tmp_fasta(input_file, fa, sp_error):
    # Create a list to store the records we want to keep
    filtered_records = []

    # Extract sequences from pysam FastaFile object
    for ref in fa.references:
        # Skip any reference containing "Macaca"
        if sp_error in ref:
            continue

        # Get the sequence for this reference
        sequence = fa.fetch(reference=ref)

        # Create a SeqRecord object
        record = SeqRecord(Seq(sequence), id=ref, description="")

        # Add to our list
        filtered_records.append(record)

    # Write to a new FASTA file
    SeqIO.write(filtered_records, input_file.replace(".gz", ".tmp"), "fasta")
    return input_file.replace(".gz", ".tmp")


def iqtree_command(
    iqtree_path, input_file, threshold, species_seqs, model=None, tree=None
):
    cmd_iqtree = f"{iqtree_path} -s {input_file} -asr -asr-min {threshold} -redo -T 1"

    if tree is not None:
        new_tree = update_tree_names(tree, species_seqs)
        tmp_file = os.path.basename(input_file) + ".tree"
        with open(tmp_file, "w") as f:
            f.write(new_tree)
        cmd_iqtree += " -t " + tmp_file
    if model is not None:
        cmd_iqtree += f" -m {model}"
    else:
        cmd_iqtree += " -m MIX+MF"
    return cmd_iqtree


def run_iqtree_anc(
    input_file,
    coordinates=None,
    strand=None,
    geneid=None,
    focal="Homosapiens",
    model=None,
    threshold=0.5,
    tree=None,
    iqtree_path=shutil.which("iqtree"),
    by_block=False,
):
    # write_fa(species_seqs, input_file)

    try:
        pattern = (
            r"^(?P<specie>[^.]+)\."
            r"(?P<chrom>[^:]+):"
            r"(?P<start>\d+)-"
            r"(?P<end>\d+)_"
            r"(?P<strand>[+-])"
        )

        fa = pysam.FastaFile(input_file)
        species_seqs = fa.references

        cmd_iqtree = iqtree_command(
            iqtree_path, input_file, threshold, species_seqs, tree=tree
        )
        iqtree_output = subprocess.run(
            cmd_iqtree, shell=True, capture_output=True, text=True
        )

        pattern_comp = re.compile(
            r"\d+\s+([A-Za-z]+)\.[^\s]+\s+([\d\.]+)%\s+passed\s+([\d\.]+)%"
        )

        records = []

        for match in pattern_comp.finditer(iqtree_output.stdout):
            species = match.group(1)
            gap = float(match.group(2))
            comp = float(match.group(3))
            records.append((species, gap, comp))

        df_comp = pl.DataFrame(
            records, schema=["specie", "gap", "composition"], orient="row"
        )

        if (df_comp["gap"] > 50).any() or len(species_seqs) < 5:
            return input_file

        anc_d = get_closest_ancestral_node(input_file + ".treefile")
        nodes = set(anc_d.values())
        df_anc = pl.read_csv(input_file + ".state", comment_prefix="#", separator="\t")

        df_seq = df_anc.pivot(index="Site", on="Node", values="State").sort("Site")

        d_aa = {}
        d_div = {}
        pattern_iqtree = (
            r"^(?P<specie>[^.]+)\."
            r"(?P<chrom>[^:]+):"
            r"(?P<start>\d+)-"
            r"(?P<end>\d+)_"
            r"(?P<strand>[+-])"
        )

        for s in species_seqs:
            match = re.search(pattern_iqtree, s)

            if match:
                sp = match.group("specie")
                chrom = match.group("chrom")
                start = int(match.group("start"))
                end = int(match.group("end"))
                if strand is None:
                    strand = match.group("strand")

            if focal not in s:
                d_aa[sp] = fa[s].upper()
            else:
                if coordinates is None:
                    coordinates_range = np.arange(start, end)
                else:
                    out_c = []

                    for c in coordinates:
                        out_c.append(list(range(c[0], c[1])))
                    coordinates_range = np.concatenate(out_c).flatten()

                    # if strand == "-":
                    #     coordinates_range = np.flip(coordinates_range)

                if "-" in fa[s]:
                    coordinates_range = maf_gap_coordinates(fa[s], coordinates_range)

                node = anc_d[sp]
                tmp_nodes = list(nodes.difference(set([node])))
                tmp_anc = df_anc.filter(pl.col("Node") == node)
                tmp_anc = (
                    tmp_anc.with_columns(
                        [pl.max_horizontal(pl.col("^p_.*$")).alias("p")]
                    )
                    .with_columns(
                        pl.when(pl.col("p") < threshold)
                        .then(pl.lit("-"))
                        .otherwise(pl.col("State"))
                        .alias("aa")
                    )
                    .select(["Node", "Site", "aa", "p"])
                )

                tmp_anc = tmp_anc.with_columns(
                    pl.Series(list(fa[s].upper())).alias("nt")
                )
                tmp_anc = tmp_anc.with_columns(
                    pl.when(
                        (pl.col("nt") != pl.col("aa"))
                        & (pl.col("nt") != "-")
                        & (pl.col("aa") != "-")
                    )
                    .then(True)
                    .otherwise(False)
                    .alias("d")
                )
                tmp_anc = tmp_anc.with_columns(
                    pl.lit(coordinates_range).alias("coordinates"),
                    pl.lit(chrom).alias("chrom"),
                    pl.lit(strand).alias("strand"),
                ).select("chrom", "coordinates", "nt", "aa", "p", "strand", "d")
                d_aa[sp] = tmp_anc

            # d_div[s] = tmp_anc.filter(pl.col("d") == True).select('chrom','coordinates','aa')

        df_focal = d_aa[focal]
        for sp in sorted(d_aa.keys()):
            if sp == focal:
                continue
            df_focal = df_focal.with_columns(pl.Series(list(d_aa[sp])).alias(sp))

        if geneid != None:
            df_focal = df_focal.with_columns(pl.lit(geneid).alias("geneid"))

        # if df_focal["strand"].unique().item() == "-":
        #     comp = {"A": "T", "T": "A", "C": "G", "G": "C", "N": "N", "-": "-"}
        #     exclude_cols = [
        #         "chrom",
        #         "coordinates",
        #         "p",
        #         "strand",
        #         "d",
        #     ]

        #     df_focal = df_focal.reverse().with_columns(
        #         pl.exclude(exclude_cols).replace(comp)
        #     )

        for f in [
            ".ckp.gz",
            ".treefile",
            ".fai",
            ".model.gz",
            ".state",
            ".gzi",
            ".log",
            ".iqtree",
        ]:
            try:
                os.remove(f"{input_file}{f}")
            except:
                continue

        return df_focal
    except:
        return input_file


def make_intervals(df):
    return df.with_columns(
        [pl.col("coordinates").alias("start"), (pl.col("coordinates") + 1).alias("end")]
    ).select(pl.exclude("coordinates"))


######## Iqtree by genes to test phylop approach
# Align with MACSE

fa = glob.glob("test_genes/*fa.gz")
df = pl.DataFrame(fa).rename({"column_0": "path"})

out_muscle = Parallel(n_jobs=100, verbose=5)(
    delayed(run_alignment)(i) for i in df.head(1000)["path"]
)

# out_muscle = glob.glob("test_by_geneid/*afa")
out_muscle = glob.glob("test_genes/cleaned/*fa")
out_muscle = glob.glob("test_genes/*fa.gz")
# Run IQtree
df_muscle = pl.DataFrame(out_muscle).with_columns(
    pl.col("column_0").str.extract(r"(ENSG\d+)").alias("geneid")
)

muscle_lookup = (
    df_muscle.group_by("geneid")
    .agg(pl.col("column_0").first())
    .to_dict(as_series=False)
)

muscle_lookup = dict(zip(muscle_lookup["geneid"], muscle_lookup["column_0"]))

df_cds = pl.read_csv(
    "canonical_cds.bed",
    separator="\t",
    schema={
        "chrom": pl.String,
        "start": pl.Int64,
        "end": pl.Int64,
        "geneid": pl.String,
    },
    has_header=False,
).with_columns(pl.col("chrom").replace(cm_to_chr))

df_gff = (
    pb.scan_gff("/labstorage/jmurgamoreno/Homo_sapiens.GRCh38.115.chr.gff3.gz")
    .filter(pl.col("type") == "mRNA")
    .select(["Parent", "strand", "tag"])
    .filter(pl.col("tag").str.contains("canonical"))
    .with_columns(pl.col("Parent").str.replace("gene:", ""))
    .rename({"Parent": "geneid"})
    .select(pl.exclude("tag"))
    .collect()
)

df_cds = df_cds.join(df_gff, on="geneid").sort("chrom", "start")

with Parallel(n_jobs=150, backend="loky", verbose=5) as parallel:
    anc = parallel(
        delayed(run_iqtree_anc)(
            muscle_lookup[k[0]],
            geneid=k[0],
            coordinates=np.column_stack([v["start"], v["end"]]),
            strand=v["strand"].unique().item(),
        )
        for k, v in df_cds.group_by("geneid")
        if k[0] in muscle_lookup
    )

df_iqtree_l = []
non_quality_aln = []

for i in anc:
    if isinstance(i, str):
        non_quality_aln.append(i)
    else:
        df_iqtree_l.append(i)

# df_iqtree = pl.concat(df_iqtree_l).with_columns(pl.col("chrom").str.split(".").list.first().alias("chrom").replace(cm_to_chr))
custom_order = {"X": 23, "Y": 24, "M": 25, "MT": 25}

df_iqtree = (
    pl.concat(df_iqtree_l)
    .with_columns(
        # Clean the chrom name
        pl.col("chrom")
        .str.split(".")
        .list.first()
        .alias("chrom")
    )
    .with_columns(
        # Map cleaned names to chr1, chr2, etc.
        pl.col("chrom")
        .replace(cm_to_chr)
        .alias("chrom")
    )
    .with_columns(
        # Create a temporary numeric column for sorting
        # This removes "chr", handles X/Y via the dict, and casts to integer
        pl.col("chrom")
        .str.replace("chr", "")
        .replace(custom_order)
        .cast(pl.Int32)
        .alias("chrom_num")
    )
    .sort("chrom_num", "coordinates")
    .drop("chrom_num")
)

# df_iqtree = pl.read_parquet("test_genes_new_cleaned/chr1_ancestral_cds.parquet")
# df_iqtree = df_iqtree.with_columns(pl.lit("chr1").alias("chrom"))
# df_iqtree = df_iqtree.with_columns(pl.col("chrom").str.replace(r"\.2$", ""))
# df_iqtree = df_iqtree.with_columns(pl.col("chrom").replace(cm_to_chr)).sort('chrom','coordinates')
# df_iqtree.write_parquet("test_gene/ancestral_cds.parquet")
# df_iqtree = pl.read_parquet("test_gene/ancestral_cds.parquet")


pb.set_option(pb.POLARS_BIO_COORDINATE_SYSTEM_ZERO_BASED, True)

# Polymorphis and divergence

# Should be 1 based [coordinates,1]
# 1-based from VCF to based [coordinates-1, coordinates)
df_pol = pl.read_parquet(
    "/labstorage/jmurgamoreno/1000GP_high_coverage/afr/afr_daf.parquet"
).with_columns(pl.col("coordinates") - 1)

# df_pol_chr = df_pol.filter(pl.col("chrom") == "chr1")
# Cannot join df_iqtree negative strand
df_pol_chr = df_pol.join(df_iqtree, on=["chrom", "coordinates"])

df_pol_chr = df_pol_chr.filter(
    (pl.col("d") == False)
    & ((pl.col("ref") == pl.col("nt")) | (pl.col("alt") == pl.col("nt")))
    & ((pl.col("ref") == pl.col("aa")) | (pl.col("alt") == pl.col("aa")))
).with_columns(
    pl.when(pl.col("ref") == pl.col("aa"))
    .then(pl.col("daf"))
    .when(pl.col("alt") == pl.col("aa"))
    .then(1 - pl.col("daf"))
    .otherwise(None)
    .alias("daf_iqtree")
)


df_pol_chr = make_intervals(df_pol_chr)
df_d = make_intervals(df_iqtree.filter(pl.col("d") == True))

species_cols = ["Gorillagorilla", "Macacamulatta", "Pantroglodytes", "Pongopygmaeus"]

df_d = df_d.filter(
    (pl.col("aa") != pl.col("nt"))
    & pl.all_horizontal(pl.col(species_cols) == pl.col("aa"))
)
df_pol_chr = df_pol_chr.filter(
    pl.all_horizontal(pl.col(species_cols) == pl.col("ref"))
    | pl.all_horizontal(pl.col(species_cols) == pl.col("alt"))
)


df_phylop = pl.read_parquet("hsap_phylop_support_250.parquet")
# df_cds_all = pl.read_csv("canonical_cds.bed",separator="\t",schema={"chrom": pl.String, "start": pl.Int64, "end": pl.Int64, "geneid": pl.String}).with_columns(pl.col('chrom').replace(cm_to_chr))


# syn_nsyn_cutoff_up = pb.overlap(df_phylop,df_cds_all, suffixes=("", "_2")).select('phylop').collect().quantile(0.3).item()
# syn_nsyn_cutoff_up = pb.overlap(df_phylop,df_pol_chr, suffixes=("", "_2")).select('phylop').collect().quantile(0.5).item()


df_d_phylop = (
    pb.overlap(df_d, df_phylop, suffixes=("", "_2"))
    .select("chrom", "start", "end", "strand", "phylop_2")
    .collect()
)

df_d_phylop = df_d_phylop.rename({"phylop_2": "phylop"})

df_pol_chr_phylop = (
    pb.overlap(df_pol_chr, df_phylop, suffixes=("", "_2"))
    .select("chrom", "start", "end", "strand", "daf_iqtree", "phylop_2")
    .collect()
)
df_pol_chr_phylop = df_pol_chr_phylop.rename({"phylop_2": "phylop"})


#######


def generate_mk_table(tmp, tmpb):
    df_mk_pol = (
        tmp.group_by("geneid_2")
        .agg(
            [
                # Counts
                pl.col("daf_iqtree")
                .filter(pl.col("effect") == "selected")
                .count()
                .alias("pn"),
                pl.col("daf_iqtree")
                .filter(pl.col("effect") == "nearly_neutral")
                .count()
                .alias("ps"),
                # DAF Selected (Pn)
                pl.col("daf_iqtree")
                .filter(pl.col("effect") == "selected")
                .round(4)
                .cast(pl.Utf8)
                .str.concat(",")
                .map_elements(
                    lambda s: f",{s}," if s is not None else ",", return_dtype=pl.Utf8
                )
                .alias("daf_pn"),
                # DAF Nearly Neutral (Ps)
                pl.col("daf_iqtree")
                .filter(pl.col("effect") == "nearly_neutral")
                .round(4)
                .cast(pl.Utf8)
                .str.concat(",")
                .map_elements(
                    lambda s: f",{s}," if s is not None else ",", return_dtype=pl.Utf8
                )
                .alias("daf_ps"),
            ]
        )
        .rename({"geneid_2": "geneid"})
        .with_columns(
            [
                pl.col("daf_pn").str.replace(",,", ","),
                pl.col("daf_ps").str.replace(",,", ","),
            ]
        )
    )

    df_mk_counts = (
        tmpb.group_by("geneid_2")
        .agg(
            [
                # dn: count rows where effect is 'selected'
                pl.col("effect")
                .filter(pl.col("effect") == "selected")
                .count()
                .alias("dn"),
                # ds: count rows where effect is 'nearly_neutral'
                pl.col("effect")
                .filter(pl.col("effect") == "nearly_neutral")
                .count()
                .alias("ds"),
            ]
        )
        .rename({"geneid_2": "geneid"})
    )

    df_mk = df_mk_pol.join(df_mk_counts, on=["geneid"], how="full")
    df_mk = (
        df_mk.with_columns(
            [
                # Combine the left and right gene IDs into one
                pl.coalesce(["geneid", "geneid_right"]).alias("geneid"),
                # Fill numeric counts with 0
                pl.col("pn").fill_null(0),
                pl.col("ps").fill_null(0),
                pl.col("dn").fill_null(0),
                pl.col("ds").fill_null(0),
                # Fill DAF strings with a single comma
                pl.col("daf_pn").fill_null(","),
                pl.col("daf_ps").fill_null(","),
            ]
        )
        # Remove the redundant right-side ID column
        .drop("geneid_right").sort("geneid")
    )
    return df_mk.select("geneid", "pn", "daf_pn", "ps", "daf_ps", "dn", "ds")


tmp = (
    pb.overlap(df_pol_chr_phylop, df_cds, suffixes=("", "_2"))
    # pb.overlap(df_pol_chr_phylop.filter((pl.col('daf_iqtree') >= 0.05) & (pl.col('daf_iqtree') >= 0.95)), df_cds, suffixes=("", "_2"))
    .collect()
)

tmpb = pb.overlap(df_d_phylop, df_cds, suffixes=("", "_2")).collect()

# syn_nsyn_cutoff_low = tmp.select("phylop").quantile(0.1).item()
syn_nsyn_cutoff_up = tmp.select("phylop").quantile(0.6).item()


tmp = tmp.with_columns(
    pl.when((pl.col("phylop") <= syn_nsyn_cutoff_up))
    # pl.when((pl.col("phylop") <= syn_nsyn_cutoff_up) & ((pl.col("phylop") >= syn_nsyn_cutoff_low)))
    .then(pl.lit("nearly_neutral"))
    .otherwise(pl.lit("selected"))
    .alias("effect")
)
tmpb = tmpb.with_columns(
    pl.when((pl.col("phylop") <= syn_nsyn_cutoff_up))
    # pl.when((pl.col("phylop") <= syn_nsyn_cutoff_up) & ((pl.col("phylop") >= syn_nsyn_cutoff_low)))
    .then(pl.lit("nearly_neutral"))
    .otherwise(pl.lit("selected"))
    .alias("effect")
)


df_mk = generate_mk_table(tmp, tmpb)

print(df_mk.sum())

df_mk.write_csv(
    "/home/jmurgamoreno/tgp_phylop_06.txt", separator="\t", include_header=False
)
