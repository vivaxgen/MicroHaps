import pandas as pd
import argparse as ap
import gff_csq
import pysam

ap = ap.ArgumentParser()
ap.add_argument("-i", "--input", required=True, help="haplotype report")
ap.add_argument("-o", "--output", required=True, help="output file with potential resistance flagged")
ap.add_argument("-d", "--database", required=True, help="database of known resistance mutations")
ap.add_argument("-m", "--min_depth", type=int, default=10, help="minimum count of haplotypes collapsed on the alteration's codons")
ap.add_argument('--min_ratio', type=float, default=0.01, help='minimum ratio of haplotype count to total amplicon count to consider a call valid')
ap.add_argument('--reference', type=str, required=True, help='Reference sequence file')
ap.add_argument('--gff_file', type=str, required=True, help='GFF file')
ap.add_argument('--samples', nargs="+", default=None, help='all sample names')
ap.add_argument('--codon_map', type=str, required=True, help='Codon map TSV from aa_to_genomic.py (marker, variant_id): amplicon of each codon')

def call_haplotypes(haps, markers, expected, min_depth=10, min_ratio=0.0):
    """
    haps: haplotypes of one sample in one amplicon with an amino acid call at every marker of the alteration(s) are used, regardless of the other codons of the amplicon.
    '+'  every usable haplotype carries all resistant amino acids (on the same haplotype)
    '-/+' at least one carries them and at least one other usable haplotype does not
    '-'  no usable haplotype carries them all
    '?'  no usable haplotype
    """
    if len(haps) == 0 or any(m not in haps.columns for m in markers):
        return "?"
    calls = haps[markers]
    usable = calls.notna().all(axis=1) & ~calls.isin(NON_AA_CALLS).any(axis=1)
    calls = calls[usable]
    if len(calls) == 0:
        return "?"
    collapsed = haps.loc[usable, "count"].groupby(calls.agg("".join, axis=1)).sum()  # key e.g. "SK" for 72+76
    collapsed = collapsed[(collapsed >= min_depth) & (collapsed >= collapsed.sum() * min_ratio)]
    if len(collapsed) == 0:
        return "?"
    carriers = collapsed.index == "".join(expected)
    if carriers.all():
        return "+"
    if carriers.any():
        return "-/+"
    return "-"


if __name__ == "__main__":
    args = ap.parse_args()
    fasta_file = pysam.FastaFile(args.reference)
    gff_ = gff_csq.GFF3(args.gff_file)
    db = pd.read_table(args.database)
    df = pd.read_table(args.input, dtype={"sample": str, "amplicon_name": str})

    gene_name_to_gene_id = {"Pfcrt": "PF3D7_0709000",
        "Pfdhfr": "PF3D7_0417200", "Pfdhps": "PF3D7_0810800",
        "Pfk13": "PF3D7_1343700", "Pfmdr1": "PF3D7_0523000"}

    INFO_COLS = ["sample", "amplicon_name", "full_haplotype", "complete", "count", "n_haplotypes"]
    marker_cols = [c for c in df.columns if c not in INFO_COLS]

    gene_coords = {}
    NON_AA_CALLS = {".", "*", "X", "-", "?"}
    def get_ref_aa(gene_id, aa_pos):
        ref_lookup = lambda seqid, pos: fasta_file.fetch(seqid, pos-1, pos).upper()
        if gene_id not in gene_coords:
            gene_coords[gene_id] = gff_csq.GeneCoords(gff_, gene_id)
        aa = gene_coords[gene_id].translate_variant(aa_pos, ref_lookup)
        if len(aa) != 1:
            raise ValueError(f"{gene_id}:{aa_pos} has {len(aa)} predicted amino acids")
        return aa.popitem()[1].ref_aa

    parts = db["Alteration"].str.strip().str.extract(r"^([A-Za-z*])(\d+)([A-Za-z*]?)$")
    unparsed = parts[1].isna()
    if unparsed.any():
        raise ValueError(f"Cannot parse Alteration(s): {db.loc[unparsed, 'Alteration'].tolist()}")
    no_sensitive = parts[2] == ""
    db["interested_aa"] = db["Gene"] + ":" + parts[1]
    db["interested_var"] = parts[2].where(~no_sensitive, parts[0])
    db["gene_id"] = db["Gene"].map(gene_name_to_gene_id)
    db["marker"] = db["gene_id"] + ":" + parts[1]
    db["ref_aa"] = db.apply(lambda row: get_ref_aa(row["gene_id"], int(row["interested_aa"].split(":")[1])), axis=1)

    codon_map = pd.read_table(args.codon_map, dtype={"marker": str, "variant_id": str})
    amplicon_of_marker = codon_map.drop_duplicates("variant_id").set_index("variant_id")["marker"].to_dict()
    db["amplicon"] = db["marker"].map(amplicon_of_marker).fillna("not_found:" + db["marker"].fillna(db["Gene"]))

    sample_cols = args.samples if args.samples is not None else list(dict.fromkeys(df["sample"]))
    haps_by = {key: g for key, g in df.groupby(["sample", "amplicon_name"], sort=False)}
    empty = df.iloc[0:0]

    results = db.copy()
    for sample in sample_cols:
        results[sample] = "?"
    # call per amplicon
    for index, entry in db.groupby("Index", sort=False):
        for amplicon, group in entry.groupby("amplicon", sort=False):
            markers = group["marker"].tolist()
            expected = group["interested_var"].tolist()
            for sample in sample_cols:
                call = call_haplotypes(haps_by.get((sample, amplicon), empty), markers, expected,
                                       min_depth=args.min_depth, min_ratio=args.min_ratio)
                results.loc[group.index, sample] = call

    results = results.rename(columns={"interested_var": "resistant_aa"})
    results.drop(columns=["interested_aa", "gene_id", "marker", "amplicon"]) \
        .to_csv(f"{args.output.replace('.tsv', '.details.tsv')}", sep="\t", index=False)

    meta_cols = ["Classification", "Drug"]

    def join_by_gene(group, col):
        return "&".join(
            group.groupby("Gene", sort=False)[col]
                .apply(lambda s: "+".join(s.astype(str)))
        )

    def aggregate_group(group):
        row = group[meta_cols].iloc[0].to_dict()
        group = group.sort_values(["Gene", "interested_aa"])
        row["Gene(s)"]         = "&".join(group["Gene"].unique())
        row["Alterations"]     = join_by_gene(group, "Alteration")
        row["resistant_aa(s)"] = join_by_gene(group, "resistant_aa")
        row["ref_aa(s)"]       = join_by_gene(group, "ref_aa")
        diff_amplicon = group["amplicon"].nunique() > 1
        for sample in sample_cols:
            values = group[sample]
            observed = sorted({v.split(" ")[0] for v in values})
            match observed:
                case _ if "?" in observed:
                    call = "?"
                case ["+"]:
                    call = "+"
                case ["-"]:
                    call = "-"
                case ["-/+"]:
                    call = "-/+"
                case _ if set(observed).issubset({"+", "-/+"}):
                    call = "+(poly)"
                case _ if set(observed).issubset({"-", "+", "-/+"}):
                    call = "-(poly)"
                case _:
                    call = "?"
            # alterations in different amplicons are called separately and cannot be phased
            row[sample] = f"{call}(diff_amplicon)" if diff_amplicon else call
        return pd.Series(row)

    results["interested_aa"] = results["interested_aa"].str.split(":").str[1].astype(int)
    grouped = results.groupby("Index").apply(aggregate_group, include_groups=False).reset_index()
    grouped.to_csv(args.output, sep="\t", index=False)
