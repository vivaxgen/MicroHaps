
import argparse

p = argparse.ArgumentParser()
p.add_argument('--aa_pos_file', type=str, required=True, help='File containing amino acid positions')
p.add_argument('--gff_file', type=str, required=True, help='GFF file')
p.add_argument('--target_bed', type=str, default=None, help='Amplicon target bed file (must 4 columns with name, no header); required with --per_marker')
p.add_argument('--per_marker', action='store_true')
p.add_argument('--output', type=str, required=True, help='Output file')
p.add_argument('--codon_map', type=str, required=True, help='Codon map TSV (chrom, pos0, pos, marker, hap_idx, marker_len, variant_id)')
args = p.parse_args()
if args.per_marker and args.target_bed is None:
    p.error("--target_bed is required with --per_marker")

def assign_marker(bed, chrom, positions):
    regions = bed[bed["chrom"] == chrom]
    best_name, best_n = None, 0
    for _, region in regions.iterrows():
        n = sum(region["start"] < p <= region["end"] for p in positions)
        if n > best_n:
            best_name, best_n = region["name"], n
    return best_name, best_n


def convert_aa_pos_to_genomic(aa_pos_file, gff_file, target_bed, output, codon_map, per_marker=False):
    import gff_csq
    import pandas as pd

    interested_aa_pos = pd.read_table(aa_pos_file)
    gff_ = gff_csq.GFF3(gff_file)
    if per_marker:
        bed = pd.read_table(target_bed, header=None, comment="#", usecols=[0, 1, 2, 3],
                            names=["chrom", "start", "end", "name"], dtype={"chrom": str, "name": str})
        duplicated = bed.loc[bed["name"].duplicated(), "name"].unique()
        if len(duplicated) > 0:
            raise ValueError(f"Marker names in {target_bed} must be unique, duplicated: {', '.join(duplicated)}")

    results = []
    for _, row in interested_aa_pos.iterrows():
        gc = gff_csq.GeneCoords(gff_, row["gene_id"]).aa_to_genomic(row["aa_pos"])
        variant_id = f"{row['gene_id']}:{row['aa_pos']}"
        if len(gc) == 0 or len(gc) > 1:
            print(f"Warning: {variant_id} has {len(gc)} genomic coordinates, skipping")
            continue
        genomic_positions = gc.popitem()[1]
        if genomic_positions is None:
            print(f"Warning: {variant_id} is out of range for {row['gene_id']}, skipping")
            continue
        if per_marker:
            chrom = genomic_positions[0].seqid
            marker, n_in = assign_marker(bed, chrom, [g.pos for g in genomic_positions])
            if marker is None:
                print(f"Warning: {variant_id} is not inside any region of {target_bed}, using it as its own marker")
                marker = variant_id
            elif n_in < len(genomic_positions):
                print(f"Warning: only {n_in}/{len(genomic_positions)} bases of {variant_id} are inside marker {marker}")
        else:
            marker = variant_id  # codon-only: each codon is its own 3-base marker
        for gpos in genomic_positions:
            results.append({
                "chrom": gpos.seqid,
                "pos0": gpos.pos - 1,  # convert to 0-based
                "pos": gpos.pos,
                "marker": marker,
                "variant_id": variant_id,
            })

    codons = pd.DataFrame(results, columns=["chrom", "pos0", "pos", "marker", "variant_id"])

    # per-marker: every base of the marker; codon-only: just the codon bases
    regions = bed.set_index("name") if per_marker else None
    marker_rows = []
    for marker, grp in codons.groupby("marker", sort=True):
        chrom = grp["chrom"].iloc[0]
        positions = set(grp["pos"])
        if per_marker and marker in regions.index:
            region = regions.loc[marker]
            positions |= set(range(region["start"] + 1, region["end"] + 1))
        marker_rows.extend((chrom, pos - 1, pos, marker) for pos in sorted(positions))

    variants = pd.DataFrame(marker_rows, columns=["chrom", "pos0", "pos", "marker"])
    variants["hap_idx"] = variants.groupby("marker").cumcount()
    variants["marker_len"] = variants.groupby("marker")["pos"].transform("size")
    variants[["chrom", "pos0", "pos", "marker"]].to_csv(output, sep="\t", index=False, header=False)

    codons = codons.merge(variants, on=["chrom", "pos0", "pos", "marker"], how="left")
    codons[["chrom", "pos0", "pos", "marker", "hap_idx", "marker_len", "variant_id"]].to_csv(codon_map, sep="\t", index=False)


if __name__ == "__main__":
    convert_aa_pos_to_genomic(args.aa_pos_file, args.gff_file, args.target_bed, args.output, args.codon_map, args.per_marker)
