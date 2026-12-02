
import argparse

p = argparse.ArgumentParser()
p.add_argument('--codon_map', type=str, required=True, help='Codon map TSV from aa_to_genomic.py (chrom, pos0, pos, marker, hap_idx, marker_len, variant_id)')
p.add_argument('--reference', type=str, required=True, help='Reference sequence file')
p.add_argument('--pseudohaplotypes', type=str, required=True, help='Per-marker pseudohaplotypes file from ngs-pl construct-pseudo-haplotypes')
p.add_argument('--gff_file', type=str, required=True, help='GFF file')
p.add_argument('--protein_predictions', type=str, required=True, help='Protein predictions file')
p.add_argument('--drug_resistance_report', type=str, required=True, help='Drug resistance report file')
p.add_argument('--min_support', type=int, default=5, help='Minimum support to consider a variant for drug resistance report')
p.add_argument('--sample', type=str, default="sample", help='Sample name to include in the drug resistance report')
args = p.parse_args()

PREDICTION_COLUMNS = ["sample", "marker", "region", "haplotype", "count",
                      "ref_codon", "ref_aa", "alt_codon", "alt_aa", "filled_from_ref"]
HAPLOTYPE_COLUMNS = ["sample", "amplicon_name", "marker", "haplotype_idx", "codon", "aa", "count"]
MISSING_AA = "?"


def extract_codon_haplotypes(codon_map, pseudohaplotypes):
    codon_idx = {}  # (region, variant_id) -> [(pos, hap_idx), ...]
    for (region, variant_id), grp in codon_map.groupby(["marker", "variant_id"], sort=False):
        codon_idx[(region, variant_id)] = list(zip(grp["pos"].astype(int), grp["hap_idx"].astype(int)))
    marker_len = codon_map.groupby("marker")["marker_len"].first().astype(int).to_dict()

    counts = {}
    for _, row in pseudohaplotypes.iterrows():
        region = row["marker"]
        if region not in marker_len:
            continue
        haplotype = str(row["haplotype"])
        if len(haplotype) != marker_len[region]:
            raise ValueError(f"Haplotype length {len(haplotype)} for marker {region} does not match "
                             f"its {marker_len[region]} positions in the codon map")
        count = int(row["count"])
        for (reg, variant_id), idxs in codon_idx.items():
            if reg != region:
                continue
            bases = tuple((pos, haplotype[i]) for pos, i in idxs)
            if count == 0 or all(b == "?" for _, b in bases):
                continue
            per_codon = counts.setdefault((variant_id, region), {})
            per_codon[bases] = per_codon.get(bases, 0) + count
    return counts


def haplotype_codon_rows(codon_map, pseudohaplotypes, translate, sample):
    codons = {}
    for region, grp in codon_map.groupby("marker", sort=False):
        per_codon = [(variant_id, list(zip(cgrp["pos"].astype(int), cgrp["hap_idx"].astype(int))))
                     for variant_id, cgrp in grp.groupby("variant_id", sort=False)]
        per_codon.sort(key=lambda c: (c[0].rsplit(":", 1)[0], int(c[0].rsplit(":", 1)[1])))
        codons[region] = per_codon
    rows = []
    for haplotype_idx, (region, haplotype, count) in enumerate(
            zip(pseudohaplotypes["marker"], pseudohaplotypes["haplotype"].astype(str), pseudohaplotypes["count"]), start=1):
        for variant_id, idxs in codons.get(region, []):
            bases = tuple((pos, haplotype[i]) for pos, i in idxs)
            res = translate(variant_id, bases)
            codon, aa = res.alt_codon, res.alt_aa
            rows.append({"sample": sample, "amplicon_name": region, "marker": variant_id,
                         "haplotype_idx": haplotype_idx, "codon": codon, "aa": aa, "count": int(count)})
    return rows

def predict_aa_change(codon_map, pseudohaplotypes, reference, gff_file, protein_predictions,
    drug_resistance_report, sample, min_support = 5):
    import gff_csq
    import pysam
    import pandas as pd

    codon_map_ = pd.read_table(codon_map, dtype={"chrom": str, "marker": str, "variant_id": str})
    pseudohaplotypes_ = pd.read_table(pseudohaplotypes, dtype={"marker": str, "haplotype": str})
    fasta_file = pysam.FastaFile(reference)
    gff_ = gff_csq.GFF3(gff_file)

    ref_lookup = lambda seqid, pos: fasta_file.fetch(seqid, pos-1, pos).upper()

    gene_coords, aa_cache = {}, {}
    def translate_codon(variant_id, bases):
        key = (variant_id, bases)
        if key not in aa_cache:
            gene_id, aa_pos = variant_id.rsplit(":", 1)
            if gene_id not in gene_coords:
                gene_coords[gene_id] = gff_csq.GeneCoords(gff_, gene_id)
            aa = gene_coords[gene_id].translate_variant(int(aa_pos), ref_lookup, dict(bases))
            if len(aa) != 1:
                raise ValueError(f"{variant_id} has {len(aa)} predicted amino acids")
            aa_cache[key] = aa.popitem()[1]
        return aa_cache[key]

    haplotype_report = drug_resistance_report.replace(".tsv", ".haplotype.tsv")
    hap_rows = haplotype_codon_rows(codon_map_, pseudohaplotypes_, translate_codon, sample)
    pd.DataFrame(hap_rows, columns=HAPLOTYPE_COLUMNS).to_csv(haplotype_report, sep="\t", index=False)

    fin_rows = []
    for (variant_id, region), haps in extract_codon_haplotypes(codon_map_, pseudohaplotypes_).items():
        for bases, count in haps.items():
            aa = translate_codon(variant_id, bases)
            fin_rows.append({
                "sample": sample,
                "marker": variant_id,
                "region": region,
                "haplotype": "".join(b for _, b in bases),
                "count": count,
                "ref_codon": aa.ref_codon,
                "ref_aa": aa.ref_aa,
                "alt_codon": aa.alt_codon,
                "alt_aa": aa.alt_aa,
            })
    fin_df = pd.DataFrame(fin_rows, columns=PREDICTION_COLUMNS)
    if len(fin_df) > 0:
        fin_df = fin_df.sort_values(["marker", "count"], ascending=[True, False])
    fin_df.to_csv(protein_predictions, sep="\t", index=False)

    final_report = []
    for id_ in codon_map_["variant_id"].unique():
        found_rows = fin_df.query("marker == @id_ and count >= @min_support")
        if len(found_rows) == 0:
            final_report.append({
                "sample": sample,
                "marker": id_,
                "codon": ".",
                "aa": ".",
                "count": 0,
            })
        else:
            for _, row in found_rows.iterrows():
                final_report.append({
                    "sample": sample,
                    "marker": id_,
                    "codon": row["alt_codon"],
                    "aa": row["alt_aa"],
                    "count": row["count"],
                })
    final_report_df = pd.DataFrame(final_report)
    final_report_df.to_csv(drug_resistance_report, sep="\t", index=False)

if __name__ == "__main__":
    predict_aa_change(args.codon_map, args.pseudohaplotypes, args.reference, args.gff_file, args.protein_predictions, args.drug_resistance_report, args.sample, args.min_support)
