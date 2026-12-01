drugs_resistance_variant_list = get_abspath(config.get("drugs_resistance_variant_list"))
drugs_resistance_codon_map = drugs_resistance_variant_list.replace(".tsv", "_codon_map.tsv")
drugs_resistance_per_marker = config.get("drugs_resistance_per_marker", True)
db_path = get_abspath(config.get("drug_resistance_db"))
aa_pos_file = get_abspath(config.get("drugs_resistance_aa_pos"))
gff = get_abspath(config.get("gff_file"))
target_bed = get_abspath(config.get("drugs_resistance_bed"))
is_long_read = ngs_platform.upper() in ['ONT']

rule final_drug_resistance_report:
    input:
        f"{outdir}/malamp/drug_resistance.tsv",
        f"{outdir}/samples/{{sample}}/drugs/drug_resistance_stats.tsv",
        f"{outdir}/malamp/drug_resistance_flagged.tsv",

rule flag_drug_resistance:
    input:
        final_report = f"{outdir}/malamp/drug_resistance.tsv",
        db = db_path,
        reference = refseq,
        gff = gff,
    output:
        flagged_report = f"{outdir}/malamp/drug_resistance_flagged.tsv"
    params:
        min_depth_drug_resistance = config.get("min_depth_drug_resistance", 10),
    shell:
        """
        python {microhaps_basedir}/scripts/flag_potential_resistance.py -i {input.final_report} \
            -d {input.db} -o {output.flagged_report} --min_depth {params.min_depth_drug_resistance} \
            --gff_file {input.gff} --reference {input.reference}
        """


rule merge_drug_resistance_report:
    input:
        reports = expand(f"{outdir}/samples/{{sample}}/drugs/drug_resistance_report.tsv", sample=IDs),
        codon_map = drugs_resistance_codon_map,
        gene_aa_pos = aa_pos_file,
    output:
        f"{outdir}/malamp/drug_resistance.tsv"
    params:
        min_ratio = config.get("min_ratio_drug_resistance", 0.01),
    run:
        import pandas as pd
        variants_ = pd.read_table(input.codon_map)
        genes = pd.read_table(input.gene_aa_pos)
        genes = genes[["gene", "gene_id"]].drop_duplicates()
        columns = ["sample"] + sorted(variants_["variant_id"].unique().tolist(), key=lambda x: (x.split(":")[0], int(x.split(":")[1])))
        all_reports = []
        for report_ in input.reports:
            report_df = pd.read_table(report_)
            result = [report_df["sample"].iloc[0]]
            for col in columns[1:]:
                if not col in report_df["marker"].values:
                    result.append(".|0")
                else:
                    res = report_df.query("marker == @col").sort_values("count", ascending=False)
                    max_count = res["count"].max()
                    res = res.query("count >= @max_count * @params.min_ratio")
                    aas = ','.join(res['aa'].values)
                    counts = ','.join([str(a) for a in res['count'].values])
                    result.append(f"{aas}|{counts}")
            all_reports.append(result)
        combined_report_df = pd.DataFrame(all_reports, columns = columns)
        # transform every cell apart from sample to aa|count format, collapsing identical aas and summing counts for identical aas
        def collapse_aa_counts(x):
            aas, counts = x.split("|")
            aa_count_dict = {}
            for aa, count in zip(aas.split(","), counts.split(",")):
                if aa == "X":
                    aa = "."
                if aa in aa_count_dict:
                    aa_count_dict[aa] += int(count)
                else:
                    aa_count_dict[aa] = int(count)
            # sortd by count descending
            sorted_aa_count = sorted(aa_count_dict.items(), key=lambda x: x[1], reverse=True)
            collapsed_aas = ','.join([aa for aa, count in sorted_aa_count])
            collapsed_counts = ','.join([str(count) for aa, count in sorted_aa_count])
            return f"{collapsed_aas}|{collapsed_counts}"
        for col in combined_report_df.columns[1:]:
            combined_report_df[col] = combined_report_df[col].apply(lambda x: collapse_aa_counts(x))
        variant_header = combined_report_df.columns[1:]
        def gene_id_to_gene_name(gene_id):
            gene_name = genes.query("gene_id == @gene_id")["gene"].values
            if len(gene_name) > 0:
                return gene_name[0]
            else:
                return gene_id
        new_variant_header = [gene_id_to_gene_name(v.split(":")[0]) + ":" + v.split(":")[1] for v in variant_header]
        combined_report_df.columns = ["sample"] + new_variant_header
        combined_report_df.to_csv(output[0], index=False, sep="\t")

rule predict_aa:
    input:
        reference = refseq,
        gff = gff,
        pseudohaplotypes =  f"{outdir}/samples/{{sample}}/drugs/haplotype_pseudohaplotypes.tsv",
        codon_map = drugs_resistance_codon_map,
    output:
        protein_predictions = f"{outdir}/samples/{{sample}}/drugs/haplotype_protein_predictions.tsv",
        final_output = f"{outdir}/samples/{{sample}}/drugs/drug_resistance_report.tsv"
    params:
        min_support = config.get("min_depth_drug_resistance", 10),
    shell:
        """
        python {microhaps_basedir}/scripts/predict_aa.py --reference {input.reference} --gff_file {input.gff} --pseudohaplotypes {input.pseudohaplotypes} --codon_map {input.codon_map} --sample {wildcards.sample} --min_support {params.min_support} --protein_predictions {output.protein_predictions} --drug_resistance_report {output.final_output}
        """

rule generate_pseudohaplotype:
    threads: config.get("drug_resistance_pseudohaplotype_threads", 1)
    input:
        filtered_bam = f"{outdir}/samples/{{sample}}/maps/named_sorted_drugs.bam", 
        variant_list = drugs_resistance_variant_list,
    output:
        details = f"{outdir}/samples/{{sample}}/drugs/haplotype_details.tsv",
        result = f"{outdir}/samples/{{sample}}/drugs/haplotype_pseudohaplotypes.tsv",
    log:
        f"{outdir}/samples/{{sample}}/logs/generate_pseudohaplotypes.log"
    params:
        min_qual = config.get("drugs_resistance_min_base_qual", 20),
        single = "--single" if is_long_read else "",
        chunk_size=lambda wildcards, threads: (
            f"--chunk_size {config.get('drug_resistance_pseudohaplotype_chunk_size', 300)}"
            if threads > 1 else ""
        )
    shell:
        """
        ngs-pl construct-pseudo-haplotypes --log {log} -j {threads} {params.chunk_size} --variants_list {input.variant_list} --min_qual {params.min_qual} {params.single} --pileup --pileout {output.details} --sample {wildcards.sample} -o {output.result} {input.filtered_bam}
        """

rule generate_stats_for_drug_resistance:
    input:
        filtered_bam = f"{outdir}/samples/{{sample}}/maps/index_sorted_drugs.bam",
        target_bed = target_bed,
    output:
        stats = f"{outdir}/samples/{{sample}}/drugs/drug_resistance_stats.tsv",
    shell:
        """
        samtools bedcov -H -d 10 -c {input.target_bed} {input.filtered_bam} > {output.stats}
        """

rule name_sort_bam:
    input:
        bam = f"{outdir}/samples/{{sample}}/maps/index_sorted_drugs.bam",
    output:
        named_sorted = f"{outdir}/samples/{{sample}}/maps/named_sorted_drugs.bam",
    shell:
        """
        samtools sort -n -o {output.named_sorted} {input.bam}
        """

if is_long_read:

    rule filter_and_sort_bam:
        input:
            merged_bam = f"{outdir}/samples/{{sample}}/maps/mapped-final.bam",
            bed = target_bed,
        output:
            index_sorted = f"{outdir}/samples/{{sample}}/maps/index_sorted_drugs.bam",
            bai = f"{outdir}/samples/{{sample}}/maps/index_sorted_drugs.bam.bai",
            rejects = f"{outdir}/samples/{{sample}}/maps/rejects_drugs.bam",
        log:
            f"{outdir}/samples/{{sample}}/logs/filter_and_sort_drugs.log"
        params:
            primers_bed = get_abspath(config.get("primers_bed")),
            samtools_ampliconclip_params = config.get(
                "ont_ampliconclip_params", "--strand --clipped --tolerance 10"
            ),
        shell:
            """
            samtools view -h -u -F 0x904 -L {input.bed} {input.merged_bam} |
            samtools ampliconclip -b {params.primers_bed} -f {log} {params.samtools_ampliconclip_params} --rejects-file {output.rejects} - |
            samtools calmd -u - {refseq} |
            samtools sort -o {output.index_sorted} && samtools index {output.index_sorted}
            """

else:

    rule filter_and_sort_bam:
        input:
            merged_bam = f"{outdir}/samples/{{sample}}/maps/mapped-final.bam",
            bed = target_bed,
        output:
            index_sorted = f"{outdir}/samples/{{sample}}/maps/index_sorted_drugs.bam",
            bai = f"{outdir}/samples/{{sample}}/maps/index_sorted_drugs.bam.bai",
            rejects = f"{outdir}/samples/{{sample}}/maps/rejects_drugs.bam",
        log:
            f"{outdir}/samples/{{sample}}/logs/filter_and_sort_drugs.log"
        params:
            primers_bed = get_abspath(config.get("primers_bed")),
            samtools_ampliconclip_params = "--strand --clipped",
        shell:
            """
            samtools view -h -u -F 0x904 -L {input.bed} {input.merged_bam} |
            samtools ampliconclip -b {params.primers_bed} -f {log} {params.samtools_ampliconclip_params} --rejects-file {output.rejects} - |
            samtools sort -n |
            samtools fixmate -mMu -  - |
            samtools calmd -u - {refseq} - |
            samtools sort -o {output.index_sorted}  && samtools index {output.index_sorted}
            """

rule generate_variant_list:
    localrule: True
    input:
        aa_pos_file = aa_pos_file,
        gff = gff,
        target_bed = target_bed,
    output:
        variant_list = drugs_resistance_variant_list,
        codon_map = drugs_resistance_codon_map,
    params:
        per_marker = "--per_marker" if drugs_resistance_per_marker else "",
    shell:
        """
        python {microhaps_basedir}/scripts/aa_to_genomic.py --aa_pos_file {input.aa_pos_file} --gff_file {input.gff} --target_bed {input.target_bed} --output {output.variant_list} --codon_map {output.codon_map} {params.per_marker}
        """