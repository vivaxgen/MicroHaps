rule hrp_species_report:
    input:
        f"{outdir}/malamp/presence_absence.tsv"
    output:
        f"{outdir}/malamp/presence_absence_report.tsv"
    run:
        import pandas as pd
        df = pd.read_table(input[0]).set_index("Amplicon_name").drop(columns=["Chr", "Start", "End"])
        is_present = df == "present"

        species_markers = {
            "Pf": "pf-species",
            "Pv": "Pv-species",
            "Po": "Po-species",
            "Pm": "Pm-species",
            "Pk": "Pk-species",
        }
        
        def call_hrp2_3_presence(calls):
            genes = {
                "hrp2": (["HRP2-1", "HRP2-2", "HRP2-3", "HRP2-4", "HRP2-5"], {"HRP2-1", "HRP2-2", "HRP2-3"}),
                "hrp3": (["HRP3-1", "HRP3-2", "HRP3-3", "HRP3-4", "HRP3-5"], {"HRP3-1", "HRP3-2"}),
            }
            results = {}
            for gene, (markers, required) in genes.items():
                deleted = [m for m in markers if m not in required]
                if all(calls[m] for m in markers):
                    results[gene] = "present"
                elif all(calls[m] for m in required) and not any(calls[m] for m in deleted):
                    results[gene] = "absent"
                else:
                    note = ", ".join(f"{m}:{'present' if calls[m] else 'absent'}" for m in markers)
                    results[gene] = f"undetermined ({note})"
            return results

        result_list = []
        for sample in df.columns:
            calls = is_present[sample]
            species = [sp for sp, marker in species_markers.items() if calls[marker]]
            hrp_results = call_hrp2_3_presence(calls)
            hrp2 = hrp_results["hrp2"]
            hrp3 = hrp_results["hrp3"]
            result_list.append({
                "sample": sample,
                "species": ", ".join(species) if species else "none",
                "hrp2": hrp2,
                "hrp3": hrp3,
            })

        with open(output[0], "w") as fh:
            header = "# HRP2-1, HRP2-2, HRP2-3 are controls and need to be present to call HRP2 absent. HRP3-1, HRP3-2 are controls and need to be present to call HRP3 absent."
            fh.write(header + "\n")
            pd.DataFrame(result_list).to_csv(fh, index=False, sep="\t")
