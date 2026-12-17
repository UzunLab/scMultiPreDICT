# Target lists of the remaining cancer genes: HPA unfavourable genes detected in >= 10% of a sample's QC cells with
# >= 1 variable ATAC peak within 25 kb of the TSS, minus the top-100 list already modelled for that cancer.
# Outputs: <OUT_DIR>/targets/<sample>.txt, <OUT_DIR>/targets/atac_only/<sample>.txt (all eligible genes) and
#          <OUT_DIR>/targets/rest_target_counts.csv
# Usage: python 03_rest_targets.py   (python_env: pandas)

import os

import pandas as pd

# Results folder (run_scripts/README.md)
BASE = os.environ["SCMP_RESULTS_ROOT"]
SOURCE = os.path.join(BASE, "CANCER_TARGETS_2026-10-20")
OUT_DIR = os.path.join(BASE, "CANCER_REST_TARGETS_2026-11-07", "targets")
# Cancer -> samples, tumours and normals
CANCERS = {
    "Sinonasal_SCC": ["Squamous_Carcinoma_CA5", "Squamous_Carcinoma_CA8",
                      "Squamous_Carcinoma_HC1", "Squamous_Carcinoma_HC2"],
    "LUAD": ["LUAD_T255", "LUAD_T264"],
}

# Folder of the ATAC-only target lists
ATAC_DIR = os.path.join(OUT_DIR, "atac_only")
os.makedirs(ATAC_DIR, exist_ok=True)
# Per sample: eligible genes, those not yet modelled, and the counts
rows = []
for cancer, samples in CANCERS.items():
    table = pd.read_csv(os.path.join(SOURCE, "tables", f"{cancer}_HPA_unfavourable_annotated.csv"))
    with open(os.path.join(SOURCE, "targets", f"{cancer}_targets.txt")) as handle:
        modelled = {line.strip() for line in handle if line.strip()}
    for sample in samples:
        # Eligible: detected in >= 10% of the sample's QC cells and >= 1 variable ATAC peak within 25 kb of the TSS
        eligible = table.loc[table[f"Pct_detected_{sample}"].notna() & (table[f"N_variable_peaks_{sample}"] >= 1), "Gene"]
        rest = sorted(set(eligible) - modelled)
        with open(os.path.join(OUT_DIR, f"{sample}.txt"), "w") as handle:
            handle.write("\n".join(rest) + "\n")
        # The ATAC-only arm has no earlier cancer runs, so it models every eligible gene
        with open(os.path.join(ATAC_DIR, f"{sample}.txt"), "w") as handle:
            handle.write("\n".join(sorted(eligible)) + "\n")
        rows.append({"Cancer": cancer, "Sample": sample, "HPA_unfavourable": len(table), "Eligible": len(eligible),
                     "Already_modelled": len(set(eligible) & modelled), "Rest": len(rest)})

# Save and print the counts
counts = pd.DataFrame(rows)
counts.to_csv(os.path.join(OUT_DIR, "rest_target_counts.csv"), index=False)
print(counts.to_string(index=False))
