# Data sources

Public data used in the manuscript. Cell numbers and QC thresholds of each sample are in Supplementary Table S1; how
each sample was prepared is in [`paper_pipeline/dataset_preparation/`](paper_pipeline/dataset_preparation/README.md).

## Single-cell multiome samples (RNA + ATAC from the same cells)

| Sample | Analysis | Source | Accession or page | Files |
|---|---|---|---|---|
| Mouse embryo E7.5, replicate 2 | Main | GEO | [GSE205117](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE205117) | RNA GSM6205417, ATAC GSM6205428 |
| Mouse embryo E7.5, replicate 1 | Cross-sample | GEO | [GSE205117](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE205117) | RNA GSM6205416, ATAC GSM6205427 |
| Mouse embryo E8.0, replicate 1 | Developmental stages | GEO | [GSE205117](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE205117) | RNA GSM6205419, ATAC GSM6205430 |
| Mouse embryo E8.5, replicate 1 | Developmental stages | GEO | [GSE205117](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE205117) | RNA GSM6205423, ATAC GSM6205434 |
| Mouse embryo E8.75, replicate 1 | Developmental stages | GEO | [GSE205117](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE205117) | RNA GSM6205425, ATAC GSM6205436 |
| Mouse brain | Main | 10x Genomics | [Mouse Brain Nuclei Isolated with Chromium Nuclei Isolation Kit, SaltyEZ Protocol, and 10x Complex Tissue DP](https://www.10xgenomics.com/datasets/mouse-brain-nuclei-isolated-with-chromium-nuclei-isolation-kit-saltyez-protocol-and-10x-complex-tissue-dp-ct-sorted-and-ct-unsorted-1-standard) | `M_Brain_Chromium_Nuc_Isolation_vs_SaltyEZ_vs_ComplexTissueDP_*` (filtered matrix, ATAC fragments) |
| Human PBMC, donor 1 | Main | 10x Genomics | [10k Human PBMCs, Multiome v1.0, Chromium X](https://www.10xgenomics.com/datasets/10-k-human-pbm-cs-multiome-v-1-0-chromium-x-1-standard-2-0-0) | `10k_PBMC_Multiome_nextgem_Chromium_X_*` (filtered matrix, ATAC fragments) |
| Human PBMC, donor 2 | Cross-sample | 10x Genomics | [PBMC from a Healthy Donor - Granulocytes Removed Through Cell Sorting (10k)](https://www.10xgenomics.com/datasets/pbmc-from-a-healthy-donor-granulocytes-removed-through-cell-sorting-10-k-1-standard-2-0-0) | `pbmc_granulocyte_sorted_10k_*` (filtered matrix, ATAC fragments) |
| Human heart, right ventricle | Main | ENCODE | Donor [ENCDO411EVD](https://www.encodeproject.org/human-donors/ENCDO411EVD/) | ATAC [ENCSR588PEE](https://www.encodeproject.org/experiments/ENCSR588PEE/), RNA [ENCSR060ZXZ](https://www.encodeproject.org/experiments/ENCSR060ZXZ/) |
| Human lung | Main | ENCODE | Donor [ENCDO528BHB](https://www.encodeproject.org/human-donors/ENCDO528BHB/), biosample ENCBS709MGO | ATAC [ENCSR083HFN](https://www.encodeproject.org/experiments/ENCSR083HFN/), RNA [ENCSR225OII](https://www.encodeproject.org/experiments/ENCSR225OII/) |
| Sinonasal normal mucosa HC1, HC2 | Cancer | GEO | [GSE277797](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE277797) | HC1: RNA GSM8530826, ATAC GSM8530827; HC2: RNA GSM8530828, ATAC GSM8530829 |
| Sinonasal squamous cell carcinoma CA5, CA8 | Cancer | GEO | [GSE277797](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE277797) | CA5: RNA GSM8530830, ATAC GSM8530831; CA8: RNA GSM8530832, ATAC GSM8530833 |
| Lung adenocarcinoma T255, T264 | Cancer | GEO | [GSE304587](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE304587) | One library of both tumors: RNA GSM9153531, ATAC GSM9153532; per-tumor objects `GSE304587_T255_{RNA,ATAC}.rds`, `GSE304587_T264_{RNA,ATAC}.rds` |

Mouse embryo cell-type labels are the authors' `celltype.predicted` from `GSE205117_cell_metadata.txt.gz` (GEO
supplementary file).

## Cell-type annotation references

| Reference | Used for | Source |
|---|---|---|
| Human Lung Cell Atlas, core (Sikkema et al., 2023, Nat Med, doi:10.1038/s41591-023-02327-2) | Human lung (SingleR) | [CELLxGENE Discover](https://cellxgene.cziscience.com/collections/6f6d381a-7701-4781-935c-db10d30de293) |
| Cells of the adult human heart (Litviňuková et al., 2020, Nature, doi:10.1038/s41586-020-2797-4) | Human heart (SingleR) | [CELLxGENE Discover](https://cellxgene.cziscience.com/collections/b52eb423-5d0d-4645-b217-e1c6d38b2e72) |
| Human Primary Cell Atlas (`hpca.main`) | Human PBMC donors 1 and 2 (SingleR) | celldex R package (Bioconductor) |
| MouseRNAseqData (`mouse.main`) | Mouse brain (SingleR) | celldex R package (Bioconductor) |

## Gene annotation, target and regulator resources

| Resource | Used for | Source | Downloaded |
|---|---|---|---|
| Human Protein Atlas v23, `pathology.tsv` | Poor-prognosis cancer targets | <https://v23.proteinatlas.org/download/pathology.tsv.zip> | 2026-10-20 |
| Human Protein Atlas v23, `proteinatlas.tsv` | Protein classes of cancer targets | <https://v23.proteinatlas.org/download/proteinatlas.tsv.zip> | 2026-10-20 |
| DGIdb interactions | Druggability of predictors | <https://dgidb.org/data/latest/interactions.tsv> | 2026-10-20 |
| ChEMBL molecule API (ATC codes of DGIdb drugs) | Drug classes | <https://www.ebi.ac.uk/chembl/api/data/molecule.json> | 2026-11-10 |
| CollecTRI regulons | Known regulator-target pairs | <https://zenodo.org/records/8192729> | 2026-11-10 |
| Human transcription factors v1.01 (Lambert et al., 2018) | Transcription factor list | <https://humantfs.ccbr.utoronto.ca/download/v_1.01/TF_names_v_1.01.txt> | 2026-11-10 |
| MGI mouse-human orthologs | Mouse to human gene mapping | <https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt> | 2026-11-10 |
| MSigDB (Hallmark, C2, Reactome) | Gene-set enrichment | msigdbr R package | - |
| Gene Ontology | Gene-set enrichment | clusterProfiler with org.Hs.eg.db / org.Mm.eg.db | - |
| HOMER known motifs | Motif enrichment of predictor peaks | HOMER `findMotifsGenome.pl` | - |
| EnsDb.Hsapiens.v86, BSgenome.Hsapiens.UCSC.hg38 | Human gene coordinates and genome | Bioconductor | - |
| EnsDb.Mmusculus.v79, BSgenome.Mmusculus.UCSC.mm10 | Mouse gene coordinates and genome | Bioconductor | - |

Download scripts, which log the date and URL of each file:
[`paper_pipeline/run_scripts/cancer_targets/01_download_external_data.sh`](paper_pipeline/run_scripts/cancer_targets/01_download_external_data.sh)
(Human Protein Atlas, DGIdb), [`manuscript/05_cancer/01_download_chembl_atc.py`](manuscript/05_cancer/01_download_chembl_atc.py)
(ChEMBL) and [`manuscript/04_feature_importance/01_download_tf_resources.sh`](manuscript/04_feature_importance/01_download_tf_resources.sh)
(CollecTRI, human transcription factors, MGI orthologs).
