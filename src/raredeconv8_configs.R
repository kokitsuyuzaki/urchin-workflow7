# RareDeconv PoC8: datasets and covariance-transfer experiments (fixed before any evaluation).
# Type labels are the PoC6/7 names per tissue; label maps of the new cohorts are applied at extraction
# (src/raredeconv8_extract_h5ad.py) or in src/raredeconv8_prep_small.R (Kang, Baron).
# genes: genes.tsv of the extraction (gene_id, gene_name) to map rownames (gene names) to Ensembl IDs;
# NULL = rownames are already Ensembl IDs.
PB_MAJ <- c("CD4_T", "CD8_T", "unconv_T", "NK", "B", "CD14_Mono", "CD16_Mono")
DS8 <- list(
    onek1k=list(file="data/raredeconv_poc6/datasets/onek1k.rds", genes="data/raredeconv_poc6/public/onek1k/extract/genes.tsv",
        major=PB_MAJ, rare=c("cDC", "pDC", "Plasmablast", "HSPC", "Platelet"), platform="10x 3' v2", tissue="PBMC"),
    perez=list(file="data/raredeconv_poc6/datasets/perez_sle.rds", genes="data/raredeconv_poc6/public/perez_sle/extract/genes.tsv",
        major=setdiff(PB_MAJ, "unconv_T"), rare=c("cDC", "pDC", "Plasmablast", "HSPC"), platform="10x 3' v2", tissue="PBMC"),
    kang=list(file="data/raredeconv_poc8/datasets/kang.rds", genes=NULL,
        major=setdiff(PB_MAJ, "unconv_T"), rare=c("DC", "Platelet"), platform="10x 3' v1 (multiplexed)", tissue="PBMC"),
    islet=list(file="data/raredeconv_poc7/datasets/islet.rds", genes="data/raredeconv_poc6/public/onek1k/extract/genes.tsv",  # rownames = symbols (PoC7 prep)
        major=c("Alpha", "Beta", "Delta", "Ductal", "Acinar", "Stellate"), rare=c("Endothelial", "Gamma", "Immune", "Mast", "Schwann", "Epsilon"),
        platform="10x 3' v2/v3", tissue="islet"),
    islet_hpap=list(file="data/raredeconv_poc8/datasets/islet_hpap.rds", genes=NULL,
        major=c("Alpha", "Beta", "Delta", "Ductal", "Acinar", "Stellate"), rare=c("Endothelial", "Gamma", "Epsilon"), platform="10x 3' v2/v3", tissue="islet"),
    baron=list(file="data/raredeconv_poc8/datasets/baron.rds", genes=NULL,
        major=c("Alpha", "Beta", "Delta", "Ductal", "Acinar", "Stellate"), rare=c("Endothelial", "Gamma", "Immune", "Mast", "Schwann", "Epsilon"),
        platform="inDrop", tissue="islet"),
    kidney=list(file="data/raredeconv_poc7/datasets/kidney.rds", genes="data/raredeconv_poc7/public/kidney/extract/genes.tsv",
        major=c("PT", "TAL", "PC", "IC", "DCT_CNT", "LOH_thin", "EC", "T", "Myeloid", "Interstitial"),
        rare=c("Podocyte", "PEC", "B", "Plasma", "NK", "cDC", "pDC", "Mast"), platform="10x 3' v3", tissue="kidney"),
    kidney_jci=list(file="data/raredeconv_poc8/datasets/kidney_jci.rds", genes=NULL,
        major=c("PT", "TAL", "PC", "IC", "DCT_CNT", "LOH_thin", "EC", "T", "Myeloid", "Interstitial"),
        rare=c("Podocyte", "PEC", "B", "Plasma", "NK", "pDC", "Mast"), platform="10x 3' v3", tissue="kidney"),
    lung=list(file="data/raredeconv_poc8/datasets/lung_hlca.rds", genes=NULL,
        major=c("Macrophages", "Basal", "Secretory", "AT2", "T_cell_lineage", "Multiciliated_lineage", "Monocytes", "EC_capillary",
            "Fibroblasts", "Innate_lymphoid_cell_NK", "EC_venous", "Dendritic_cells", "AT1", "EC_arterial"),
        rare=c("Mast_cells", "B_cell_lineage", "Lymphatic_EC_mature", "Rare", "Myofibroblasts"), platform="10x (several)", tissue="lung")
)
# Atlases: dataset + donor / cell filters (meta column = values). amap: atlas label -> target label for
# types whose names differ between studies (applied in src/raredeconv8_atlas_export.R).
AT8 <- list(
    onek1k=list(ds="onek1k", donor_filter=NULL, max_donors=100),
    perez_h=list(ds="perez", donor_filter=list(disease="normal"), max_donors=100),
    onek1k_kang=list(ds="onek1k", donor_filter=NULL, max_donors=100, amap=c(cDC="DC", pDC="DC")),
    perez_h_kang=list(ds="perez", donor_filter=list(disease="normal"), max_donors=100, amap=c(cDC="DC", pDC="DC")),
    islet=list(ds="islet", donor_filter=NULL, max_donors=48),
    islet_hpap=list(ds="islet_hpap", donor_filter=list(disease="normal"), max_donors=24),
    kidney_norm=list(ds="kidney", donor_filter=list(disease="normal"), max_donors=100),
    kidney_nonumich=list(ds="kidney", donor_filter=list(site="KPMP"), max_donors=100),
    lung_other=list(ds="lung", donor_filter=list(site="!Banovich_Kropski_2020"), max_donors=100)
)
# Transfer experiments. design: "poc6" (OneK1K / Perez PoC6 pseudo-bulks, opt = "n_test n_cal") or
# "split" (random donor split of the target donors passing target_filter; n_test, n_cal; rest = reference
# pool). cell_filter: target cells used (bulks and reference). nref: own reference donors.
# natl: atlas donor numbers (sweep at nref 1 and 3 for A3/A4/A5); natl0: atlas donors of all other arms.
# other: atlas of another tissue (negative control N5). poc7: PoC7 transplant file (reproduction arm A5_poc7).
TX8 <- list(
    ok2pz=list(target="perez", design="poc6", opt=c(25, 25), atlas="onek1k", nref=c(1, 2, 3, 5, 10), natl=c(5, 10, 20, 50, 100), natl0=50,
        other="kidney_norm", poc7="data/raredeconv_poc7/transplant/onek1k_blocks.rds"),
    pz2ok=list(target="onek1k", design="poc6", opt=c(50, 50), atlas="perez_h", nref=c(1, 2, 3, 5, 10), natl=c(5, 10, 20, 50), natl0=50, other="kidney_norm"),
    ok2sle=list(target="perez", design="split", target_filter=list(disease="systemic lupus erythematosus"), n_test=40, n_cal=40,
        atlas="onek1k", nref=c(1, 2, 3, 5, 10), natl=c(5, 20, 50), natl0=50, other="kidney_norm"),
    ok2kang=list(target="kang", design="split", cell_filter=list(stim="ctrl"), n_test=5, n_cal=0, atlas="onek1k_kang", nref=c(1, 2, 3), natl=c(5, 20, 50), natl0=50, other="kidney_norm"),
    pz2kang=list(target="kang", design="split", cell_filter=list(stim="ctrl"), n_test=5, n_cal=0, atlas="perez_h_kang", nref=c(1, 2, 3), natl=c(5, 20, 50), natl0=50, other="kidney_norm"),
    ok2kangstim=list(target="kang", design="split", cell_filter=list(stim="stim"), n_test=5, n_cal=0, atlas="onek1k_kang", nref=c(1, 2, 3), natl=c(5, 20, 50), natl0=50, other="kidney_norm"),
    at2hpap=list(target="islet_hpap", design="split", n_test=8, n_cal=6, atlas="islet", nref=c(1, 2, 3, 5, 10), natl=c(5, 10, 20, 48), natl0=48, other="onek1k"),
    hpap2at=list(target="islet", design="split", n_test=14, n_cal=19, atlas="islet_hpap", nref=c(1, 2, 3, 5, 10), natl=c(5, 10, 19), natl0=19, other="onek1k"),
    at2baron=list(target="baron", design="split", n_test=2, n_cal=0, atlas="islet", nref=c(1, 2), natl=c(5, 20, 48), natl0=48, other="onek1k"),
    kpmp2jci=list(target="kidney_jci", design="split", n_test=8, n_cal=0, atlas="kidney_norm", nref=c(1, 2, 3, 5, 10), natl=c(5, 10, 20, 26), natl0=26, other="onek1k"),
    norm2dis=list(target="kidney", design="split", target_filter=list(disease="!normal"), n_test=18, n_cal=19, atlas="kidney_norm",
        nref=c(1, 2, 3, 5, 10), natl=c(5, 10, 20, 26), natl0=26, other="onek1k"),
    site2umich=list(target="kidney", design="split", target_filter=list(site="UMICH"), n_test=8, n_cal=0, atlas="kidney_nonumich",
        nref=c(1, 2, 3, 5, 10), natl=c(5, 20, 50), natl0=50, other="onek1k"),
    lung2banovich=list(target="lung", design="split", target_filter=list(site="Banovich_Kropski_2020"), n_test=14, n_cal=14, atlas="lung_other",
        nref=c(1, 2, 3, 5, 10), natl=c(5, 10, 20, 50), natl0=50, other="onek1k")
)
# filter helper: list(col = "value" | "!value") on a data.frame (all conditions)
filt8 <- function(df, f){
    if(is.null(f)) return(rep(TRUE, nrow(df)))
    Reduce(`&`, lapply(names(f), function(k){ v <- f[[k]]; if(startsWith(v, "!")) df[[k]] != substring(v, 2) else df[[k]] == v }))
}
