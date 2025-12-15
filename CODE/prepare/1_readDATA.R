library(SeuratDisk)
library(patchwork)
setwd("~/20240415_heart_SMC/data/1-raw_data")
seurat_obj <- LoadH5Seurat("~/20230410_heart-SMC/Download_data/2020_Litvinukova_Nature_Normal/hca_heart_vascular_raw.h5seurat")
head(seurat_obj)
a <- seurat_obj@meta.data
seurat_obj <- subset(seurat_obj,cell_type == "Smooth_muscle_cells")
seurat_obj <- subset(seurat_obj,source == "Nuclei")
saveRDS(seurat_obj,"./20_nature_normal_Lit/seurat.rds")


# CHD Normal DCM HCM (Hill et al., Nature, 2022)----
seurat_obj1 <- readRDS("/home/liml/20240415_heart_SMC/data/1-raw_data/CHD_new/2022_nature_Hill_CHD_original_rawcounts.rds")
seurat_obj <- subset(seurat_obj1, MainCellType == "SMC")
dim(seurat_obj)
seurat_obj_case1 <- subset(seurat_obj, ClinicalRank %in% c("HF_HLHS","Neo_HLHS","TOF"))
table(seurat_obj_case1$patientID, seurat_obj_case1$ClinicalRank, useNA = "ifany")
saveRDS(seurat_obj_case1,"./22_nature_Hill/CHD_rawcounts.rds")


# COVID (Delorey et al., Nature, 2021)------
seurat_obj <- readRDS("/home/lvxq/pan_heart_disease/6_Covid19_nature_2022/desease_LV_public.rds")
a <- seurat_obj@meta.data
seurat_obj <- subset(seurat_obj,manual_labels_leiden1.5 == "14: VSMC")
saveRDS(seurat_obj,"./21_Nature_COVID_Del/seurat.rds")


# MI (Kuppe et al., Nature, 2022)------
seurat_obj <- readRDS("/home/lvxq/pan_heart_disease/4_MI_Nature_2022/all.rds")
a <- seurat_obj@meta.data
seurat_obj <- subset(seurat_obj,cell_type_original == "vSMCs")
head(rownames(seurat_obj))
library(org.Hs.eg.db)
ids=select(org.Hs.eg.db,keys = rownames(seurat_obj),
           columns = c('ENSEMBL','SYMBOL'),
           keytype = 'ENSEMBL')
head(ids)
ids=na.omit(ids)
ids=ids[!duplicated(ids$SYMBOL),]
ids=ids[!duplicated(ids$ENSEMBL),]
pos=match(ids$ENSEMBL,rownames(seurat_obj) )
seurat_obj=seurat_obj[pos,]
RenameGenesSeurat <- function(obj , 
                              newnames ) { 
  print("Run this before integration. It only changes obj@assays$RNA@counts, @data and @scale.data.")
  RNA <- obj@assays$RNA
  
  if (nrow(RNA) == length(newnames)) {
    if (length(RNA@counts)) RNA@counts@Dimnames[[1]] <- newnames
    if (length(RNA@data)) RNA@data@Dimnames[[1]] <- newnames
    if (length(RNA@scale.data)) RNA@scale.data@Dimnames[[1]] <- newnames
  } else {"Unequal gene sets: nrow(RNA) != nrow(newnames)"}
  obj@assays$RNA <- RNA
  return(obj)
}
seurat_obj=RenameGenesSeurat(obj = seurat_obj, 
                      newnames = ids$SYMBOL)
a <- seurat_obj@meta.data
seurat_obj_control <- subset(seurat_obj,major_labl == "CTRL")
saveRDS(seurat_obj_control,"./22_nature_MI_Kup/seurat_ctrl.rds")
seurat_obj_icm <- subset(seurat_obj,donor_id 
                         %in% c("P14","P18","P20","P19","P4","P13","P11","P12"))
saveRDS(seurat_obj_icm,"./22_nature_MI_Kup/icm.rds")
seurat_obj_ami <- subset(seurat_obj,donor_id 
                         %in% c("P15","P9","P10","P16","P3","P2","P6","P9","P21","P22","P23"))
saveRDS(seurat_obj_ami,"./22_nature_MI_Kup/ami.rds")
seurat_obj_cadhf <- subset(seurat_obj,donor_id %in% c("P5"))
saveRDS(seurat_obj_cadhf,"./22_nature_MI_Kup/cadhf.rds")

# AF (Hulsmans et al., Science, 2023)------
seurat_obj <- readRDS("./23_science_Hul/anno_RAW_harmony_AF/res0.3/harmony_dim20_0.3_anno.rds")
a <- seurat_obj@meta.data
seurat_obj <- subset(seurat_obj,cell_type == "SMC")
saveRDS(seurat_obj,"./23_science_Hul/mraf.rds")

# CS (Liu et al., Circulation research 2022)----
seurat_obj <- readRDS("22_CR_Liu/anno_RAW_merge/merge_dim20_0.6_anno.rds")
a <- seurat_obj@meta.data
seurat_obj <- subset(seurat_obj,cell_type == "SMC")
saveRDS(seurat_obj,"./22_CR_Liu/CS.rds")

# DCM HCM (Chaffin et al., nature,2022)------
seurat_obj <- readRDS("/home/pingxr/20230410_heart-SMC/Download_data/2022_MarkChaffin_Nature_HCM_DCM/seurat.rds")
seurat_obj@assays[1] 
seurat_obj@assays <- seurat_obj@assays[1]
a <- seurat_obj@meta.data
seurat_obj <- subset(seurat_obj,cell_type_leiden0.6 == "VSMC")
seurat_obj_hcm <- subset(seurat_obj,disease == "HCM") 
saveRDS(seurat_obj_hcm,"./22_nature_Cha/hcm.rds")
seurat_obj_dcm <- subset(seurat_obj,disease == "DCM") 
saveRDS(seurat_obj_dcm,"./22_nature_Cha/DCM.rds")
seurat_obj_nf <- subset(seurat_obj,disease == "NF")
saveRDS(seurat_obj_nf,"./22_nature_Cha/NF.rds")

# ICM (Simonson et al., Cell Reports,2023)--------
seurat_obj <- readRDS("./23_CellR_Sim/allsmc.rds")
a <- seurat_obj@meta.data
seurat_obj_normal <- subset(seurat_obj,disease__ontology_label == "normal")
saveRDS(seurat_obj_normal,"./23_CellR_Sim/normal.rds")
seurat_obj_icm <- subset(seurat_obj,disease__ontology_label == "cardiomyopathy")
saveRDS(seurat_obj_icm,"./23_CellR_Sim/icm.rds")

# ACM DCM (Reichart et al., Science, 2022)----
seurat_obj <- readRDS("/home/lvxq/pan_heart_disease/1_ACM_DCM_science_2022/processed_data.rds")
a <- seurat_obj@meta.data
table(seurat_obj$cell_type,seurat_obj$cell_states)
seurat_obj <- subset(seurat_obj,cell_states %in% c("SMC1.1","SMC1.2","SMC2")) 

library(org.Hs.eg.db)
ids=select(org.Hs.eg.db,keys = rownames(seurat_obj),
           columns = c('ENSEMBL','SYMBOL'),
           keytype = 'ENSEMBL')
ids=na.omit(ids)
ids=ids[!duplicated(ids$SYMBOL),]
ids=ids[!duplicated(ids$ENSEMBL),]
pos=match(ids$ENSEMBL,rownames(seurat_obj) )
seurat_obj=seurat_obj[pos,]
RenameGenesSeurat <- function(obj , 
                              newnames ) { 
  print("Run this before integration. It only changes obj@assays$RNA@counts, @data and @scale.data.")
  RNA <- obj@assays$RNA
  
  if (nrow(RNA) == length(newnames)) {
    if (length(RNA@counts)) RNA@counts@Dimnames[[1]] <- newnames
    if (length(RNA@data)) RNA@data@Dimnames[[1]] <- newnames
    if (length(RNA@scale.data)) RNA@scale.data@Dimnames[[1]] <- newnames
  } else {"Unequal gene sets: nrow(RNA) != nrow(newnames)"}
  obj@assays$RNA <- RNA
  return(obj)
}
seurat_obj=RenameGenesSeurat(obj = seurat_obj, newnames = ids$SYMBOL) 
a <- seurat_obj@meta.data
seurat_obj <- subset(seurat_obj,donor_id != "H84") 

seurat_obj_ACM <- subset(seurat_obj,disease == "arrhythmogenic right ventricular cardiomyopathy")
saveRDS(seurat_obj_ACM,"./22_science_Rei/acm.rds")
seurat_obj_DCM <- subset(seurat_obj,disease == "dilated cardiomyopathy")
saveRDS(seurat_obj_DCM,"./22_science_Rei/dcm.rds")
seurat_obj_normal <- subset(seurat_obj,disease == "normal") 
saveRDS(seurat_obj_normal,"./22_science_Rei/normal.rds")
