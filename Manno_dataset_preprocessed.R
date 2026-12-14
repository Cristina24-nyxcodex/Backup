# ==============================================================================
# ccAFv2 PROJECT SCRIPT - VERSION 1
# Author: Cristina Torredemer
# Environment: Shiva Cluster (R 4.6.0)
# ==============================================================================

# ------------------------------------------------------------------------------
# STEP 0: PERSONAL LIBRARY CONFIGURATION ~ related to working in the cluster
# (Must go first and should be included in all the scripts) 
# ------------------------------------------------------------------------------

# Ensures that R reads and installs packages in my personal cluster folder.

dir.create(Sys.getenv("R_LIBS_USER"), recursive = TRUE, showWarnings = FALSE) # Creates my personal library folder
.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths())) # Puts my personal library first 

# ------------------------------------------------------------------------------
# STEP 1: ONE-TIME INSTALLATION (should be commented after running it)
# ------------------------------------------------------------------------------

# 1. Installs the last version of Seurat, TensorFlow, Remotes, Ggplot2 and Circular in my personal folder:

# install.packages(c("Seurat", "tensorflow", "remotes", "ggplot2", "circular")) # Installs the R packages.

# ggplot2: plotting 
# circular: calculating the angular bins 

# 2. Configures the TensorFlow Python engine: 

# reticulate::install_python(version = "3.11:latest") # Installs a standalone Python version in my personal folder.

# tensorflow::install_tensorflow() # Installs the engine of tensorflow.

# 3. Verify installation environment: 

# Checks that the path to the packages is the correct one (my personal folder).

# find.package(c("Seurat", "tensorflow", "remotes", "ggplot2", "circular"))

# [1] "/users/genomics/cristina/R/x86_64-pc-linux-gnu-library/4.6/Seurat"    
# [2] "/users/genomics/cristina/R/x86_64-pc-linux-gnu-library/4.6/tensorflow"
# [3] "/users/genomics/cristina/R/x86_64-pc-linux-gnu-library/4.6/remotes"              
# [4] "/users/genomics/cristina/R/x86_64-pc-linux-gnu-library/4.6/ggplot2"   
# [5] "/users/genomics/cristina/R/x86_64-pc-linux-gnu-library/4.6/circular"  

# https://plaisier-lab.github.io/ccafv2_R/src/installation.html
# (info extracted from the official web) It is suggested that the latest version of Seurat be installed. The classifier has been tested on Seurat version 5.3.1.

# Making sure we have the latest and most updated Seurat version required by ccAFv2.

# packageVersion("Seurat") # 6.0.1 

# Doing the same with tensorFlow just for the record.

# packageVersion("tensorflow") # 2.20.0

# 4. Installs ccAFv2 from the official github through remote:

# library(remotes) # Enables installing R packages directly from GitHub or remote repositories.

# remotes::install_github("plaisier-lab/ccafv2_R/ccAFv2")

# ------------------------------------------------------------------------------
# STEP 2: LOAD LIBRARIES 
# ------------------------------------------------------------------------------

library(Seurat)       # Core framework for single-cell RNA-seq data handling and analysis.
library(tensorflow)   # R interface to TensorFlow for running neural network predictions.
library(ggplot2)      # Data visualization package for generating custom plots.
library(circular)     # Statistical analysis and plotting of circular/periodic data (such as cell cycle phases).
library(sctransform)  # Variance-stabilizing normalization for scRNA-seq count data.
library(ccAFv2)       # Neural network classifier for assigning cell cycle states.

# Prevent Seurat/future from hitting the default 500 MB global object limit on large datasets.

options(future.globals.maxSize = 32 * 1024^3)

# ------------------------------------------------------------------------------
# STEP 3: LOAD & UPDATE SEURAT OBJECT
# ------------------------------------------------------------------------------

# Reading the mouse brain development atlas dataset from La Manno et al. (2021).

manno_dataset <- readRDS(file = "/projects_ng/SC_DATA/Manno2021/mdev_seu_0503_2021.rds") 

# Update the legacy Seurat object structure (2021) to the current Seurat format.

manno_dataset <- UpdateSeuratObject(manno_dataset)

# ------------------------------------------------------------------------------
# STEP 4: EVALUATION OF THE MANNO_DATASET OBJECT ~ exploration & QC
# ------------------------------------------------------------------------------

# STEP 4.1: Display Basic Information About The Object

manno_dataset

# An object of class Seurat 
# 31053 features across 292495 samples within 1 assay 
# Active assay: RNA (31053 features, 2000 variable features)
# 2 layers present: counts, data

# ~31.000 features/genes: reference genome of the mm10 mouse.
# The object contains a messenger RNA (mRNA) gene expression matrix, which is active by default.
# 2000 variable features: the top 2,000 most variable genes across cells are already pre-computed.
# 2 layers present: counts, data
# counts: the original raw UMI counts per gene and cell.
# data: initially contains an un-normalized copy of raw counts (log-normalized in Step 4.2.3).

# Verify dimensions (genes x cells) 

dim(manno_dataset) # 31053 features (genes) x 292495 samples (cells)

# STEP 4.2.1: Exploring The Molecular Measurements 

# Show the available expression matrices (assays)

Assays(manno_dataset) # "RNA"

# Show the available layers 

Layers(manno_dataset) # "counts" "data"

# Show the "counts" layer 

LayerData(manno_dataset, assay = "RNA", layer = "counts")[1:5, 1:5]

# These are raw, un-normalized counts representing the number of sequence reads mapped to each gene in each sample (UMI counts).

# Show the "data" layer 

LayerData(manno_dataset, assay = "RNA", layer = "data")[1:5, 1:5]

# Are the "counts" and the "data" layers identical?

identical(LayerData(manno_dataset, layer = "counts"), LayerData(manno_dataset, layer = "data")) # TRUE 

# Inspection of the RNA assay shows that the "data" layer is an identical copy of the raw "counts" layer, indicating that log-normalization was not saved in this object.

# STEP 4.2.2: Data Integrity & Single-Cell Quality Control (QC)

# 1. Verify cell barcode uniqueness and matrix-metadata alignment

any(duplicated(colnames(manno_dataset))) # FALSE (all cell barcodes are unique)

all(colnames(manno_dataset) == rownames(manno_dataset@meta.data)) # TRUE (counts and metadata match in exact order)

# 2. Assess overall sequencing depth (total UMIs per cell)

summary(manno_dataset$nCount_RNA) # Automatically computed by Seurat in the object metadata (nCount_RNA).

# Min.  1st Qu.  Median   Mean  3rd Qu.   Max. 
# 2000    3755    5410    7011    8250   71135

# Sequencing depth summary (total UMIs per cell):
# - Min (2,000): Confirms the dataset was pre-filtered with a hard minimum cutoff to exclude empty droplets and low-quality cells.
# - Central range (Median = 5,410; IQR = 3,755-8,250): Solid 10x Genomics coverage, sufficient for reliable ccAFv2 classification.
# - Right-skewed tail (Mean = 7,011; Max = 71,135): Captures a ~35-fold range in library size, reflecting potential doublets as well as larger or actively cycling S/G2/M progenitors with higher RNA content, 
#   justifying SCTransform depth normalization without further upper-threshold filtering.

# 3. Assess gene complexity (detected genes per cell) (nFeature_RNA) 

summary(manno_dataset$nFeature_RNA)

# Min. 1st Qu. Median   Mean   3rd Qu.  Max. 
# 21    1852    2394    2515    3059    8989 

# Gene complexity summary (detected genes per cell):
# - Min (21): Despite the 2,000-UMI minimum cutoff, a small subset of ultra-low-complexity cells remains (commonly embryonic erythrocytes dominated by hemoglobin transcripts or damaged cells), which ccAFv2 will likely assign as "Unknown".
# - Central range (Median = 2,394; IQR = 1,852-3,059): High transcriptomic complexity typical of 10x Genomics brain datasets, providing broad gene coverage for reliable ccAFv2 marker detection.
# - Upper tail (Mean = 2,515; Max = 8,989): Mildly right-skewed distribution; high-complexity cells reflect large or actively cycling neural progenitors as well as occasional multiplets/doublets.

# 4. Assess mitochondrial transcript fraction

# Compute the percentage of mouse mitochondrial transcripts (lowercase "^mt-" prefix) as a QC metric for cell integrity.
# Elevated percent.mt indicates damaged or dying cells that leaked cytoplasmic RNA while retaining mitochondrial RNA. 

# Verify the presence and nomenclature of mouse mitochondrial genes (lowercase "mt-" prefix in mm10 MGI symbols)

grep("^mt-", rownames(manno_dataset), value = TRUE, ignore.case = TRUE)

# [1] "mt-Nd6"  "mt-Cytb" "mt-Co2"  "mt-Co1"  "mt-Co3"  "mt-Atp8" "mt-Nd4" 
# [8] "mt-Nd5"  "mt-Nd1"  "mt-Nd2"  "mt-Atp6" "mt-Nd4l" "mt-Nd3"

# Mouse mitochondrial genes start with lowercase "mt-" (mm10 MGI nomenclature; all 13 canonical protein-coding mt- genes verified present)

manno_dataset[["percent.mt"]] <- PercentageFeatureSet(manno_dataset, assay = "RNA", pattern = "^mt-")

summary(manno_dataset$percent.mt)

# Min.    1st Qu. Median   Mean   3rd Qu.  Max. 
# 0.0000  0.1641  0.2583  0.3099  0.3908 11.0173 

# Mitochondrial transcript summary (% mitochondrial UMIs per cell):
# - Central range (Median = 0.26%; IQR = 0.16-0.39%): Very low mitochondrial fraction across the dataset, confirming intact, high-viability cells after upstream atlas QC.
# - Upper tail (Mean = 0.31%; Max = 11.02%): Distribution is tightly clustered near zero; even the highest outlier (11.02%) remains within standard scRNA-seq viability thresholds (typically 10-20%).
# - Conclusion: No additional mitochondrial threshold filtering is needed prior to SCTransform and ccAFv2 classification.

# 5. Audit zero-count genes across the entire dataset (descriptive check only)

# Note: Unlike bulk RNA-seq, global low-expression gene filtering is not applied here, because cell-cycle phase markers (such as G2/M genes) are expressed only in small subsets of proliferating cells.

zero_genes <- sum(rowSums(LayerData(manno_dataset, assay = "RNA", layer = "counts")) == 0)
zero_genes # 3971

# Zero-count gene summary (unexpressed features across all 292,495 cells):
# - Count (3,971 / 31,053 = 12.8%): Normal for a tissue-specific atlas aligned to the full mm10 reference genome (reflects genes restricted to non-neural tissues, olfactory receptors, pseudogenes, or unexpressed loci).
# - Expressed transcriptome (27,082 / 31,053 = 87.2%): Broad gene detection across the developing brain atlas.
# - Pipeline impact: No manual gene pre-filtering is applied; sctransform::vst() (via SCTransform, Choudhary & Satija 2022) automatically excludes genes detected in fewer than 5 cells (default min_cells = 5), preserving rare cell-cycle markers needed by ccAFv2.

# 6. Lightweight QC distribution plots (histograms avoid rendering 292k individual points)

# Ensure output directory exists (creates parent /ccAFv2_manno directory as well)

dir.create("/users/genomics/cristina/ccAFv2_manno/plots", showWarnings = FALSE, recursive = TRUE)

# Open a PNG graphics device

png(filename = "/users/genomics/cristina/ccAFv2_manno/plots/qc_histograms.png",
    width = 1800, height = 600, res = 150)

par(mfrow = c(1, 3))
hist(log10(manno_dataset$nCount_RNA), breaks = 50, col = "steelblue",
     main = "Sequencing Depth", xlab = "log10(Total UMIs per cell)")
hist(manno_dataset$nFeature_RNA, breaks = 50, col = "darkseagreen3",
     main = "Detected Genes", xlab = "Genes per cell (nFeature_RNA)")
hist(manno_dataset$percent.mt, breaks = 50, col = "salmon",
     main = "Mitochondrial %", xlab = "% Mitochondrial UMIs")
par(mfrow = c(1, 1))

# Close the graphics device (required to finish writing the file)

dev.off()

# STEP 4.2.3: Normalization 

# STEP 4.2.3.1: Log-normalization

# Log-normalize the RNA assay for downstream visualization (FeaturePlot, VlnPlot, etc.)

manno_dataset <- NormalizeData(manno_dataset, assay = "RNA")

# Check it worked 

LayerData(manno_dataset, assay = "RNA", layer = "data")[1:5, 1:5]

# STEP 4.2.3.2: SCTransform normalization 

# Run SCTransform (v2 regularization) on the "RNA" assay as recommended for ccAFv2.
# - set.seed(42) + seed.use = 42: makes the default 5,000-cell subsampling used for NB (Negative Binomial) model fitting reproducible.
# - return.only.var.genes = TRUE + conserve.memory = TRUE: keeps only the top 3,000 HVGs (Highly Variable Genes) in dense 'scale.data'
#   to avoid allocating a ~63 GB dense matrix across all ~27k genes x 292,495 cells. 
# - classifier-specific residuals missing from the top 3,000 HVGs are appended on demand in Step 4.5 via GetResidual().
#   (Note: O'Connor et al. report only minor differences between Seurat v5+ default vst.flavor = "v2" and legacy "v1".)

# ?SCTransform()

set.seed(42)
manno_dataset <- SCTransform(
  object                = manno_dataset,
  assay                 = "RNA",
  vst.flavor            = "v2",
  min_cells             = 5,
  return.only.var.genes = TRUE,
  conserve.memory       = TRUE,
  seed.use              = 42
)

# Running SCTransform on assay: RNA
# vst.flavor='v2' set. Using model with fixed slope and excluding poisson genes.
# Calculating cell attributes from input UMI matrix: log_umi
# Variance stabilizing transformation of count matrix of size 25081 by 292495
# Model formula is y ~ log_umi
# Get Negative Binomial regression parameters per gene
# Using 2000 genes, 5000 cells
# Found 245 outliers - those will be ignored in fitting/regularization step

# Skip calculation of full residual matrix
# Will not return corrected UMI because residual type is not set to 'pearson'
# Calculating gene attributes
# Wall clock passed: Time difference of 1.124596 mins
# Setting min_variance based on median UMI:  0.04
# Calculating variance for residuals of type pearson for 25081 genes

# Check the 50 warnings

head(warnings())

# Release temporary memory allocated during SCTransform model fitting

gc()

# Check it worked (it should have been saved in a new assay called "SCT")

Assays(manno_dataset) # "RNA" "SCT"

# This new assay should have been saved as the default one 

DefaultAssay(manno_dataset) # "SCT"

# The "SCT" assay should contain three different layers: "counts", "data", "scale.data"

Layers(manno_dataset) # "counts" "data" "scale.data"

# "counts": sequencing-depth-corrected counts reverse-transformed from the negative binomial model.

LayerData(manno_dataset, assay = "SCT", layer = "counts")[1:5, 1:5]

# "data": log1p-transformed corrected counts (log(counts + 1)), used for downstream visualization.

LayerData(manno_dataset, assay = "SCT", layer = "data")[1:5, 1:5]

# "scale.data": variance-stabilized Pearson residuals for variable features (plus ccAFv2 markers added in Step 4.5), used for PCA/UMAP and ccAFv2 input.

LayerData(manno_dataset, assay = "SCT", layer = "scale.data")[1:5, 1:5]

# check the dimensions of scale.data

dim(LayerData(manno_dataset, assay = "SCT", layer = "scale.data")) # 3000 292495

# STEP 4.3: Exploring Column and Row Names 

# Column (cell/sample) names 

head(colnames(manno_dataset)) 

# [1] "10X39_2_A_1:AAACTTGAGAGCAGx" "10X39_3_A_1:AAGTTCCTAGCCTAx"
# [3] "10X39_2_A_1:GGGACCACAGCGTTx" "10X39_2_A_1:CAGCAATGGGTAGGx"
# [5] "10X39_3_A_1:CAGCCTACAGAGATx" "10X39_3_A_1:TGATACCTAGGGTGx"

# Cell barcodes (colnames) follow the format "<SampleID>:<10xBarcode>x":
# - Prefix ("10X39_2_A_1"): 10x Chromium channel/sample identifier linking each cell to its experimental batch.
# - Suffix ("AAACTTGAGAGCAGx"): 14-bp 10x GEM droplet barcode sequence with a trailing 'x' appended during dataset merging.

# Row (gene/feature) names

head(rownames(manno_dataset)) # [1] "Ptk6"  "Aqp8"  "Neil2" "Lamc1" "Fxyd3" "Lama1" 

# Genes are formatted as official mouse MGI gene symbols in title case (e.g., "Ptk6", "Aqp8").
# IMPORTANT: Keep rownames in original title case. When calling ccAFv2::PredictCellCycle() with species = "mouse" and gene_id = "symbol",
# ccAFv2 automatically maps official mouse MGI symbols to human ortholog Ensembl IDs internally.

# STEP 4.4: Exploring the Metadata & Per-Channel QC Summary

dim(manno_dataset@meta.data) # [1] 292495     43
colnames(manno_dataset@meta.data)

# [1] "orig.ident"         "nCount_RNA"         "nFeature_RNA"      
# [4] "Age"                "CellCycle"          "Cell_Conc"         
# [7] "Chemistry"          "ChipID"             "Class"             
# [10] "Clusters"           "Date_Captured"      "DonorID"           
# [13] "DoubletFinderPCA"   "HPF_LogPP"          "IsCycling"         
# [16] "Label"              "Location_E9_E11"    "NCellsCluster"     
# [19] "NGenes"             "Num_Pooled_Animals" "PCR_Cycles"        
# [22] "Plug_Date"          "Project"            "PseudoAge"         
# [25] "PseudoTissue"       "Region"             "SampleID"          
# [28] "SampleName"         "Sample_Index"       "Sex"               
# [31] "Species"            "Split"              "Strain"            
# [34] "Subclass"           "Target_Num_Cells"   "Tissue"            
# [37] "TotalUMI"           "Transcriptome"      "cDNA_Lib_Ok"       
# [40] "ngperul_cDNA"       "percent.mt"         "nCount_SCT"        
# [43] "nFeature_SCT" 

head(manno_dataset@meta.data, 5)

# Biological & Cell-Cycle Annotations (really important for ccAFv2) ~ 12 columns.

# CellCycle ex: 0.004568296 -> fraction of total UMIs derived from canonical cell-cycle genes.
# IsCycling 0/1 -> Binary proliferation call derived from CellCycle: 1 (actively cycling) when cell-cycle gene UMIs exceed 1% (CellCycle above 0.01), and 0 (non-cycling) otherwise. Direct benchmark for ccAFv2.
# Class -> Broad cell-type lineage (e.g., Radial glia, Neuroblast, Neuron, Glioblast, Gastrulation, Erythrocyte).
# Subclass -> Finer cell-type subdivision nested within Class.
# Clusters -> Numeric cluster ID from the original atlas clustering (942 developmental cell-state clusters in total).
# NCellsCluster ex: 21 -> Total number of cells assigned to that cell's cluster in Clusters.
# Age ex: e7.0 -> Chronological embryonic collection day (ranging from e7.0 to e18.0).
# PseudoAge ex: 7.050 -> Transcriptomic developmental age, calculated as the mean gestational age of the cell and its 25 nearest neighbors in the manifold.
# Region ex: Head -> Broad anatomical region dissected from the embryo.
# Tissue ex: All (No extraembryonal) -> Exact dissected tissue description recorded during sample collection.
# PseudoTissue ex: Forebrain -> Consensus anatomical region inferred from nearest neighbors in expression space (useful for early stages dissected whole).
# Location_E9_E11 ex: nan -> Finer anatomical sub-region recorded specifically for E9–E11 embryos (stored as the literal string "nan" from Python/loom export for other stages).

# Total number of distinct cell classes and full breakdown (counts + % of atlas)

length(unique(manno_dataset$Class)) # 24 
unique(manno_dataset$Class)

# [1] Gastrulation                Radial glia               
# [3] Mesenchyme                  Neural tube               
# [5] Mesoderm                    Neural crest              
# [7] Bad cells                   Endoderm                  
# [9] Ectoderm                    Blood                     
# [11] Fibroblast                 Vascular                  
# [13] Immune                     Glioblast                 
# [15] Choroid plexus             Ependymal                 
# [17] Pineal gland               Subcommissural organ      
# [19] Olfactory ensheathing cell Schwann cell              
# [21] Oligodendrocyte            Neuroblast                
# [23] Undefined                  Neuron  

class_counts <- sort(table(manno_dataset$Class, useNA = "ifany"), decreasing = TRUE)
class_summary <- data.frame(
  Class   = names(class_counts),
  Cells   = as.numeric(class_counts),
  Percent = round(as.numeric(class_counts) / ncol(manno_dataset) * 100, 2)
)
class_summary # Class + num cells + % atlas 

#                       Class  Cells  Percent
# 1                     Neuron 111063   37.97
# 2                  Neuroblast 45178   15.45
# 3                Radial glia  40629   13.89
# 4                Gastrulation 14343    4.90
# 5                   Glioblast 13063    4.47
# 6                       Blood 12923    4.42
# 7                   Bad cells 10648    3.64
# 8                  Mesenchyme  8809    3.01
# 9                  Fibroblast  7713    2.64
# 10                   Vascular  7193    2.46
# 11                   Ectoderm  4193    1.43
# 12                     Immune  3973    1.36
# 13                Neural tube  3897    1.33
# 14            Oligodendrocyte  2203    0.75
# 15               Neural crest  1900    0.65
# 16                   Mesoderm  1765    0.60
# 17             Choroid plexus   849    0.29
# 18               Schwann cell   626    0.21
# 19                   Endoderm   470    0.16
# 20                  Ependymal   379    0.13
# 21 Olfactory ensheathing cell   286    0.10
# 22                  Undefined   169    0.06
# 23       Subcommissural organ   116    0.04
# 24               Pineal gland   107    0.04

# Overall cycling vs. non-cycling cell breakdown (IsCycling benchmark)

cycling_counts <- table(manno_dataset$IsCycling, useNA = "ifany")
data.frame(
  IsCycling = names(cycling_counts),
  Cells     = as.numeric(cycling_counts),
  Percent   = round(as.numeric(cycling_counts) / ncol(manno_dataset) * 100, 2)
)

#    IsCycling  Cells Percent
# 1          0  199765   68.3
# 2          1   92730   31.7

# Cross-tabulation of Class x IsCycling (% proliferating cells within each lineage)

class_x_cycling <- table(manno_dataset$Class, manno_dataset$IsCycling, useNA = "ifany")
class_x_cycling_df <- data.frame(
  Class       = rownames(class_x_cycling),
  NonCycling  = as.numeric(class_x_cycling[, "0"]),
  Cycling     = as.numeric(class_x_cycling[, "1"]),
  Pct_Cycling = round(as.numeric(class_x_cycling[, "1"]) / rowSums(class_x_cycling) * 100, 1)
)
class_x_cycling_df[order(-class_x_cycling_df$Pct_Cycling), ]

# Embryonic stage distribution (Age) and total number of fine-grained Subclasses

table(manno_dataset$Age, useNA = "ifany")

# e10.0  e11.0  e12.0  e12.5  e13.0  e13.5  e14.0  e14.5  e15.0  e15.5  e16.0 
# 30244  17395  27509   5222   9093  16336   8150  14217  18443   8796  15710 
# e16.25  e16.5  e17.0  e17.5  e18.0   e7.0   e8.0   e8.5   e9.0 
# 4250  14067  21974  10654  30436  12981   7658   3387  15973

length(unique(manno_dataset$Subclass)) # 133

# Extract the 10x Chromium sample/channel identifier from cell barcodes (prefix before ":")

manno_dataset$sample_channel <- sub(":.*", "", colnames(manno_dataset))
length(unique(manno_dataset$sample_channel)) # Total number of 10x Chromium channels/samples = 93

# Generate an aggregated QC summary table per 10x sample channel

qc_summary_by_channel <- data.frame(
  Cells        = as.numeric(table(manno_dataset$sample_channel)),
  Median_UMIs  = as.numeric(tapply(manno_dataset$nCount_RNA, manno_dataset$sample_channel, median)),
  Median_Genes = as.numeric(tapply(manno_dataset$nFeature_RNA, manno_dataset$sample_channel, median)),
  Median_MT    = round(as.numeric(tapply(manno_dataset$percent.mt, manno_dataset$sample_channel, median)), 2),
  row.names    = names(table(manno_dataset$sample_channel))
)

head(qc_summary_by_channel, 10) # num Cells + Median_UMIs + Median_Genes + Median_MT

# Global summary of the 93 channels 

summary(qc_summary_by_channel)

# Save intermediate checkpoint (normalized RNA + SCT assay + QC and channel metadata) before running ccAFv2.
# Note: compress = FALSE speeds up saving/loading significantly for large (~292k cell) Seurat objects on the cluster.

saveRDS(manno_dataset, file = "/users/genomics/cristina/ccAFv2_manno/manno_dataset_preprocessed.rds", compress = FALSE)

# ------------------------------------------------------------------------------
# STEP 4.5: ccAFv2 - CELL CYCLE PREDICTION
# ------------------------------------------------------------------------------

# Official protocol reference: https://plaisier-lab.github.io/ccafv2_R/
# (Note: include_g0 = TRUE is recommended for developing brain/neuroepithelial data to retain the quiescent/post-mitotic Neural G0 state.)

manno_dataset <- readRDS(file = "/users/genomics/cristina/ccAFv2_manno/manno_dataset_preprocessed.rds")

# Check that everything is fine. 

Assays(manno_dataset) # "RNA" "SCT"

# Set the "SCT" assay as the default one.

DefaultAssay(manno_dataset) <- "SCT"

# 1. Inspect internal ccAFv2 reference files and PredictCellCycle() implementation.

# List internal reference files (gene tables and models) included in the ccAFv2 package

list.files(system.file("extdata", package = "ccAFv2"), recursive = TRUE)

# [1] "ccAFv2_classes.txt"  the list of cell cycle phase labels assigned by the classifier              
# [2] "ccAFv2_genes.csv"    the lookup table containing the classifier's marker genes across species               
# [3] "rownames_u5_ref.csv" the reference gene list used to project cells and calculate their circular position (thetaPos) along the cell cycle                
# [4] "seurat_ref_U5_hNSC_SCT_7_29_2026.rds"  the internal SCTransform-normalized Seurat reference object of human neural stem cells (U5 hNSC) used by ccAFv2 for cell cycle projection

# Print PredictCellCycle() arguments and source code to verify the mouse gene tables
# ("ccAFv2_genes.csv" and "rownames_u5_ref.csv") and column ("mouse_symbol") read from SCT "scale.data"

args(ccAFv2::PredictCellCycle)

# function (seurat_obj, threshold = 0, include_g0 = FALSE, do_sctransform = TRUE, 
# assay = "SCT", layer = "scale.data", species = "human", gene_id = "ensembl", 
# spatial = FALSE) 

print(ccAFv2::PredictCellCycle)

# 2. Extract both internal mouse gene lists required by PredictCellCycle()
#    - ccAFv2_genes.csv: classifier marker genes used as neural network input.
#    - rownames_u5_ref.csv: reference genes used by ProjectCycleFromSeurat() to compute circular thetaPos angles.

ccafv2_marker_genes <- read.csv(
  system.file("extdata", "ccAFv2_genes.csv", package = "ccAFv2"),
  header = TRUE, row.names = 1
)[, "mouse_symbol"]

ccafv2_u5_genes <- read.csv(
  system.file("extdata", "rownames_u5_ref.csv", package = "ccAFv2"),
  header = TRUE
)[, "mouse_symbol"]

# Combine both lists, drop NAs/empty entries, and keep genes present in the SCT assay (passed min_cells = 5)

ccafv2_all_genes <- unique(na.omit(c(ccafv2_marker_genes, ccafv2_u5_genes)))

ccafv2_all_genes <- ccafv2_all_genes[nzchar(ccafv2_all_genes)]

ccafv2_in_sct    <- intersect(ccafv2_all_genes, rownames(manno_dataset[["SCT"]]))

length(ccafv2_all_genes) # Total unique mouse symbols across classifier + U5 reference

# 1162

length(ccafv2_in_sct)    # Subset present in manno_dataset SCT assay

# 1086 ((1086/1162)*100 = 93,5%) ccAFv2 needs a 80% of the marker genes to be present for the results to be reliable

# 3. Append Pearson residuals for all ccAFv2 genes missing from the top 3,000 HVGs
#    Avoids re-running full SCTransform across all ~25k genes (which would exceed R's 32-bit dense
#    matrix index limit on 292,495 cells) and prevents 'subscript out of bounds' inside PredictCellCycle().

# it needed to add 808 genes (278 were already inside the most variable genes)

manno_dataset <- GetResidual(
  object        = manno_dataset,
  features      = ccafv2_in_sct,
  assay         = "SCT",
  replace.value = FALSE,
  verbose       = TRUE
)

# Release temporary memory before neural network inference

gc()

# Audit scale.data dimensions after appending ccAFv2 genes (expected: ~3,500-3,900 x 292,495)

dim(LayerData(manno_dataset, assay = "SCT", layer = "scale.data")) # [1] 3808 292495

# 4. Run ccAFv2 cell cycle state classification
# Key parameter notes:
# - species = "mouse", gene_id = "symbol": matches mm10 MGI symbols ("Ptk6", "Aqp8"...) against the "mouse_symbol" column in ccAFv2's internal tables.
# - threshold = 0.5: likelihood cutoff; cells whose maximum state probability is below 0.5 are labeled "Unknown".
# - include_g0 = TRUE: keeps "Neural G0" separate from "G1" and "Late G1" (essential for developing brain atlases).
# - do_sctransform = FALSE: uses our pre-computed SCT 'scale.data' layer enriched via GetResidual() above.
#   Check that console output reports > 689 marker genes (80% minimum reliability cutoff).

set.seed(42)
manno_dataset <- PredictCellCycle(
  seurat_obj     = manno_dataset,
  threshold      = 0.5,
  include_g0     = TRUE,
  do_sctransform = FALSE,
  assay          = "SCT",
  layer          = "scale.data",
  species        = "mouse",
  gene_id        = "symbol",
  spatial        = FALSE
)

# Running ccAFv2:
  # Total possible marker genes for this classifier: 861
  # Marker genes present in this dataset: 798 (92,7%)
  # Missing marker genes in this dataset: 62
  # The number of projection genes found in the new data is 485.
  # Predicting cell cycle state probabilities...
  # Choosing cell cycle state...
  # Adding probabilities and predictions to metadata
  # Done

# Record actual console marker overlap output here after running on La Manno (2021):
# Reliability guideline from Plaisier Lab: predictions degrade if <= 689 marker genes (80%) are present.

# 5. Verify that 'ccAFv2' prediction and state probability columns were added to metadata

colnames(manno_dataset@meta.data)

# [43] "nFeature_SCT"       "sample_channel"     "Neural.G0"         
# [46] "G1"                 "G2.M"               "Late.G1"           
# [49] "M.Early.G1"         "S"                  "S.G2"              
# [52] "ccAFv2" 

# 6. Inspect cell counts and percentages per predicted cell cycle state

table(manno_dataset$ccAFv2, useNA = "ifany")

# Neural G0         G1    Late G1          S       S/G2       G2/M   M/Early G1 
#     12618     192309        276      15529        359      30177        23288 
# Unknown 
#   17939

round(prop.table(table(manno_dataset$ccAFv2, useNA = "ifany")) * 100, 2)

# Neural G0         G1    Late G1          S       S/G2       G2/M   M/Early G1 
#      4.31      65.75       0.09       5.31       0.12      10.32         7.96 
# Unknown 
#    6.13 

# 7. Cross-validate ccAFv2 states against the original Manno (2021) annotation (IsCycling: 0 vs 1)

cc_vs_manno <- table(ccAFv2 = manno_dataset$ccAFv2, IsCycling = manno_dataset$IsCycling, useNA = "ifany")
cc_vs_manno

           # IsCycling
# ccAFv2      0        1
 # Neural G0  11424    1194
 # G1         183975   8334
 # Late G1       189    87
 # S              95  15434
 # S/G2            0    359
 # G2/M          308  29869
 # M/Early G1   1801  21487
 # Unknown      1973  15966

round(prop.table(cc_vs_manno, margin = 1) * 100, 1) # Row-wise % cycling within each ccAFv2 state

            # IsCycling
# ccAFv2           0     1
  # Neural G0   90.5   9.5
  #  G1         95.7   4.3
  # Late G1     68.5  31.5
  # S            0.6  99.4
  # S/G2         0.0 100.0
  # G2/M         1.0  99.0
  # M/Early G1   7.7  92.3
  # Unknown     11.0  89.0

# 8. Evaluate likelihood threshold sensitivity and save plot to disk (cluster-safe)

p_thresh <- ThresholdPlot(manno_dataset)
ggsave(
  filename = "/users/genomics/cristina/ccAFv2_manno/plots/ccAFv2_threshold_plot.png",
  plot     = p_thresh,
  width    = 8,
  height   = 5,
  dpi      = 150
)

# If a different likelihood threshold is chosen after inspecting ccAFv2_threshold_plot.png, reassign the updated object:
# manno_dataset <- AdjustCellCycleThreshold(manno_dataset, threshold = 0.5)

# 9. Visualize cell cycle states on dimensionality reduction (requires a pre-computed UMAP/tSNE reduction in the object)

Reductions(manno_dataset) # Check whether UMAP/tSNE already exists in the object

# p_umap <- DimPlot.ccAFv2(manno_dataset)
# ggsave("/users/genomics/cristina/ccAFv2_manno/plots/ccAFv2_umap.png", plot = p_umap, width = 8, height = 6, dpi = 150)

# 10. Save lightweight metadata predictions first (fast to reload for downstream stats, QC/batch checks, and plots)

ccafv2_cols <- grep("^ccAFv2$|^Neural\\.G0$|^G1$|^Late\\.G1$|^S$|^S\\.G2$|^G2\\.M$|^M\\.Early\\.G1$|^Unknown$",
                    colnames(manno_dataset@meta.data), value = TRUE)
meta_keep <- intersect(
  c("Class", "Subclass", "Age", "PseudoAge", "Region", "Chemistry", "sample_channel", "IsCycling", "CellCycle", ccafv2_cols),
  colnames(manno_dataset@meta.data)
)
saveRDS(
  manno_dataset@meta.data[, meta_keep, drop = FALSE],
  file = "/users/genomics/cristina/ccAFv2_manno/manno_ccAFv2_predictions_metadata.rds"
)

# 11. Save final Seurat object including SCT assay, QC metrics, and ccAFv2 predictions

saveRDS(manno_dataset, file = "/users/genomics/cristina/ccAFv2_manno/manno_dataset_ccAFv2.rds", compress = FALSE)

sessionInfo()