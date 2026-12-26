# Hallmarks of CD4 T cell adaptive tolerance

The data and scripts of this repository generate the figures  of the following manuscript: Chronically stimulated CD4 T cells acquire a molecular signature of tolerance that overlaps with T follicular helper differentiation. Zachary Fasana, Budha Chatterjee, Michelle Radov, Courtney A. Matson, Nicole Flegel, Gabrielle C. McBroom, Carly Blair, Katrina Gorga, Yuko Ohta, Elizabeth M. Hill, Nevil J. Singh.

The single cell data generated and analyzed in this paper is downloadable as a Seurat object in .Rds format from the Releases section of this repository. Before running the R markdown files in this repository, please download and keep this .Rds file within the directory named "data". 

The following are brief descriptions of each markdown file:

#### 001_Feature_Plots.Rmd: 
This markdown generates the feature plots of Pdcd1, Lag3 etc (main text figure 3B).

#### 002_PCA_and_Density_Visualizations.Rmd: 
Use this markdown to regenerate the PCA plot (main text figure 3C) and the density plots (main text figure 3A).

#### 003_Signature_Dot_Plots.Rmd:
This markdown generates the dot plot of gene expression for the numeric clusters and arranges them hierarchically (main text figure 4B). It also generates the associated dendrograms.

#### 004_Differential_Expression.Rmd: 
Use this markdown to carryout the differential gene expression analysis. It pseudo-bulks the whole data, carries out DESeq analysis and generates the volcano plots (main text figure 3D). It also generates waffle plots of differential expression at the cluster level (main text figure 4D) and several cluster-level volcano plots (main text figures 4E, F and supplementary figure 8).

#### 005_Differential_Abundance.Rmd: 
This markdown carries out the differential abundance analysis and generates the visualization (main text figure 4C, S7B).

#### 006_Differential_Expression_Naive.Rmd:
Run this markdown for the comparison of the acute and chronic timepoints with naive. This comparison used Seurat's Findamarkers function for evaluation of the differential expression. It compares all 4 scenarios (A6, A15, C6, C15) with naive cells and generates the waffle plots.

#### 007_RAS_GSEA.Rmd:
Carries out the gene set enrichment analysis of the ranked fold changes, comparing the Tol-polyfx cells (cluster 4) with naive cells (cluster 7) using the Hallmark KRAS signaling geneset.

#### 008_Velocity_analysis.ipynb: 
This python notebook carries out the velocity analysis. It reads the loom files kept in the directory data. These files are zipped - unzip them and keep them in the directory data/loom_files/Extracted before running this notebook. It generates the velocity analysis related figures in the paper (Figure 5).   

#### 009_Polyclonal_Repertoire.Rmd:
Run this markdown to regenerate the figures related to signatures of adaptive tolerance in polyclonal CD4 T cell dataset. It loads the polyclonal CD4 data, calculates the tolerance signature in it (main text figure 8B), and then it explores the gene expression signature in the clusters of this polyclonal data (main text figure 8C). It further generates the feature plots and the correlation analysis for 16 different genes (main text figure 8D, E, supplementary figure 10).




