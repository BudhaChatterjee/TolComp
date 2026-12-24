# Hallmarks of CD4 T cell adaptive tolerance

The data and scripts of this repository generate the figures  of the following manuscript: Chronically stimulated CD4 T cells acquire a molecular signature of tolerance that overlaps with T follicular helper differentiation. Zachary Fasana, Budha Chatterjee, Michelle Radov, Courtney A. Matson, Nicole Flegel, Gabrielle C. McBroom, Carly Blair, Katrina Gorga, Yuko Ohta, Elizabeth M. Hill, Nevil J. Singh.

Before running the R markdown files in this repository, please download the single cell data as a Seurat object in rds format from the Releases section of this repository and keep this object within a directory named "data" in your local directory.

## Summary

#### 01_Feature_Plots.Rmd: 
This markdown generates the feature plots of Pdcd1, Lag3 etc (main text figure 3B).

#### 02_PCA_and_Density_Visualizations.Rmd: 
Use this markdown to regenerate the PCA plot (main text figure 3C) and the density plots (main text figure 3A).

#### 03_Signature_Dot_Plots.Rmd:
This markdown generates the dot plot of gene expression for the numeric clusters and arranges them hierarchically (main text figure 4B). It also generates the associated dendrograms.

#### 04_Differential_Expression.Rmd:


#### 05_Differential_Abundance.Rmd: 
This markdown generates the stacked bar diagrams of differential abundance analysis (main text figure 4C, S7B).

#### 06_Differential_Expression_Naive.Rmd:


#### 07_Violins_Combined.Rmd


#### 08_RAS_GSEA.Rmd:


#### 09_Polyclonal_Repertoire.Rmd:
Run this code to regenerate the figures related to signatures of adaptive tolerance in polyclonal CD4 T cell dataset. It loads the polyclonal CD4 data, calculates the tolerance signature in it (main text figure 8B), it explores the gene expression signature in the clusters of this polyclonal data (main text figure 8C). It further generates the feature plots and the correlation analysis for 16 different genes (main text figure 8D, E, supplementary figure 10).




