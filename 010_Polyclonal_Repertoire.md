Polyclonal Repertoire
================

This markdown is for searching the signature of adaptive tolerance in
polyclonal CD4 T cells.

Load packages.

``` r
library(Seurat)
library(ggplot2)
library(ggpubr)
library(openxlsx)
library(ggdendro)
```

Load the polyclonal CD4 data.

``` r
CD4_poly <- readRDS("./data/CD4_polyclonal.rds")
```

Cluster names table

“5” -\> “T1” “9” -\> “T2” “11” -\> “T3” “21” -\> “T4” “25” -\> “T5” “26”
-\> “T6” “30” -\> “T7”

Function for making signature dot plots.

``` r
generate_sig_dotplot <- function(markers, seurat_obj, obj_name)
{
  Idents(seurat_obj) <- "rpca_clusters_T_cell"
  DefaultAssay(seurat_obj) <- "RNA"
  
  sig_dotplot <- DotPlot(seurat_obj, scale = FALSE, features = markers, cols = "RdBu") + coord_flip()
  name_string <- paste0(obj_name, "_sig_dotplot")
  assign(name_string, sig_dotplot, envir = .GlobalEnv)
  
  sig_dotplot_data <- sig_dotplot$data
  colnames(sig_dotplot_data) <- c("Ave.Exp", "Pct.Exp", "Gene", "ClustID", "Ave.Exp.Scaled")
  
  # Prepare scaled avg expression as matrix
  temp_dp_data1 <- sig_dotplot_data[, -c(1, 2)]  # remove Ave.Exp and Pct.Exp columns
  temp_dp_data1 <- tidyr::pivot_wider(temp_dp_data1, names_from = ClustID, values_from = Ave.Exp.Scaled)
  rownames_temp_dp_data1 <- temp_dp_data1$Gene
  temp_dp_data1 <- temp_dp_data1[, -1]  # remove Gene column
  rownames(temp_dp_data1) <- rownames_temp_dp_data1
  mat1 <- as.matrix(temp_dp_data1)
  
  # Prepare pct expression as matrix
  temp_dp_data2 <- sig_dotplot_data[, -c(1, 5)]  # remove Ave.Exp and Ave.Exp.Scaled columns
  temp_dp_data2 <- tidyr::pivot_wider(temp_dp_data2, names_from = ClustID, values_from = Pct.Exp)
  rownames_temp_dp_data2 <- temp_dp_data2$Gene
  temp_dp_data2 <- temp_dp_data2[, -1]  # remove Gene column
  rownames(temp_dp_data2) <- rownames_temp_dp_data2
  mat2 <- as.matrix(temp_dp_data2)
  
  # Multiply matrices element-wise
  conj_mat <- mat1 * mat2
  
  # Perform clustering
  clust_rows <- hclust(dist(conj_mat))
  clust_cols <- hclust(dist(t(conj_mat)))
  
  # Reorder factors in the data
  sig_dotplot_data$Gene <- factor(sig_dotplot_data$Gene, levels = clust_rows$labels[clust_rows$order])
  sig_dotplot_data$ClustID <- factor(sig_dotplot_data$ClustID, levels = clust_cols$labels[clust_cols$order])
  
    # Generate dendrograms for both dimensions
  ggdendro_plot1 <- ggdendrogram(clust_rows, labels = FALSE) + coord_flip() + 
                theme(axis.text.x = element_text(size = 0)) +
                theme(axis.text.y = element_text(size = 0))
  ggdendro_plot2 <- ggdendrogram(clust_cols, labels = FALSE) + 
                theme(axis.text.x = element_text(size = 0)) +
                theme(axis.text.y = element_text(size = 0))
  print(ggdendro_plot1)
  print(ggdendro_plot2)
  
  # Plot with ggplot
  sig_dp_graph <- ggplot(sig_dotplot_data, aes(x = ClustID, y = Gene, size = Pct.Exp)) + 
                  geom_point(aes(colour = Ave.Exp.Scaled), shape = 16) +
                  geom_point(shape = 1, colour = "white") +
                  scale_color_gradientn(colours = c("#1bff94", "#1b27ff")) +
                  theme_grey() +
                  theme(legend.position = 'left',
                  panel.grid.major = element_line(color = "darkgrey"),
                  panel.grid.minor = element_line(color = "darkgrey"))
  
  return(list(sig_dp_graph, ggdendro_plot1, ggdendro_plot2))
}
```

Calculate and plot the signature dot plot.

``` r
Markers <- c("Gzmb", "Nkg7", "Ifng", "Tnf", "Sostdc1", "Entpd1", "Nt5e", 
             "Izumo1r", "Pdcd1", "Tcf7", "Tox", "Slamf6", "Sell",
             "Klf2", "Ccr7", "Nr4a1", "Bcl6", "Icos", "Ctla4",
             "Cd69", "Cd28", "Cd44", "Irf4", "Foxp3", "Il7r")
plotout <- generate_sig_dotplot(Markers, CD4_poly, "Tcell") 
```

    ## Warning: Setting row names on a tibble is deprecated.
    ## Setting row names on a tibble is deprecated.

![](010_Polyclonal_Repertoire_files/figure-gfm/unnamed-chunk-102-1.png)<!-- -->![](010_Polyclonal_Repertoire_files/figure-gfm/unnamed-chunk-102-2.png)<!-- -->

``` r
plot(plotout[[1]])
```

![](010_Polyclonal_Repertoire_files/figure-gfm/unnamed-chunk-102-3.png)<!-- -->

Get the chronic signature from the supplementary item.

``` r
df <- read.xlsx("./data/Supplemental_File_3.xlsx", sheet = "a15_vs_c15 total cells")
df_arrange <- df[order(df$log2FoldChange, decreasing = TRUE),]
df_arrange <- df_arrange[-which(df_arrange$log2FoldChange<0),]

top250 <- df_arrange$gene[1:250]
```

Next, calculate and add the 250 signature module score.

``` r
CD4_poly <- AddModuleScore(CD4_poly, assay = "RNA", features = list(top250), name = "top250")
```

Plot the 250 signature.

``` r
seuratobj <- CD4_poly
genename <- "top2501"
def_assay <- "RNA"
ptsize <- 1.5

DefaultAssay(seuratobj) <- def_assay
expression_val <- FetchData(object = seuratobj, vars = genename)

expression_val[expression_val[,1] == 0,] <- NA 
seuratobj[[paste0(genename, "ref_plot")]] <- expression_val

temp_plot <- FeaturePlot(seuratobj, features = paste0(genename, "ref_plot"), 
                         reduction = "umap.rpca",
            cols = c("lightgrey", "blue"), combine = FALSE)

temp_plot_shuffle <- temp_plot[[1]]

dframe <- temp_plot_shuffle$data

dframe_na <- dframe[is.na(dframe[[paste0(genename, "ref_plot")]]) == TRUE,]
dframe_real <- dframe[is.na(dframe[[paste0(genename, "ref_plot")]]) == FALSE,]
dframe_real[[paste0(genename, "ref_plot")]] <- as.numeric(dframe_real[[paste0(genename, "ref_plot")]])
dframe_real <- dframe_real[order(dframe_real[[paste0(genename, "ref_plot")]]),]

build_custom <- ggplot(NULL, aes(x, y)) +
  geom_point(data = dframe_na, aes(umaprpca_1, umaprpca_2), color = "gray75", size = ptsize/2) +
  geom_point(data = dframe_real, aes(umaprpca_1, umaprpca_2, color = .data[[paste0(genename, "ref_plot")]]), size = ptsize) +
  scale_color_gradientn(colours = c("black","red","yellow")) +
  theme_bw() + ylim(c(-12.5, 0)) + xlim(c(0, 12.5)) +
  theme(line = element_blank(),
        text = element_blank(),
        title = element_blank())

plot(build_custom)
```

![](010_Polyclonal_Repertoire_files/figure-gfm/unnamed-chunk-105-1.png)<!-- -->

Function for refined feature plot.

``` r
refined_featureplot <- function(seuratobj, genename, def_assay, ptsize) {
  
DefaultAssay(seuratobj) <- def_assay
expression_val <- FetchData(object = seuratobj, vars = genename)

expression_val[expression_val[,1] == 0,] <- NA 
seuratobj[[paste0(genename, "ref_plot")]] <- expression_val

temp_plot <- FeaturePlot(seuratobj, features = paste0(genename, "ref_plot"), 
                         reduction = "umap.rpca",
            cols = c("lightgrey", "blue"), combine = FALSE)

temp_plot_shuffle <- temp_plot[[1]]

dframe <- temp_plot_shuffle$data

dframe_na <- dframe[is.na(dframe[[paste0(genename, "ref_plot")]]) == TRUE,]
dframe_real <- dframe[is.na(dframe[[paste0(genename, "ref_plot")]]) == FALSE,]
dframe_real[[paste0(genename, "ref_plot")]] <- as.numeric(dframe_real[[paste0(genename, "ref_plot")]])
dframe_real <- dframe_real[order(dframe_real[[paste0(genename, "ref_plot")]]),]
#dframe_real$orderrank <- rank(dframe_real[[paste0(genename, "ref_plot")]],ties.method="first")

build_custom <- ggplot(NULL, aes(x, y)) +
  geom_point(data = dframe_na, aes(umaprpca_1, umaprpca_2), color = "gray75", size = ptsize/2) +
  geom_point(data = dframe_real, aes(umaprpca_1, umaprpca_2, color = .data[[paste0(genename, "ref_plot")]]), size = ptsize) +
  scale_color_gradientn(colours = c("black","red","yellow")) +
  theme_bw() +
  theme(line = element_blank(),
        text = element_blank(),
        title = element_blank())

return(build_custom)
}
```

Foxp3 feature plot.

``` r
Foxp3_plot <- refined_featureplot(CD4_poly, "Foxp3", "RNA", 1.5)
plot(Foxp3_plot)
```

![](010_Polyclonal_Repertoire_files/figure-gfm/unnamed-chunk-107-1.png)<!-- -->

Calculate correlation.

``` r
corrplots <- function(seurat_obj, cluster_id, metadata_var, gene) {

Idents(seurat_obj) <- "rpca_clusters_T_cell"
cluster_obj <- subset(seurat_obj, idents = cluster_id)

# Extract gene expression and metadata
df <- FetchData(cluster_obj, vars = c(gene, metadata_var),
  assay = "RNA", layer = "count")

# Remove missing values
df <- na.omit(df)

# Calculate Spearman correlation
cor_result <- cor.test(df[[gene]], df[[metadata_var]], method = "spearman", exact = FALSE)

# View results
print(cor_result)

plotout <- ggplot(df, aes(x = .data[[gene]],
               y = .data[[metadata_var]])) +
  geom_point(alpha = 0.4, size = 0.8) +
  geom_smooth(method = "loess", se = FALSE, span = 1, linetype = "dashed") +
  theme_classic() +
  labs(x = paste0(gene, " expression"), y = metadata_var,
    title = paste("Cluster", cluster_id),
    subtitle = paste0("Spearman rho = ",
      round(unname(cor_result$estimate), 3), ", p = ",
      signif(cor_result$p.value, 3)))

return(plotout)
}
```

Generate the correlation plots next.

``` r
plot1 <- corrplots(CD4_poly, "11", "top2501", "Foxp3")
```

    ## 
    ##  Spearman's rank correlation rho
    ## 
    ## data:  df[[gene]] and df[[metadata_var]]
    ## S = 613030569, p-value = 0.9614
    ## alternative hypothesis: true rho is not equal to 0
    ## sample estimates:
    ##          rho 
    ## -0.001234454

``` r
plot2 <- corrplots(CD4_poly, "11", "top2501", "Pdcd1")
```

    ## 
    ##  Spearman's rank correlation rho
    ## 
    ## data:  df[[gene]] and df[[metadata_var]]
    ## S = 374163627, p-value < 2.2e-16
    ## alternative hypothesis: true rho is not equal to 0
    ## sample estimates:
    ##       rho 
    ## 0.3888959

``` r
plot3 <- corrplots(CD4_poly, "11", "top2501", "Icos")
```

    ## 
    ##  Spearman's rank correlation rho
    ## 
    ## data:  df[[gene]] and df[[metadata_var]]
    ## S = 536966209, p-value = 1.26e-06
    ## alternative hypothesis: true rho is not equal to 0
    ## sample estimates:
    ##       rho 
    ## 0.1229979

``` r
plot4 <- corrplots(CD4_poly, "11", "top2501", "Entpd1")
```

    ## 
    ##  Spearman's rank correlation rho
    ## 
    ## data:  df[[gene]] and df[[metadata_var]]
    ## S = 560775703, p-value = 0.0009425
    ## alternative hypothesis: true rho is not equal to 0
    ## sample estimates:
    ##      rho 
    ## 0.084111

``` r
plot5 <- corrplots(CD4_poly, "11", "top2501", "Ctla4")
```

    ## 
    ##  Spearman's rank correlation rho
    ## 
    ## data:  df[[gene]] and df[[metadata_var]]
    ## S = 495207553, p-value = 3.607e-14
    ## alternative hypothesis: true rho is not equal to 0
    ## sample estimates:
    ##       rho 
    ## 0.1912004

``` r
plot6 <- corrplots(CD4_poly, "11", "top2501", "Nt5e")
```

    ## 
    ##  Spearman's rank correlation rho
    ## 
    ## data:  df[[gene]] and df[[metadata_var]]
    ## S = 480006462, p-value < 2.2e-16
    ## alternative hypothesis: true rho is not equal to 0
    ## sample estimates:
    ##       rho 
    ## 0.2160277

``` r
plot7 <- corrplots(CD4_poly, "11", "top2501", "Izumo1r")
```

    ## 
    ##  Spearman's rank correlation rho
    ## 
    ## data:  df[[gene]] and df[[metadata_var]]
    ## S = 400375693, p-value < 2.2e-16
    ## alternative hypothesis: true rho is not equal to 0
    ## sample estimates:
    ##       rho 
    ## 0.3460849

``` r
plot8 <- corrplots(CD4_poly, "11", "top2501", "Slamf6")
```

    ## 
    ##  Spearman's rank correlation rho
    ## 
    ## data:  df[[gene]] and df[[metadata_var]]
    ## S = 555348864, p-value = 0.0002551
    ## alternative hypothesis: true rho is not equal to 0
    ## sample estimates:
    ##        rho 
    ## 0.09297441

``` r
plot9 <- corrplots(CD4_poly, "11", "top2501", "Tcf7")
```

    ## 
    ##  Spearman's rank correlation rho
    ## 
    ## data:  df[[gene]] and df[[metadata_var]]
    ## S = 604262273, p-value = 0.6075
    ## alternative hypothesis: true rho is not equal to 0
    ## sample estimates:
    ##       rho 
    ## 0.0130864

``` r
plot10 <- corrplots(CD4_poly, "11", "top2501", "Tox") 
```

    ## 
    ##  Spearman's rank correlation rho
    ## 
    ## data:  df[[gene]] and df[[metadata_var]]
    ## S = 299474830, p-value < 2.2e-16
    ## alternative hypothesis: true rho is not equal to 0
    ## sample estimates:
    ##       rho 
    ## 0.5108816

``` r
plot11 <- corrplots(CD4_poly, "11", "top2501", "Il7r")
```

    ## 
    ##  Spearman's rank correlation rho
    ## 
    ## data:  df[[gene]] and df[[metadata_var]]
    ## S = 779708783, p-value < 2.2e-16
    ## alternative hypothesis: true rho is not equal to 0
    ## sample estimates:
    ##        rho 
    ## -0.2734623

``` r
plot12 <- corrplots(CD4_poly, "11", "top2501", "Cd44")
```

    ## 
    ##  Spearman's rank correlation rho
    ## 
    ## data:  df[[gene]] and df[[metadata_var]]
    ## S = 632667445, p-value = 0.191
    ## alternative hypothesis: true rho is not equal to 0
    ## sample estimates:
    ##         rho 
    ## -0.03330645

``` r
plot13 <- corrplots(CD4_poly, "11", "top2501", "Cxcr5")
```

    ## 
    ##  Spearman's rank correlation rho
    ## 
    ## data:  df[[gene]] and df[[metadata_var]]
    ## S = 510671135, p-value = 5.427e-11
    ## alternative hypothesis: true rho is not equal to 0
    ## sample estimates:
    ##       rho 
    ## 0.1659445

``` r
plot14 <- corrplots(CD4_poly, "11", "top2501", "Cd28")
```

    ## 
    ##  Spearman's rank correlation rho
    ## 
    ## data:  df[[gene]] and df[[metadata_var]]
    ## S = 565672598, p-value = 0.002774
    ## alternative hypothesis: true rho is not equal to 0
    ## sample estimates:
    ##        rho 
    ## 0.07611313

``` r
plot15 <- corrplots(CD4_poly, "11", "top2501", "Bcl6")
```

    ## 
    ##  Spearman's rank correlation rho
    ## 
    ## data:  df[[gene]] and df[[metadata_var]]
    ## S = 473681469, p-value < 2.2e-16
    ## alternative hypothesis: true rho is not equal to 0
    ## sample estimates:
    ##      rho 
    ## 0.226358

``` r
plot16 <- corrplots(CD4_poly, "11", "top2501", "Sell")
```

    ## 
    ##  Spearman's rank correlation rho
    ## 
    ## data:  df[[gene]] and df[[metadata_var]]
    ## S = 717680897, p-value = 9.908e-12
    ## alternative hypothesis: true rho is not equal to 0
    ## sample estimates:
    ##       rho 
    ## -0.172155

``` r
Fig <- ggarrange(plot1, plot2, plot3, plot4,
          plot5, plot6, plot7, plot8,
          plot9, plot10, plot11, plot12,
          plot13, plot14, plot15, plot16, ncol = 4, nrow = 4)
plot(Fig)
```

![](010_Polyclonal_Repertoire_files/figure-gfm/unnamed-chunk-109-1.png)<!-- -->
