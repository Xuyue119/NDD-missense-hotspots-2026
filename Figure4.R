rm(list=ls())
setwd(".")

####################Packages and settings####################

library(ggplot2)
library(dplyr)
library(data.table)
library(Matrix)
library(Seurat)
library(svglite)

set.seed(123)
options(timeout=max(3600,getOption("timeout")))

dir.create("output",recursive=TRUE,showWarnings=FALSE)

save_plot <- function(p,filename,width,height){
  print(p)
  for(ext in c("svg","pdf")){
    ggsave(
      file.path("output",paste0(filename,".",ext)),
      plot=p,width=width,height=height,units="cm"
    )
  }
}

get_stars <- function(p){
  ifelse(p<0.001,"***",
         ifelse(p<0.01,"**",
                ifelse(p<0.05,"*","")))
}

####################Figure 4A-B: genetic burden####################

# 1. Read summary statistics

forest <- read.csv(
  "data/Figure4_forest.csv",
  stringsAsFactors=FALSE,
  check.names=FALSE
)

required <- c(
  "Panel","Type","Category","Group","N_genes",
  "Observed","Estimate","CI_low","CI_high",
  "P","FDR"
)

stopifnot(all(required %in% names(forest)))

forest$Category <- gsub(
  "Dual-framework-supported",
  "Both-supported",
  forest$Category,
  fixed=TRUE
)

forest$Category <- gsub(
  "\u2013","-",forest$Category,fixed=TRUE
)

class_order <- c(
  "Both-supported",
  "Denovonear-supported",
  "3D-CLUMP-supported"
)

stopifnot(
  all(is.finite(forest$Estimate)),
  all(forest$CI_low<=forest$Estimate),
  all(forest$CI_high>=forest$Estimate),
  all(forest$FDR>=0 & forest$FDR<=1)
)

# 2. Figure 4A: proband-to-sibling rate ratios

a <- forest %>%
  filter(Panel=="A",Category!="Overall") %>%
  mutate(
    Category=factor(Category,levels=class_order),
    Stars=get_stars(FDR),
    Label=sprintf(
      "%.2f (%.2f-%.2f)",
      Estimate,CI_low,CI_high
    )
  )

stopifnot(
  nrow(a)==3,
  !anyNA(a$Category),
  sum(a$N_genes)==115
)

xmax_a <- max(a$CI_high)

p4a <- ggplot(a,aes(x=Estimate,y=Category))+
  geom_vline(
    xintercept=1,linetype=2,
    color="#9A9A9A",linewidth=0.45
  )+
  geom_segment(
    aes(x=CI_low,xend=CI_high,
        y=Category,yend=Category),
    linewidth=0.6,color="#333333"
  )+
  geom_point(size=2.2,color="#333333")+
  geom_text(
    aes(x=xmax_a*1.08,label=Label),
    hjust=0,size=3
  )+
  geom_text(
    aes(x=xmax_a*1.48,label=Stars),
    hjust=0,size=3.5
  )+
  coord_cartesian(
    xlim=c(min(0.9,min(a$CI_low)*0.95),
           xmax_a*1.60)
  )+
  labs(x="Rate ratio (proband/sibling)",y=NULL)+
  theme_classic(base_size=10)+
  theme(
    axis.text=element_text(color="black"),
    axis.ticks.y=element_blank()
  )

save_plot(p4a,"Figure4A_RR_forest",15,6)

# 3. Figure 4B: observed-to-expected ratios

b <- forest %>%
  filter(Panel=="B") %>%
  mutate(
    Category=factor(
      Category,
      levels=c(class_order,"Overall")
    ),
    Group=factor(Group,levels=c("PRO","SIB")),
    Stars=get_stars(FDR)
  )

stopifnot(
  nrow(b)==8,
  !anyNA(b$Category),
  !anyNA(b$Group),
  !anyDuplicated(b[c("Category","Group")])
)

stopifnot(
  all(abs(b$Observed/b$Expected-b$Estimate)<1e-5)
)

group_colors <- c(
  "PRO"="#C95131",
  "SIB"="#377EB8"
)

pd <- position_dodge(width=0.55)

p4b <- ggplot(
  b,aes(x=Estimate,y=Category,
        color=Group,group=Group)
)+
  geom_vline(
    xintercept=1,linetype=2,
    color="#9A9A9A",linewidth=0.45
  )+
  geom_errorbar(
    aes(xmin=CI_low,xmax=CI_high),
    orientation="y",width=0.12,
    linewidth=0.55,position=pd
  )+
  geom_point(size=2,position=pd)+
  geom_text(
    aes(x=CI_high+0.25,label=Stars),
    position=pd,size=3.3
  )+
  scale_color_manual(
    values=group_colors,
    labels=c("NDD probands","Unaffected siblings")
  )+
  scale_x_continuous(
    expand=expansion(mult=c(0.05,0.12))
  )+
  labs(
    x="Observed-to-expected ratio",
    y=NULL,color=NULL
  )+
  theme_classic(base_size=10)+
  theme(
    axis.text=element_text(color="black"),
    legend.position="top"
  )

save_plot(p4b,"Figure4B_OE_forest",15,8)

####################Figure 4C: GTEx tissue expression####################

# 4. Read expression sampling results

x <- read.csv(
  "data/GTEx_sampling.csv",
  stringsAsFactors=FALSE
)

stopifnot(
  all(c("GeneSet","Tissue","Group",
        "Mean","Lower","Upper") %in% names(x))
)

x <- x %>%
  filter(GeneSet=="115")

if(nrow(x)==0){
  stop("Missing GTEx results for the 115-gene set.")
}

x$Tissue <- factor(x$Tissue,levels=unique(x$Tissue))

x$Group <- factor(
  x$Group,
  levels=c("Control","Hotspot","NDD_associated")
)

stopifnot(
  !anyNA(x$Group),
  all(x$Mean>=0 & x$Mean<=100),
  !anyDuplicated(x[c("Tissue","Group")])
)

colors <- c(
  "Control"="#377EB8",
  "Hotspot"="#E69F00",
  "NDD_associated"="#D73027"
)

p4c <- ggplot(
  x,aes(Tissue,Mean,color=Group,group=Group)
)+
  geom_ribbon(
    data=subset(x,Group!="Hotspot"),
    aes(ymin=Lower,ymax=Upper,fill=Group),
    alpha=0.13,color=NA
  )+
  geom_line(linewidth=0.4)+
  geom_point(size=0.7)+
  scale_color_manual(values=colors)+
  scale_fill_manual(values=colors)+
  scale_y_continuous(
    limits=c(0,100),expand=c(0,0)
  )+
  labs(
    x=NULL,y="Proportion of expressed genes (%)",
    color=NULL,fill=NULL
  )+
  theme_classic(base_size=10)+
  theme(
    axis.text.x=element_text(
      size=6,angle=45,hjust=1
    ),
    legend.position="top"
  )

save_plot(p4c,"Figure4C_GTEx",22,15)

####################Figure 4D: developing human cortex####################

# 5. Download expression data and metadata

expr_file <- "exprMatrix.tsv.gz"
meta_file <- "meta.tsv"
gene_file <- "data/hotspot115_genes.csv"

if(!file.exists(expr_file)){
  download.file(
    "https://cells.ucsc.edu/cortex-dev/exprMatrix.tsv.gz",
    expr_file,mode="wb"
  )
}

if(!file.exists(meta_file)){
  download.file(
    "https://cells.ucsc.edu/cortex-dev/meta.tsv",
    meta_file,mode="wb"
  )
}

# 6. Prepare the expression matrix

mat <- fread(expr_file,check.names=FALSE)

meta <- data.frame(
  fread(meta_file),
  row.names=1,check.names=FALSE
)

genes <- sub(".*\\|","",as.character(mat[[1]]))

if(anyNA(genes) || anyDuplicated(genes) ||
   any(genes=="")){
  stop("Invalid or duplicated gene symbols.")
}

expr <- as.matrix(mat[,-1,with=FALSE])
storage.mode(expr) <- "double"
rownames(expr) <- genes

if(any(!is.finite(expr)) || any(expr<0)){
  stop("Invalid expression values.")
}

if(!setequal(colnames(expr),rownames(meta))){
  stop("Expression and metadata cell identifiers differ.")
}

meta <- meta[colnames(expr),,drop=FALSE]
expr <- Matrix(expr,sparse=TRUE)

rm(mat)
gc()

# 7. Create the Seurat object

so <- CreateSeuratObject(
  counts=expr,
  project="Cortex",
  meta.data=meta,
  min.cells=0,
  min.features=0
)

rm(expr,meta)
gc()

DefaultAssay(so) <- "RNA"

# 8. Cell quality control

so[["pct.RB"]] <- PercentageFeatureSet(
  so,pattern="^RP[LS]"
)

hb <- intersect(
  c("HBA1","HBA2","HBB","HBD","HBE1",
    "HBG1","HBG2","HBM","HBQ1","HBZ"),
  rownames(so)
)

so[["pct.HB"]] <- if(length(hb)>0){
  PercentageFeatureSet(so,features=hb)
} else {
  rep(0,ncol(so))
}

n_before <- ncol(so)

so <- subset(
  so,
  subset=nFeature_RNA>200 &
    nFeature_RNA<10000 &
    pct.RB<7.5 &
    pct.HB<0.05
)

message("Cells before QC: ",n_before)
message("Cells after QC: ",ncol(so))

if(ncol(so)!=4238){
  stop("Unexpected number of cells after quality control.")
}

# 9. Log-transform the normalized UCSC expression matrix

expr_norm <- GetAssayData(
  so,assay="RNA",layer="counts"
)

so <- SetAssayData(
  so,assay="RNA",layer="data",
  new.data=log1p(expr_norm)
)

rm(expr_norm)
gc()

# 10. Dimensionality reduction and clustering

set.seed(123)

so <- FindVariableFeatures(
  so,selection.method="dispersion",
  nfeatures=2000,verbose=FALSE
)

so <- ScaleData(
  so,features=VariableFeatures(so),
  verbose=FALSE
)

so <- RunPCA(
  so,features=VariableFeatures(so),
  npcs=30,verbose=FALSE
)

so <- FindNeighbors(
  so,reduction="pca",dims=1:8,
  verbose=FALSE
)

so <- FindClusters(
  so,resolution=0.1,algorithm=1,
  verbose=FALSE
)

so <- RunTSNE(
  so,reduction="pca",dims=1:8,
  seed.use=123,verbose=FALSE
)

# 11. Identify cluster-specific markers

markers <- FindAllMarkers(
  so,
  only.pos=TRUE,
  min.pct=0.25,
  logfc.threshold=0.1,
  test.use="wilcox",
  slot="data",
  verbose=FALSE
)

if(nrow(markers)==0){
  stop("No cluster-specific markers were identified.")
}

marker_sig <- markers %>%
  filter(p_val_adj<0.05,avg_log2FC>0.25) %>%
  arrange(cluster,p_val_adj,desc(avg_log2FC))

write.csv(
  marker_sig,
  "output/scRNA_cluster_markers.csv",
  row.names=FALSE
)

# 12. Examine established lineage markers

marker_panel <- list(
  Excitatory=c(
    "SLC17A7","SLC17A6","SATB2","TBR1","NEUROD6"
  ),
  Inhibitory=c(
    "GAD1","GAD2","SLC32A1","LHX6","ERBB4"
  ),
  Radial_glia=c(
    "SOX2","HES1","VIM","PAX6","HOPX"
  ),
  Fibroblast=c(
    "COL1A1","COL3A1","DCN","LUM","FMOD"
  ),
  Microglia=c(
    "P2RY12","CX3CR1","C1QA","C1QB","TREM2"
  ),
  Vascular=c(
    "PECAM1","VWF","CLDN5","KDR","FLT1",
    "PDGFRB","RGS5","KCNJ8"
  ),
  OPC=c(
    "PDGFRA","CSPG4","SOX10","OLIG1","OLIG2"
  )
)

marker_genes <- intersect(
  unique(unlist(marker_panel)),
  rownames(so)
)

p_marker <- DotPlot(
  so,features=marker_genes
)+RotatedAxis()

save_plot(p_marker,"scRNA_lineage_markers",32,10)

# 13. Apply the study-specific manual cell annotations

cluster_map <- c(
  "0"="Excitatory neuron",
  "1"="Radial glia",
  "2"="Inhibitory neuron",
  "3"="Fibroblast",
  "4"="Microglia",
  "5"="Vascular-associated cell",
  "6"="OPC-like cells"
)

expected_cells <- c(
  1816,1074,1060,105,84,53,46
)

cluster_sizes <- table(
  factor(
    as.character(so$seurat_clusters),
    levels=names(cluster_map)
  )
)

print(cluster_sizes)

if(!all(as.numeric(cluster_sizes)==expected_cells)){
  stop("Cluster sizes differ. Review markers and cluster identities.")
}

so$celltype <- unname(
  cluster_map[as.character(so$seurat_clusters)]
)

so$celltype <- factor(
  so$celltype,
  levels=unname(cluster_map)
)

stopifnot(!anyNA(so$celltype))

print(table(so$celltype))

Idents(so) <- "celltype"

# 14. Prepare hotspot gene sets

g <- read.csv(
  gene_file,
  stringsAsFactors=FALSE,
  check.names=FALSE
)

stopifnot(all(c("Gene","Class") %in% names(g)))

g$Gene <- trimws(g$Gene)
g$Class <- trimws(g$Class)
g$Class <- gsub("\u2013","-",g$Class,fixed=TRUE)

stopifnot(
  nrow(g)==115,
  !anyDuplicated(g$Gene),
  all(g$Class %in% class_order),
  all(table(factor(g$Class,levels=class_order))==
        c(44,23,48))
)

gene_alias <- c(
  "TAFA4"="FAM19A4",
  "YARS1"="YARS",
  "GALNT17"="WBSCR17",
  "GFUS"="TSTA3",
  "SEPTIN2"="SEPT2",
  "CEMIP2"="TMEM2"
)

convert_gene <- function(x){
  idx <- x %in% names(gene_alias)
  x[idx] <- unname(gene_alias[x[idx]])
  unique(x)
}

hotspot <- intersect(
  convert_gene(g$Gene),
  rownames(so)
)

gene_list <- lapply(
  class_order,
  function(cl){
    intersect(
      convert_gene(g$Gene[g$Class==cl]),
      rownames(so)
    )
  }
)

names(gene_list) <- c(
  "Both","Denovonear-only","3D-CLUMP-only"
)

stopifnot(
  all(lengths(gene_list)>=5),
  setequal(unlist(gene_list),hotspot),
  length(unique(unlist(gene_list)))==
    sum(lengths(gene_list))
)

gene_qc <- data.frame(
  Class=names(gene_list),
  Total=c(44,23,48),
  Detected=lengths(gene_list)
)

print(gene_qc)

write.csv(
  gene_qc,
  "output/scRNA_gene_detection.csv",
  row.names=FALSE
)

# 15. Overall module score

so_overall <- AddModuleScore(
  so,
  features=list(hotspot),
  name="hotspot_module_score",
  assay="RNA",
  slot="data",
  ctrl=100,
  seed=123
)

coords <- Embeddings(
  so_overall,reduction="tsne"
)

plot_data <- data.frame(
  Cell=rownames(coords),
  tSNE_1=coords[,1],
  tSNE_2=coords[,2],
  hotspot_score=so_overall@meta.data[
    rownames(coords),"hotspot_module_score1"
  ],
  Celltype=so_overall@meta.data[
    rownames(coords),"celltype"
  ]
)

stopifnot(all(is.finite(plot_data$hotspot_score)))

# 16. Figure 4D

p4d <- ggplot(
  plot_data,
  aes(tSNE_1,tSNE_2,color=hotspot_score)
)+
  geom_point(size=1.5,alpha=0.8)+
  scale_color_gradient2(
    low="#3B549D",
    mid="#F3EED9",
    high="#B53300",
    midpoint=median(plot_data$hotspot_score)
  )+
  theme_classic()+
  theme(
    axis.line=element_blank(),
    axis.ticks=element_blank(),
    axis.text=element_blank()
  )+
  labs(x=NULL,y=NULL,color="Module score")

save_plot(p4d,"Figure4D_scRNA_tsne",12,10)

write.csv(
  plot_data,
  "output/Figure4D_scRNA_scores.csv",
  row.names=FALSE
)

####################Figure S4B: cell-type comparisons####################

# 17. Class-specific module scores

so_class <- AddModuleScore(
  so,
  features=unname(gene_list),
  name="S4B_Module",
  assay="RNA",
  slot="data",
  ctrl=100,
  seed=123
)

score_cols <- paste0("S4B_Module",1:3)

stopifnot(
  all(score_cols %in% colnames(so_class@meta.data))
)

# 18. Standardize module scores across cells

module_data <- bind_rows(
  lapply(seq_along(gene_list),function(i){
    data.frame(
      Cell=rownames(so_class@meta.data),
      Class=names(gene_list)[i],
      Celltype=as.character(so_class$celltype),
      Score=as.numeric(
        so_class@meta.data[[score_cols[i]]]
      )
    )
  })
) %>%
  group_by(Class) %>%
  mutate(Z_score=as.numeric(scale(Score))) %>%
  ungroup()

stopifnot(all(is.finite(module_data$Z_score)))

# 19. Compare each cell type with all remaining cells

cell_order <- unname(cluster_map)

stats <- bind_rows(
  lapply(names(gene_list),function(cl){

    d <- module_data %>% filter(Class==cl)

    bind_rows(lapply(cell_order,function(ct){

      x <- d$Z_score[d$Celltype==ct]
      y <- d$Z_score[d$Celltype!=ct]

      test <- wilcox.test(
        x,y,alternative="two.sided",
        exact=FALSE
      )

      data.frame(
        Class=cl,
        Celltype=ct,
        N_target=length(x),
        N_other=length(y),
        Mean_Z=mean(x),
        Median_Z=median(x),
        SD_Z=sd(x),
        Mean_Z_other=mean(y),
        Delta_mean_Z=mean(x)-mean(y),
        P=test$p.value
      )
    }))
  })
)

# 20. Benjamini-Hochberg correction across 21 tests

stats$FDR <- p.adjust(stats$P,method="BH")

stopifnot(
  nrow(stats)==21,
  all(stats$N_target+stats$N_other==4238),
  !anyNA(stats$FDR)
)

print(stats)

write.csv(
  stats,
  "output/FigureS4B_statistics.csv",
  row.names=FALSE
)

bubble <- stats %>%
  select(Class,Celltype,Mean_Z,P,FDR)

write.csv(
  bubble,
  "output/scRNA_bubble.csv",
  row.names=FALSE
)

# 21. Compare recalculated and deposited results

if(file.exists("data/scRNA_bubble.csv")){

  reference <- read.csv(
    "data/scRNA_bubble.csv",
    stringsAsFactors=FALSE
  )

  check <- merge(
    bubble,reference,
    by=c("Class","Celltype"),
    suffixes=c("_new","_reference")
  )

  if(nrow(check)!=21 ||
     max(abs(check$Mean_Z_new-
             check$Mean_Z_reference))>1e-6 ||
     max(abs(check$FDR_new-
             check$FDR_reference))>1e-6){

    warning(
      "Recalculated module scores differ from deposited results."
    )
  }
}

capture.output(
  sessionInfo(),
  file="output/Figure4_sessionInfo.txt"
)
