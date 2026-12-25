library(ggplot2)
library(dplyr)
library(tidyr)
library(rstatix)
library(ggpubr)
library(svglite)
library(tidytext)
library(cowplot)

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

#Figure S4A: GTEx expression

# 1. Read gene-level median expression

gene_expr <- read.csv(
  "data/FigureS4A_gene_expression.csv",
  stringsAsFactors=FALSE,
  check.names=FALSE
)

required <- c(
  "Gene","Group","Brain_TPM","Other_TPM"
)

stopifnot(
  all(required %in% names(gene_expr)),
  !anyDuplicated(gene_expr$Gene),
  all(is.finite(gene_expr$Brain_TPM)),
  all(is.finite(gene_expr$Other_TPM)),
  all(gene_expr$Brain_TPM>=0),
  all(gene_expr$Other_TPM>=0)
)

group_order <- c(
  "Control","Hotspot","NDD_associated"
)

gene_expr$Group <- factor(
  gene_expr$Group,
  levels=group_order
)

stopifnot(!anyNA(gene_expr$Group))

print(table(gene_expr$Group))

# 2. Transform expression values

expr_long <- gene_expr %>%
  pivot_longer(
    cols=c(Brain_TPM,Other_TPM),
    names_to="Tissue_group",
    values_to="TPM"
  ) %>%
  mutate(
    Tissue_group=factor(
      Tissue_group,
      levels=c("Brain_TPM","Other_TPM"),
      labels=c("Brain tissues","Other tissues")
    ),
    logTPM=log10(TPM+1)
  )

# 3. Overall comparisons

kw <- expr_long %>%
  group_by(Tissue_group) %>%
  kruskal_test(logTPM~Group)

# 4. Pairwise comparisons within each tissue group

dunn <- expr_long %>%
  group_by(Tissue_group) %>%
  dunn_test(
    logTPM~Group,
    p.adjust.method="BH"
  ) %>%
  ungroup()

stopifnot(nrow(kw)==2,nrow(dunn)==6)

print(kw)
print(dunn)

write.csv(
  kw,
  "output/FigureS4A_Kruskal_Wallis.csv",
  row.names=FALSE
)

write.csv(
  dunn,
  "output/FigureS4A_Dunn.csv",
  row.names=FALSE
)

# 5. Prepare significance annotations

max_values <- expr_long %>%
  group_by(Tissue_group) %>%
  summarise(
    ymax=max(logTPM),
    .groups="drop"
  )

dunn_plot <- dunn %>%
  left_join(max_values,by="Tissue_group") %>%
  group_by(Tissue_group) %>%
  mutate(
    Signif=case_when(
      p.adj<0.001~"***",
      p.adj<0.01~"**",
      p.adj<0.05~"*",
      TRUE~"ns"
    ),
    y.position=ymax+case_when(
      group1=="Control" &
        group2=="Hotspot"~0.15,
      group1=="Hotspot" &
        group2=="NDD_associated"~0.35,
      TRUE~0.55
    )
  ) %>%
  ungroup()

colors <- c(
  "Control"="#377EB8",
  "Hotspot"="#E69F00",
  "NDD_associated"="#D73027"
)

# 6. Violin plot

pS4a <- ggplot(
  expr_long,
  aes(x=Group,y=logTPM,fill=Group)
)+
  geom_violin(
    scale="width",trim=TRUE
  )+
  geom_boxplot(
    width=0.15,outlier.shape=NA,
    fill="white",color="black"
  )+
  facet_grid(.~Tissue_group)+
  scale_fill_manual(values=colors)+
  scale_x_discrete(
    labels=c(
      "Control","Hotspot","NDD-associated"
    )
  )+
  stat_pvalue_manual(
    dunn_plot,
    label="Signif",
    xmin="group1",
    xmax="group2",
    y.position="y.position",
    hide.ns=TRUE,
    inherit.aes=FALSE,
    tip.length=0.01
  )+
  labs(
    x=NULL,
    y="log10(Median TPM + 1)"
  )+
  theme_classic(base_size=10)+
  theme(
    legend.position="none",
    strip.background=element_blank(),
    strip.text=element_text(face="bold"),
    axis.text.x=element_text(
      angle=30,hjust=1,color="black"
    ),
    axis.text.y=element_text(color="black")
  )

save_plot(
  pS4a,
  "FigureS4A_Brain_vs_Other_expression",
  14,8
)

#Figure S4B: cell-type module scores
# 7. Read recalculated or deposited statistics

score_file <- if(
  file.exists("output/scRNA_bubble.csv")
){
  "output/scRNA_bubble.csv"
} else {
  "data/scRNA_bubble.csv"
}

message("Using module score statistics from: ",score_file)

s <- read.csv(
  score_file,
  stringsAsFactors=FALSE
)

stopifnot(
  all(c("Class","Celltype","Mean_Z","P","FDR")
      %in% names(s)),
  nrow(s)==21,
  all(is.finite(s$Mean_Z)),
  all(s$FDR>=0 & s$FDR<=1)
)

class_order <- c(
  "Both","Denovonear-only","3D-CLUMP-only"
)

cell_order <- c(
  "Excitatory neuron",
  "Radial glia",
  "Inhibitory neuron",
  "Fibroblast",
  "Microglia",
  "Vascular-associated cell",
  "OPC-like cells"
)

s$Class <- factor(
  s$Class,levels=rev(class_order)
)

s$Celltype <- factor(
  s$Celltype,levels=cell_order
)

stopifnot(
  !anyNA(s$Class),
  !anyNA(s$Celltype),
  !anyDuplicated(s[c("Class","Celltype")])
)

s$Significance <- ifelse(
  s$FDR<0.001,"***",
  ifelse(s$FDR<0.01,"**",
         ifelse(s$FDR<0.05,"*",""))
)

s$Bubble_size <- pmin(
  -log10(pmax(s$FDR,.Machine$double.xmin)),
  10
)

z_limit <- max(0.5,max(abs(s$Mean_Z)))

# 8. Bubble plot

pS4b <- ggplot(
  s,aes(x=Celltype,y=Class)
)+
  geom_point(
    aes(size=Bubble_size,fill=Mean_Z),
    shape=21,color="grey25",stroke=0.35
  )+
  geom_text(
    aes(label=Significance),
    color="black",size=3.3,fontface="bold"
  )+
  scale_y_discrete(
    labels=c(
      "Both"="Both-supported",
      "Denovonear-only"="Denovonear-supported",
      "3D-CLUMP-only"="3D-CLUMP-supported"
    )
  )+
  scale_fill_gradient2(
    low="#4575B4",mid="#F7F7F7",
    high="#D73027",
    midpoint=0,
    limits=c(-z_limit,z_limit),
    name="Mean Z-score"
  )+
  scale_size_continuous(
    range=c(2.5,12),
    limits=c(0,10),
    breaks=c(1,2,3,5,10),
    name=expression(-log[10]("BH-adjusted P"))
  )+
  labs(x=NULL,y=NULL)+
  theme_classic(base_size=11)+
  theme(
    axis.line=element_blank(),
    axis.ticks=element_blank(),
    panel.grid=element_blank(),
    axis.text.x=element_text(
      angle=35,hjust=1,size=9
    ),
    legend.position="right"
  )

save_plot(
  pS4b,"FigureS4B_scRNA_bubble",16,8
)

#Figure S4C-D: functional enrichment
# 9. Read enrichment results

z <- read.csv(
  "data/Enrichment_plot.csv",
  stringsAsFactors=FALSE,
  check.names=FALSE
)

required <- c(
  "Analysis","Database","Class","Description",
  "GeneRatio_num","Count","FDR"
)

stopifnot(
  all(required %in% names(z)),
  all(z$GeneRatio_num>=0),
  all(z$Count>=0),
  all(z$FDR>=0 & z$FDR<=1),
  setequal(unique(z$Analysis),
           c("methods","annotation"))
)

z <- z %>% filter(FDR<0.05)

# 10. Generate enrichment plots

for(analysis in c("methods","annotation")){

  d <- z[z$Analysis==analysis,,drop=FALSE]

  if(analysis=="methods"){

    db_order <- c("GO_BP","KEGG","DisGeNET")
    panel <- "FigureS4C"

  } else {

    db_order <- c("GO_MF","KEGG","DisGeNET")
    panel <- "FigureS4D"
  }

  plots <- lapply(db_order,function(db){

    g <- d[d$Database==db,,drop=FALSE]

    if(nrow(g)==0){
      return(
        ggplot()+theme_void()+labs(title=db)
      )
    }

    g$Class <- factor(
      g$Class,levels=unique(g$Class)
    )

    g$Term <- tidytext::reorder_within(
      g$Description,
      g$GeneRatio_num,
      g$Class
    )

    ggplot(g,aes(x=GeneRatio_num,y=Term))+
      geom_point(
        aes(size=Count,fill=FDR),
        shape=21,color="black",stroke=0.3
      )+
      scale_size(
        range=c(3,8),name="Count"
      )+
      scale_fill_gradient(
        low="#2166AC",high="#B2182B",
        name="BH-adjusted P"
      )+
      tidytext::scale_y_reordered()+
      facet_grid(
        Class~.,
        scales="free_y",space="free_y"
      )+
      labs(
        x="Gene ratio",y=NULL,title=db
      )+
      theme_classic(base_size=10)+
      theme(
        strip.text=element_text(face="bold"),
        plot.title=element_text(face="bold"),
        axis.text.y=element_text(size=8)
      )
  })

  p <- cowplot::plot_grid(
    plotlist=plots,
    nrow=1,align="h",axis="tb"
  )

  save_plot(
    p,
    paste0(panel,"_enrichment"),
    52,18
  )
}
