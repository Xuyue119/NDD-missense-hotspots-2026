#Figure S5F: structural descriptors
library(ggplot2)
library(dplyr)
library(svglite)

dir.create("output",recursive=TRUE,showWarnings=FALSE)

# 1. Read structural descriptor statistics

input_file <- "data/FigureS5F_parameters.csv"

if(!file.exists(input_file)){
  stop("Missing input: ",input_file)
}

df <- read.csv(
  input_file,
  stringsAsFactors=FALSE,
  check.names=FALSE
)

required <- c(
  "Parameter","Dimension","SMD",
  "CI_low","CI_high","P","FDR"
)

stopifnot(
  all(required %in% names(df)),
  nrow(df)==27,
  !anyDuplicated(df$Parameter),
  length(unique(df$Dimension))==7,
  !anyNA(df[required]),
  all(df$CI_low<=df$SMD),
  all(df$CI_high>=df$SMD),
  all(df$P>=0 & df$P<=1),
  all(df$FDR>=0 & df$FDR<=1)
)

# 2. Define significance using adjusted P values

df <- df %>%
  mutate(
    Significance=ifelse(
      FDR<0.05,
      "FDR < 0.05",
      "FDR >= 0.05"
    ),
    Stars=case_when(
      FDR<0.001~"***",
      FDR<0.01~"**",
      FDR<0.05~"*",
      TRUE~""
    )
  ) %>%
  arrange(SMD)

df$Parameter <- factor(
  df$Parameter,
  levels=df$Parameter
)

df$Significance <- factor(
  df$Significance,
  levels=c("FDR < 0.05","FDR >= 0.05")
)

# 3. Check significant descriptors

significant <- df %>%
  filter(FDR<0.05)

print(significant)

if(!setequal(as.character(significant$Parameter),"dRSA")){
  warning("Significant descriptors differ from the study results.")
}

# 4. Forest plot

colors <- c(
  "FDR < 0.05"="#C95131",
  "FDR >= 0.05"="#999999"
)

offset <- 0.035*diff(
  range(c(df$CI_low,df$CI_high))
)

pS5f <- ggplot(
  df,
  aes(x=SMD,y=Parameter,color=Significance)
)+
  geom_vline(
    xintercept=0,
    linetype="dashed",
    color="grey50",
    linewidth=0.55
  )+
  geom_segment(
    aes(
      x=CI_low,
      xend=CI_high,
      y=Parameter,
      yend=Parameter
    ),
    linewidth=0.65
  )+
  geom_point(size=2.7)+
  geom_text(
    aes(
      x=CI_high+offset,
      label=Stars
    ),
    size=4,
    fontface="bold",
    show.legend=FALSE
  )+
  scale_color_manual(
    values=colors,
    drop=FALSE
  )+
  scale_x_continuous(
    expand=expansion(mult=c(0.05,0.12))
  )+
  labs(
    x=paste0(
      "Standardized mean difference (95% CI)\n",
      "Non-clustered - Both-clustered"
    ),
    y=NULL,
    color=NULL
  )+
  theme_classic(base_size=10)+
  theme(
    axis.text=element_text(color="black"),
    axis.text.y=element_text(size=8),
    axis.ticks.y=element_blank(),
    axis.line.y=element_blank(),
    legend.position="top",
    legend.text=element_text(size=9),
    plot.margin=margin(6,12,6,6)
  )

print(pS5f)

# 5. Export vector graphics

ggsave("output/FigureS5F_structural_descriptors.svg",pS5f,width=17,height=19,units="cm")
