#### 0. Load packages and functions, define colors ####
library(openxlsx)
library(ggplot2)
library(dplyr)
library(tidyr)
library(ggrepel)
library(tidyverse)
library(patchwork)
library(circlize)
library(ComplexHeatmap)

HI = "#839FBF"
HVI = "#074080"
SLEI = "#DFBFDF"
SLEVI = "#800080"
BF7 = "#88C0C0"
Cross = "grey"
Ancestral = "grey92"
cluster_col <- c("A" = "#086233","B" = "#FF4040","C" = "#FFDF33","D1" = "#4EDDA2","D2" = "#4BAA30",
                 "E2" = "#AA364E","E3" = "#5C1A14","F1" = "#C58F50","F2" = "#325099","F3" = "#8AA3C8")

#### 1. Visualize mAb info ####
#### 1.1 Binder and neutralizer distribution in each cluster ####
mAb_df <- read.xlsx("./DMS/processed_files/mAb_df.xlsx")
sub_mAb_df <- mAb_df[is.na(mAb_df$CohortType) == F,]
sub_mAb_df$manual_assign <- as.character(sub_mAb_df$DMS_cluster)
sub_mAb_df$manual_assign[sub_mAb_df$DMS_cluster %in% c("B", "C", "F3")] <- "B/C/F3"

plot_by_cluster <- function(column, colors, legend_title, y_label,
                            legend_order, legend_labels = names(colors)) {
  counts <- as.data.frame(table(
    sample = factor(sub_mAb_df[[column]], levels = names(colors)),
    cluster = sub_mAb_df$manual_assign
  ))
  ggplot(counts, aes(x = cluster, y = Freq, fill = sample)) +
    geom_col(position = "fill", width = 0.9, colour = "grey90", linewidth = 0.5) +
    scale_y_continuous(
      breaks = seq(0, 1, by = 0.25),
      labels = function(x) x * 100,
      expand = expansion(mult = c(0, 0.02))
    ) +
    scale_fill_manual(
      name = legend_title,
      values = colors,
      breaks = names(colors),
      labels = legend_labels,
      guide = guide_legend(order = legend_order)
    ) +
    labs(x = NULL, y = y_label) +
    theme_classic(base_size = 16) +
    theme(axis.title = element_text(size = 16),axis.line.x = element_line(colour = "black", linewidth = 0.5),
          axis.line.y = element_line(colour = "black", linewidth = 0.5),
      axis.text.x = element_text(
        size = 16, angle = 45, hjust = 1, vjust = 1, colour = "black"
      ),
      axis.text.y = element_text(size = 16,colour = "black"),
      legend.title = element_text(size = 16),
      legend.text = element_text(size = 16),
      legend.key.size = grid::unit(4.5, "mm")
    )
}

p_binding <- plot_by_cluster(
  column = "ImprintingType",
  colors = c("BF.7 specific" = BF7, "Cross" = Cross, "Ancestral" = Ancestral),
  legend_title = "RBD binding specificity",
  y_label = "RBD binding specificity (%)",
  legend_order = 1,
  legend_labels = c("BF.7", "Cross", "Ancestral")
)

p_neut <- plot_by_cluster(
  column = "Neutralizer",
  colors = c("BF.7" = BF7, "Cross" = Cross, "Ancestral" = Ancestral,
             "Non-Neutralizer" = "white"),
  legend_title = "Neutralization specificity",
  y_label = "Neutralization specificity (%)",
  legend_order = 2
)

p_combined <- (p_binding + p_neut + plot_layout(nrow = 1, guides = "collect")) &
  theme(legend.position = "right", legend.box = "vertical")

print(p_combined)

#### 1.2 cluster distribution across 4 cohorts ####
sub_mAb_df$CohortType <- factor(sub_mAb_df$CohortType, levels = c("H-I","SLE-I","H-V3x-I","SLE-V3x-I"))
tt = as.data.frame(round(100*prop.table(x = table(sub_mAb_df$DMS_cluster,sub_mAb_df$CohortType),margin = 2),2))
names(tt) = c("cluster","sample","Freq")
tt$cluster <- factor(tt$cluster, levels = c("F2","F3","B","C","D2","D1","A","E2","E3","F1"))
p <- ggplot(tt,aes(y = Freq, x = sample, fill = cluster)) + geom_bar(stat="identity",width = 0.7)+
  scale_fill_manual(values = c(cluster_col),name = "Cluster") +
  labs(x="", y="Epitope cluster (%)") + 
  theme(axis.title = element_text(size = 16),axis.text.x = element_text(size = 16, colour = "black",angle = 45, vjust = 1, hjust = 1),
        axis.text.y = element_text(size = 16, colour = "black"),axis.line.x = element_line(colour = "black", linewidth = 0.5),axis.line.y = element_line(colour = "black", linewidth = 0.5),
        legend.position = "right",legend.title = element_text(size = 16),legend.text = element_text(size = 16),
        panel.grid = element_blank(),panel.background = element_rect(fill = "white", colour = NA))
print(p)

p_all <- wrap_plots(p_combined, p,nrow = 1,widths = c(2, 0.7),guides = "keep")

print(p_all)
ggsave("./DMS/figures/Fig.Barplot.pdf", plot = p_all, width = 16.5, height = 5.5)


#### 2. Plot mutation trend ####
#generate escape score by cluster
mAb_df <- read.xlsx("./DMS/processed_files/mAb_df.xlsx")
table(mAb_df$DMS_cluster)
A <- mAb_df[mAb_df$DMS_cluster == "A","mAb_Number"]
B <- mAb_df[mAb_df$DMS_cluster == "B","mAb_Number"]
C <- mAb_df[mAb_df$DMS_cluster == "C","mAb_Number"]
D1 <- mAb_df[mAb_df$DMS_cluster == "D1","mAb_Number"]
D2 <- mAb_df[mAb_df$DMS_cluster == "D2","mAb_Number"]
E2 <- mAb_df[mAb_df$DMS_cluster == "E2","mAb_Number"]
E3 <- mAb_df[mAb_df$DMS_cluster == "E3","mAb_Number"]
F1 <- mAb_df[mAb_df$DMS_cluster == "F1","mAb_Number"]
F2 <- mAb_df[mAb_df$DMS_cluster == "F2","mAb_Number"]
F3 <- mAb_df[mAb_df$DMS_cluster == "F3","mAb_Number"]

dms_avg <- read.csv("./DMS/processed_files/antibody_dms_merged_avg.csv")

sub_dms_avg <- dms_avg[dms_avg$antibody %in% A,]
sub_dms_avg$id <- paste0(sub_dms_avg$site,"_",sub_dms_avg$wildtype,"_",sub_dms_avg$mutation)
A_dms_avg <- sub_dms_avg %>%
  group_by(id) %>%
  summarize(mut_escape = mean(mut_escape, na.rm = TRUE)) %>%
  separate(id, into = c("site", "wildtype", "mutation"), sep = "_")
A_dms_avg$manual_assign <- "A"

sub_dms_avg <- dms_avg[dms_avg$antibody %in% B,]
sub_dms_avg$id <- paste0(sub_dms_avg$site,"_",sub_dms_avg$wildtype,"_",sub_dms_avg$mutation)
B_dms_avg <- sub_dms_avg %>%
  group_by(id) %>%
  summarize(mut_escape = mean(mut_escape, na.rm = TRUE)) %>%
  separate(id, into = c("site", "wildtype", "mutation"), sep = "_")
B_dms_avg$manual_assign <- "B"

sub_dms_avg <- dms_avg[dms_avg$antibody %in% C,]
sub_dms_avg$id <- paste0(sub_dms_avg$site,"_",sub_dms_avg$wildtype,"_",sub_dms_avg$mutation)
C_dms_avg <- sub_dms_avg %>%
  group_by(id) %>%
  summarize(mut_escape = mean(mut_escape, na.rm = TRUE)) %>%
  separate(id, into = c("site", "wildtype", "mutation"), sep = "_")
C_dms_avg$manual_assign <- "C"

sub_dms_avg <- dms_avg[dms_avg$antibody %in% D1,]
sub_dms_avg$id <- paste0(sub_dms_avg$site,"_",sub_dms_avg$wildtype,"_",sub_dms_avg$mutation)
D1_dms_avg <- sub_dms_avg %>%
  group_by(id) %>%
  summarize(mut_escape = mean(mut_escape, na.rm = TRUE)) %>%
  separate(id, into = c("site", "wildtype", "mutation"), sep = "_")
D1_dms_avg$manual_assign <- "D1"

sub_dms_avg <- dms_avg[dms_avg$antibody %in% D2,]
sub_dms_avg$id <- paste0(sub_dms_avg$site,"_",sub_dms_avg$wildtype,"_",sub_dms_avg$mutation)
D2_dms_avg <- sub_dms_avg %>%
  group_by(id) %>%
  summarize(mut_escape = mean(mut_escape, na.rm = TRUE)) %>%
  separate(id, into = c("site", "wildtype", "mutation"), sep = "_")
D2_dms_avg$manual_assign <- "D2"

sub_dms_avg <- dms_avg[dms_avg$antibody %in% E2,]
sub_dms_avg$id <- paste0(sub_dms_avg$site,"_",sub_dms_avg$wildtype,"_",sub_dms_avg$mutation)
E2_dms_avg <- sub_dms_avg %>%
  group_by(id) %>%
  summarize(mut_escape = mean(mut_escape, na.rm = TRUE)) %>%
  separate(id, into = c("site", "wildtype", "mutation"), sep = "_")
E2_dms_avg$manual_assign <- "E2"

sub_dms_avg <- dms_avg[dms_avg$antibody %in% E3,]
sub_dms_avg$id <- paste0(sub_dms_avg$site,"_",sub_dms_avg$wildtype,"_",sub_dms_avg$mutation)
E3_dms_avg <- sub_dms_avg %>%
  group_by(id) %>%
  summarize(mut_escape = mean(mut_escape, na.rm = TRUE)) %>%
  separate(id, into = c("site", "wildtype", "mutation"), sep = "_")
E3_dms_avg$manual_assign <- "E3"

sub_dms_avg <- dms_avg[dms_avg$antibody %in% F1,]
sub_dms_avg$id <- paste0(sub_dms_avg$site,"_",sub_dms_avg$wildtype,"_",sub_dms_avg$mutation)
F1_dms_avg <- sub_dms_avg %>%
  group_by(id) %>%
  summarize(mut_escape = mean(mut_escape, na.rm = TRUE)) %>%
  separate(id, into = c("site", "wildtype", "mutation"), sep = "_")
F1_dms_avg$manual_assign <- "F1"

sub_dms_avg <- dms_avg[dms_avg$antibody %in% F2,]
sub_dms_avg$id <- paste0(sub_dms_avg$site,"_",sub_dms_avg$wildtype,"_",sub_dms_avg$mutation)
F2_dms_avg <- sub_dms_avg %>%
  group_by(id) %>%
  summarize(mut_escape = mean(mut_escape, na.rm = TRUE)) %>%
  separate(id, into = c("site", "wildtype", "mutation"), sep = "_")
F2_dms_avg$manual_assign <- "F2"

sub_dms_avg <- dms_avg[dms_avg$antibody %in% F3,]
sub_dms_avg$id <- paste0(sub_dms_avg$site,"_",sub_dms_avg$wildtype,"_",sub_dms_avg$mutation)
F3_dms_avg <- sub_dms_avg %>%
  group_by(id) %>%
  summarize(mut_escape = mean(mut_escape, na.rm = TRUE)) %>%
  separate(id, into = c("site", "wildtype", "mutation"), sep = "_")
F3_dms_avg$manual_assign <- "F3"

dms_avg_cluster <- rbind(A_dms_avg,B_dms_avg,C_dms_avg,D1_dms_avg,D2_dms_avg,E2_dms_avg,E3_dms_avg,F1_dms_avg,F2_dms_avg,F3_dms_avg)

rm(A_dms_avg,B_dms_avg,C_dms_avg,D1_dms_avg,D2_dms_avg,E2_dms_avg,E3_dms_avg,F1_dms_avg,F2_dms_avg,F3_dms_avg,sub_dms_avg)

colnames(dms_avg_cluster)[5] <- "antibody"
write.csv(dms_avg_cluster,"./DMS/processed_files/antibody_dms_merge_bycluster.csv",row.names = F)

# plot mutation trend
dms_avg_cluster <- read.csv("./DMS/processed_files/antibody_dms_merge_bycluster.csv")
data <- dms_avg_cluster %>%
  group_by(antibody, site) %>%
  mutate(mut_escape_site = sum(mut_escape)) %>%
  distinct(site, antibody, .keep_all = T) %>%
  dplyr::select(site, antibody, mut_escape_site)

p <- list()

data$site <- as.numeric(data$site)

trend_theme <- theme_classic() +
  theme(
    panel.background = element_rect(fill = "white"),
    plot.background = element_rect(fill = "white", color = NA),
    panel.grid.major.y = element_line(color = "gray90", size = 0.5, linetype = "dotted"),
    panel.grid.minor = element_blank(),
    
    axis.line = element_line(color = "black", size = 0.8),
    axis.ticks = element_line(color = "black", size = 0.6),
    axis.ticks.length = unit(0.25, "cm"),
    
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, 
                               size = 14, color = "black"),
    axis.text.y = element_text(size = 14, color = "black"),
    axis.title = element_text(size = 18, color = "black"),
    
    plot.title = element_text(size = 18, hjust = 0.5, 
                              margin = margin(b = 20)),
    plot.margin = margin(t = 15, r = 20, b = 15, l = 15)
  )

cluster_col <- c("A" = "#086233","B" = "#FF4040","C" = "#FFD700","D1" = "#7CCD7C","D2" = "#4BAA30",
                 "E2" = "#AA364E","E3" = "#5C1A14","F1" = "#C58F50","F2" = "#325099","F3" = "#8AA3C8")

for (cluster in c("A", "B", "C", "D1", "D2", "E2", "E3", "F1", "F2", "F3")) {
  print(paste0("Plotting cluster ", cluster))
  data_cluster <- data %>% filter(antibody == cluster)
  top_sites <- data_cluster %>% 
    arrange(desc(mut_escape_site)) %>% 
    head(n = 8) #only label top 8 sites on Figure S3D
  write.table(top_sites,file = paste0("./DMS/figures/Mut_Trend/", cluster, "_test.txt"),sep = "\t") #.txt files for Figure S2C visualization
  print(min(top_sites$mut_escape_site))
  cluster_color <- cluster_col[cluster]
  p[[cluster]] <- ggplot(data_cluster, aes(x = site, y = mut_escape_site)) + 
    geom_ribbon(aes(ymin = 0, ymax = mut_escape_site), 
                fill = cluster_color, alpha = 0.15) +
    geom_line(color = cluster_color, size = 1.2, alpha = 0.9) + 
    geom_point(color = cluster_color, fill = "white", 
               shape = 21, size = 1.2, stroke = 1.2) + 
    geom_point(data = top_sites, 
               color = cluster_color, fill = cluster_color,
               shape = 21, size = 1.5, stroke = 1.5) +
    trend_theme +
    scale_x_continuous(breaks=seq(331,531,8),expand = expansion(mult = 0.02)) + 
    scale_y_continuous(limits = c(0, max(data_cluster$mut_escape_site)+0.5)) +
    labs(
      y = 'Site escape score',
      x = 'RBD residues'
    ) +
    geom_label_repel(
      data = top_sites, 
      aes(label = site), 
      min.segment.length = 0, 
      direction = "both", 
      fill = alpha("white", 0.9),
      color = "black",
      size = 5,
      fontface = "bold",
      box.padding = 0.5,
      point.padding = 0.3,
      segment.color = "gray50",
      segment.size = 0.5,
      max.overlaps = Inf
    )
  ggsave(paste0("./DMS/figures/Mut_Trend/", cluster, "_test.pdf"), plot = p[[cluster]], width = 8, height = 3)
}

#### 3. Plot heatmap ####
dms_avg <- read.csv("./DMS/processed_files/antibody_dms_merged_avg.csv")
data <- dms_avg %>%
  group_by(antibody, site) %>%
  mutate(mut_escape_site = sum(mut_escape)) %>%
  distinct(site, antibody, .keep_all = T) %>%
  dplyr::select(site, antibody, mut_escape_site) %>%
  pivot_wider(
    id_cols = antibody,
    names_from = site,
    values_from = mut_escape_site
  )
data <- data.frame(data)
rownames(data) <- data$antibody

mAb_df <- read.xlsx("./DMS/processed_files/mAb_df.xlsx")
rownames(mAb_df) <- mAb_df$mAb_Number
mAb_df <- mAb_df[is.na(mAb_df$CohortType) == F,]
mAb_choose <- mAb_df$mAb_Number
mAb_df$antibody <- mAb_df$mAb_Number

data <- merge(data[data$antibody %in% mAb_choose,], mAb_df[c(1,34:40,60)], by = "antibody")

colnames(data)[2:170] <- unique(paste0(dms_avg$wildtype,dms_avg$site))

data$antibody <- sapply(strsplit(as.character(data$antibody), "_"), `[`, 2)
data$ImprintingType <- factor(data$ImprintingType, levels = c("BF.7 specific","Cross","Ancestral"))
data$CohortType <- factor(data$CohortType, levels = c("H-I","H-V3x-I","SLE-I","SLE-V3x-I"))
data <- data %>% arrange(DMS_cluster,ImprintingType,CohortType)
data$cluster <- data$DMS_cluster

escape_matrix <- data[,c(1:170)]
rownames(escape_matrix) <- escape_matrix$antibody
escape_matrix$antibody <- NULL


NT50_data <- data %>%
  dplyr::select(antibody, BF.7_NT50, Ancestral_NT50) %>%
  dplyr::mutate(
    dplyr::across(
      c(BF.7_NT50, Ancestral_NT50),
      ~ tidyr::replace_na(.x, 10000)
    )
  ) %>%
  distinct() %>%
  column_to_rownames("antibody")
colnames(NT50_data) <- c("BF.7 NT50","Ancestral NT50")
NT50_data <- NT50_data[rownames(escape_matrix), ]

NT50_colors <- colorRamp2(
  breaks = c(min(NT50_data, na.rm = TRUE), 
             max(NT50_data, na.rm = TRUE)),
  colors = c("#F08080", "#CAE1FF")
)

Binding_data <- data %>%
  dplyr::select(antibody, ImprintingType) %>%
  distinct() %>%
  column_to_rownames("antibody")

Binding_data <- Binding_data[rownames(escape_matrix), ]
Binding_colors <- c("BF.7 specific" = BF7, "Cross" = "grey", "Ancestral" = "grey90")

Cohort_data <- data %>%
  dplyr::select(antibody, CohortType) %>%
  distinct() %>%
  column_to_rownames("antibody")

Cohort_data <- Cohort_data[rownames(escape_matrix), ]
Cohort_colors <- c("H-I" = HI, "H-V3x-I" = HVI, "SLE-I" = SLEI, "SLE-V3x-I" = SLEVI)

Cluster_data <- data %>%
  dplyr::select(antibody, cluster) %>%
  distinct() %>%
  column_to_rownames("antibody")

Cluster_data <- Cluster_data[rownames(escape_matrix), ]
Cluster_data <- factor(Cluster_data, levels = c("A", "B", "C", "D1", "D2", "E2", "E3", "F1", "F2", "F3"))

WT_ACE2_interface_site <- c("417", "446", "449", "453", "455", "456", "475", "486",
                            "487", "489", "493", "496", "498", "500", "501", "502", "505") #https://www.nature.com/articles/s41586-020-2180-5, aa ≤ 4 Å 

BF7_ACE2_interface_site <- c("449","453","455","456","475","476","477","487","489",
                             "493","494","498","500","501","502","505") #https://www.rcsb.org/structure/8WE1 and https://link.springer.com/article/10.1038/s44318-024-00062-z, aa ≤ 4 Å   

BF7_mutation_site <- c("339", "346", "371", "373", "375", "376", "405", "408", "417",
                       "440", "452", "477", "478", "484", "486", "498", "501","505") #https://www.rcsb.org/structure/8WE1 and https://link.springer.com/article/10.1038/s44318-024-00062-z

# ACE2 interface
WT_ACE2_Interface <- data.frame(matrix("0", nrow = 1, ncol = ncol(escape_matrix)))
colnames(WT_ACE2_Interface) <- colnames(escape_matrix)
rownames(WT_ACE2_Interface) <- "WT_ACE2_Interface"

BF7_ACE2_Interface <- data.frame(matrix("0", nrow = 1, ncol = ncol(escape_matrix)))
colnames(BF7_ACE2_Interface) <- colnames(escape_matrix)
rownames(BF7_ACE2_Interface) <- "BF7_ACE2_Interface"

BF7_Mutation <- data.frame(matrix("0", nrow = 1, ncol = ncol(escape_matrix)))
colnames(BF7_Mutation) <- colnames(escape_matrix)
rownames(BF7_Mutation) <- "BF7_Mutation"

for (site in WT_ACE2_interface_site) {  
  WT_ACE2_Interface[, grepl(site, colnames(WT_ACE2_Interface))] <- "1"
}
for (site in BF7_ACE2_interface_site) {  
  BF7_ACE2_Interface[, grepl(site, colnames(BF7_ACE2_Interface))] <- "1"
}
for (site in BF7_mutation_site) {  
  BF7_Mutation[, grepl(site, colnames(BF7_Mutation))] <- "1"
}


WT_ACE2_Interface <- data.frame(t(WT_ACE2_Interface))
BF7_ACE2_Interface <- data.frame(t(BF7_ACE2_Interface))
BF7_Mutation <- data.frame(t(BF7_Mutation))

# Heatmap Annotation
ACE2_anno <- HeatmapAnnotation(
  `Ancestral ACE2 Interface` = WT_ACE2_Interface$WT_ACE2_Interface,
  `BF7 ACE2 Interface` = BF7_ACE2_Interface$BF7_ACE2_Interface,
  `BF7 Mutation` = BF7_Mutation$BF7_Mutation,
  col = list(
    `Ancestral ACE2 Interface` = c("0" = "#F3F5F7", "1" = "#E44728"), 
    `BF7 ACE2 Interface` = c("0" = "#F3F5F7", "1" = "#E44728") , 
    `BF7 Mutation` = c("0" = "#F3F5F7", "1" = "#28313D") 
  ),
  border = TRUE,
  gap = unit(1, "points"),
  show_legend = FALSE,
  show_annotation_name = TRUE,
  annotation_name_side = "left",
  annotation_name_gp = gpar(fontsize = 10)
)

row_split = rep("A", nrow(escape_matrix))
row_split[15:16] = "B"
row_split[17:18] = "C"
row_split[19:23] = "D1"
row_split[24:29] = "D2"
row_split[30:39] = "E2"
row_split[40:49] = "E3"
row_split[50:67] = "F1"
row_split[68:81] = "F2"
row_split[82] = "F3"
row_split <- factor(row_split, levels = c("A","B","C","D1","D2","E2","E3","F1","F2","F3"))

escape_col <- circlize::colorRamp2(
  c(0, 2, 4, 6, 8),
  c("#FFFFFF", "#FEE5D9", "#FCAE91", "#FB6A4A", "#E44728")
)

main_heatmap <- Heatmap(as.matrix(escape_matrix),
                        name = "Escape Score",
                        col = escape_col,
                        show_row_names = TRUE,
                        show_column_names = TRUE,
                        row_title = NULL,
                        cluster_rows = F,
                        cluster_columns = F,
                        row_names_gp = gpar(fontsize = 10),
                        column_names_gp = gpar(fontsize = 10),
                        row_split = row_split,
                        border = T,
                        row_names_side ="left",
                        column_names_side = "top",
                        use_raster=F,
                        column_gap = unit(1.5, "mm"),
                        width = unit(65,"cm"),
                        height = unit(28,"cm"),
                        row_labels = rownames(escape_matrix),
                        row_title_rot = 0,
                        column_names_rot = 90,
                        bottom_annotation = ACE2_anno)

Cluster_heatmap <- Heatmap(
  as.matrix(Cluster_data),
  name = "Cluster",
  col = cluster_col,
  show_row_names = TRUE,
  show_column_names = TRUE,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_names_gp = gpar(fontsize = 10),
  column_names_gp = gpar(fontsize = 10),
  width = unit(0.7, "cm"),
  height = unit(28, "cm"),
  row_split = row_split,
  border = T,
  row_names_side ="left",
  use_raster=F,
  column_gap = unit(1.5, "mm"),
  row_labels = rownames(escape_matrix),
  row_title_rot = 0,
  show_heatmap_legend = FALSE
)

NT50_heatmap <- Heatmap(
  as.matrix(NT50_data),
  name = "NT50",
  col = NT50_colors,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = FALSE,
  show_column_names = TRUE,
  column_names_rot = 90,
  width = unit(1.4, "cm"),
  height = unit(28, "cm"),
  column_names_side = "top"
)

Binding_heatmap <- Heatmap(
  as.matrix(Binding_data),
  name = "RBD reactivity",
  col = Binding_colors,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = FALSE,
  show_column_names = FALSE,
  width = unit(0.7, "cm"),
  height = unit(28, "cm")
)

Cohort_heatmap <- Heatmap(
  as.matrix(Cohort_data),
  name = "CohortType",
  col = Cohort_colors,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = FALSE,
  show_column_names = FALSE,
  width = unit(0.7, "cm"),
  height = unit(28, "cm")
)

combined_heatmap <- Cluster_heatmap + main_heatmap + NT50_heatmap + Binding_heatmap + Cohort_heatmap

pdf("./DMS/figures/Heatmap_mAb_site_score.pdf",width = 35,height = 20)
draw(combined_heatmap, heatmap_legend_side = "right")
dev.off()


