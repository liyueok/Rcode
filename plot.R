#######loading package and Data###########
library(ape)
library(aplot)
library(broom)
library(car)
library(circlize)
library(cols4all)
library(ComplexHeatmap)
library(doParallel)
library(ecodist)
library(FSA)
library(ggalluvial)
library(gggenes)
library(gghalves)
library(ggplot2)
library(ggpmisc)
library(ggprism)
library(ggpubr)
library(ggrepel)
library(ggsankey)
library(ggstar)
library(ggtree)
library(glue)
library(grid)
library(gridExtra)
library(igraph)
library(linkET) 
library(magrittr)
library(multcompView)
library(networkD3)
library(openxlsx)
library(paletteer)
library(patchwork)
library(pheatmap)
library(phyloseq)
library(plotly)
library(plyr)
library(purrr)
library(reshape2)
library(rstatix)
library(scales)
library(stringr)
library(taxize)
library(tidyr)
library(treeio)
library(tidyverse)
library(vegan)
library(VennDiagram)
library(webshot)
library(dplyr)
rm(list = ls())
#
metadata <- read.xlsx("Supplyment tables.xlsx",sheet = "Table S1")
pathogen <- read.xlsx("Supplyment tables.xlsx",sheet = "Table S2")
pa.class <- read.xlsx("Supplyment tables.xlsx",sheet = "Table S3")
dataARG1 <- read.xlsx("Supplyment tables.xlsx",sheet = "Table S4")
dataVFG1 <- read.xlsx("Supplyment tables.xlsx",sheet = "Table S6")
dataMGE1 <- read.xlsx("Supplyment tables.xlsx",sheet = "Table S5")
####Figure 1A####
df <- metadata %>% dplyr::select(Class,order,Diet,Condition,Sample.type,Season) %>% mutate(Freq = 1)
df_long <- df %>% make_long(Season,Sample.type,Condition,Class,Diet,order)%>%filter(!is.na(node)) 
ggplot(df_long, aes(x = x, next_x = next_x, node = node, next_node = next_node, fill = node)) +
  geom_sankey(flow.alpha = 0.3, node.color = "gray", show.legend = FALSE) +
  geom_sankey_text(aes(label = node), size =2.5, color = "black") +
  scale_fill_viridis_d(option = "turbo",alpha = .6) +
  theme_minimal() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    panel.grid = element_blank(),
    legend.position = "none")
ggsave("Figure.1A.pdf",width = 8, height = 3)
####Figure 1C and 1D####
#
df1 <- merge(metadata, pathogen, by = "Library") %>%
  group_by(S, Library) %>%
  summarise(Total_RPM = sum(RPM), .groups = "drop") %>%
  pivot_wider(
    names_from = Library,
    values_from = Total_RPM,
    values_fill = 0)%>%
  column_to_rownames(var = "S")%>%t()
df2 <- as.data.frame(decostand(df1, method = "hellinger"))
df2$Library <- rownames(df2)
df1 <- metadata %>% dplyr::select(order,"Library","Sample.type")%>% 
  filter(if (!any(c("Sample.type", "Season") %in% names(.))) !is.na(order) else TRUE) %>% 
  mutate(Sample.type = ifelse(Sample.type != "Soil", "Animal", Sample.type)) %>%
  dplyr::select(-order)
colnames(df1)[1] <- "sample"
colnames(df1)[2] <- "group"
genus <- df2 %>% dplyr::select(-Library) %>% t()
group <- df1
Shannon <- vegan::diversity(genus, index = "shannon", MARGIN = 2, base = exp(1))
index <- as.data.frame(cbind(Shannon))
index$sample<- c(rownames(index))
alphadata <- merge(index,group,by = 'sample')
data_long <- tidyr::gather(alphadata, variable, value, -sample, -group)
#
data_long2 <- metadata %>% mutate(pathogen_ratio=pathogen.reads/clean.reads,pathogen_num=pathogen_number/Number_of_Species) %>%
  dplyr::select("Library","pathogen_ratio","pathogen_num","Sample.type") %>%
  mutate(Sample.type = ifelse(Sample.type != "Soil", "Animal", Sample.type)) %>%
  pivot_longer(
    cols = c(pathogen_ratio, pathogen_num),
    names_to = "variable",
    values_to = "value") %>% rename(sample=Library,group=Sample.type)
#
df1 <- rbind(data_long, data_long2)
result <- df1 %>%
  rstatix::group_by(variable) %>%
  rstatix::wilcox_test(value ~ group) %>%
  rstatix::adjust_pvalue(method = "BH") %>%  
  rstatix::add_significance("p.adj")
print(result)
df2 <- df1 %>%
  left_join(result, by = "variable")%>%
  mutate(facet_title = paste0(variable, p.adj.signif))
col <- c(Soil = "#8B7500", Animal = "#24693D")
p1 <- ggplot(df2, aes(x = group, y = value, color = group)) +
  stat_boxplot(geom = "errorbar", linewidth = 0.1) +
  geom_boxplot(linewidth = 0.5, outlier.shape = NA) +
  geom_jitter(width = 0.1, alpha = 0.5, size = 1) +
  scale_color_manual(values = col) +
  facet_wrap(~ variable, scales = "free_y", ncol = 1) +  
  labs(title = "", x = "", y = "Shannon Index  pathogen reads proportion(%)  pathogen number proportion(%)") +
  theme_bw() +
  theme(
    panel.background = element_blank(),
    panel.grid = element_blank(),
    strip.text = element_blank(),  
    strip.background = element_blank(),  
    plot.title = element_text(hjust = 0.5, size = 6),
    axis.text.x = element_text(size = 6, colour = "black", angle = 90, hjust = 1),
    axis.text.y = element_text(size = 6, colour = "black"),
    axis.title.y = element_text(size = 7, colour = "black"),
    legend.position = "none" )
p1

#1D
df2 <- metadata %>%
  mutate(Class = ifelse(is.na(Class), "Soil", "Animal")) %>%
  inner_join(pathogen, by = "Library") %>%
  left_join(dplyr::select(pa.class, S, Host, Disease, Biosafety.level), by = "S")
result_Biosafety.level <- df2 %>%
  group_by(Class, Biosafety.level) %>%
  summarise(Count = n_distinct(S), .groups = "drop") %>%group_by(Class) %>% 
  mutate(
    Total_Species = sum(Count),
    Percentage = round(Count / Total_Species * 100, 2)) %>%ungroup()%>%  mutate(variable = "Biosafety.level")
result_Disease <- df2 %>%
  dplyr::select(Class, S, Disease) %>%
  separate_rows(Disease, sep = ",") %>%
  distinct() %>%group_by(Class, Disease) %>%
  summarise(Count = n_distinct(S), .groups = "drop") %>%
  group_by(Class) %>%
  mutate(
    Total_Species = sum(Count),
    Percentage = round(Count / Total_Species * 100, 2)) %>%ungroup() %>%  mutate(variable = "Disease")
head(result_Disease)
###
p2_data <- bind_rows(
  result_Biosafety.level %>%
    rename(category = Biosafety.level),
  result_Disease %>%
    rename(category = Disease))  %>%
  filter(!is.na(category)) %>%
  mutate(Count = ifelse(Count == 0, 0, log10(Count)))%>%
  mutate(variable = factor(variable, levels = c("Biosafety.level", "Disease")))
p2 <- ggplot(p2_data,aes(x = Class, y = category,size = Percentage, color = Count)) +geom_point() +
  scale_size_continuous(
    name = "Detection rate(%)",
    range = c(1, 4),
    breaks =seq(0, 60, by = 20)) +
  scale_color_gradientn(
    name = "Richness",
    colors = c("#2878B5", "#FEFBBA","#C82423"),
    breaks = pretty(p2_data$Count, n = 6)) +
  labs(x = "", y = "", title = "") +theme_bw() +
  theme( 
    legend.title = element_text(size = 6),         
    legend.text = element_text(size = 6), legend.key.size = unit(0.3, "cm"),
    panel.grid.major = element_line(color = "grey90", linewidth = 0.2),
    panel.grid.minor = element_blank(),
    axis.text.x = element_blank(),
    axis.text.y = element_text(size = 6, colour = "black"),
    legend.position = "right",
    strip.text = element_blank(),
    strip.background = element_blank() ,axis.ticks.x = element_blank()) +
  facet_grid(variable ~ ., scales = "free_y", space = "free_y")
p3 <- p1/p2   + 
  plot_layout(heights = c(1, 1))+
  theme(plot.margin = margin(0, 0, 0, 0))
p3
ggsave("Figure.1C.D.pdf",height =6,width =3)

####Figure S1####
#
Classcolor <- c("Mammalia" = "#003366", "Aves" = "#ff6600", Reptilia = "#42B540","Soil" = "#8B7500")
Sample.typecolor <- c("Feces"= "#FFD700","Organ"="black","Oral swab"="#5CFFCD","Soil" = "#8B7500") 
Conditioncolor <-c("healthy"	=	"#7fb961","unhealthy"	=	"#ffe788","Soil" = "#8B7500")
Seasoncolor = c("Apr-May" = "#1E90FF", "Sep-Oct" = "#FF69B4")
Dietcolor = c(Carnivore = "#CD4F39", Omnivore = "#9B30FF", Herbivore = "#85B22E", Frugivore = "#00CED1", Soil = "#8B7500")

ann_colors <- list(
  Diet = Dietcolor,
  Sample.type = Sample.typecolor,
  Class = Classcolor,
  Condition = Conditioncolor,
  Season = Seasoncolor,
  K = c(Bacteria = "#708090", Viruses = '#68A180', Eukaryota = '#D6E7A3'),
  Reads = c(pathogen_reads = "#E74C3C", other_reads = "#3498DB"))

color_mapping <- c("Actinomycetota" = "#4E79A7","Bacillota" = "#A0CBE8",
                   "Bacteroidota" = "#F28E2B","Campylobacterota" = "#FFBE7D",
                   "Fornicata" = "#59A14F","Fusobacteriota" = "#8CD17D",
                   "Pisuviricota" = "#B6992D","Pseudomonadota" = "#F1CE63",
                   "Evosea" = "#499894","Parabasalia" = "#86BCB6",
                   "Spirochaetota" = "#E15759","Apicomplexa" = "#FF9D9A",
                   "Ascomycota" = "#79706E","Basidiomycota" = "#BAB0AC",
                   "Discosea" = "#D37295","Mucoromycota" = "#FABFD2",
                   "Nematoda" = "#B07AA1","Chlorophyta" = "#D4A6C8",
                   "Negarnaviricota" = "#9D7660","unclassified Viruses phylum" = "#D7B5A6",
                   "Euglenozoa" = "#027B8E","Oomycota" = "#E69F00",
                   "unclassified Eukaryota phylum" = "#56B4E9","Mycoplasmatota" = "#009E73",
                   "Heterolobosea" = "#F0E442","Chlamydiota" = "#D55E00","Zoopagomycota" = "#CC79A7")
Phylum_widesheet <- metadata %>%
  inner_join(pathogen, by = "Library") %>%
  group_by(Library, P) %>%
  summarise(RPM_total = sum(RPM), .groups = "drop") %>%
  pivot_wider(names_from = Library, values_from = RPM_total, values_fill = 0) %>%
  column_to_rownames("P") %>%t() %>% as.data.frame() 
Phylum_widesheet1 <- Phylum_widesheet %>%rownames_to_column("Library")
#
annotation_col <- metadata %>% dplyr::select(Library,Species)
merged_data <- merge(annotation_col, Phylum_widesheet1, by ="Library",  all.x = T)
rownames(merged_data) <- merged_data[,1]
fecalP_wide <-merged_data[,-c(1,2)]
P_dis<-vegan::vegdist(fecalP_wide, method = 'bray')
P_dis_df <- as.data.frame(as.matrix(P_dis))
p1 <- ggtree(hclust(dist(P_dis),method = 'average'))
tree_data <- p1$data
sample_order <- tree_data %>% filter(isTip) %>% arrange(y) %>% pull(label)
#
heatmap_matrix <- pathogen %>% dplyr::select(Library, P, RPM) %>%
  merge(metadata, ., by = "Library") %>%group_by(Library, P) %>%
  summarise(RPM_log10 = log10(sum(RPM) + 1), .groups = "drop")%>% 
  pivot_wider(names_from = Library, values_from = RPM_log10, values_fill = 0) %>%
  column_to_rownames("P") %>% as.matrix() %>% t()
heatmap_matrix <- heatmap_matrix[sample_order, ]
row_order <- rownames(heatmap_matrix)
#
df1 <-as.data.frame(t(Phylum_widesheet))    
df2 <- apply(df1, 2, function(u) u/sum(u))
df2 <- as.data.frame(df2)
head(df2)
df2$sum <- rowSums(df2)
head(df2)
df3<- df2[order(df2$sum,decreasing = T),]
df3 <- df3[,-ncol(df3)]
Phylum_wide_relative <-as.data.frame(t(df3)) 
rowSums(Phylum_wide_relative)
Phylum_wide_relative <- Phylum_wide_relative[sample_order, ]
#
stack_data <- metadata %>% dplyr::select(Library,clean.reads,pathogen.reads) %>%
  mutate(
    other_reads = clean.reads - pathogen.reads,
    pathogen_reads_per_million = pathogen.reads / 10^6,
    other_reads_per_million = other_reads / 10^6) %>%
  dplyr::select(Library, pathogen_reads_per_million, other_reads_per_million) %>%
  arrange(match(Library, row_order)) %>%
  column_to_rownames("Library") %>%
  as.matrix()
#
row_anno_data <- metadata %>% 
  dplyr::select(Library, Diet, Sample.type, Condition, Class, Season) %>%
  distinct() %>%
  mutate(across(everything(), ~replace_na(., "Soil"))) %>%
  arrange(match(Library, row_order)) %>%
  column_to_rownames("Library")
#
phylum_anno <- rowAnnotation(
  "Phylum Composition" = anno_barplot(
    Phylum_wide_relative, 
    bar_width = 0.8,
    gp = gpar(fill = color_mapping[colnames(Phylum_wide_relative)], col = NA),
    axis_param = list(gp = gpar(fontsize = 6)),
    annotation_name_side = "bottom",
    width = unit(8, "cm")))
break_trans <- function(x) {
  ifelse(x <= 50, 
         x * 0.8,
         40 + (x - 50) * 0.2)
}
stack_data_trans <- apply(stack_data, 2, break_trans)
other_annos <- rowAnnotation(
  Diet = row_anno_data$Diet,Sample.type = row_anno_data$Sample.type,Condition = row_anno_data$Condition,Class = row_anno_data$Class,Season = row_anno_data$Season,
  "Reads (per million)" = 
    anno_barplot(stack_data_trans,bar_width = 0.8,
    gp = gpar(fill = c("#E74C3C", "#3498DB"), col = NA),
    axis_param = list(at = break_trans(c(0, 50, 100, 200)),
                      labels = c("0", "50", "100", "200"),gp = gpar(fontsize = 6)),annotation_name_side = "bottom",
                      width = unit(2, "cm")),col = ann_colors,annotation_name_side = "bottom")
row_ha <- c(other_annos, phylum_anno)
#
k_annotation <- pathogen %>% dplyr::select(P, K) %>% distinct()
P_Species_num <- pathogen %>%
  dplyr::select(P, S) %>% distinct() %>%
  add_count(P, name = "Species_Number") %>%
  dplyr::select(-S) %>% distinct() %>%
  arrange(match(P, colnames(heatmap_matrix)))
col_ha <- HeatmapAnnotation(
  "Species Count" = anno_barplot(P_Species_num$Species_Number,bar_width = 0.8, gp = gpar(fill = "#4682B4", col = NA),annotation_name_side = "left",annotation_name_rot = 0 ),
  "Kingdom" = k_annotation$K, 
  col = list("Kingdom" = ann_colors$K), 
  annotation_name_side = "left")
#
ht <- Heatmap(heatmap_matrix,name = "log10(RPM+1)",
  col = colorRamp2(c(0, max(heatmap_matrix)), c("white", "#1f3a73")),
  row_names_gp = gpar(fontsize = 2),column_names_gp = gpar(fontsize = 6),
  show_column_names = TRUE,show_row_names = FALSE,top_annotation = col_ha, cluster_rows = FALSE,right_annotation = row_ha)
lgd_list <- list(
  Legend(labels = c("Pathogen", "Other"),  title = "Reads",legend_gp = gpar(fill = c("#E74C3C", "#3498DB"))),
  Legend(labels = names(color_mapping), title = "Phylum",
         legend_gp = gpar(fill = unname(color_mapping)),ncol = 2, title_gp = gpar(fontsize = 10), labels_gp = gpar(fontsize = 8)))
pdf("Figure.S1.pdf", width = 14, height = 14)
draw(ht, 
     heatmap_legend_list = lgd_list,
     heatmap_legend_side = "right",
     padding = unit(c(2, 10, 2, 2), "mm"))
dev.off()
####Figure 2A####
df1 <- metadata %>% mutate(Pathogen_abun_pct = (pathogen.reads/clean.reads)*100 )
df2 <- metadata %>% mutate(Pathogen_num_pct = (pathogen_number/Number_of_Species)*100)
df3 <- merge(df1[, c("Library", "Sample.type", "Diet","Class","Condition","Season","Pathogen_abun_pct")],
             df2[, c("Library", "Pathogen_num_pct")], by = "Library", all.x = T)
#
halfviolin1 <- df3 %>%
  dplyr::select(Sample.type, Pathogen_abun_pct, Pathogen_num_pct) %>%
  pivot_longer(
    cols = c(Pathogen_abun_pct, Pathogen_num_pct),
    names_to = "Metric",
    values_to = "Value")             
colnames(halfviolin1) <- c("Group","half","Values")
halfviolin1.1 <- halfviolin1 %>% 
  filter(half == "Pathogen_abun_pct") %>% 
  dplyr::select("Group","Values")
colnames(halfviolin1.1) <- c("x","y")

mod1 <- lm(y~x,data = halfviolin1.1)
shapiro.test(resid(mod1))

leveneTest(y~x,data = halfviolin1.1)
hist(halfviolin1.1$y)
#
kw_result1 <- kruskal.test(y ~ x, data = halfviolin1.1)
kw_result1
# Kruskal-Wallis rank sum test
# data:  y by x
# Kruskal-Wallis chi-squared = 33.585, df = 3, p-value = 2.424e-07
dunn_result1 <-dunnTest(y ~ x,data= halfviolin1.1, method="bh")
dunn_df1 <- as.data.frame(dunn_result1$res)
head(dunn_df1)
# Comparison          Z      P.unadj        P.adj
# 1 fecal_swab - Oral_swab -0.7268594 4.673121e-01 4.673121e-01
# 2     fecal_swab - organ  2.2380213 2.521967e-02 3.026360e-02
# 3      Oral_swab - organ  2.3025354 2.130500e-02 3.195749e-02
# 4      fecal_swab - Soil  5.3141924 1.071314e-07 6.427881e-07
# 5       Oral_swab - Soil  4.8059844 1.539919e-06 4.619758e-06
# 6           organ - Soil  2.7900021 5.270770e-03 1.054154e-02
dunn_df1 <- dunn_df1 %>% mutate(comparison = gsub(" - ", "-", Comparison))
pval_vec1 <- setNames(dunn_df1$P.adj, dunn_df1$comparison)
print(names(pval_vec1))  
letter_list1 <- multcompLetters(pval_vec1)$Letters
halfviolin1.1.1 <- data.frame(group = names(letter_list1),letter = letter_list1,y_pos = 100) %>% arrange(group) 
halfviolin1.1.1
halfviolin1.2 <- halfviolin1 %>% filter(half == "Pathogen_num_pct") %>% dplyr::select("Group","Values")
colnames(halfviolin1.2) <- c("x","y")
mod1 <- lm(y~x,data = halfviolin1.2)
shapiro.test(resid(mod1))
leveneTest(y~x,data = halfviolin1.2)
hist(halfviolin1.2$y)
kw_result2 <- kruskal.test(y ~ x, data = halfviolin1.2)
kw_result2
# Kruskal-Wallis rank sum test
# data:  y by x
# Kruskal-Wallis chi-squared = 119.84, df = 3, p-value < 2.2e-16
dunn_result2 <-dunnTest(y ~ x,data= halfviolin1.2,method="bh")
print(dunn_result2)
dunn_df2 <- as.data.frame(dunn_result2$res)
head(dunn_df2)
# Comparison          Z      P.unadj        P.adj
# 1 fecal_swab - Oral_swab -0.9306923 3.520128e-01 4.224153e-01
# 2     fecal_swab - organ  8.2430907 1.678183e-16 1.006910e-15
# 3      Oral_swab - organ  7.0455260 1.847622e-12 3.695243e-12
# 4      fecal_swab - Soil  7.7098241 1.259912e-14 3.779737e-14
# 5       Oral_swab - Soil  6.8783069 6.056807e-12 9.085210e-12
# 6           organ - Soil  0.3710586 7.105939e-01 7.105939e-01
dunn_df2 <- dunn_df2 %>% mutate(comparison = gsub(" - ", "-", Comparison))
pval_vec2 <- setNames(dunn_df2$P.adj, dunn_df2$comparison)
print(names(pval_vec2))  
letter_list2 <- multcompLetters(pval_vec2)$Letters
groups2 <- unique(c(dunn_df2$group1, dunn_df2$group2))
halfviolin1.2.1 <- data.frame(group = names(letter_list2),letter = letter_list2,y_pos = 100) %>% arrange(group)
halfviolin1.2.1
#
ann_colors <- list(Group = c(Feces = "#FFD700", Organ = "black", "Oral swab" = "#5CFFCD", Soil = "#8B7500"))
violin_Sample.type <-  ggplot() +
  geom_half_violin(data = halfviolin1 %>% filter(half == "Pathogen_abun_pct"),
    aes(x = Group, y = Values, fill = Group),side = "l",color = NA,alpha = 0.6, position = position_nudge(x = -0.03),show.legend = FALSE) +
  geom_half_violin(data = halfviolin1 %>% filter(half == "Pathogen_num_pct"),
    aes(x = Group, y = Values, fill = Group),side = "r",color = NA,alpha = 0.3,position = position_nudge(x = 0.03),show.legend = FALSE) +
  geom_text(data =halfviolin1.1.1,aes(x = group, y = 50, label = letter),size = 3.5, fontface = "bold", hjust = 1,color="red")+
  geom_text(data = halfviolin1.2.1,aes(x = group, y = 75, label = letter),size = 3.5, fontface = "bold",hjust = -1)+
  lapply(c("Pathogen_abun_pct", "Pathogen_num_pct"), function(h){
    stat_summary(
      data = halfviolin1 %>% filter(half == h),
      aes(x = Group, y = Values, fill = Group),
      fun = median,geom = "point", shape = 21, size = 2,color = "white",alpha = 1,
      position = position_nudge(x = ifelse(h == "Pathogen_abun_pct", -0.03, 0.03)),show.legend = FALSE)
  }) +
  lapply(c("Pathogen_abun_pct", "Pathogen_num_pct"), function(h){
    stat_summary(
      data = halfviolin1 %>% filter(half == h),
      aes(x = Group, y = Values, color = Group),
      fun.min = function(x) quantile(x, 0.25),fun.max = function(x) quantile(x, 0.75),
      geom = "errorbar",width = 0.05,size = 0.8, alpha = 1,
      position = position_nudge(x = ifelse(h == "Pathogen_abun_pct", -0.03, 0.03)))
  }) +
  scale_fill_manual(values = ann_colors$Group) +scale_color_manual(values = ann_colors$Group) + 
  theme_bw() +labs(x = "", y = "Pathogen species count/abundance ratio%") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),panel.grid = element_blank(),legend.position = "none")
violin_Sample.type
#Diet
halfviolin2 <- df3 %>% dplyr::select(Diet, Pathogen_abun_pct, Pathogen_num_pct) %>%
  pivot_longer(cols = c(Pathogen_abun_pct, Pathogen_num_pct),names_to = "Metric",values_to = "Value")%>%na.omit()             
colnames(halfviolin2) <- c("Group","half","Values")
halfviolin2.1 <- halfviolin2 %>%  filter(half == "Pathogen_abun_pct") %>% dplyr::select("Group","Values")
colnames(halfviolin2.1) <- c("x","y")
mod1 <- lm(y~x,data = halfviolin2.1)
shapiro.test(resid(mod1))
leveneTest(y~x,data = halfviolin2.1)
hist(halfviolin2.1$y)
kw_result1 <- kruskal.test(y ~ x, data = halfviolin2.1)
kw_result1
# Kruskal-Wallis rank sum test
# data:  y by x
# Kruskal-Wallis chi-squared = 31.787, df = 3, p-value = 5.803e-07
dunn_result1 <- dunnTest(y ~ x,data= halfviolin2.1,method="bh")
dunn_df1 <- as.data.frame(dunn_result1$res)
head(dunn_df1)
# Comparison          Z      P.unadj        P.adj
# 1 Carnivore - Frugivore -1.5929120 1.111799e-01 1.334159e-01
# 2 Carnivore - Herbivore  3.8126807 1.374676e-04 4.124029e-04
# 3 Frugivore - Herbivore  5.1872702 2.133989e-07 1.280394e-06
# 4  Carnivore - Omnivore  0.7688609 4.419759e-01 4.419759e-01
# 5  Frugivore - Omnivore  2.5174107 1.182209e-02 1.773314e-02
# 6  Herbivore - Omnivore -3.7956553 1.472540e-04 2.945079e-04
dunn_df1 <- dunn_df1 %>% mutate(comparison = gsub(" - ", "-", Comparison))
pval_vec1 <- setNames(dunn_df1$P.adj, dunn_df1$comparison)
print(names(pval_vec1))  
letter_list1 <- multcompLetters(pval_vec1)$Letters
groups1 <- unique(c(dunn_df1$group1, dunn_df1$group2))
halfviolin2.1.1 <- data.frame(group = names(letter_list1),letter = letter_list1,y_pos = 100) %>% arrange(group)
halfviolin2.1.1
halfviolin2.2 <- halfviolin2 %>% filter(half == "Pathogen_num_pct") %>% dplyr::select("Group","Values")
colnames(halfviolin2.2) <- c("x","y")
mod1 <- lm(y~x,data = halfviolin2.2)
shapiro.test(resid(mod1))
leveneTest(y~x,data = halfviolin2.2)
hist(halfviolin2.2$y)
kw_result2 <- kruskal.test(y ~ x, data = halfviolin2.2)
kw_result2
# Kruskal-Wallis rank sum test
# data:  y by x
# Kruskal-Wallis chi-squared = 9.3314, df = 3, p-value = 0.02519
dunn_result2 <-dunnTest(y ~ x,data= halfviolin2.2,method="bh")
dunn_df2 <- as.data.frame(dunn_result2$res)
head(dunn_df2)
# Comparison          Z     P.unadj      P.adj
# 1 Carnivore - Frugivore  1.0525065 0.292567232 0.43885085
# 2 Carnivore - Herbivore  2.9153741 0.003552624 0.02131574
# 3 Frugivore - Herbivore  1.5283991 0.126413486 0.25282697
# 4  Carnivore - Omnivore  2.3082918 0.020982912 0.06294874
# 5  Frugivore - Omnivore  0.8681799 0.385295877 0.38529588
# 6  Herbivore - Omnivore -0.9595168 0.337298481 0.40475818
dunn_df2 <- dunn_df2 %>% mutate(comparison = gsub(" - ", "-", Comparison))
pval_vec2 <- setNames(dunn_df2$P.adj, dunn_df2$comparison)
print(names(pval_vec2))  
letter_list2 <- multcompLetters(pval_vec2)$Letters
groups2 <- unique(c(dunn_df2$group1, dunn_df2$group2))
halfviolin2.2.1 <- data.frame(group = names(letter_list2),letter = letter_list2,y_pos = 100) %>% arrange(group)
halfviolin2.2.1
#
ann_colors <- list(Group = c(Carnivore = "#CD4F39", Omnivore = "#9B30FF", Herbivore = "#85B22E",  Frugivore = "#00CED1"))
violin_Diet <- ggplot() +
  geom_half_violin(
    data = halfviolin2 %>% filter(half == "Pathogen_abun_pct"),
    aes(x = Group, y = Values, fill = Group),side = "l",color = NA,alpha = 0.6,position = position_nudge(x = -0.03),show.legend = FALSE) +
  geom_half_violin(
    data = halfviolin2 %>% filter(half == "Pathogen_num_pct"),
    aes(x = Group, y = Values, fill = Group),side = "r",color = NA,alpha = 0.3,position = position_nudge(x = 0.03),show.legend = FALSE) +
  geom_text(data =halfviolin2.1.1,aes(x = group, y = 50, label = letter), size = 3.5, fontface = "bold", hjust = 1,color="red")+
  geom_text(data = halfviolin2.2.1,aes(x = group, y = 75, label = letter),size = 3.5, fontface = "bold",hjust = -1)+
  lapply(c("Pathogen_abun_pct", "Pathogen_num_pct"), function(h){
    stat_summary(data = halfviolin2 %>% filter(half == h),aes(x = Group, y = Values, fill = Group),
      fun = median,geom = "point",shape = 21,size = 2,color = "white",alpha = 1, 
      position = position_nudge(x = ifelse(h == "Pathogen_abun_pct", -0.03, 0.03)),show.legend = FALSE)
  }) +
  lapply(c("Pathogen_abun_pct", "Pathogen_num_pct"), function(h){
    stat_summary(data = halfviolin2 %>% filter(half == h),aes(x = Group, y = Values, color = Group),fun.min = function(x) quantile(x, 0.25),fun.max = function(x) quantile(x, 0.75),
      geom = "errorbar",width = 0.05,size = 0.8,alpha = 1, position = position_nudge(x = ifelse(h == "Pathogen_abun_pct", -0.03, 0.03)))
  }) +
  scale_fill_manual(values = ann_colors$Group) +scale_color_manual(values = ann_colors$Group) +
  theme_bw() +labs(x = "", y = "Pathogen species count/abundance ratio%") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),panel.grid = element_blank(),legend.position = "none")
#Class
halfviolin3 <- df3 %>% dplyr::select(Class, Pathogen_abun_pct, Pathogen_num_pct) %>%
  pivot_longer(cols = c(Pathogen_abun_pct, Pathogen_num_pct),names_to = "Metric", values_to = "Value")%>%na.omit()             
colnames(halfviolin3) <- c("Group","half","Values")
halfviolin3.1 <- halfviolin3 %>% filter(half == "Pathogen_abun_pct") %>% dplyr::select("Group","Values")
colnames(halfviolin3.1) <- c("x","y")
mod1 <- lm(y~x,data = halfviolin3.1)
shapiro.test(resid(mod1))
leveneTest(y~x,data = halfviolin3.1)
hist(halfviolin3.1$y)
kw_result1 <- kruskal.test(y ~ x, data = halfviolin3.1)
kw_result1
# Kruskal-Wallis rank sum test
# data:  y by x
# Kruskal-Wallis chi-squared = 48.021, df = 2, p-value = 3.735e-11
dunn_result1 <-dunnTest(y ~ x,data= halfviolin3.1,method="bh")
dunn_df1 <- as.data.frame(dunn_result1$res)
head(dunn_df1)
# Comparison        Z      P.unadj        P.adj
# 1     Aves - Mammalia 6.699934 2.085138e-11 6.255413e-11
# 2     Aves - Reptilia 2.544247 1.095136e-02 1.642704e-02
# 3 Mammalia - Reptilia 1.155723 2.477943e-01 2.477943e-01
dunn_df1 <- dunn_df1 %>% mutate(comparison = gsub(" - ", "-", Comparison))
pval_vec1 <- setNames(dunn_df1$P.adj, dunn_df1$comparison)
letter_list1 <- multcompLetters(pval_vec1)$Letters
groups1 <- unique(c(dunn_df1$group1, dunn_df1$group2))
halfviolin3.1.1 <- data.frame(group = names(letter_list1),letter = letter_list1,y_pos = 100) %>% arrange(group)
halfviolin3.1.1
halfviolin3.2 <- halfviolin3 %>% filter(half == "Pathogen_num_pct") %>% dplyr::select("Group","Values")
colnames(halfviolin3.2) <- c("x","y")
mod1 <- lm(y~x,data = halfviolin3.2)
shapiro.test(resid(mod1))
leveneTest(y~x,data = halfviolin3.2)
hist(halfviolin3.2$y)
kw_result2 <- kruskal.test(y ~ x, data = halfviolin3.2)
kw_result2
# Kruskal-Wallis rank sum test
# data:  y by x
# Kruskal-Wallis chi-squared = 8.9962, df = 2, p-value = 0.01113
dunn_result2 <-dunnTest(y ~ x,data= halfviolin3.2,method="bh")
dunn_df2 <- as.data.frame(dunn_result2$res)
head(dunn_df2)
# > head(dunn_df2)
# Comparison        Z    P.unadj      P.adj
# 1     Aves - Mammalia 2.285373 0.02229094 0.06687281
# 2     Aves - Reptilia 2.197394 0.02799235 0.04198853
# 3 Mammalia - Reptilia 1.727520 0.08407427 0.08407427
dunn_df2 <- dunn_df2 %>% mutate(comparison = gsub(" - ", "-", Comparison))
pval_vec2 <- setNames(dunn_df2$P.adj, dunn_df2$comparison)
print(names(pval_vec2))  
letter_list2 <- multcompLetters(pval_vec2)$Letters
groups2 <- unique(c(dunn_df2$group1, dunn_df2$group2))
halfviolin3.2.1 <- data.frame(group = names(letter_list2),letter = letter_list2,y_pos = 100) %>% arrange(group)
halfviolin3.2.1
ann_colors <- list(Group = c(Mammalia = "#003366", Aves = "#ff6600", Reptilia = "#42B540"))
violin_Class <- ggplot() +
  geom_half_violin(data = halfviolin3 %>% filter(half == "Pathogen_abun_pct"),
    aes(x = Group, y = Values, fill = Group),side = "l",color = NA,alpha = 0.6,position = position_nudge(x = -0.03),show.legend = FALSE) +
  geom_half_violin( data = halfviolin3 %>% filter(half == "Pathogen_num_pct"),
    aes(x = Group, y = Values, fill = Group),side = "r",color = NA,alpha = 0.3,position = position_nudge(x = 0.03),show.legend = FALSE) +
  geom_text(data =halfviolin3.1.1,aes(x = group, y = 50, label = letter),size = 3.5, fontface = "bold", hjust = 1,color="red")+
  geom_text(data = halfviolin3.2.1,aes(x = group, y = 75, label = letter),size = 3.5, fontface = "bold",hjust = -1)+
  lapply(c("Pathogen_abun_pct", "Pathogen_num_pct"), function(h){
    stat_summary(data = halfviolin3 %>% filter(half == h),
      aes(x = Group, y = Values, fill = Group),fun = median,geom = "point",shape = 21,size = 2,color = "white",alpha = 1,position = position_nudge(x = ifelse(h == "Pathogen_abun_pct", -0.03, 0.03)),show.legend = FALSE)
  }) +
  lapply(c("Pathogen_abun_pct", "Pathogen_num_pct"), function(h){
    stat_summary(data = halfviolin3 %>% filter(half == h),
      aes(x = Group, y = Values, color = Group),fun.min = function(x) quantile(x, 0.25),fun.max = function(x) quantile(x, 0.75),
      geom = "errorbar",width = 0.05,size = 0.8,alpha = 1,position = position_nudge(x = ifelse(h == "Pathogen_abun_pct", -0.03, 0.03)))
  }) +
  scale_fill_manual(values = ann_colors$Group) +scale_color_manual(values = ann_colors$Group) +
  theme_bw() +labs(x = "", y = "Pathogen species count/abundance ratio%") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),panel.grid = element_blank(),legend.position = "none")
#Condition
halfviolin4 <- df3 %>% dplyr::select(Condition, Pathogen_abun_pct, Pathogen_num_pct) %>%
  pivot_longer(cols = c(Pathogen_abun_pct, Pathogen_num_pct),names_to = "Metric",values_to = "Value")%>%na.omit()             
colnames(halfviolin4) <- c("Group","half","Values")
results_pct <- halfviolin4 %>% filter(half == "Pathogen_abun_pct") %>% 
  wilcox_test(Values ~ Group, p.adjust.method = "BH", detailed = T) %>% 
  mutate(p.adj = p.adjust(p, method = "BH"))%>% add_significance() %>%  mutate(half = "Pathogen_abun_pct")
results_number <- halfviolin4 %>%
  filter(half == "Pathogen_num_pct") %>%
  wilcox_test(Values ~ Group, p.adjust.method = "BH", detailed = T) %>% mutate(p.adj = p.adjust(p, method = "BH")) %>%
  add_significance() %>% mutate(half = "Pathogen_num_pct") 
combined_results <- bind_rows(results_pct, results_number)
combined_results
result_labels <- combined_results %>%
  mutate(p_formatted = ifelse(p < 0.001, format.pval(p, digits = 1, eps = 0.001), round(p, 3)),
    label = paste0(
      case_when(
        half == "Pathogen_abun_pct" ~ "Abundance ratio",
        half == "Pathogen_num_pct" ~ "Species count ratio",
        TRUE ~ half ),
      ": p = ", p_formatted, " ", p.adj.signif),
    x_pos = 1.8,y_pos = case_when( half == "Pathogen_abun_pct" ~ 100, half == "Pathogen_num_pct" ~ 110))
result_labels
ann_colors <- list(Group = c(healthy = "#7fb961", unhealthy = "#ffe788"))
violin_Condition <- ggplot() +
  geom_half_violin(  data = halfviolin4 %>% filter(half == "Pathogen_abun_pct"),
    aes(x = Group, y = Values, fill = Group), side = "l", color = NA, alpha = 0.6,position = position_nudge(x = -0.03), show.legend = FALSE ) +
  geom_half_violin( data = halfviolin4 %>% filter(half == "Pathogen_num_pct"),
    aes(x = Group, y = Values, fill = Group), side = "r", color = NA, alpha = 0.3,  position = position_nudge(x = 0.03),show.legend = FALSE) +
  geom_text(data = result_labels,aes(x = 1.8, y = y_pos, label = label),size = 3) +
  lapply(c("Pathogen_abun_pct", "Pathogen_num_pct"), function(h){
    stat_summary(data = halfviolin4 %>% filter(half == h),
aes(x = Group, y = Values, fill = Group),fun = median,geom = "point",shape = 21,size = 2,color = "white",alpha = 1,position = position_nudge(x = ifelse(h == "Pathogen_abun_pct", -0.03, 0.03)),show.legend = FALSE)
  }) +
  lapply(c("Pathogen_abun_pct", "Pathogen_num_pct"), function(h){
    stat_summary(data = halfviolin4 %>% filter(half == h),
    aes(x = Group, y = Values, color = Group),fun.min = function(x) quantile(x, 0.25),fun.max = function(x) quantile(x, 0.75),geom = "errorbar",width = 0.05,size = 0.8,alpha = 1,position = position_nudge(x = ifelse(h == "Pathogen_abun_pct", -0.03, 0.03)))
  }) +
  scale_fill_manual(values = ann_colors$Group) + scale_color_manual(values = ann_colors$Group) + 
  theme_bw() + labs(x = "", y = "Pathogen species count/abundance ratio%") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),panel.grid = element_blank(),legend.position = "none")
#Season
halfviolin5 <- df3 %>%dplyr::select(Season, Pathogen_abun_pct, Pathogen_num_pct) %>%
  pivot_longer(cols = c(Pathogen_abun_pct, Pathogen_num_pct),names_to = "Metric",values_to = "Value")%>%na.omit()             
colnames(halfviolin5) <- c("Group","half","Values")
results_pct <- halfviolin5 %>% filter(half == "Pathogen_abun_pct") %>% 
  wilcox_test(Values ~ Group, p.adjust.method = "BH",detailed = T) %>%
  mutate(p.adj = p.adjust(p, method = "BH")) %>% add_significance() %>%  mutate(half = "Pathogen_abun_pct")
results_number <- halfviolin5 %>% filter(half == "Pathogen_num_pct") %>% 
  wilcox_test(Values ~ Group,p.adjust.method = "BH", detailed = T) %>% 
  mutate(p.adj = p.adjust(p, method = "BH")) %>% add_significance() %>% mutate(half = "Pathogen_num_pct") 
combined_results <- bind_rows(results_pct, results_number)
combined_results
result_labels <- combined_results %>%
  mutate(p_formatted = ifelse(p < 0.001,format.pval(p, digits = 1, eps = 0.001), round(p, 3)),
    label = paste0(case_when(
        half == "Pathogen_abun_pct" ~ "Abundance ratio",
        half == "Pathogen_num_pct" ~ "Species count ratio",
        TRUE ~ half),
      ": p = ", p_formatted, ifelse(p.adj.signif == "ns", "", paste0(" ", p.adj.signif))),
      x_pos = 1.8, y_pos = case_when(
      half == "Pathogen_abun_pct" ~ 100,
      half == "Pathogen_num_pct" ~ 110))
ann_colors <- list(Group = c("Apr-May" = "#1E90FF", "Sep-Oct" = "#FF69B4"))
ggplot() + geom_half_violin(
    data = halfviolin5 %>% filter(half == "Pathogen_abun_pct"),
    aes(x = Group, y = Values, fill = Group),side = "l", color = NA,alpha = 0.6,position = position_nudge(x = -0.03),show.legend = FALSE) +
  geom_half_violin( data = halfviolin5 %>% filter(half == "Pathogen_num_pct"),
    aes(x = Group, y = Values, fill = Group),side = "r",color = NA,alpha = 0.3,position = position_nudge(x = 0.03),show.legend = FALSE) +
  geom_text(data = result_labels,aes(x = 1.8, y = y_pos, label = label),size = 3) +
  lapply(c("Pathogen_abun_pct", "Pathogen_num_pct"), function(h){
    stat_summary(data = halfviolin5 %>% filter(half == h),
      aes(x = Group, y = Values, fill = Group),fun = median,geom = "point",shape = 21, size = 2,color = "white",alpha = 1,position = position_nudge(x = ifelse(h == "Pathogen_abun_pct", -0.03, 0.03)),show.legend = FALSE)
  }) +
  lapply(c("Pathogen_abun_pct", "Pathogen_num_pct"), function(h){
    stat_summary( data = halfviolin5 %>% filter(half == h),
      aes(x = Group, y = Values, color = Group),fun.min = function(x) quantile(x, 0.25),fun.max = function(x) quantile(x, 0.75),geom = "errorbar",width = 0.05,size = 0.8,alpha = 1,position = position_nudge(x = ifelse(h == "Pathogen_abun_pct", -0.03, 0.03)))
  }) +
  scale_fill_manual(values = ann_colors$Group) + scale_color_manual(values = ann_colors$Group) +
  theme_bw() +labs(x = "", y = "Pathogen species count/abundance ratio%") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank(),
    legend.position = "none")->violin_Season
combined_plot <- grid.arrange(violin_Sample.type, violin_Class, violin_Diet,violin_Condition, violin_Season,ncol = 3)
ggsave("Figure.2A.pdf", plot = combined_plot, width = 8,height = 5)
#
summary_stats <- halfviolin1 %>%
  group_by(Group, half) %>%
  summarise(
    median = median(Values, na.rm = TRUE),
    Q1 = quantile(Values, 0.25, na.rm = TRUE),
    Q3 = quantile(Values, 0.75, na.rm = TRUE),
    .groups = "drop")
summary_stats %>%
  dplyr::select(Group, half, median, Q1, Q3) %>%
  arrange(half,median)
summary_stats <- halfviolin2 %>%
  group_by(Group, half) %>%
  summarise(
    median = median(Values, na.rm = TRUE),
    Q1 = quantile(Values, 0.25, na.rm = TRUE),
    Q3 = quantile(Values, 0.75, na.rm = TRUE),
    .groups = "drop")
summary_stats %>%
  dplyr::select(Group, half, median, Q1, Q3) %>%
  arrange(half,median)
summary_stats <- halfviolin3 %>%
  group_by(Group, half) %>%
  summarise(
    median = median(Values, na.rm = TRUE),
    Q1 = quantile(Values, 0.25, na.rm = TRUE),
    Q3 = quantile(Values, 0.75, na.rm = TRUE),
    .groups = "drop")
summary_stats %>%
  dplyr::select(Group, half, median, Q1, Q3) %>%
  arrange(half,median)
####Figure 2B and Figure S2C####
ann_colors <- list(
  color = c(
    Carnivore = "#CD4F39", Omnivore = "#9B30FF", Herbivore = "#85B22E", 
    Frugivore = "#00CED1", Soil = "#8B7500", Feces = "#FFD700", 
    Organ = "black", "Oral swab" = "#5CFFCD", Mammalia = "#003366", 
    Aves = "#ff6600", Reptilia = "#42B540", healthy = "#7fb961", 
    unhealthy = "#ffe788", "Apr-May" = "#1E90FF", "Sep-Oct" = "#FF69B4", 
    Bacteria = "#708090", Viruses = "#68A180", Eukaryota = "#D6E7A3", 
    pathogen_reads = "#E74C3C", other_reads = "#3498DB"),
  shape = c(
    Carnivore = 17, Omnivore = 18, Herbivore = 0, Frugivore = 1, 
    Mammalia = 17, Aves = 18, Reptilia = 15, healthy = 17, 
    unhealthy = 18, "Apr-May" = 17, "Sep-Oct" = 18, "Oral swab" = 17, 
    Feces = 18, Organ = 15, Soil = 8))
#
df1 <- merge(metadata, pathogen, by = "Library") %>%
  group_by(S, Library) %>%
  summarise(Total_RPM = sum(RPM), .groups = "drop") %>%
  pivot_wider(
    names_from = Library,
    values_from = Total_RPM,
    values_fill = 0)%>%
  column_to_rownames(var = "S")%>%t()
df2 <- as.data.frame(decostand(df1, method = "hellinger"))
df2$Library <- rownames(df2)

##Sample.type
df1 <- metadata %>% dplyr::select(order,"Library","Sample.type")%>% filter(if (!any(c("Sample.type", "Season") %in% names(.))) !is.na(order) else TRUE) %>% dplyr::select(-order)
colnames(df1)[1] <- "sample"
colnames(df1)[2] <- "group"
genus <- df2 %>% dplyr::select(-Library) %>% t()
group <- df1
Shannon <- vegan::diversity(genus, index = "shannon", MARGIN = 2, base = exp(1))
Richness <- specnumber(genus, MARGIN = 2)
index <- as.data.frame(cbind(Shannon, Richness))
index$sample<- c(rownames(index))
alphadata <- merge(index,group,by = 'sample')
data_long <- tidyr::gather(alphadata, variable, value, -sample, -group)
# write.csv(alphadata,file = "alphadata.csv")
#Kruskal-Wallis检验
result_letters1 <- data_long %>% group_by(variable) %>% group_modify(~ {
  kw_result1 <- kruskal.test(value ~ group, data = .x)
  dunn_result1 <- dunnTest(value ~ factor(group), data = .x, method = "bh")
  dunn_df1 <- as.data.frame(dunn_result1$res) %>% mutate(comparison = gsub(" - ", "-", Comparison))
  pval_vec1 <- setNames(dunn_df1$P.adj, dunn_df1$comparison)
  letter_list1 <- multcompLetters(pval_vec1)$Letters
  tibble(group = names(letter_list1), letter = letter_list1, y_pos = max(.x$value) * 1.05, kw_pvalue = kw_result1$p.value)
})
facet_labels <- result_letters1 %>% distinct(variable, kw_pvalue) %>% mutate(
  star = case_when(kw_pvalue < 0.001 ~ "***", kw_pvalue < 0.01 ~ "**", kw_pvalue < 0.05 ~ "*", TRUE ~ ""),
  facet_title = paste0(variable, star))
plotdata <- data_long %>% left_join(facet_labels, by = "variable")
#
alphaSample.type <- ggplot(plotdata, aes(x = group, y = value, color = group)) +
  stat_boxplot(geom = "errorbar", linewidth = 0.1) +
  geom_boxplot(linewidth = 0.5, outlier.shape = NA) +
  geom_jitter(width = 0.1, alpha = 0.5, size = 1) +
  geom_text(data = ~ left_join(., result_letters1, by = c("variable", "group")),
            aes(x = group, y = y_pos, label = letter), color = "black", size = 3) +
  scale_color_manual(values = ann_colors$color) +
  facet_wrap(~ facet_title, scales = "free_y", nrow = 1) +
  labs(title = "Alpha Diversity", x = "", y = "") +
  theme_bw() +
  theme(text = element_text(), panel.background = element_blank(), panel.grid = element_blank(),
        strip.text.x = element_text(size = 8, colour = "black"), plot.title = element_text(hjust = 0.5, size = 8),
        axis.text.x = element_text(size = 8, colour = "black", angle = 45, hjust = 1),
        axis.text.y = element_text(size = 8, colour = "black"), legend.position = "none")
print(alphaSample.type)
group <- metadata %>% dplyr::select(order, Library, Sample.type)%>%
  filter(if (!any(c("Sample.type", "Season") %in% names(.))) !is.na(order) else TRUE)
df_group <- merge(group,df2,by="Library",all.x =F) %>% dplyr::select(-1)
df_group.distance <- vegdist(dplyr::select(df_group, c(3:ncol(df_group))), method = 'bray')
nmds <- metaMDS(df_group.distance,k=2)
nmds_points <- as.data.frame(scores(nmds))
names(nmds_points) <- c("NMDS1", "NMDS2")
nmds$stress 
adonis_result <- adonis2(df_group.distance~Sample.type,df_group, permutations = 999, method = "bray")
# Df SumOfSqs      R2      F Pr(>F)    
# Model      3   11.940 0.11584 13.669  0.001 ***
#   Residual 313   91.133 0.88416                  
# Total    316  103.073 1.00000                  
# ---
#   Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
adonis_r2 <- adonis_result$R2[1] 
adonis_p <- adonis_result$`Pr(>F)`[1]
adonis_label <- paste0("PERMANOVA: ","R² = ", round(adonis_r2, 3), ", ","P = ", ifelse(adonis_p < 0.001, "<0.001", round(adonis_p, 3)))
betaSample.type <- cbind(nmds_points, df_group) %>% 
  ggplot(aes(x = NMDS1, y = NMDS2)) +
  geom_point(aes(color = Sample.type, shape = Sample.type), size = 1, alpha = 0.8) + 
  labs(title = adonis_label, color = "Sample.type", fill = "Type") +
  annotate("text", x = min(nmds_points$NMDS1) + 0.1, y = max(nmds_points$NMDS2) + 0.1,
           label = paste0("Stress = ", format(nmds$stress, digits = 3)), hjust = 0, size = 3) +
  scale_color_manual(values = ann_colors$color) +
  scale_shape_manual(values = ann_colors$shape) +
  theme_bw(base_size = 8) +
  theme(legend.position = "right", plot.title = element_text(hjust = 0.5))
betaSample.type
pSample.type=alphaSample.type+betaSample.type+plot_layout(widths = c(2,1))
pSample.type
##Diet
df1 <- metadata %>% dplyr::select(order,"Library","Diet")%>% filter(if (!any(c("Sample.type", "Season") %in% names(.))) !is.na(order) else TRUE) %>% dplyr::select(-order)
colnames(df1)[1] <- "sample"
colnames(df1)[2] <- "group"
genus <- df2 %>% dplyr::select(-Library) %>% t()
group <- df1
Shannon <- vegan::diversity(genus, index = "shannon", MARGIN = 2, base = exp(1))
Richness <- specnumber(genus, MARGIN = 2)
index <- as.data.frame(cbind(Shannon, Richness))
index$sample<- c(rownames(index))
alphadata <- merge(index,group,by = 'sample')
data_long <- tidyr::gather(alphadata, variable, value, -sample, -group)
result_letters2 <- data_long %>% group_by(variable) %>% group_modify(~ {
  kw <- kruskal.test(value ~ group, .x)
  dunn <- dunnTest(value ~ factor(group), .x, method = "bh")$res
  pvals <- setNames(dunn$P.adj, gsub(" - ", "-", dunn$Comparison))
  tibble(group = names(multcompLetters(pvals)$Letters), letter = multcompLetters(pvals)$Letters,
         y_pos = max(.x$value) * 1.05, kw_pvalue = kw$p.value)
})

facet_labels <- result_letters2 %>% distinct(variable, kw_pvalue) %>% mutate(
  star = case_when(kw_pvalue < 0.001 ~ "***", kw_pvalue < 0.01 ~ "**", kw_pvalue < 0.05 ~ "*", TRUE ~ ""),
  facet_title = paste0(variable, star))

data_long <- left_join(data_long, facet_labels, by = "variable")

alphaDiet <- ggplot(data_long, aes(x = group, y = value, color = group)) +
  stat_boxplot(geom = "errorbar", linewidth = 0.1) + geom_boxplot(linewidth = 0.5, outlier.shape = NA) +
  geom_jitter(width = 0.1, alpha = 0.5, size = 1) +
  geom_text(data = ~ left_join(., result_letters2, by = c("variable", "group")),
            aes(x = group, y = y_pos, label = letter), color = "black", size = 3) +
  scale_color_manual(values = ann_colors$color) + facet_wrap(~ facet_title, scales = "free_y", nrow = 1) +
  labs(title = "Alpha Diversity", x = "", y = "") + theme_bw() +
  theme(panel.background = element_blank(), panel.grid = element_blank(),
        strip.text.x = element_text(size = 8, colour = "black"), plot.title = element_text(hjust = 0.5, size = 8),
        axis.text.x = element_text(size = 8, colour = "black", angle = 45, hjust = 1),
        axis.text.y = element_text(size = 8, colour = "black"), legend.position = "none")

print(alphaDiet)
group <- metadata %>% dplyr::select(order, Library, Diet)%>%filter(if (!any(c("Sample.type", "Season") %in% names(.))) !is.na(order) else TRUE)
df_group <- merge(group,df2,by="Library",all.x =F) %>% dplyr::select(-1)
df_group.distance <- vegdist(dplyr::select(df_group, c(3:ncol(df_group))), method = 'bray')
nmds <- metaMDS(df_group.distance,k=2)
nmds_points <- as.data.frame(scores(nmds))
names(nmds_points) <- c("NMDS1", "NMDS2")
nmds$stress 
adonis_result <- adonis2(df_group.distance~Diet,df_group, permutations = 999, method = "bray")
adonis_result
# Df SumOfSqs      R2      F Pr(>F)    
# Model      3    8.861 0.09727 9.8777  0.001 ***
#   Residual 275   82.231 0.90273                  
# Total    278   91.092 1.00000
adonis_r2 <- adonis_result$R2[1] 
adonis_p <- adonis_result$`Pr(>F)`[1] 
adonis_label <- paste0("PERMANOVA: ","R² = ", round(adonis_r2, 3), ", ","P = ", ifelse(adonis_p < 0.001, "<0.001", round(adonis_p, 3)))
betaDiet <- cbind(nmds_points, df_group) %>% 
  ggplot(aes(x = NMDS1, y = NMDS2)) +
  geom_point(aes(color = Diet, shape = Diet), size = 1, alpha = 0.8) + 
  labs(title = adonis_label, color = "Diet", fill = "Type") +
  annotate("text", x = min(nmds_points$NMDS1) + 0.1, y = max(nmds_points$NMDS2) + 0.1,
           label = paste0("Stress = ", format(nmds$stress, digits = 3)), 
           hjust = 0, size = 3) +
  scale_color_manual(values = ann_colors$color) +
  scale_shape_manual(values = ann_colors$shape) +
  theme_bw(base_size = 8) +
  theme(legend.position = "right", plot.title = element_text(hjust = 0.5))
betaDiet
pDiet=alphaDiet+betaDiet+
  plot_layout(widths = c(2,1))
pDiet

##Season
df1 <- metadata %>% dplyr::select(order,"Library","Season")%>% filter(if (!any(c("Sample.type", "Season") %in% names(.))) !is.na(order) else TRUE) %>% dplyr::select(-order)
colnames(df1)[1] <- "sample"
colnames(df1)[2] <- "group"
genus <- df2 %>% dplyr::select(-Library) %>% t()
group <- df1
Shannon <- vegan::diversity(genus, index = "shannon", MARGIN = 2, base = exp(1))
Richness <- specnumber(genus, MARGIN = 2)
index <- as.data.frame(cbind(Shannon, Richness))
index$sample<- c(rownames(index))
alphadata <- merge(index,group,by = 'sample')
data_long <- tidyr::gather(alphadata, variable, value, -sample, -group)
#Wilcoxon检验
result <- data_long %>% 
  rstatix::group_by(variable) %>%
  rstatix::wilcox_test(value ~ group) %>%
  rstatix::adjust_pvalue(method = "BH") %>%
  rstatix::add_significance("p.adj")
data_long1 <- data_long %>% left_join(result, by = "variable")%>%
  mutate(facet_title = paste0(variable, p.adj.signif))
alphaSeason <- ggplot(data_long1, aes(x = group, y = value, color = group)) +
  stat_boxplot(geom = "errorbar", linewidth = 0.1) +
  geom_boxplot(linewidth = 0.5, outlier.shape = NA) +
  geom_jitter(width = 0.1, alpha = 0.5, size = 1) +
  scale_color_manual(values = ann_colors$color) +
  facet_wrap(~ facet_title, scales = "free_y", nrow = 1) +
  labs(title = "Alpha Diversity", x = "", y = "") +
  theme_bw() +
  theme(panel.background = element_blank(), panel.grid = element_blank(),
        strip.text.x = element_text(size = 8, colour = "black"),
        plot.title = element_text(hjust = 0.5, size = 8),
        axis.text.x = element_text(size = 8, colour = "black", angle = 45, hjust = 1),
        axis.text.y = element_text(size = 8, colour = "black"),
        legend.position = "none")
alphaSeason
group <-  metadata %>% dplyr::select(order, Library, Season)%>% filter(if (!any(c("Sample.type", "Season") %in% names(.))) !is.na(order) else TRUE)
df_group <- merge(group,df2,by="Library",all.x = TRUE) %>% dplyr::select(-1)
df_group.distance <- vegdist(dplyr::select(df_group, c(3:ncol(df_group))), method = 'bray')
nmds <- metaMDS(df_group.distance,k=2)
nmds_points <- as.data.frame(scores(nmds))
names(nmds_points) <- c("NMDS1", "NMDS2")
nmds$stress 
adonis_result <- adonis2(df_group.distance~Season,df_group, permutations = 999, method = "bray")
adonis_result
# Df SumOfSqs      R2      F Pr(>F)    
# Model      1    2.006 0.01946 6.2507  0.001 ***
#   Residual 315  101.068 0.98054                  
# Total    316  103.073 1.00000 
adonis_r2 <- adonis_result$R2[1]
adonis_p <- adonis_result$`Pr(>F)`[1]
adonis_label <- paste0("PERMANOVA: ","R² = ", round(adonis_r2, 3), ", ","P = ", ifelse(adonis_p < 0.001, "<0.001", round(adonis_p, 3)))
betaSeason <- cbind(nmds_points, df_group) %>% 
  ggplot(aes(x = NMDS1, y = NMDS2)) +
  geom_point(aes(color = Season, shape = Season), size = 1, alpha = 0.8) + 
  labs(title = adonis_label, color = "Season", fill = "Type") +
  annotate("text", x = min(nmds_points$NMDS1) + 0.1, y = max(nmds_points$NMDS2) + 0.1,
           label = paste0("Stress = ", format(nmds$stress, digits = 3)),
           hjust = 0, size = 3) +
  scale_color_manual(values = ann_colors$color) +
  scale_shape_manual(values = ann_colors$shape) +
  theme_bw(base_size = 8) +
  theme(legend.position = "right", plot.title = element_text(hjust = 0.5))
betaSeason
pSeason=alphaSeason+betaSeason+
  plot_layout(widths = c(2,1))
pSeason
##Class
df1 <- metadata %>% dplyr::select(order,"Library","Class")%>% filter(if (!any(c("Sample.type", "Season") %in% names(.))) !is.na(order) else TRUE) %>% dplyr::select(-order)
colnames(df1)[1] <- "sample"
colnames(df1)[2] <- "group"
genus <- df2 %>% dplyr::select(-Library) %>% t()
group <-df1
Shannon <- vegan::diversity(genus, index = "shannon", MARGIN = 2, base = exp(1))
Richness <- specnumber(genus, MARGIN = 2)
index <- as.data.frame(cbind(Shannon, Richness))
index$sample<- c(rownames(index))
alphadata <- merge(index,group,by = 'sample')
data_long <- tidyr::gather(alphadata, variable, value, -sample, -group)
result_letters4 <- data_long %>% group_by(variable) %>% group_modify(~ {
  kw <- kruskal.test(value ~ group, .x)
  dunn <- dunnTest(value ~ factor(group), .x, method = "bh")$res
  pvals <- setNames(dunn$P.adj, gsub(" - ", "-", dunn$Comparison))
  letters <- multcompLetters(pvals)$Letters
  tibble(group = names(letters), letter = letters,
         y_pos = max(.x$value) * 1.05, kw_pvalue = kw$p.value)
})

facet_labels <- result_letters4 %>% distinct(variable, kw_pvalue) %>% mutate(
  star = case_when(kw_pvalue < 0.001 ~ "***", kw_pvalue < 0.01 ~ "**", 
                   kw_pvalue < 0.05 ~ "*", TRUE ~ ""),
  facet_title = paste0(variable, star))

data_long <- left_join(data_long, facet_labels, by = "variable")

alphaClass <- ggplot(data_long, aes(x = group, y = value, color = group)) +
  stat_boxplot(geom = "errorbar", linewidth = 0.1) +
  geom_boxplot(linewidth = 0.5, outlier.shape = NA) +
  geom_jitter(width = 0.1, alpha = 0.5, size = 1) +
  geom_text(data = ~ left_join(., result_letters4, by = c("variable", "group")),
            aes(x = group, y = y_pos, label = letter), color = "black", size = 3) +
  scale_color_manual(values = ann_colors$color) +
  facet_wrap(~ facet_title, scales = "free_y", nrow = 1) +
  labs(title = "Alpha Diversity", x = "", y = "") +
  theme_bw() +
  theme(panel.background = element_blank(), panel.grid = element_blank(),
        strip.text.x = element_text(size = 8, colour = "black"),
        plot.title = element_text(hjust = 0.5, size = 8),
        axis.text.x = element_text(size = 8, colour = "black", angle = 45, hjust = 1),
        axis.text.y = element_text(size = 8, colour = "black"),
        legend.position = "none")
group <- metadata %>% dplyr::select(order, Library, Class) %>% filter(if (!any(c("Sample.type", "Season") %in% names(.))) !is.na(order) else TRUE)
df_group <- merge(group,df2,by="Library",all.x = TRUE) %>% dplyr::select(-1)
df_group.distance <- vegdist(dplyr::select(df_group, c(3:ncol(df_group))), method = 'bray')
nmds <- metaMDS(df_group.distance,k=2)
nmds_points <- as.data.frame(scores(nmds))
names(nmds_points) <- c("NMDS1", "NMDS2")
nmds$stress 
adonis_result <- adonis2(df_group.distance~Class,df_group, permutations = 999, method = "bray")
adonis_result
# Df SumOfSqs      R2      F Pr(>F)    
# Model      2    5.667 0.06221 9.1541  0.001 ***
#   Residual 276   85.425 0.93779                  
# Total    278   91.092 1.00000 
adonis_r2 <- adonis_result$R2[1] 
adonis_p <- adonis_result$`Pr(>F)`[1]
adonis_label <- paste0("PERMANOVA: ","R² = ", round(adonis_r2, 3), ", ","P = ", ifelse(adonis_p < 0.001, "<0.001", round(adonis_p, 3)))
betaClass <- cbind(nmds_points, df_group) %>% 
  ggplot(aes(x = NMDS1, y = NMDS2)) +
  geom_point(aes(color = Class, shape = Class), size = 1, alpha = 0.8) + 
  labs(title = adonis_label, color = "Class", fill = "Type") +
  annotate("text", x = min(nmds_points$NMDS1) + 0.1, y = max(nmds_points$NMDS2) + 0.1,
           label = paste0("Stress = ", format(nmds$stress, digits = 3)),
           hjust = 0, size = 3) +
  scale_color_manual(values = ann_colors$color) +
  scale_shape_manual(values = ann_colors$shape) +
  theme_bw(base_size = 8) +
  theme(legend.position = "right", plot.title = element_text(hjust = 0.5))
betaClass
pClass=alphaClass+betaClass+
  plot_layout(widths = c(2,1))
pClass

##Condition
df1 <- metadata %>% dplyr::select(order,"Library","Condition") %>% filter(if (!any(c("Sample.type", "Season") %in% names(.))) !is.na(order) else TRUE) %>% dplyr::select(-order)
colnames(df1)[1] <- "sample"
colnames(df1)[2] <- "group"
genus <- df2 %>% dplyr::select(-Library) %>% t()
group <- df1
Shannon <- vegan::diversity(genus, index = "shannon", MARGIN = 2, base = exp(1))
Richness <- specnumber(genus, MARGIN = 2)
index <- as.data.frame(cbind(Shannon, Richness))
index$sample<- c(rownames(index))
alphadata <- merge(index,group,by = 'sample')
data_long <- tidyr::gather(alphadata, variable, value, -sample, -group)
result <- data_long %>%
  rstatix::group_by(variable) %>%
  rstatix::wilcox_test(value ~ group) %>%
  rstatix::adjust_pvalue(method = "BH") %>%
  rstatix::add_significance("p.adj")
data_long1 <- data_long %>% left_join(result, by = "variable")%>% mutate(facet_title = paste0(variable, p.adj.signif))
alphaCondition <- ggplot(data_long1, aes(x = group, y = value, color = group)) +
  stat_boxplot(geom = "errorbar", linewidth = 0.1) +
  geom_boxplot(linewidth = 0.5, outlier.shape = NA) +
  geom_jitter(width = 0.1, alpha = 0.5, size = 1) +
  scale_color_manual(values = ann_colors$color) +
  facet_wrap(~ facet_title, scales = "free_y", nrow = 1) +
  labs(title = "Alpha Diversity", x = "", y = "") +
  theme_bw() +
  theme(panel.background = element_blank(), panel.grid = element_blank(),
        strip.text.x = element_text(size = 8, colour = "black"),
        plot.title = element_text(hjust = 0.5, size = 8),
        axis.text.x = element_text(size = 8, colour = "black", angle = 45, hjust = 1),
        axis.text.y = element_text(size = 8, colour = "black"),
        legend.position = "none")
alphaCondition
group <- metadata %>% dplyr::select(order, Library, Condition)%>% filter(if (!any(c("Sample.type", "Season") %in% names(.))) !is.na(order) else TRUE)
df_group <- merge(group,df2,by="Library",all.x = TRUE) %>% dplyr::select(-1)
df_group.distance <- vegdist(dplyr::select(df_group, c(3:ncol(df_group))), method = 'bray')
nmds <- metaMDS(df_group.distance,k=2)
nmds_points <- as.data.frame(scores(nmds))
names(nmds_points) <- c("NMDS1", "NMDS2")
nmds$stress
adonis_result <- adonis2(df_group.distance~Condition,df_group, permutations = 999, method = "bray")
# Df SumOfSqs      R2      F Pr(>F)    
# Model      1    2.875 0.03156 9.0278  0.001 ***
#   Residual 277   88.217 0.96844                  
# Total    278   91.092 1.00000  
adonis_r2 <- adonis_result$R2[1] 
adonis_p <- adonis_result$`Pr(>F)`[1]
adonis_label <- paste0("PERMANOVA: ","R² = ", round(adonis_r2, 3), ", ","P = ", ifelse(adonis_p < 0.001, "<0.001", round(adonis_p, 3)))
betaCondition <- cbind(nmds_points, df_group) %>% 
  ggplot(aes(x = NMDS1, y = NMDS2)) +
  geom_point(aes(color = Condition, shape = Condition), size = 1, alpha = 0.8) + 
  labs(title = adonis_label, color = "Condition", fill = "Type") +
  annotate("text", x = min(nmds_points$NMDS1) + 0.1, y = max(nmds_points$NMDS2) + 0.1,
           label = paste0("Stress = ", format(nmds$stress, digits = 3)),
           hjust = 0, size = 3) +
  scale_color_manual(values = ann_colors$color) +
  scale_shape_manual(values = ann_colors$shape) +
  theme_bw(base_size = 8) +
  theme(legend.position = "right", plot.title = element_text(hjust = 0.5))
betaCondition
pCondition=alphaCondition+betaCondition+plot_layout(widths = c(2,1))
pCondition

pSample.type/pDiet/pClass/pSeason/pCondition
ggsave("Figure.2B Figure.S2C.pdf",height =12,width =6)

####Figure 2C####
fas.F = read.FASTA("rename_cytb_mafft.fas")
mat = dist.dna(fas.F,as.matrix = T)
write.csv(mat,file = "genetic distance.csv")
#
alpha_div <- read.csv("alphadata.csv",header = T, row.names = 1) %>% filter(group != "Soil") %>% dplyr::select(-group)
host_tree_dist_file <- read.csv("genetic distance.csv", row.names = 1,header = TRUE, sep = ",")
diet_data <- metadata%>%filter(!Diet=="Soil")%>%dplyr::select(Library,Diet)
Condition_data <- metadata%>%filter(!Diet=="Soil")%>%dplyr::select(Library,Condition)
Season_data <- metadata%>%filter(!Diet=="Soil")%>%dplyr::select(Library,Season)
diet_data1 <- metadata%>%filter(!Diet=="Soil")%>%dplyr::select(Library,Diet,Species)
Sample.type_data <- metadata%>%filter(!Diet=="Soil")%>%dplyr::select(Library,Sample.type)
metadata1 <- metadata %>% filter(!Diet=="Soil")
pathogen1 <- pathogen %>% dplyr::select(Library, S, RPM) %>% pivot_wider(names_from = S, values_from = RPM, values_fill = 0)

#
dist_mtx_order = function(d, x){
  # Ordering distance matrixes
  # d = distance matrix (dist class)
  # x = vector to order dist. obj. by
  m = d %>% as.matrix
  d = as.dist(m[x,x])
  return(d)
}
rescale_dist_mtx = function(m){
  m = m %>% as.matrix
  labs = m %>% colnames
  n_row = m %>% nrow
  n_col = m %>% ncol
  x = m %>% as.vector 
  x = scales::rescale(x) 
  m = matrix(x, nrow=n_row, ncol=n_col)
  colnames(m) = labs
  rownames(m) = labs
  m = m %>% as.dist
  return(m)
}
one_per_group = function(L, df_grps, ...){
  colnames(df_grps) = c('Sample', 'Group')
  df_grps = df_grps %>%
    group_by(Group) %>%
    sample_n(1)
  lapply(L, function(x) dist_mtx_order(x, df_grps$Sample))
}
mrm_each = function(i, L, f, nperm=99){
  library(dplyr)
  m = L[[i]]
  f = as.formula(f)
  x = ecodist::MRM(f, nperm=nperm, mrank=TRUE)
  # coefficients
  df = x$coef %>% as.data.frame
  colnames(df) = c('coef', 'coef_pval')
  df$variable=rownames(df)
  df$R2 = x$r.squared[1]
  df$pval=x$r.squared[2]
  df$F=x$  F.test[1]
  df$rep = i
  return(df)
}
rename_df = data.frame(old_name = c('m$diet','m$Sample.type','m$host_phy',  'm$Condition','m$Season'),new_name = c('Diet','Sample.type','Host_Phylogeny', 'Condition','Season'))
nperm_datasets = 100
nperm = 1000
rownames(alpha_div) <- alpha_div[,1]
alpha_div <- alpha_div[,-1]
head(alpha_div)
alpha_div_mtx = list()
n = ncol(alpha_div) -1 
for(x in colnames(alpha_div)[1:n]){
  y = as.data.frame(alpha_div[,x])
  rownames(y) = rownames(alpha_div)
  alpha_div_mtx[[x]] = cluster::daisy(y, metric='gower')
}
alpha_div = alpha_div_mtx    
lapply(alpha_div, function(x) x %>% as.vector %>% summary)
#
host_tree_d = as.dist(host_tree_dist_file)
options(repr.plot.height=4, repr.plot.width=10)
plot(hclust(host_tree_d), cex=0.4)
diet_table <- table(diet_data)
diet_matrix <- as.data.frame.matrix(diet_table)
diet_matrix[diet_matrix > 0] <- 1
diet_matrix$Library <- rownames(diet_matrix)
head(diet_matrix)
dietD =diet_matrix %>%
  dplyr::select("Carnivore", "Frugivore", "Herbivore", "Omnivore")
dietD_d = vegan::vegdist(dietD, metric='jaccard')
options(repr.plot.width=9, repr.plot.height=4)
plot(hclust(dietD_d), cex=0.4)
head(Condition_data)
Condition_table <- table(Condition_data)
Condition_matrix <- as.data.frame.matrix(Condition_table)
Condition_matrix[Condition_matrix > 0] <- 1
Condition_matrix$Library <- rownames(Condition_matrix)
head(Condition_matrix)
ConditionD =Condition_matrix %>%
  dplyr::select(-Library)
ConditionD_d = vegan::vegdist(ConditionD, metric='jaccard')
options(repr.plot.width=9, repr.plot.height=4)
plot(hclust(ConditionD_d), cex=0.4)
Season_table <- table(Season_data)
Season_matrix <- as.data.frame.matrix(Season_table)
Season_matrix[Season_matrix > 0] <- 1
Season_matrix$Library <- rownames(Season_matrix)
head(Season_matrix)
SeasonD =Season_matrix %>%
  dplyr::select(-Library)
SeasonD_d = vegan::vegdist(SeasonD, metric='jaccard')
options(repr.plot.width=9, repr.plot.height=4)
plot(hclust(SeasonD_d), cex=0.4)
Sample.type_table <- table(Sample.type_data)
Sample.type_matrix <- as.data.frame.matrix(Sample.type_table)
Sample.type_matrix[Sample.type_matrix > 0] <- 1
Sample.type_matrix$Library <- rownames(Sample.type_matrix)
head(Sample.type_matrix)
Sample.typeD =Sample.type_matrix %>%
  dplyr::select(-Library)
Sample.typeD_d = vegan::vegdist(Sample.typeD, metric='jaccard')
options(repr.plot.width=9, repr.plot.height=4)
plot(hclust(Sample.typeD_d), cex=0.4)
#shannon
X = labels(alpha_div$Shannon)
host_tree_d_o = dist_mtx_order(host_tree_d, X)
dietD_d_o = dist_mtx_order(dietD_d, X)
ConditionD_d_o = dist_mtx_order(ConditionD_d, X)
SeasonD_d_o = dist_mtx_order(SeasonD_d, X)
Sample.typeD_d_o = dist_mtx_order(Sample.typeD_d, X)
df_grps = diet_data1 %>% filter(Library %in% labels(dietD_d_o)) %>% dplyr::select(Library, Species)
L = list(alpha = alpha_div$Shannon,host_phy = host_tree_d_o,Sample.type = Sample.typeD_d_o,diet = dietD_d_o,Condition=ConditionD_d_o,Season=SeasonD_d_o)
m_perm = lapply(as.list(1:nperm_datasets), function(x) one_per_group(L, df_grps, x))
m_perm %>% length  
m_perm[[1]][[1]] %>% as.matrix %>% dim
threads=2
doParallel::registerDoParallel(threads)
x = as.list(1:length(m_perm))
f = 'm$alpha~m$Sample.type + m$diet + m$host_phy +m$Condition + m$Season'
mrm_res = plyr::llply(x, mrm_each, L=m_perm, f=f, nperm=nperm, .parallel=TRUE)
mrm_res = do.call(rbind, mrm_res)
mrm_res %>% distinct(R2, pval, rep) %>% summary
mrm_res_s = mrm_res %>% filter(variable != 'Int') %>%
  gather(category, value, -variable, -R2, -pval, -F, -rep) %>%
  mutate(category = ifelse(category == 'coef', 'Coef.', 'Adj. P-value'))
mrm_res_s = mrm_res_s %>% inner_join(rename_df, c('variable'='old_name')) %>%
  dplyr::select(-variable) %>% dplyr::rename('variable' = new_name)  
p_G_shannon  = ggplot(mrm_res_s, aes(variable, value)) +
  geom_boxplot()  +ggtitle("Shannon")+ facet_grid(category ~ ., scales='free_y') +
  theme_bw()+theme(axis.title.x = element_blank(),axis.title.y = element_blank())
options(repr.plot.width=5, repr.plot.height=3)
p_G_shannon 
unique_variables <- unique(mrm_res$variable)
variable_dfs <- list()
for (var in unique_variables) {
  variable_dfs[[var]] <- mrm_res[mrm_res$variable == var, ]
}
results <- list()
for (var in unique_variables) {
  df <- variable_dfs[[var]]
  pval_sensitivity <- 1 - mean(df$coef_pval < 0.05)
  sig_pval_sensitivity <- pval_sensitivity < 0.05
  results[[var]] <- data.frame(variable = var, pval_sensitivity = pval_sensitivity, sig_pval_sensitivity = sig_pval_sensitivity)
}
final_data_G_shannon <- do.call(rbind, results)

##bray
df <- merge(metadata1, pathogen1, by = "Library",all.x = F) %>% dplyr::select(-c(Class:pathogen_number)) %>% column_to_rownames("Library")
methods <- list(bray = 'bray')
num_cores <- detectCores() - 1 
registerDoParallel(cores = num_cores)
beta_div <- foreach(x = names(methods), .packages = "vegan") %dopar% {
  dist_matrix <- vegan::vegdist(df, method = methods[[x]])
  return(dist_matrix)
}
dist_mtx_order = function(d, x){
  # Ordering distance matrixes
  # d = distance matrix (dist class)
  # x = vector to order dist. obj. by
  m = d %>% as.matrix
  d = as.dist(m[x,x])
  return(d)
}
names(beta_div) <- names(methods)
beta_div %>% length 
beta_div[["bray"]] 
summary_stats <- lapply(beta_div, function(x) x %>% as.vector %>% summary)
beta_d <- beta_div
L = list(beta = beta_d$bray,host_phy = host_tree_d_o,Sample.type = Sample.typeD_d_o,diet = dietD_d_o,Condition=ConditionD_d_o,Season=SeasonD_d_o)
mrm_each = function(i, L, f, nperm=99){
  library(dplyr)
  m = L[[i]]
  f = as.formula(f)
  x = ecodist::MRM(f, nperm=nperm, mrank=TRUE)
  df = x$coef %>% as.data.frame
  colnames(df) = c('coef', 'coef_pval')
  df$variable=rownames(df)
  df$R2 = x$r.squared[1]
  df$pval=x$r.squared[2]
  df$F=x$F.test[1]
  df$rep = i
  return(df)
}
rename_df = data.frame(old_name = c('m$diet','m$Sample.type','m$host_phy',  'm$Condition','m$Season'),new_name = c('Diet','Sample.type','Host Phylogeny', 'Condition','Season'))

#
df_grps = diet_data1 %>%
  filter(Library %in% labels(dietD_d_o)) %>%
  dplyr::select(Library, Species)
head(df_grps)
one_per_group = function(L, df_grps, ...){
  # get subsample
  colnames(df_grps) = c('Sample', 'Group')
  df_grps = df_grps %>%
    group_by(Group) %>%
    sample_n(1)
  # subsetting all matrices
  lapply(L, function(x) dist_mtx_order(x, df_grps$Sample))
}
m_perm = lapply(as.list(1:nperm_datasets), function(x) one_per_group(L, df_grps, x))
m_perm %>% length 
threads=2
doParallel::registerDoParallel(threads)
x = as.list(1:length(m_perm))

f = 'm$beta~m$Sample.type + m$diet + m$host_phy +m$Condition + m$Season'
mrm_res = plyr::llply(x, mrm_each, L=m_perm, f=f, nperm=nperm, .parallel=TRUE)
mrm_res = do.call(rbind, mrm_res)
mrm_res %>% distinct(R2, pval, rep) %>%summary
mrm_res_s = mrm_res %>% filter(variable != 'Int') %>%
  gather(category, value, -variable, -R2, -pval, -F, -rep) %>%
  mutate(category = ifelse(category == 'coef', 'Coef.', 'Adj. P-value'))
mrm_res_s = mrm_res_s %>% inner_join(rename_df, c('variable'='old_name')) %>%
  dplyr::select(-variable) %>% dplyr::rename('variable' = new_name)  
p_G_Bray = ggplot(mrm_res_s, aes(variable, value)) +
  geom_boxplot() +ggtitle("Bray-Curtis")+
  facet_grid(category ~ ., scales='free_y') +
  theme_bw()+theme(axis.title.x=element_blank(),axis.title.y=element_blank())
p_G_Bray
unique_variables <- unique(mrm_res$variable)
variable_dfs <- list()
for (var in unique_variables) {
  variable_dfs[[var]] <- mrm_res[mrm_res$variable == var, ]
}
results <- list()
for (var in unique_variables) {
  df <- variable_dfs[[var]]
  pval_sensitivity <- 1 - mean(df$coef_pval < 0.05)
  sig_pval_sensitivity <- pval_sensitivity < 0.05
  results[[var]] <- data.frame(variable = var, pval_sensitivity = pval_sensitivity, sig_pval_sensitivity = sig_pval_sensitivity)
}
final_data_G_Bray <- do.call(rbind, results)

(p_G_shannon)/(p_G_Bray)
ggsave("Figure.2C.pdf",width = 4,height = 8)
final_data_G_shannon$data <- c("final_data_G_shannon")
final_data_G_Bray$data <- c("final_data_G_Bray")
final_data <- rbind(final_data_G_shannon,final_data_G_Bray)
write.xlsx(final_data,"MRM_data.xlsx")

####Figure 2D and Figure S2D####
#
fas.F <- read.FASTA("rename_cytb_mafft.fas")
genetic_dist <- as.matrix(dist.dna(fas.F))
df <- merge(metadata, pathogen, by = "Library",all.x = F)
pathogen_data <- df %>% dplyr::select("P", "C", "O", "F", "G", "S","Library","RPM")
taxonomic_levels <- c("P", "C", "O", "F", "G", "S")
level_names <- c("Phylum", "Class", "Order", "Family", "Genus", "Species")
results <- map2_dfr(taxonomic_levels, level_names, ~{
  level_data <- pathogen_data %>%
    group_by(Library, across(all_of(.x))) %>%
    summarise(RPM = sum(RPM), .groups = "drop") %>%
    pivot_wider(names_from = all_of(.x), values_from = RPM, values_fill = 0) %>%
    column_to_rownames("Library")
  bray_dist <- vegdist(level_data, method = "bray")
  common_samples <- intersect(rownames(genetic_dist), rownames(level_data))
  genetic_sub <- as.dist(genetic_dist[common_samples, common_samples])
  bray_sub <- as.dist(as.matrix(bray_dist)[common_samples, common_samples])
  mantel_result <- mantel(genetic_sub, bray_sub, permutations = 999, method = "spearman")
  tibble(Taxonomic_Level = .y,
    Mantel_r = mantel_result$statistic,
    p_value = mantel_result$signif,
    N_samples = length(common_samples))
})
results
# Taxonomic_Level Mantel_r p_value N_samples
# <chr>              <dbl>   <dbl>     <int>
#   1 Phylum             0.180   0.001       279
# 2 Class              0.183   0.001       279
# 3 Order              0.186   0.001       279
# 4 Family             0.204   0.001       279
# 5 Genus              0.216   0.001       279
# 6 Species            0.217   0.001       279
results <- results %>% mutate(signif = case_when(
  p_value < 0.001 ~ "***",
  p_value >= 0.001 & p_value < 0.01 ~ "**",
  p_value >= 0.01 & p_value < 0.05 ~ "*",
  TRUE ~ "ns"))
results$Taxonomic_Level <- factor(results$Taxonomic_Level, levels = results$Taxonomic_Level)

p <- ggplot(results, aes(x = Taxonomic_Level, y = Mantel_r, fill = Taxonomic_Level)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_text(aes(label = signif), vjust = 0, size = 4, position = position_nudge(y = -0.002)) +
  scale_fill_grey(start = 0.9, end = 0.3) +
  labs(x = NULL, y = "Mantel's r", subtitle = "Host Phylogenetic Distance vs Pathogen Distance") +
  theme_classic() +
  theme(legend.position = "none", 
        plot.subtitle = element_text(size = 8), panel.border = element_rect(fill = NA),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 10, color = "black"))
p
##
fas.F <- read.FASTA("rename_cytb_Mammalia_mafft.fa")
names(fas.F) <- sapply(strsplit(names(fas.F), "_"), "[", 1)
head(names(fas.F))
genetic_dist <- as.matrix(dist.dna(fas.F))
#
metadata_M <- metadata %>% filter(Class=="Mammalia")
df <- merge(metadata_M, pathogen, by = "Library",all.x = F)
pathogen_data <- df %>% dplyr::select("P", "C", "O", "F", "G", "S","Library","RPM")
taxonomic_levels <- c("P", "C", "O", "F", "G", "S")
level_names <- c("Phylum", "Class", "Order", "Family", "Genus", "Species")
results <- map2_dfr(taxonomic_levels, level_names, ~{
  level_data <- pathogen_data %>%
    group_by(Library, across(all_of(.x))) %>%
    summarise(RPM = sum(RPM), .groups = "drop") %>%
    pivot_wider(names_from = all_of(.x), values_from = RPM, values_fill = 0) %>%
    column_to_rownames("Library")
  bray_dist <- vegdist(level_data, method = "bray")
  common_samples <- intersect(rownames(genetic_dist), rownames(level_data))
  genetic_sub <- as.dist(genetic_dist[common_samples, common_samples])
  bray_sub <- as.dist(as.matrix(bray_dist)[common_samples, common_samples])
  mantel_result <- mantel(genetic_sub, bray_sub, permutations = 999, method = "spearman")
  tibble(Taxonomic_Level = .y,
         Mantel_r = mantel_result$statistic,
         p_value = mantel_result$signif,
         N_samples = length(common_samples))
})
results
# Taxonomic_Level Mantel_r p_value N_samples
# <chr>              <dbl>   <dbl>     <int>
#   1 Phylum            0.0902   0.002       156
# 2 Class             0.0792   0.006       156
# 3 Order             0.0874   0.005       156
# 4 Family            0.132    0.001       156
# 5 Genus             0.153    0.002       156
# 6 Species           0.152    0.001       156
results <- results %>% mutate(signif = case_when(
  p_value < 0.001 ~ "***",
  p_value >= 0.001 & p_value < 0.01 ~ "**",
  p_value >= 0.01 & p_value < 0.05 ~ "*",
  TRUE ~ "ns"))
results$Taxonomic_Level <- factor(results$Taxonomic_Level, levels = results$Taxonomic_Level)

pM <- ggplot(results, aes(x = Taxonomic_Level, y = Mantel_r, fill = Taxonomic_Level)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_text(aes(label = signif), vjust = 0, size = 4, position = position_nudge(y = -0.002)) +
  scale_fill_grey(start = 0.9, end = 0.3) +
  labs(x = NULL, y = "Mantel's r", subtitle = "Host Phylogenetic Distance vs Pathogen Distance") +
  theme_classic() +
  theme(legend.position = "none", 
        plot.subtitle = element_text(size = 8), panel.border = element_rect(fill = NA),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 10, color = "black"))
pM
##
fas.F <- read.FASTA("rename_cytb_Aves_mafft.fa")
names(fas.F) <- sapply(strsplit(names(fas.F), "_"), "[", 1)
head(names(fas.F))
genetic_dist <- as.matrix(dist.dna(fas.F))
#
metadata_A <- metadata%>% filter(Class=="Aves")
df <- merge(metadata_A, pathogen, by = "Library",all.x = F)
pathogen_data <- df %>% dplyr::select("P", "C", "O", "F", "G", "S","Library","RPM")
taxonomic_levels <- c("P", "C", "O", "F", "G", "S")
level_names <- c("Phylum", "Class", "Order", "Family", "Genus", "Species")
results <- map2_dfr(taxonomic_levels, level_names, ~{
  level_data <- pathogen_data %>%
    group_by(Library, across(all_of(.x))) %>%
    summarise(RPM = sum(RPM), .groups = "drop") %>%
    pivot_wider(names_from = all_of(.x), values_from = RPM, values_fill = 0) %>%
    column_to_rownames("Library")
  bray_dist <- vegdist(level_data, method = "bray")
  common_samples <- intersect(rownames(genetic_dist), rownames(level_data))
  genetic_sub <- as.dist(genetic_dist[common_samples, common_samples])
  bray_sub <- as.dist(as.matrix(bray_dist)[common_samples, common_samples])
  mantel_result <- mantel(genetic_sub, bray_sub, permutations = 999, method = "spearman")
  tibble(Taxonomic_Level = .y,
         Mantel_r = mantel_result$statistic,
         p_value = mantel_result$signif,
         N_samples = length(common_samples))
})
results
# Taxonomic_Level Mantel_r p_value N_samples
# <chr>              <dbl>   <dbl>     <int>
#   1 Phylum            0.0179   0.324       120
# 2 Class             0.0660   0.056       120
# 3 Order             0.0706   0.032       120
# 4 Family            0.0709   0.052       120
# 5 Genus             0.0832   0.021       120
# 6 Species           0.0889   0.023       120
results <- results %>% mutate(signif = case_when(
  p_value < 0.001 ~ "***",
  p_value >= 0.001 & p_value < 0.01 ~ "**",
  p_value >= 0.01 & p_value < 0.05 ~ "*",
  TRUE ~ "ns"))
results$Taxonomic_Level <- factor(results$Taxonomic_Level, levels = results$Taxonomic_Level)

pA <- ggplot(results, aes(x = Taxonomic_Level, y = Mantel_r, fill = Taxonomic_Level)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_text(aes(label = signif), vjust = 0, size = 4, position = position_nudge(y = -0.002)) +
  scale_fill_grey(start = 0.9, end = 0.3) +
  labs(x = NULL, y = "Mantel's r", subtitle = "Host Phylogenetic Distance vs Pathogen Distance") +
  theme_classic() +
  theme(legend.position = "none", 
        plot.subtitle = element_text(size = 8), panel.border = element_rect(fill = NA),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 10, color = "black"))
pA

p/pM/pA
ggsave("Figure.2D Figure.S2D.pdf",width =3.5, height = 9)

####Figure S2A####
metadata <- metadata %>% mutate(upsetgroup = paste(Class, Sample.type, sep = "."))
df <- merge(metadata, pathogen, by = "Library",all.x = F)
#
prevalence_by_upsetgroup <- df %>%
  count(upsetgroup, S, name = "Freq") %>%
  group_by(upsetgroup) %>%
  mutate(Prevalence = Freq / sum(Freq) ) %>%
  arrange(desc(Prevalence))
filtered_data <- prevalence_by_upsetgroup %>% filter(Prevalence > 0.02)
merged_data <- inner_join(df,filtered_data %>% dplyr::select(S, upsetgroup),by = c("S", "upsetgroup"))
df0 <- merged_data %>% dplyr::select(S, upsetgroup,RPM)
df0_log <- df0 %>%mutate(log10RPM = log10(RPM + 1)) %>%dplyr::select(-RPM)%>%filter(!grepl("Reptilia", upsetgroup))
p <- ggplot(na.omit(df0_log), aes(x = S, y = log10RPM)) + 
  geom_boxplot(fill = "white", color = "black", outlier.shape = NA) + 
  geom_jitter(width = 0.2, size = .1, alpha = 0.6, color = "grey50", show.legend = FALSE) +
  labs(title = "High Frequency Pathogen", x = "", y = "log10(RPM+1)") +
  theme_classic() +
  theme(plot.title = element_text(size = 6), axis.title.y = element_text(size = 6), 
        axis.text.x = element_text(angle = 45, hjust = 1, size = 6)) +
  coord_flip()
p
ggsave("Figure.S2A.pdf",device = "pdf",height =3,width =3)
####Figure S2B####
df <- merge(metadata, pathogen, by = "Library", all.x = F) %>%
  group_by(S, Library, Condition) %>%
  summarise(Total_RPM = sum(RPM), .groups = "drop") %>%
  pivot_wider(names_from = S, values_from = Total_RPM, values_fill = 0)
data_long <- df %>% pivot_longer(cols = -c(Library, Condition), names_to = "Microorganism", values_to = "Abundance")
microbe_stats <- data_long %>%
  group_by(Microorganism) %>%
  do({
    test <- wilcox.test(Abundance ~ Condition, data = .)
    means_positive <- tapply(.$Abundance, .$Condition, function(x) {
      positive_vals <- x[x > 0]
      if(length(positive_vals) > 0) mean(positive_vals, na.rm = TRUE) else 0
    })
    fc <- means_positive["unhealthy"] / means_positive["healthy"]
    data.frame(p_value = test$p.value, healthy_mean = means_positive["healthy"],
               unhealthy_mean = means_positive["unhealthy"], fold_change = fc)
  }) %>% ungroup()
microbe_stats <- microbe_stats %>%
  mutate(p_adjusted = p.adjust(p_value, method = "BH"), log2_fold_change = log2(fold_change))
unhealthy_enriched <- microbe_stats %>%
  filter(p_adjusted < 0.05, log2_fold_change > 1, unhealthy_mean > healthy_mean) %>%
  arrange(desc(unhealthy_mean), desc(log2_fold_change))
volcano_plot <- ggplot(microbe_stats, aes(x = log2_fold_change, y = -log10(p_adjusted))) +
  geom_point(color = "grey95", alpha = 0.6, size = 2) +
  geom_point(data = subset(microbe_stats, log2_fold_change > 1 & -log10(p_adjusted) > -log10(0.05)),
             aes(color = log10(unhealthy_mean)), alpha = 0.8, size = 2) +
  scale_color_gradient(low = "#BCBCD1", high = "#1f3a73", name = "Mean abundance in unhealth") +
  geom_text_repel(data = subset(microbe_stats, log2_fold_change > 1 & -log10(p_adjusted) > -log10(0.05)),
                  aes(label = Microorganism), color = "black", size = 2,
                  segment.color = "black", segment.size = 0.3, segment.alpha = 0.6,
                  min.segment.length = 0, box.padding = 0.5, point.padding = 0.5,
                  max.overlaps = Inf, force = 4, nudge_y = 0.1, direction = "both", hjust = 0.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "red") +
  geom_vline(xintercept = 1, linetype = "dashed", color = "blue") +
  labs(title = "", x = "Log2 Fold Change", y = "-Log10(Adjusted p-value)") +
  theme_classic() +
  theme(legend.position = "right",
        plot.subtitle = element_text(size = 6), panel.border = element_rect(fill = NA))
ggsave("Figure.S2B.pdf",plot = volcano_plot,device = "pdf",height =5,width =7)

####Figure 3 and Figure 4####
##
plot_gene_segments <- function(domains, low_saturation_colors) {
  par(mar = c(5, 1, 2, 1), family = "serif")
  plot(0, 0, type = "n", xlim = c(0, max(domains$End) + 1000), ylim = c(0, 1),
       xlab = "Conserved domains Position in pp1ab polyprotein", ylab = "", 
       xaxt = "n", yaxt = "n", bty = "n", cex.lab = 1.2)
  domains_to_plot <- domains[domains$Domain %in% c("Mpro", "HEL1", "NiRAN", "RdRp", "ZBD", "pp1a", "pp1b"), ]
  alt_counter <- 1
  for (i in 1:nrow(domains_to_plot)) {
    x_Start <- domains_to_plot$Start[i]
    x_End <- domains_to_plot$End[i]
    y_pos <- if(domains_to_plot$Domain[i] == "pp1a") {
      0.7
    } else if(domains_to_plot$Domain[i] == "pp1b") {
      0.6
    } else {
      pos <- c(0.3, 0.1)[alt_counter %% 2 + 1]
      alt_counter <- alt_counter + 1
      pos
    }
    segments(x_Start, y_pos, x_End, y_pos, col = low_saturation_colors[i], lwd = 8, lend = 1)
    arrows(x_End, y_pos, x_End + 50, y_pos, col = low_saturation_colors[i], length = 0.1, lwd = 5)
    text(x = (x_Start + x_End) / 2, y = y_pos + ifelse(y_pos < 0.5, 0.1, -0.1),
         labels = domains_to_plot$Domain[i], cex = 0.8, col = "black", font = 2)
  }
  axis(1, at = seq(0, max(domains$End), by = 1000), cex.axis = 0.8, las = 1)
}
domains <- data.frame(
  Domain = c("Mpro", "HEL1", "PKinase", "NiRAN", "RdRp", "ZBD", "ExoN", "NEndoU", "O-MT","pp1a","pp1b"),
  Start = c(4826, 6887, 2314, 5797, 6166, 6644, 7189, 7678, 7861,1,5426),
  End = c(4955, 7044, 2460, 6031, 6612, 6738, 7409, 7808, 8047,5445,8095))
low_saturation_colors <- c("#FFBBBB", "#BBFFBB", "#BBBBFF", "#FFBBFF", "#BBFFFF", "#FFFFBB",
                           "#FFDDBB", "#BBDDFF", "#FFBBDD", "#DDFFBB", "#DDBBFF", "#BBFFDD",
                           "#DDFFFF", "#FFDDFF", "#FFFFDD", "#DDFFDD", "#DDDDFF", "#FFDDDD",
                           "#DDFFFF", "#FFDDDD", "#DDDDFF")
dev.new()
pdf("Figure.4A.pdf",width =7, height = 3)
plot_gene_segments(domains, low_saturation_colors)
dev.off()
##
domains <- data.frame(
  Domain = c("ORF1a","ORF1b","S","TM1","M","N","TM2","GP"),
  Start = c(1108,18419,25333,28209,28967,29627,30057,32081),
  End = c(18422,25336,28212,28964,29614,30085,31985,32509))
plot_gene_segments <- function(domains, low_saturation_colors) {
  par(mar = c(5, 1, 2, 1), family = "serif")
  plot(0, 0, type = "n", xlim = c(0, max(domains$End) + 1000), ylim = c(0, 1),
       xlab = "Conserved domains Position in pp1ab polyprotein", ylab = "", 
       xaxt = "n", yaxt = "n", bty = "n", cex.lab = 1.2)
  y_positions <- c("ORF1a" = 0.4, "ORF1b" = 0.2, "S" = 0.4, "TM1" = 0.2,
                   "M" = 0.4, "N" = 0.4, "TM2" = 0.2, "GP" = 0.2)
  for (i in 1:nrow(domains)) {
    x_Start <- domains$Start[i]
    x_End <- domains$End[i]
    domain_name <- domains$Domain[i]
    y_pos <- y_positions[domain_name]
    segments(x_Start, y_pos, x_End, y_pos, col = low_saturation_colors[i], lwd = 8, lend = 1)
    arrows(x_End, y_pos, x_End + 50, y_pos, col = low_saturation_colors[i], length = 0.1, lwd = 5)
    text(x = (x_Start + x_End) / 2, y = y_pos + ifelse(y_pos < 0.5, 0.1, -0.1),
         labels = domain_name, cex = 0.8, col = "black", font = 2)
  }
  axis(1, at = seq(0, max(domains$End), by = 1000), cex.axis = 0.8, las = 1)
}
pdf("Figure.4B.1.pdf",width =7, height = 3)
plot_gene_segments(domains, low_saturation_colors)
dev.off()
#
data <- read.csv("SimPlot Results BPNV.csv")
head(data)
data_long <- data %>%
  pivot_longer(cols = -CenterPos, names_to = "Sequence", values_to = "Similarity")
same_similarity <- data %>% filter(MK722372 == OR131620, MK722372 != 1.00)
print(same_similarity)
x_intercept <- 25451
ggplot(data_long, aes(x = CenterPos, y = Similarity, color = Sequence)) +
  geom_line(linewidth = 0.5) +
  geom_vline(xintercept = x_intercept, linetype = "dashed", color = "black", linewidth = 0.4) +
  annotate("text", x = x_intercept, y = .6, label = paste0(x_intercept, " nt"),
           vjust = -0.5, hjust = 0.5, size = 3, family = "serif") +
  scale_x_continuous(name = "Position (nt)", breaks = seq(12000, 32000, by = 5000),
                     limits = c(12000, 32000), expand = c(0, 0)) +
  scale_y_continuous(name = "Similarity", breaks = seq(0.5, 1, by = 0.1), limits = c(0.5, 1)) +
  scale_color_manual(values = c("MK722372" = "#342FEC", "OR131620" = "#EC1818"),
                     labels = c("MK722372", "OR131620")) +
  labs(title = NULL, color = NULL) +
  annotate("text", x = 30000, y = 0.5, label = "Window Size : 1000  Step Size : 50", 
           hjust = 1, vjust = 0, size = 3.5, family = "serif") +
  theme_minimal(base_size = 12) +
  theme( panel.grid = element_blank(),
        legend.position = "top", panel.border = element_rect(fill = NA, color = "black"),
        axis.line = element_blank(), axis.ticks = element_line(color = "black"), 
        axis.ticks.x = element_line(color = "black"), plot.margin = margin(5.5, 5.5, 5.5, 5.5))
ggsave("Figure.4B.2.pdf", width = 5, height = 3)
data <- read.csv("SimPlot Results Cov.csv") %>% 
  dplyr::select(-KF294357_Longquan_Aa_mouse_coronavirus, -OQ297695_Niviventer_confucianus_coronavirus)
data_long <- data %>% pivot_longer(cols = -CenterPos, names_to = "Sequence", values_to = "Similarity")
ggplot(data_long, aes(x = CenterPos, y = Similarity, color = Sequence)) +
  geom_line(linewidth = 0.5) +
  scale_x_continuous(name = "Position (nt)", breaks = seq(0, 32000, by = 5000),
                     limits = c(0, 32000), expand = c(0, 0)) +
  scale_y_continuous(name = "Similarity", breaks = seq(0.5, 1, by = 0.1), limits = c(0.5, 1)) +
  labs(title = NULL, color = NULL) +
  annotate("text", x = 30000, y = 0.5, label = "Window Size : 1000  Step Size : 200", 
           hjust = 1, vjust = 0, size = 3.5) +
  theme_minimal(base_size = 12) +
  theme(panel.grid = element_blank(), legend.position = "top",
        panel.border = element_rect(fill = NA, color = "black"),
        axis.line = element_blank(), axis.ticks = element_line(color = "black"), 
        axis.ticks.x = element_line(color = "black"), plot.margin = margin(5.5, 5.5, 5.5, 5.5))
ggsave("Figure.3D.pdf", width = 5, height = 3, dpi = 300)
####phylogenetic signal####
library(caper) 
library(geiger) 
library(phangorn) 
library(phytools)
library(picante)
library(readr)
##
tree <- read.tree("rename_cytb_mafft.fa.contree")
tree$tip.label <- gsub("_.*", "", tree$tip.label)
tree <- midpoint.root(tree)
tree <- compute.brlen(tree, method = "Grafen")
str(tree)
is.binary(tree)
is.rooted(tree)
is.ultrametric(tree)
Sample.type <- metadata %>% dplyr::select(Library,Sample.type) %>% filter(!Sample.type=="Soil")
data1 <- read.csv("alphadata.csv") %>% dplyr::select(-1) %>% dplyr::rename(Library=sample)
dat <- merge(Sample.type, data1, by = "Library")
head(dat)
dat1 <-dat %>% dplyr::select(Library,Shannon)
Group <- metadata %>% dplyr::select( Library,Species)
merged_data <- merge(Group, dat1, by ="Library",  all.x = F)
merged_data$tiplabel <- merged_data$Library
data <-merged_data
glimpse(data)
check <- name.check(phy = tree, data = data, data.names = data$tiplabel)
mytree <- tree
mydata <- data
str(mytree)
glimpse(mydata)
mydata <- as.data.frame(mydata)
class(mydata)
log <- pull(mydata, Shannon)
names(log) <- mydata$tiplabel
lambda1 <- phylosig(mytree, log, method = "lambda", test = TRUE)
K1 <- phylosig(mytree, log, method = "K", test = TRUE, nsim = 1000)
#
tree <- read.tree("rename_cytb_Mammalia_mafft.fa.contree")
tree$tip.label <- gsub("_.*", "", tree$tip.label)
tree <- midpoint.root(tree)
tree <- compute.brlen(tree, method = "Grafen")
str(tree)
is.binary(tree)
is.rooted(tree)
is.ultrametric(tree)
Sample.type <- metadata %>% dplyr::select(Library, Sample.type) %>% filter(!Sample.type == "Soil")
data1 <- read.csv("alphadata.csv") %>% dplyr::select(-1) %>% rename(Library = sample)
dat <- merge(Sample.type, data1, by = "Library")
dat1 <- dat %>% dplyr::select(Library, Shannon)
Group <- metadata %>% filter(Class == "Mammalia") %>% dplyr::select(Library, Species)
merged_data <- merge(Group, dat1, by = "Library", all.x = F) %>% mutate(tiplabel = Library)
data <- merged_data
check <- name.check(phy = tree, data = data, data.names = data$tiplabel)
mytree <- tree
mydata <- as.data.frame(data)
log <- setNames(mydata$Shannon, mydata$tiplabel)
lambda2 <- phylosig(mytree, log, method = "lambda", test = TRUE)
K2 <- phylosig(mytree, log, method = "K", test = TRUE, nsim = 1000)
#
tree <- read.tree("rename_cytb_Aves_mafft.fa.contree")
tree$tip.label <- gsub("_.*", "", tree$tip.label)
tree <- midpoint.root(tree)
tree <- compute.brlen(tree, method = "Grafen")
str(tree)
is.binary(tree)
is.rooted(tree)
is.ultrametric(tree)
Sample.type <- metadata %>% dplyr::select(Library, Sample.type) %>% filter(!Sample.type == "Soil")
data1 <- read.csv("alphadata.csv") %>% dplyr::select(-1) %>% rename(Library = sample)
dat <- merge(Sample.type, data1, by = "Library") %>% dplyr::select(Library, Shannon)
Group <- metadata %>% filter(Class == "Aves") %>% dplyr::select(Library, Species)
merged_data <- merge(Group, dat, by = "Library", all.x = F) %>% mutate(tiplabel = Library)
check <- name.check(phy = tree, data = merged_data, data.names = merged_data$tiplabel)
mydata <- as.data.frame(merged_data)
log <- setNames(mydata$Shannon, mydata$tiplabel)
lambda3 <- phylosig(tree, log, method = "lambda", test = TRUE)
K3 <- phylosig(tree, log, method = "K", test = TRUE, nsim = 1000)
extract_lambda <- function(phylosig_obj) {
  c(lambda = phylosig_obj$lambda,
    logL = phylosig_obj$logL,
    LR = 2*(phylosig_obj$logL - phylosig_obj$logL0),
    p.value = phylosig_obj$P)
}
extract_K <- function(phylosig_obj) {
  c(K = phylosig_obj$K,
    p.value = phylosig_obj$P)
}
lambda_results <- bind_rows(
  extract_lambda(lambda1) %>% as.data.frame() %>% t() %>% as.data.frame() %>% mutate(Trait = "ALL"),
  extract_lambda(lambda2) %>% as.data.frame() %>% t() %>% as.data.frame() %>% mutate(Trait = "Mammalia"), 
  extract_lambda(lambda3) %>% as.data.frame() %>% t() %>% as.data.frame() %>% mutate(Trait = "Aves"))
K_results <- bind_rows(
  extract_K(K1) %>% as.data.frame() %>% t() %>% as.data.frame() %>% mutate(Trait = "ALL"),
  extract_K(K2) %>% as.data.frame() %>% t() %>% as.data.frame() %>% mutate(Trait = "Mammalia"),
  extract_K(K3) %>% as.data.frame() %>% t() %>% as.data.frame() %>% mutate(Trait = "Aves"))
final_results <- left_join(lambda_results, K_results, by = "Trait") %>% dplyr::select(Trait, lambda, lambda_p = p.value.x, K, K_p = p.value.y, logL, LR)
# Trait       lambda     lambda_p          K   K_p       logL            LR
# 1      ALL 4.369428e-01 7.313561e-12 0.01446054 0.041 -261.94872 46.9415506961
# 2 Mammalia 4.299241e-01 3.050432e-09 0.02898824 0.010 -158.96113 35.1513922963
# 3     Aves 7.393505e-05 1.000000e+00 0.02844386 0.335  -94.13284 -0.0005108987

####Figure 5B####
mycol1 <- c(
  "antibiotic efflux" = "#5C88DAFF", "antibiotic efflux;reduced permeability to antibiotic" = "#00AF66FF",
  "antibiotic inactivation" = "#CC0C00FF", "antibiotic target alteration" = "#84BD00FF",
  "antibiotic target protection" = "#00B5E2FF", "antibiotic target replacement" = "#FFCD00FF",
  "Others" = "#7C878EFF",
  "acridine_dye" = "#D63A3AFF", "aminocoumarin" = "#FF7F0EFF", "aminoglycoside" = "#FFBF50FF",
  "beta-lactam" = "yellow", "diaminopyrimidine" = "#FFFFBF", "fluoroquinolone" = "#2CA02C",
  "fosfomycin" = "#B2FF8C", "glycopeptide" = "#10CF9BFF", "MLS" = "#CCFDFF",
  "Multidrug" = "#009DD9FF", "nitroimidazole" = "#0BD0D9FF", "peptide" = "#0066FF",
  "phenicol" = "#FFBCFF", "rifamycin" = "#C7519CFF", "sulfonamide" = "#8A60B0FF",
  "tetracycline" = "#924900",
  "IE|conjugation" = "#FB9A99FF", "T|NA" = "#A6CEE3FF", "T|conjugation" = "#B2DF8AFF",
  "RRR|initiation,copy number control,plasmid" = "#33A02CFF", "IE|NA" = "#1F78B4FF",
  "P|regulation,infection" = "#E31A1CFF", "RRR|transfer,initiation,conjugation" = "#FDBF6FFF",
  "RRR|NA" = "#FF7F00FF", "RRR|partitioning" = "#CAB2D6FF", "IE|regulation" = "#6A3D9AFF",
  "STD|NA" = "#FFFF99FF", "Other" = "#B15928FF",
  "Adherence" = "#B2E5FFFF", "Antimicrobial activity/Competitive advantage" = "#7EC3E5FF",
  "Biofilm" = "#2C85B2FF", "Effector delivery system" = "#BFB2FFFF", "Exoenzyme" = "#FFB2B2FF",
  "Exotoxin" = "#B22C2CFF", "Immune modulation" = "#CC8E51FF", "Invasion" = "#FFD8B2FF",
  "Motility" = "#A3CC51FF", "Nutritional/Metabolic factor" = "#C3E57EFF",
  "Stress survival" = "#8F7EE5FF", "Others" = "#E5FFB2FF")

gene_abundance <- dataARG1 %>% group_by(GENE, ARG.classes) %>%
  summarise(Total_RPKM = sum(RPKM), .groups = "drop") %>% arrange(desc(Total_RPKM))
gene_prevalence <- dataARG1 %>% distinct(GENE, Library, ARG.classes) %>%
  group_by(GENE, ARG.classes) %>%
  summarise(Present_in_n_Libraries = n(),
            Prevalence = n() / n_distinct(dataARG1$Library) * 100,.groups = "drop") %>% arrange(desc(Prevalence))
merged_data <- gene_abundance %>% inner_join(gene_prevalence, by = c("GENE", "ARG.classes"))
ARGpoint <- ggplot(merged_data, aes(x = Prevalence, y = Total_RPKM, color = ARG.classes)) + geom_point(size = 2, alpha = 0.8) +
  ggrepel::geom_text_repel(aes(label = ifelse(Prevalence > 10 & Total_RPKM > 50, GENE, "")), size = 2, box.padding = 0.3, max.overlaps = 20, min.segment.length = 0.2, force = 0.5) +
  scale_color_manual(values = mycol1) + scale_y_log10() +labs(x = "Prevalence (%)", y = "Abundance", color = "ARG Classes") +
  theme_minimal() + theme(panel.grid = element_blank(), panel.background = element_blank(),
                          axis.line = element_line(color = "black"), axis.ticks = element_line(color = "black"),
                          axis.ticks.length = unit(0.1, "cm"), legend.position = "none",
                          text = element_text(size = 6), axis.text = element_text(size = 6),
                          axis.title = element_text(size = 6))
ARGpoint
ggsave("Figure.5B.pdf",plot=ARGpoint,device = "pdf",height =3,width =2.5)

####Figure 5C and Figure S6A####
gene_summary <- bind_rows(
  dataARG1 %>% count(ARG.classes, name = "count") %>% 
    rename(Category = ARG.classes) %>% mutate(Group = "ARG.classes", percentage = count / sum(count) * 100),
  dataARG1 %>% count(Mechanism, name = "count") %>% 
    rename(Category = Mechanism) %>% mutate(Group = "Mechanism", percentage = count / sum(count) * 100)) %>% group_by(Group) %>% mutate(Category = fct_reorder(Category, percentage, .desc = TRUE)) %>% ungroup()
ARGDonut1 <- ggplot(gene_summary, aes(x = factor(Group, levels = c('Mechanism', 'ARG.classes')), y = percentage, fill = Category)) +
  geom_bar(stat = 'identity', width = 0.8, position = position_stack(reverse = TRUE), linewidth = 0.3) +
  coord_polar(theta = 'y') + scale_fill_manual(values = mycol1) + theme_void() + 
  labs(title = "ARGs Number") + theme(legend.position = "none",plot.title = element_text(size = 6))
RPKM_summary <- bind_rows(
  dataARG1 %>% group_by(ARG.classes) %>% summarise(RPKM_sum = sum(RPKM)) %>% 
    rename(Category = ARG.classes) %>% mutate(Group = "ARG.classes", percentage = round(RPKM_sum / sum(RPKM_sum) * 100, 2)),
  dataARG1 %>% group_by(Mechanism) %>% summarise(RPKM_sum = sum(RPKM)) %>% 
    rename(Category = Mechanism) %>% mutate(Group = "Mechanism", percentage = round(RPKM_sum / sum(RPKM_sum) * 100, 2))) %>% group_by(Group) %>% mutate(Category = fct_reorder(Category, percentage, .desc = TRUE)) %>% ungroup()
ARGDonut2 <- ggplot(RPKM_summary, aes(x = factor(Group, levels = c('Mechanism', 'ARG.classes')), 
                                      y = percentage, fill = Category)) +
  geom_bar(stat = 'identity', width = 0.8, position = position_stack(reverse = TRUE), color = "white", linewidth = 0.3) +
  coord_polar(theta = 'y') + scale_fill_manual(values = mycol1) + theme_void() + 
  labs(title = "ARGs Abundance") + theme(legend.position = "right", legend.title = element_text(size = 8), 
                                         legend.text = element_text(size = 6), legend.key.size = unit(0.5, "lines"),plot.title = element_text(size = 6))

result <- dataMGE1 %>% group_by(Mechanism) %>% summarise(Count = n(), Total_RPKM = sum(RPKM))
result_long <- result %>%
  mutate(Count_Pct = Count / sum(Count) * 100, RPKM_Pct = Total_RPKM / sum(Total_RPKM) * 100) %>%
  pivot_longer(cols = c(Count_Pct, RPKM_Pct), names_to = "group", values_to = "percentage") %>%
  mutate(group = case_when(group == "Count_Pct" ~ "Count", group == "RPKM_Pct" ~ "Total_RPKM"),percentage = round(percentage, 2)) %>%
  dplyr::select(Mechanism, group, percentage) %>% arrange(group, desc(percentage)) %>%
  group_by(group) %>% mutate(Mechanism = fct_reorder(Mechanism, percentage, .desc = TRUE)) %>% ungroup()
MGEDonut <- ggplot(result_long, aes(x = factor(group, levels = c('Count', 'Total_RPKM')), y = percentage, fill = Mechanism)) +
  geom_bar(stat = 'identity', width = 0.8, position = position_stack(reverse = TRUE), color = "white", linewidth = 0.3) +
  coord_polar(theta = 'y') + scale_fill_manual(values = mycol1) + theme_void() + 
  labs(title = "MGEs") + theme(legend.position = "right", legend.title = element_text(size = 8), 
                               legend.text = element_text(size = 6), legend.key.size = unit(0.5, "lines"),plot.title = element_text(size = 6))

result <- dataVFG1 %>% group_by(Mechanism) %>% summarise(Count = n(), Total_RPKM = sum(RPKM))
result_long <- result %>%
  mutate(Count_Pct = Count / sum(Count) * 100,  RPKM_Pct = Total_RPKM / sum(Total_RPKM) * 100) %>%
  pivot_longer(cols = c(Count_Pct, RPKM_Pct), names_to = "group", values_to = "percentage") %>%
  mutate(group = case_when(group == "Count_Pct" ~ "Count", group == "RPKM_Pct" ~ "Total_RPKM"),percentage = round(percentage, 2)) %>%
  dplyr::select(Mechanism, group, percentage) %>% arrange(group, desc(percentage)) %>% group_by(group) %>%
  mutate(Mechanism = fct_reorder(Mechanism, percentage, .desc = TRUE)) %>% ungroup()
VFGDonut <- ggplot(result_long, aes(x = factor(group, levels = c('Count', 'Total_RPKM')), y = percentage, fill = Mechanism)) +
  geom_bar(stat = 'identity', width = 0.8, position = position_stack(reverse = TRUE), color = "white", linewidth = 0.3) +
  coord_polar(theta = 'y') + scale_fill_manual(values = mycol1) + theme_void() + 
  labs(title = "VFs") + theme(legend.position = "right", legend.title = element_text(size = 8),
                              legend.text = element_text(size = 6), legend.key.size = unit(0.5, "lines"),plot.title = element_text(size = 6))
#
Donut=ARGDonut1|ARGDonut2|MGEDonut|VFGDonut
ggsave("Figure.5C and Figure.S6A.pdf",plot=Donut,device = "pdf",height =3,width =10)

####Figure 5A and Figure S4####
ann_colors = list(ARG.classes = mycol1, Sample.type = Sample.typecolor, Class = Classcolor, Condition = Conditioncolor, Season = Seasoncolor)
#
annotation_col_order <- metadata %>%
  dplyr::select(Library, Class, Sample.type, Season, Condition) %>%
  arrange(Class, desc(Sample.type), Season, Condition) %>%
  mutate(across(everything(), ~replace_na(., "Soil")))
annotation_col <- annotation_col_order %>% column_to_rownames("Library")
#
gene_counts <- dataARG1 %>% dplyr::select(ARG.classes,GENE) %>% distinct() %>% 
               group_by(ARG.classes) %>% summarise(Gene_Count=n_distinct(GENE)) %>% arrange(desc(Gene_Count))
data <- merge(metadata,dataARG1,by=c("Library"), all.x = F) %>% group_by(GENE, Library) %>%
        summarise(RPKM = log10(sum(RPKM)+1), .groups = "drop") %>%
        pivot_wider(names_from = Library, values_from = RPKM, values_fill = 0) %>% as.data.frame() 
rownames(data) <- data$GENE
data1 <- data %>% arrange(GENE) %>% dplyr::select(-GENE)
col_names <- names(data1)
sorted_col_names <- col_names[order(match(col_names, annotation_col_order$Library))]
data1_sorted <- data1[, sorted_col_names]
#
plotdata1 <- as.data.frame(data1_sorted[
  apply(data1_sorted > 0, 1, sum) > 5,
  apply(data1_sorted > 0, 2, sum) > 5]) 
#
data <- dataARG1 %>% dplyr::select(ARG.classes,GENE) %>% distinct()
annotation_row <- subset(data, GENE %in% rownames(plotdata1))
rownames(annotation_row) <- annotation_row$GENE
annotation_row <- annotation_row %>% dplyr::select(ARG.classes)
annotation_row <- annotation_row[rownames(plotdata1), , drop = FALSE]
#
ARGheatmap <- pheatmap(plotdata1,show_rownames=T,show_colnames=F,
                       cluster_rows = T,cluster_cols = F,
                       color = colorRampPalette(c("white" ,"firebrick3"))(1000),
                       border= T, border_color = "grey80",legend = T,
                       legend_breaks=c(0,0.5,1,1.5,2,max(plotdata1)),legend_labels = c("0","0.5","1","1.5","2","log10RPKM+1"),
                       fontsize = 6,cellwidth = 6,cellheight =6,angle_col = 90,
                       annotation_col = annotation_col,annotation_row = annotation_row,
                       gaps_col = c(21),annotation_colors = ann_colors,annotation_height = 1)
ARGheatmap
ggsave("Figure.5A.pdf",plot=ARGheatmap,device = "pdf",height =5,width =5)
#
plotdata2 <- as.data.frame(data1_sorted)
#
data <- dataARG1 %>% dplyr::select(ARG.classes,GENE) %>% distinct()
annotation_row <- subset(data, GENE %in% rownames(plotdata2))
rownames(annotation_row) <- annotation_row$GENE
annotation_row <- annotation_row %>% dplyr::select(ARG.classes)
annotation_row <- annotation_row[rownames(plotdata2), , drop = FALSE]
ARGheatmap2 <- pheatmap(plotdata2,show_rownames=T,show_colnames=F,cluster_rows = T,cluster_cols = F,
                        color = colorRampPalette(c("white" ,"firebrick3"))(1000),
                        border= T, border_color = "grey80",legend = T,
                        legend_breaks=c(0,0.5,1,1.5,2,max(plotdata2)),legend_labels = c("0","0.5","1","1.5","2","log10RPKM+1"),
                        fontsize = 6,cellwidth = 6,cellheight =9,angle_col = 90,
                        annotation_col = annotation_col,annotation_row = annotation_row,
                        gaps_col = c(58,91),annotation_colors = ann_colors,annotation_height = 1)
ARGheatmap2
ggsave("Figure.S4.pdf",plot=ARGheatmap2,device = "pdf",height =15,width =15)
####Figure 5D and 5E####
dataARG2 <- dataARG1 %>%
  group_by(GENE, Library) %>%
  summarise(RPKM = sum(RPKM), .groups = "drop") %>%
  pivot_wider(names_from = Library, values_from = RPKM, values_fill = 0) %>%
  column_to_rownames(var = "GENE") %>% t() %>%
  decostand(method = "hellinger") %>% as.data.frame()
dataARG2$Library <- rownames(dataARG2)

df1 <- metadata %>% dplyr::select(order, Library, Class) %>%
  filter(if (!any(c("Sample.type", "Season") %in% names(.))) !is.na(order) else TRUE) %>%
  dplyr::select(-order)
colnames(df1)[1:2] <- c("sample", "group")

genus <- dataARG2 %>% dplyr::select(-Library) %>% t()
Shannon <- vegan::diversity(genus, index = "shannon", MARGIN = 2)
Richness <- specnumber(genus, MARGIN = 2)
index <- as.data.frame(cbind(Shannon, Richness))
index$sample <- rownames(index)
alphadata <- merge(index, df1, by = 'sample')
write.csv(alphadata, "alphadata_ARG.csv")
data_long <- tidyr::gather(alphadata, variable, value, -sample, -group)
result <- data_long %>%
  rstatix::group_by(variable) %>%
  rstatix::wilcox_test(value ~ group) %>%
  rstatix::adjust_pvalue(method = "BH") %>%
  rstatix::add_significance("p.adj")
result

data_long1 <- data_long %>%
  left_join(result, by = "variable") %>%
  mutate(facet_title = paste0(variable, p.adj.signif))

alphaClass <- ggplot(data_long1, aes(x = group, y = value, color = group)) +
  stat_boxplot(geom = "errorbar", linewidth = 0.1) +
  geom_boxplot(linewidth = 0.5, outlier.shape = NA) +
  geom_jitter(width = 0.1, alpha = 0.5, size = 1) +
  scale_color_manual(values = ann_colors$color) +
  facet_wrap(~ facet_title, scales = "free_y", nrow = 1) +
  labs(title = "Alpha Diversity", x = "", y = "") +
  theme_bw() + theme(panel.background = element_blank(), panel.grid = element_blank(),
                     strip.text.x = element_text(size = 8), plot.title = element_text(hjust = 0.5, size = 8),
                     axis.text.x = element_text(size = 8, angle = 45, hjust = 1),
                     axis.text.y = element_text(size = 8), legend.position = "none")
alphaClass

group <- metadata %>% dplyr::select(order, Library, Class) %>%
  filter(if (!any(c("Sample.type", "Season") %in% names(.))) !is.na(order) else TRUE)
df_group <- merge(group, dataARG2, by = "Library", all.x = F) %>% dplyr::select(-1)
df_group.distance <- vegdist(dplyr::select(df_group, 3:ncol(df_group)), method = 'bray')
pcoa <- cmdscale(df_group.distance, k = 2, eig = TRUE)
plot_data <- data.frame(pcoa$points)
eig <- pcoa$eig
data <- data.frame(Class = df_group$Class, PCoA1 = plot_data[,1], PCoA2 = plot_data[,2])

adonis_result <- adonis2(df_group.distance ~ Class, df_group, permutations = 999, method = "bray")
adonis_r2 <- adonis_result$R2[1]
adonis_p <- adonis_result$`Pr(>F)`[1]
adonis_label <- paste0("PERMANOVA: R² = ", round(adonis_r2, 3), ", P = ", ifelse(adonis_p < 0.001, "<0.001", round(adonis_p, 3)))
#
betaClass <- ggplot(data, aes(x = PCoA1, y = PCoA2, shape = Class, color = Class)) +
  geom_point(size = 1, alpha = 0.8) + 
  labs(x = paste0("PCoA1(", format(100 * eig[1] / sum(eig), digits = 4), "%)"),
       y = paste0("PCoA2(", format(100 * eig[2] / sum(eig), digits = 4), "%)"),
       title = adonis_label) +
  scale_color_manual(values = ann_colors$color) +
  scale_shape_manual(values = ann_colors$shape) +
  scale_fill_manual(values = ann_colors$color) +
  geom_vline(aes(xintercept = 0), linetype = "dotted") +
  geom_hline(aes(yintercept = 0), linetype = "dotted") +
  stat_ellipse(geom = "polygon", aes(fill = Class), alpha = 0.2,
               level = 0.95, linetype = 1, linewidth = 0.1, show.legend = F) +
  theme(panel.background = element_rect(fill = 'white', colour = 'black'),
        panel.grid = element_blank(),
        axis.title = element_text(size = 8), axis.text = element_text(size = 8),
        axis.ticks.length = unit(0.5, "lines"), axis.ticks = element_line(color = 'black'),
        axis.line = element_line(colour = "black"),
        legend.title = element_text(size = 8), legend.text = element_text(size = 8),
        legend.key = element_blank(), legend.background = element_blank(),
        plot.title = element_text(size = 8, hjust = 0.5, face = "bold"))
betaClass
pClass = alphaClass+betaClass + plot_layout(widths = c(2,1))
ggsave("Figure.5D and 5E.pdf",height =3,width =8)

####Figure 5F#####
positive <- merge(metadata, dataARG1, by = "Library") %>% mutate(Class = replace_na(Class, "Soil")) %>% 
  filter(ARG.classes == "Multidrug") %>% 
  distinct(Library, Class, ARG.classes)%>% 
  count(Class) %>% rename(n_positive = n)
prevalence_data <- metadata %>% dplyr::select(Library, Class) %>% mutate(Class = replace_na(Class, "Soil")) %>% count(Class) %>% rename(n_total = n) %>% left_join(positive, by = "Class") %>% mutate(n_positive = coalesce(n_positive, 0),Prevalence = n_positive / n_total * 100) %>% filter(Class != "Reptilia")
ggplot(prevalence_data, aes(x = Class, y = Prevalence, fill = Class)) + geom_bar(stat = "identity", width = 0.7) +
  scale_fill_manual(values = c(Mammalia = "#003366", Aves = "#ff6600",Soil = "#8B7500")) +
  labs(x = "Class", y = "Multidrug Prevalence (%)") +
  theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6),
        panel.grid = element_blank(), legend.position = "none",
        axis.title.x = element_text(size = 6), axis.title.y = element_text(size = 6))
ggsave("Figure.5F.pdf",device = "pdf",height =2,width =2)
#
Multidrug <- merge(metadata, dataARG1, by = "Library") %>% mutate(Class = replace_na(Class, "Soil")) %>% filter(ARG.classes %in% c("Multidrug")) %>% dplyr::select(Class,GENE) %>% distinct() 
table(Multidrug$Class)
gene_list <- list(
  Aves = unique(Multidrug$GENE[Multidrug$Class == "Aves"]),
  Mammalia = unique(Multidrug$GENE[Multidrug$Class == "Mammalia"]),
  Soil = unique(Multidrug$GENE[Multidrug$Class == "Soil"]))
fill_colors <- c("#ff660099", "#00336699", "#8B750099")
venn.plot <- venn.diagram(x = gene_list,category.names = c("Aves", "Mammalia", "Soil"),filename = NULL,output = TRUE,fill = fill_colors,alpha = 0.6,col = "transparent",cat.col = "black",lty = "blank",lwd = 0,cat.cex = 1.2,cex = 1.2)
venn.plot 
pdf("Figure.5F_venn.pdf")
grid.draw(venn.plot)
dev.off()
####Figure S5#####
data <- dataARG1 %>% dplyr::select(GENE,RESISTANCE, ARG.classes, CONTIGS, phylum, class, order, family) %>%
  mutate(contig_bac = sapply(1:nrow(.), function(i) {
    parts <- c("d__Bacteria")
    if (!is.na(phylum[i])) parts <- c(parts, paste0("p__", phylum[i]))
    if (!is.na(class[i])) parts <- c(parts, paste0("c__", class[i]))
    if (!is.na(order[i])) parts <- c(parts, paste0("o__", order[i]))
    if (!is.na(family[i])) parts <- c(parts, paste0("f__", family[i]))
    paste(parts, collapse = "|")
  })) %>% dplyr::select(-c(phylum, class, order, family))
gene_counts <- table(data$GENE)
gene_counts <- sort(gene_counts, decreasing = TRUE)
head(gene_counts,10)
data_contig <- data
Freq <- aggregate(data_contig$CONTIGS,by=list(data_contig$contig_bac,data_contig$GENE),length)
names(Freq) <- c("Taxa","GENE","Freq")
Tax <- strsplit(Freq$Taxa,"|",fixed = T)
result <- NULL
for (i in 1:7) {
  level <- sapply(Tax, "[",i)
  result <- cbind(result,level)
}
result <- data.frame(Freq$GENE, result,Freq$Freq)
names(result) <- c("ARG","Kingdom","Phylum","Class","Order","Family","Genus","Species","Freq")
ARGs_m <- dataARG1 %>% dplyr::select(GENE,ARG.classes) %>% dplyr::rename(ARG=GENE)
result <-  merge(ARGs_m,result, by = "ARG",all.x = F)
head(result)
top5 <- names(sort(gene_counts, decreasing = TRUE))[1:10]
result <- result[which(result$ARG %in% top5),]
#
result$Phylum[which(is.na(result$Phylum) | result$Phylum=="unknown")] <- "p_unknown"
result$Class[which(is.na(result$Class) | result$Class=="unknown")] <- "c_unknown"
result$Order[which(is.na(result$Order) | result$Order=="unknown")] <- "o_unknown"
result$Family[which(is.na(result$Family) | result$Family=="unknown")] <- "f_unknown"
result$Genus[which(is.na(result$Genus) | result$Genus=="unknown")] <- "g_unknown"
result$Species[which(is.na(result$Species) | result$Species=="unknown")] <- "s_unknown"
ARG.classes_phylum <- aggregate(result$Freq, by = list(result$ARG.classes,result$ARG), FUN = sum)
names(ARG.classes_phylum) <- c('source', 'target', 'Freq')
ARG_phylum <- aggregate(result$Freq, by = list(result$ARG,result$Phylum), FUN = sum)
names(ARG_phylum) <- c('source', 'target', 'Freq')
phylum_class <- aggregate(result$Freq, by = list(result$Phylum,result$Class), FUN = sum)
names(phylum_class) <- c('source', 'target', 'Freq')
class_order <- aggregate(result$Freq, by = list(result$Class,result$Order), FUN = sum)
names(class_order) <- c('source', 'target', 'Freq')
order_family <- aggregate(result$Freq, by = list(result$Order,result$Family), FUN = sum)
names(order_family) <- c('source', 'target', 'Freq')
family_genus <- aggregate(result$Freq, by = list(result$Family,result$Genus), FUN = sum)
names(family_genus) <- c('source', 'target', 'Freq')
genus_species <- aggregate(result$Freq, by = list(result$Genus,result$Species), FUN = sum)
names(genus_species) <- c('source', 'target', 'Freq')
link_list <- rbind(ARG.classes_phylum,ARG_phylum,phylum_class,class_order,order_family,family_genus,genus_species)
unknown_row <- unique(c(grep("unknown",link_list$source,fixed = F),
                        grep("unknown",link_list$target,fixed = F)))
link_list <- link_list[-unknown_row,]
node_list <- reshape2::melt(result[,-3], id = 'Freq')
node_list <- node_list[!duplicated(node_list$value), ]
node_list <- node_list[-grep("unknown",node_list$value,fixed = F),]
link_list$IDsource <- match(link_list$source, node_list$value) - 1 
link_list$IDtarget <- match(link_list$target, node_list$value) - 1
ARG_Taxa_Sankey <- sankeyNetwork(Links = link_list, Nodes = node_list,
                                 Source = 'IDsource', Target = 'IDtarget', Value = 'Freq', 
                                 NodeID = 'value', NodeGroup = 'variable', 
                                 fontSize = 20,fontFamily = "Arial",
                                 sinksRight = FALSE,width = 1700,height = 1400)

ARG_Taxa_Sankey
saveNetwork(ARG_Taxa_Sankey,"Figure.S5.html")
webshot("Figure.S5.html","Figure.S5.png") 
####Figure S6B and C####
dataARG2 <- dataARG1 %>%
  mutate(ARG.classes = paste0("ARG_", ARG.classes))%>%
  group_by(ARG.classes, Library) %>%
  summarise(RPKM = sum(RPKM), .groups = "drop") %>%
  pivot_wider(
    names_from = Library,
    values_from = RPKM,
    values_fill = 0)%>%
  column_to_rownames(var = "ARG.classes")%>%t()
dataARG3 <- as.data.frame(decostand(dataARG2, method = "hellinger"))
#
datapathogen <-  pathogen %>%
  mutate(S = paste0("pathogen_", S))%>%
  group_by(S, Library) %>%
  summarise(RPM = sum(RPM), .groups = "drop") %>%
  pivot_wider(
    names_from = Library,
    values_from = RPM,
    values_fill = 0)%>%
  column_to_rownames(var = "S")%>%t()
datapathogen1 <- as.data.frame(decostand(datapathogen, method = "hellinger"))
#
dataVFG2 <- dataVFG1 %>%
  mutate(GENE = paste0("VFG_", GENE)) %>%
  group_by(GENE, Library) %>%
  summarise(RPKM = sum(RPKM), .groups = "drop") %>%
  pivot_wider(
    names_from = Library,
    values_from = RPKM,
    values_fill = 0)%>%
  column_to_rownames(var = "GENE")%>%t()
dataVFG3 <-  as.data.frame(decostand(dataVFG2, method = "hellinger"))
#

dataMGE2 <- dataMGE1 %>%
  mutate(GENE = paste0("MGE_", GENE))  %>%
  group_by(GENE, Library) %>%
  summarise(RPKM = sum(RPKM), .groups = "drop") %>%
  pivot_wider(
    names_from = Library,
    values_from = RPKM,
    values_fill = 0)%>%
  column_to_rownames(var = "GENE")%>%t()
dataMGE3 <-  as.data.frame(decostand(dataMGE2, method = "hellinger"))
datapathogen1$Library <- rownames(datapathogen1)
dataARG3$Library <- rownames(dataARG3)
dataVFG3$Library <- rownames(dataVFG3)
dataMGE3$Library <- rownames(dataMGE3)

df1 <- datapathogen1 %>%
  inner_join(dataARG3, by = "Library") %>%
  inner_join(dataVFG3, by = "Library") %>%
  inner_join(dataMGE3, by = "Library")
df2 <- df1 %>% dplyr::select(where(~ is.numeric(.) && sum(., na.rm = TRUE) != 0)) 
"Library" %in% colnames(df2)

col_names <- colnames(df2)
microbe_cols <- grep("^pathogen_", col_names)
arg_cols <- grep("^ARG_", col_names)
mge_cols <- grep("^MGE_", col_names)
vfg_cols <- grep("^VFG_", col_names)
mantel_ARG_data <- df2 %>% 
  dplyr::select(all_of(arg_cols)) %>%
  rename_with(~ str_remove(., "ARG_"))
mantel <- mantel_test(df2,mantel_ARG_data,
                      mantel_fun = 'mantel',
                      spec_select = list(Pathogen= microbe_cols,VFs= vfg_cols,MGEs= mge_cols)) %>%
  mutate(rd = cut(r, breaks = c(-Inf, 0.2, 0.3, Inf),
                  labels = c("< 0.2", "0.2 - 0.3", ">= 0.3")),
         pd = cut(p, breaks = c(-Inf, 0.01, 0.05, Inf),
                  labels = c("< 0.01", "0.01 - 0.05", ">= 0.05")));
mantel
pdf("Figure.S6C.pdf", width = 14, height = 12)
correlate( mantel_ARG_data,method = "spearman",
           adjust = TRUE, 
           adjust_method = "BH") %>%
  qcorrplot(type = "lower", diag = F) +
  geom_square() +
  geom_couple(aes(colour = pd, size = rd), data = mantel, curvature = 0.1) +
  geom_mark(sep = '\n',size = 4, sig_level = c(0.05, 0.01, 0.001),
            sig_thres = 0.05, color = 'black') +
  scale_fill_gradientn(colours = RColorBrewer::brewer.pal(9, "RdBu")) +
  scale_size_manual(values = c(0.5, 1, 2)) +
  scale_colour_manual(values = color_pal(3)) +
  labs(fill = "Spearman's correlation",
       size = "Mantel's r",
       colour = "Mantel's p")+
  theme(
    text = element_text(size = 14),
    plot.title = element_text(size = 14, colour = "black", hjust = 0.5),
    legend.title = element_text(color = "black", size = 14),
    legend.text = element_text(color = "black", size = 14),
    axis.text.y = element_text(size = 14, color = "black", vjust = 0.5, hjust = 1, angle = 0),
    axis.text.x = element_text(size = 14, color = "black", vjust = 0.5, hjust = 0.5, angle = 45))
dev.off()  
#
dataMGE4 <- dataMGE1 %>%
  mutate(Mechanism = paste0("MGE_", Mechanism)) %>%
  group_by(Mechanism, Library) %>% summarise(RPKM = sum(RPKM), .groups = "drop") %>%
  pivot_wider(names_from = Mechanism, values_from = RPKM, values_fill = 0) %>%
  column_to_rownames("Library")
dataMGE5 <-  as.data.frame(decostand(dataMGE4, method = "hellinger"))
#
dataARG4 <- dataARG1 %>%
  mutate(GENE = paste0("ARG_", GENE)) %>%
  group_by(GENE, Library) %>% summarise(RPKM = sum(RPKM), .groups = "drop") %>%
  pivot_wider(names_from = Library, values_from = RPKM, values_fill = 0) %>%
  column_to_rownames("GENE") %>% t() 
dataARG5 <- as.data.frame(decostand(dataARG4, method = "hellinger"))
#
dataVFG2 <- dataVFG1 %>%
  mutate(GENE = paste0("VFG_", GENE)) %>%
  group_by(GENE, Library) %>% summarise(RPKM = sum(RPKM), .groups = "drop") %>%
  pivot_wider(names_from = Library, values_from = RPKM, values_fill = 0)%>%
  column_to_rownames(var = "GENE") %>% t()
dataVFG3 <-  as.data.frame(decostand(dataVFG2, method = "hellinger"))

dataARG5$Library <- rownames(dataARG5)
dataVFG3$Library <- rownames(dataVFG3)
dataMGE5$Library <- rownames(dataMGE5)
#
df3 <- dataARG5 %>% inner_join(dataVFG3, by = "Library") %>% inner_join(dataMGE5, by = "Library")
df4 <- df3 %>% dplyr::select(where(~ is.numeric(.) && sum(., na.rm = TRUE) != 0)) 
"Library" %in% colnames(df4)
#
col_names <- colnames(df4)
arg_cols <- grep("^ARG_", col_names)
mge_cols <- grep("^MGE_", col_names)
vfg_cols <- grep("^VFG_", col_names)
#
mantel_MGE_data <- df4 %>% dplyr::select(all_of(mge_cols)) %>% rename_with(~ str_remove(., "MGE_"))
mantel <- mantel_test(df4, mantel_MGE_data, mantel_fun = 'mantel',
                      spec_select =  list(ARGs= arg_cols,VFGs= vfg_cols)) %>%
  mutate(rd = cut(r, breaks = c(-Inf, 0.2, 0.4, Inf), labels = c("< 0.2", "0.2 - 0.4", ">= 0.4")),
         pd = cut(p, breaks = c(-Inf, 0.01, 0.05, Inf), labels = c("< 0.01", "0.01 - 0.05", ">= 0.05")));
mantel
pdf("Figure.S6B.pdf", width = 12, height = 10)
correlate( mantel_MGE_data ,method = "spearman", adjust = TRUE,  adjust_method = "BH") %>%
  qcorrplot(type = "lower", diag = F) +
  geom_square() + geom_couple(aes(colour = pd, size = rd), data = mantel, curvature = 0.1) +
  geom_mark(sep = '\n',size = 4, sig_level = c(0.05, 0.01, 0.001),
            sig_thres = 0.05, color = 'black' ) +
  scale_fill_gradientn(colours = RColorBrewer::brewer.pal(9, "RdBu")) +
  scale_size_manual(values = c(0.5, 1, 2)) + scale_colour_manual(values = c("< 0.01" = "#D95F02","0.01 - 0.05" = "#1B9E77", ">= 0.05" = "#CCCCCC99" )) +
  labs(fill = "Spearman's correlation", size = "Mantel's r", colour = "Mantel's p")+
  theme(
    text = element_text(size = 14),  plot.title = element_text(size = 14, colour = "black", hjust = 0.5),
    legend.title = element_text(color = "black", size = 14),
    legend.text = element_text(color = "black", size = 14),
    axis.text.y = element_text(size = 14, color = "black", vjust = 0.5, hjust = 1, angle = 0),
    axis.text.x = element_text(size = 14, color = "black", vjust = 0.5, hjust = 0.5, angle = 45))
dev.off()  
####Figure 6A######
color_mapping <- c(acridine_dye = "#D63A3A", aminocoumarin = "#FF7F0E", aminoglycoside = "#FFBF50", 
                   "beta-lactam" = "yellow", diaminopyrimidine = "#FFFFBF", fluoroquinolone = "#2CA02C", 
                   fosfomycin = "#B2FF8C", glycopeptide = "#10CF9B", MLS = "#CCFDFF", 
                   Multidrug = "#009DD9", nitroimidazole = "#0BD0D9", peptide = "#0066FF", 
                   phenicol = "#FFBCFF", rifamycin = "#C7519C", sulfonamide = "#8A60B0", 
                   tetracycline = "#924900", Host = "black")
#
ARGs <- dataARG1 %>% merge(metadata, by = "Library", all.x = F) %>% 
  dplyr::select(Class, GENE, ARG.classes, RPKM) %>% mutate_all(~ ifelse(is.na(.), "Soil", .))
bipartite_edges <- ARGs %>% group_by(Class, GENE, ARG.classes) %>%
  summarise(Weight = sum(RPKM), Gene_Count = n(), .groups = "drop") %>% arrange(Class, desc(Weight))
head(bipartite_edges)
unique(bipartite_edges$ARG.classes)
bipartite_edges_with_color <- bipartite_edges %>% mutate(edgeColor = color_mapping[ARG.classes])
write.xlsx(bipartite_edges_with_color, "Figure.6A_edges.xlsx")
#
class_nodes <- data.frame(ID = unique(bipartite_edges$Class), Type = "Host", stringsAsFactors = FALSE)
gene_nodes <- data.frame(ID = bipartite_edges$GENE, Type = bipartite_edges$ARG.classes, stringsAsFactors = FALSE) %>% distinct()
nodes <- rbind(class_nodes, gene_nodes) %>% mutate(Type2 = ifelse(Type == "Host", "Host", "GENE"))
nodes_with_color <- nodes %>% mutate(FillColor = ifelse(Type == "Host", color_mapping["Host"], color_mapping[Type]))
write.xlsx(nodes_with_color, "Figure.6A_nodes.xlsx")

####Figure 6B######
#
AMV <- bind_rows(
  dataARG1 %>% dplyr::select(Library, CONTIGS, GENE, Type, Location, Full.Length),
  dataVFG1 %>% dplyr::select(Library, CONTIGS, GENE, Type, Location, Full.Length),
  dataMGE1 %>% dplyr::select(Library, CONTIGS, GENE, Type, Location, Full.Length))
head(AMV)
AMV2 <- AMV %>% dplyr::select(-CONTIGS) %>%
  separate(Location, into = c("CONTIGS", "start", "end", "direction"), sep = "\\.") %>%
  mutate(direction = case_when(direction == "-" ~ "1",direction == "+" ~ "0"),
    strand = ifelse(direction == "0", "forward", "reverse")) %>%
    mutate(start = as.numeric(start),end = as.numeric(end) )
head(AMV2)
AMV2_sorted <- AMV2 %>% arrange(CONTIGS)
AMV2_sorted1 <- metadata %>% 
  dplyr::select(Library, Class) %>%
  mutate_all(~ ifelse(is.na(.), "Soil", .)) %>%
  inner_join(AMV2_sorted, by = "Library")
unique(AMV2_sorted1$Class)
AMV2_sorted1 <- AMV2_sorted1 %>%
  group_by(CONTIGS) %>%
  mutate(to_remove = any(sapply(1:n(), function(i) {
    others <- setdiff(1:n(), i)
    any(abs(start[i] - start[others]) <= 10 | abs(end[i] - end[others]) <= 10)
  }))) %>%
  filter(!to_remove) %>% dplyr::select(-to_remove) %>% filter(n_distinct(Type) > 1) %>%
  ungroup() 

#
AMV2_sorted1_updated <- AMV2_sorted1 %>%
  mutate(
    new_start = ifelse(direction == "1", end, start),
    new_end = ifelse(direction == "1", start, end)) %>%
  dplyr::select(-start, -end) %>%
  dplyr::rename(start = new_start, end = new_end) %>%
  dplyr::select(Library, Class, GENE, Type, CONTIGS, start, end, direction, Full.Length, strand)
AMV2_sorted1 <- AMV2_sorted1_updated 
head(AMV2_sorted1)
arg_genes <- AMV2_sorted1 %>%
  filter(Type == "ARGs") %>%
  dplyr::select(GENE, Type) %>% distinct()
#
AMV2_sorted2 <-AMV2_sorted1 %>% filter(Class=="Aves")
AMV2_sorted3 <-AMV2_sorted1 %>% filter(Class=="Mammalia")
AMV2_sorted4 <-AMV2_sorted1 %>% filter(Class=="Soil")
#
Aves_ARGs <- AMV2_sorted2$GENE[AMV2_sorted2$Type == "ARGs"]
Mammalia_ARGs <- AMV2_sorted3$GENE[AMV2_sorted3$Type == "ARGs"]
Soil_ARGs <- AMV2_sorted4$GENE[AMV2_sorted4$Type == "ARGs"]
#
Aves_Mammalia <- intersect(Aves_ARGs, Mammalia_ARGs)
Aves_Soil <- intersect(Aves_ARGs, Soil_ARGs)
Mammalia_Soil <- intersect(Mammalia_ARGs, Soil_ARGs)
shared_genes <- unique(c(Aves_Mammalia, Aves_Soil,Mammalia_Soil))
shared_genes

for(gene_name in shared_genes) {
  gene_CONTIGSs <- unique(AMV2_sorted1$CONTIGS[AMV2_sorted1$GENE == gene_name])
  ARG_filtered <- AMV2_sorted1 %>% filter(CONTIGS %in% gene_CONTIGSs)
  CONTIGS_groups <- split(unique(ARG_filtered$CONTIGS), 
                           ceiling(seq_along(unique(ARG_filtered$CONTIGS)) / 10))
  pdf_file <- paste0("Figure.6B_", gene_name, ".pdf")
  pdf(pdf_file, width = 8, height = 2 * min(length(CONTIGS_groups), 5))
  for(i in seq_along(CONTIGS_groups)) {
    subset_data <- ARG_filtered %>% filter(CONTIGS %in% CONTIGS_groups[[i]])
    p <- ggplot(subset_data, aes(xmin = start, xmax = end, y = CONTIGS, fill = Type, label = GENE)) +
      geom_gene_arrow() + geom_gene_label(align = "centre", min.size = 0, size = 8) +
      facet_wrap(~ CONTIGS, scales = "free_y", ncol = 1, strip.position = "top") +
      scale_x_continuous(limits = c(0, max(ARG_filtered$Full.Length, na.rm = TRUE) * 1.05),
                         expand = expansion(mult = 0.02)) +
      scale_fill_brewer(palette = "Set3") + labs(title = paste("Gene:", gene_name, "- Group", i)) +
      theme_genes() + theme(text = element_text(size = 6), panel.spacing = unit(0.02, "lines"),
                            legend.position = "bottom", plot.title = element_text(size = 6, hjust = 0.5))
    print(p)
  }
  dev.off()
  cat("Save:", pdf_file, "\n\n")
}
####Figure 7A####
#ARG Richness-abundance
#
alphadata <- read.csv("alphadata_ARG.csv",header = T, row.names = 1) %>% rename(Library=sample)
ARG.Richness<- merge(metadata,alphadata, by = "Library",all.x = F) %>%
  replace(is.na(.), 0) %>% rename(Richness.ARG=Richness)%>%dplyr::select(Library, Richness.ARG)
ARG.Abundance <- dataARG1%>%
  dplyr::select(Library, RPKM) %>%
  group_by(Library) %>% 
  summarise(log10RPKM.ARG = log10(sum(RPKM)+1) )
head(ARG.Richness)
head(ARG.Abundance)
#pathogen Richness-abundance
#
alphadata <- read.csv("alphadata.csv",header = T, row.names = 1) %>% rename(Library=sample)
pathogen.Richness<- merge(metadata,alphadata, by = "Library",all.x = F) %>%
  replace(is.na(.), 0) %>% rename(Richness.pathogen=Richness)%>%dplyr::select(Library, Richness.pathogen)
pathogen.Abundance <- pathogen %>%
  dplyr::select(Library, RPM) %>%
  group_by(Library) %>% 
  summarise(log10RPM.pathogen = log10(sum(RPM)+1) )
head(pathogen.Richness)
head(pathogen.Abundance)

#MGE Richness-abundance
dataMGE2 <-  dataMGE1 %>%
  group_by(GENE, Library) %>%
  summarise(RPKM = sum(RPKM), .groups = "drop") %>%
  pivot_wider(
    names_from = Library,
    values_from = RPKM,
    values_fill = 0)%>%
  column_to_rownames(var = "GENE")%>%t()
row_sums <- rowSums(dataMGE2)
dataMGE2_relative <- dataMGE2/row_sums
dataMGE2 <- as.data.frame(t(dataMGE2_relative)) 
#
tdataMGE2 <- as.data.frame(t(dataMGE2)) %>% rownames_to_column(var = "Library")
metadata_MGE <- merge(metadata,tdataMGE2,by="Library", all.x =T)
metadata_MGE1 <- metadata_MGE[,c("Library","Diet")]
colnames(metadata_MGE1)[1] <- "sample"
colnames(metadata_MGE1)[2] <- "group"
genus <- dataMGE2
group <- metadata_MGE1
#Shannon <- vegan::diversity(genus, index = "shannon", MARGIN = 2, base = exp(1))
Richness <- specnumber(genus, MARGIN = 2)
index <- as.data.frame(Richness)
index$sample<- c(rownames(index))
data <- merge(index,group,by = 'sample')
#
alphadata <- data %>% rename(Library=sample)
MGE.Richness<- merge(metadata,alphadata, by = "Library",all.x = F) %>%
  replace(is.na(.), 0) %>% rename(Richness.MGE=Richness)%>%dplyr::select(Library, Richness.MGE)
MGE.Abundance <- dataMGE1%>%
  dplyr::select(Library, RPKM) %>%
  group_by(Library) %>% 
  summarise(log10RPKM.MGE = log10(sum(RPKM)+1) )
head(MGE.Richness)
head(MGE.Abundance)
#VFG Richness-abundance
dataVFG2 <-  dataVFG1 %>%
  group_by(GENE, Library) %>%
  summarise(RPKM = sum(RPKM), .groups = "drop") %>%
  pivot_wider(
    names_from = Library,
    values_from = RPKM,
    values_fill = 0)%>%
  column_to_rownames(var = "GENE")%>%t()
row_sums <- rowSums(dataVFG2)
dataVFG2_relative <- dataVFG2/row_sums
dataVFG2 <- as.data.frame(t(dataVFG2_relative)) 
#
tdataVFG2 <- as.data.frame(t(dataVFG2)) %>% rownames_to_column(var = "Library")
metadata_VFG <- merge(metadata,tdataVFG2,by="Library", all.x =T)
metadata_VFG1 <- metadata_VFG[,c("Library","Diet")]
colnames(metadata_VFG1)[1] <- "sample"
colnames(metadata_VFG1)[2] <- "group"
genus <- dataVFG2
group <- metadata_VFG1
#Shannon <- vegan::diversity(genus, index = "shannon", MARGIN = 2, base = exp(1))
Richness <- specnumber(genus, MARGIN = 2)
index <- as.data.frame(Richness)
index$sample<- c(rownames(index))
data <- merge(index,group,by = 'sample')
#
alphadata <- data %>% rename(Library=sample)
VFG.Richness<- merge(metadata,alphadata, by = "Library",all.x = F) %>%
  replace(is.na(.), 0) %>% rename(Richness.VFG=Richness)%>%dplyr::select(Library, Richness.VFG)
VFG.Abundance <- dataVFG1%>%
  dplyr::select(Library, RPKM) %>%
  group_by(Library) %>% 
  summarise(log10RPKM.VFG = log10(sum(RPKM)+1) )
head(VFG.Richness)
head(VFG.Abundance)

#
Richness <- ARG.Richness %>%
  full_join(pathogen.Richness, by = "Library") %>%
  full_join(MGE.Richness, by = "Library") %>%
  full_join(VFG.Richness, by = "Library")
Abundance <- ARG.Abundance %>%
  full_join(pathogen.Abundance, by = "Library") %>%
  full_join(MGE.Abundance, by = "Library") %>%
  full_join(VFG.Abundance, by = "Library") %>%
  mutate_all(~replace(., is.na(.), 0)) 

Richness.merge.Abundance<- merge(Richness,Abundance, by = "Library",all.x = T) %>% replace(is.na(.), 0)
colnames(Richness.merge.Abundance)

create_regression_plot <- function(data, x_var, y_var, x_lab = x_var, y_lab = y_var) {
  if (grepl("Richness", x_var) || grepl("Richness", y_var)) {
    line_color <- "#0AA1FF"
    fill_color <- "#a5dff9"
  } else if (grepl("log", x_var) || grepl("log", y_var)) {
    line_color <- "#C388FE"
    fill_color <- "#D1B6E1"
  } 
  ggscatter(data, x = x_var, y = y_var,size = 1.5, add = "reg.line",
            add.params = list(color = line_color, fill = fill_color, size = 1),conf.int = TRUE) +
    stat_cor(method = "spearman", 
             label.x = min(data[[x_var]], na.rm = TRUE) + 0.1*diff(range(data[[x_var]], na.rm = TRUE)),
             label.y = max(data[[y_var]], na.rm = TRUE) - 0.1*diff(range(data[[y_var]], na.rm = TRUE)),
             label.sep = "\n",color = "red") +
    xlab(x_lab) + ylab(y_lab) + theme(plot.title = element_blank())
}
plot_pairs <- list(
  c("Richness.ARG", "Richness.pathogen"), c("Richness.ARG", "Richness.VFG"),
  c("Richness.ARG", "Richness.MGE"), c("Richness.VFG", "Richness.MGE"),
  c("Richness.VFG", "Richness.pathogen"), c("Richness.MGE", "Richness.pathogen"),
  c("log10RPKM.ARG", "log10RPM.pathogen"), c("log10RPKM.ARG", "log10RPKM.VFG"),
  c("log10RPKM.ARG", "log10RPKM.MGE"), c("log10RPKM.VFG", "log10RPKM.MGE"),
  c("log10RPKM.VFG", "log10RPM.pathogen"), c("log10RPKM.MGE", "log10RPM.pathogen"))
all_plots <- purrr::map(plot_pairs, ~ create_regression_plot(
  Richness.merge.Abundance,
  x_var = .x[1], y_var = .x[2],
  x_lab = gsub("Richness\\.|log10RPKM\\.", "", .x[1]),
  y_lab = gsub("Richness\\.|log10RPKM\\.|log10RPM\\.", "", .x[2])))
combined_plot <- ggarrange(plotlist = all_plots, ncol = 6, nrow = 2)
ggsave("Figure.7A.pdf",width =18, height = 6)

####Figure 7B####
ARGs <- dataARG1 %>% mutate(GENE = paste0("ARG_", GENE)) %>%
  group_by(GENE, Library) %>% summarise(RPKM = sum(RPKM), .groups = "drop") %>%
  pivot_wider(names_from = Library, values_from = RPKM, values_fill = 0) %>%
  column_to_rownames("GENE") %>% t()
Procru.ARGs <- as.data.frame(decostand(ARGs, "hellinger")) %>% mutate(Library = rownames(.))

Procru.pathogen <- merge(metadata, pathogen, by = "Library") %>%
  mutate(S = paste0("pathogen_", S)) %>%
  group_by(S, Library) %>% summarise(RPM = sum(RPM), .groups = "drop") %>%
  pivot_wider(names_from = Library, values_from = RPM, values_fill = 0) %>%
  column_to_rownames("S") %>% t() %>% decostand("hellinger") %>% 
  as.data.frame() %>% mutate(Library = rownames(.))

Procru.data <- inner_join(Procru.pathogen, Procru.ARGs, by = "Library")

arg_cols <- grep("^ARG_", colnames(Procru.data), value = TRUE)
pathogen_cols <- grep("^pathogen_", colnames(Procru.data), value = TRUE)
arg_range <- range(match(arg_cols, colnames(Procru.data)))
pathogen_range <- range(match(pathogen_cols, colnames(Procru.data)))
cat("ARG:col", arg_range[1], "to col", arg_range[2], "\n")
cat("pathogen:col", pathogen_range[1], "to col", pathogen_range[2], "\n")

pathogen.dist <- vegdist(Procru.data[,pathogen_cols])
ARGs.dist <- vegdist(Procru.data[,arg_cols])
ARGs.pcoa <- cmdscale(ARGs.dist, k=2, eig=TRUE)
pathogen.pcoa <- cmdscale(pathogen.dist, k=2, eig=TRUE)

Procru.result <- procrustes(ARGs.pcoa$points, pathogen.pcoa$points, symmetric=TRUE)
Procru.result.P <- protest(ARGs.pcoa$points, pathogen.pcoa$points, permutations = 999)
Pro_Y <- cbind(data.frame(Procru.result.P$Yrot), data.frame(Procru.result.P$X))
Pro_X <- data.frame(Procru.result.P$rotation)

p1=ggplot(Pro_Y) +
  geom_segment(aes(x = X1, y = X2, xend = (X1 + Dim1)/2, yend = (X2 + Dim2)/2),
               arrow = arrow(length = unit(0, 'cm')), color = "#56B4E9", linewidth = .5) +
  geom_segment(aes(x = (X1 + Dim1)/2, y = (X2 + Dim2)/2, xend = Dim1, yend = Dim2),
               arrow = arrow(length = unit(0, 'cm')), color = "#A6D854", linewidth = .5) +
  geom_point(aes(X1, X2), color = "#56B4E9", size=1.5, shape = 16) +
  geom_point(aes(Dim1, Dim2), color = "#A6D854", size=1.5, shape = 16) +
  theme(panel.grid = element_blank(), panel.background = element_rect(color = 'black', fill = 'transparent'),
        legend.key = element_rect(fill = 'transparent'), axis.ticks.length = unit(0.4,"lines"),
        axis.ticks = element_line(color='black'), axis.line = element_line(colour = "black"),
        axis.title = element_text(colour='black', size=6), axis.text = element_text(colour='black',size=6)) +
  labs(x = 'Dimension 1', y = 'Dimension 2', title = "Correlation between Pathogen and ARGs community") +
  geom_abline(intercept = 0, slope = Pro_X[1,2]/Pro_X[1,1], size = 0.3) +
  geom_abline(intercept = 0, slope = Pro_X[2,2]/Pro_X[2,1], size = 0.3) +
  geom_vline(xintercept = 0, color = 'gray', linetype = 2, size = 0.3) +
  geom_hline(yintercept = 0, color = 'gray', linetype = 2, size = 0.3) +
  annotate('text', label = sprintf('Procrustes analysis:\nM² = %.3f, p = %.3f', 
                                   Procru.result.P$ss, Procru.result.P$signif), x = 0, y = 0.1, hjust = 0, size = 2) +
  theme(text = element_text(), plot.title = element_text(size=6, hjust = 0.5, face = "bold"))
##
VFGs <- dataVFG1 %>% mutate(GENE = paste0("VFG_", GENE)) %>%
  group_by(GENE, Library) %>% summarise(RPKM = sum(RPKM), .groups = "drop") %>%
  pivot_wider(names_from = Library, values_from = RPKM, values_fill = 0) %>%
  column_to_rownames("GENE") %>% t()
Procru.VFGs <- as.data.frame(decostand(VFGs, "hellinger")) %>% mutate(Library = rownames(.))

Procru.pathogen <- merge(metadata, pathogen, by = "Library") %>%
  mutate(S = paste0("pathogen_", S)) %>%
  group_by(S, Library) %>% summarise(RPM = sum(RPM), .groups = "drop") %>%
  pivot_wider(names_from = Library, values_from = RPM, values_fill = 0) %>%
  column_to_rownames("S") %>% t() %>% decostand("hellinger") %>% 
  as.data.frame() %>% mutate(Library = rownames(.))

Procru.data <- inner_join(Procru.pathogen, Procru.VFGs, by = "Library")

VFG_cols <- grep("^VFG_", colnames(Procru.data), value = TRUE)
pathogen_cols <- grep("^pathogen_", colnames(Procru.data), value = TRUE)
VFG_range <- range(match(VFG_cols, colnames(Procru.data)))
pathogen_range <- range(match(pathogen_cols, colnames(Procru.data)))
cat("VFG:col", VFG_range[1], "to col", VFG_range[2], "\n")
cat("pathogen:col", pathogen_range[1], "to col", pathogen_range[2], "\n")

pathogen.dist <- vegdist(Procru.data[,pathogen_cols])
VFGs.dist <- vegdist(Procru.data[,VFG_cols])
VFGs.pcoa <- cmdscale(VFGs.dist, k=2, eig=TRUE)
pathogen.pcoa <- cmdscale(pathogen.dist, k=2, eig=TRUE)

Procru.result <- procrustes(VFGs.pcoa$points, pathogen.pcoa$points, symmetric=TRUE)
Procru.result.P <- protest(VFGs.pcoa$points, pathogen.pcoa$points, permutations = 999)
Pro_Y <- cbind(data.frame(Procru.result.P$Yrot), data.frame(Procru.result.P$X))
Pro_X <- data.frame(Procru.result.P$rotation)

p2=ggplot(Pro_Y) +
  geom_segment(aes(x = X1, y = X2, xend = (X1 + Dim1)/2, yend = (X2 + Dim2)/2),
               arrow = arrow(length = unit(0, 'cm')), color = "#56B4E9", linewidth = .5) +
  geom_segment(aes(x = (X1 + Dim1)/2, y = (X2 + Dim2)/2, xend = Dim1, yend = Dim2),
               arrow = arrow(length = unit(0, 'cm')), color = "#FC8D62", linewidth = .5) +
  geom_point(aes(X1, X2), color = "#56B4E9", size=1.5, shape = 16) +
  geom_point(aes(Dim1, Dim2), color = "#FC8D62", size=1.5, shape = 16) +
  theme(panel.grid = element_blank(), panel.background = element_rect(color = 'black', fill = 'transparent'),
        legend.key = element_rect(fill = 'transparent'), axis.ticks.length = unit(0.4,"lines"),
        axis.ticks = element_line(color='black'), axis.line = element_line(colour = "black"),
        axis.title = element_text(colour='black', size=6), axis.text = element_text(colour='black',size=6)) +
  labs(x = 'Dimension 1', y = 'Dimension 2', title = "Correlation between Pathogen and VFGs community") +
  geom_abline(intercept = 0, slope = Pro_X[1,2]/Pro_X[1,1], size = 0.3) +
  geom_abline(intercept = 0, slope = Pro_X[2,2]/Pro_X[2,1], size = 0.3) +
  geom_vline(xintercept = 0, color = 'gray', linetype = 2, size = 0.3) +
  geom_hline(yintercept = 0, color = 'gray', linetype = 2, size = 0.3) +
  annotate('text', label = sprintf('Procrustes analysis:\nM² = %.3f, p = %.3f', 
                                   Procru.result.P$ss, Procru.result.P$signif), x = 0, y = 0.1, hjust = 0,size = 2) +
  theme(text = element_text(), plot.title = element_text(size=6, hjust = 0.5, face = "bold"))

####
MGEs <- dataMGE1 %>% mutate(GENE = paste0("MGE_", GENE)) %>%
  group_by(GENE, Library) %>% summarise(RPKM = sum(RPKM), .groups = "drop") %>%
  pivot_wider(names_from = Library, values_from = RPKM, values_fill = 0) %>%
  column_to_rownames("GENE") %>% t()
Procru.MGEs <- as.data.frame(decostand(MGEs, "hellinger")) %>% mutate(Library = rownames(.))

Procru.pathogen <- merge(metadata, pathogen, by = "Library") %>%
  mutate(S = paste0("pathogen_", S)) %>%
  group_by(S, Library) %>% summarise(RPM = sum(RPM), .groups = "drop") %>%
  pivot_wider(names_from = Library, values_from = RPM, values_fill = 0) %>%
  column_to_rownames("S") %>% t() %>% decostand("hellinger") %>% 
  as.data.frame() %>% mutate(Library = rownames(.))

Procru.data <- inner_join(Procru.pathogen, Procru.MGEs, by = "Library")

MGE_cols <- grep("^MGE_", colnames(Procru.data), value = TRUE)
pathogen_cols <- grep("^pathogen_", colnames(Procru.data), value = TRUE)
MGE_range <- range(match(MGE_cols, colnames(Procru.data)))
pathogen_range <- range(match(pathogen_cols, colnames(Procru.data)))
cat("MGE:col", MGE_range[1], "to col", MGE_range[2], "\n")
cat("pathogen:col", pathogen_range[1], "to col", pathogen_range[2], "\n")

pathogen.dist <- vegdist(Procru.data[,pathogen_cols])
MGEs.dist <- vegdist(Procru.data[,MGE_cols])
MGEs.pcoa <- cmdscale(MGEs.dist, k=2, eig=TRUE)
pathogen.pcoa <- cmdscale(pathogen.dist, k=2, eig=TRUE)

Procru.result <- procrustes(MGEs.pcoa$points, pathogen.pcoa$points, symmetric=TRUE)
Procru.result.P <- protest(MGEs.pcoa$points, pathogen.pcoa$points, permutations = 999)
Pro_Y <- cbind(data.frame(Procru.result.P$Yrot), data.frame(Procru.result.P$X))
Pro_X <- data.frame(Procru.result.P$rotation)

p3=ggplot(Pro_Y) +
  geom_segment(aes(x = X1, y = X2, xend = (X1 + Dim1)/2, yend = (X2 + Dim2)/2),
               arrow = arrow(length = unit(0, 'cm')), color = "#56B4E9", linewidth = .5) +
  geom_segment(aes(x = (X1 + Dim1)/2, y = (X2 + Dim2)/2, xend = Dim1, yend = Dim2),
               arrow = arrow(length = unit(0, 'cm')), color = "#E5C494", linewidth = .5) +
  geom_point(aes(X1, X2), color = "#56B4E9", size=1.5, shape = 16) +
  geom_point(aes(Dim1, Dim2), color = "#E5C494", size=1.5, shape = 16) +
  theme(panel.grid = element_blank(), panel.background = element_rect(color = 'black', fill = 'transparent'),
        legend.key = element_rect(fill = 'transparent'), axis.ticks.length = unit(0.4,"lines"),
        axis.ticks = element_line(color='black'), axis.line = element_line(colour = "black"),
        axis.title = element_text(colour='black', size=6), axis.text = element_text(colour='black',size=6)) +
  labs(x = 'Dimension 1', y = 'Dimension 2', title = "Correlation between Pathogen and MGEs community") +
  geom_abline(intercept = 0, slope = Pro_X[1,2]/Pro_X[1,1], size = 0.3) +
  geom_abline(intercept = 0, slope = Pro_X[2,2]/Pro_X[2,1], size = 0.3) +
  geom_vline(xintercept = 0, color = 'gray', linetype = 2, size = 0.3) +
  geom_hline(yintercept = 0, color = 'gray', linetype = 2, size = 0.3) +
  annotate('text', label = sprintf('Procrustes analysis:\nM² = %.3f, p = %.3f', 
                                   Procru.result.P$ss, Procru.result.P$signif), x = 0, y = 0.1, hjust = 0, size = 2) +
  theme(text = element_text(), plot.title = element_text(size=6, hjust = 0.5, face = "bold"))
p1/p2/p3
ggsave("Figure.7B.pdf",device = "pdf",height =9,width =3)

####Figure 7C and D####
set.seed(123)
library(plspm)
dataARG2 <-  dataARG1 %>%
  mutate(GENE = paste0("ARG_", GENE))%>%
  group_by(GENE, Library) %>%
  summarise(RPKM = sum(RPKM), .groups = "drop") %>%
  pivot_wider(
    names_from = Library,
    values_from = RPKM,
    values_fill = 0)%>%
  column_to_rownames(var = "GENE")%>%t()
dataARG3 <- as.data.frame(decostand(dataARG2, method = "hellinger"))
#
pathogen1 <- merge(metadata, pathogen, by = "Library")  %>%
  mutate(S = paste0("pathogen_", S))%>%
  group_by(S, Library) %>%
  summarise(RPM = sum(RPM), .groups = "drop") %>%
  pivot_wider(
    names_from = Library,
    values_from = RPM,
    values_fill = 0)%>%
  column_to_rownames(var = "S")%>%t()
pathogen2 <- as.data.frame(decostand(pathogen1, method = "hellinger"))
#
dataVFG2 <-  dataVFG1 %>%
  mutate(GENE = paste0("VFG_", GENE)) %>%
  group_by(GENE, Library) %>%
  summarise(RPKM = sum(RPKM), .groups = "drop") %>%
  pivot_wider(
    names_from = Library,
    values_from = RPKM,
    values_fill = 0)%>%
  column_to_rownames(var = "GENE")%>%t()
dataVFG3 <-  as.data.frame(decostand(dataVFG2, method = "hellinger"))
#
dataMGE2 <-  dataMGE1%>%
  mutate(GENE = paste0("MGE_", GENE))  %>%
  group_by(GENE, Library) %>%
  summarise(RPKM = sum(RPKM), .groups = "drop") %>%
  pivot_wider(
    names_from = Library,
    values_from = RPKM,
    values_fill = 0)%>%
  column_to_rownames(var = "GENE")%>%t()
dataMGE3 <-  as.data.frame(decostand(dataMGE2, method = "hellinger"))
pathogen2$Library <- rownames(pathogen2)
dataARG3$Library <- rownames(dataARG3)
dataVFG3$Library <- rownames(dataVFG3)
dataMGE3$Library <- rownames(dataMGE3)

df <- pathogen2 %>%
  inner_join(dataARG3, by = "Library") %>%
  inner_join(dataVFG3, by = "Library") %>%
  inner_join(dataMGE3, by = "Library") %>% 
  dplyr::select(where(~ is.numeric(.) && sum(., na.rm = TRUE) != 0)) 
dim(df)
#
ARG_cols <- df %>% dplyr::select(starts_with("ARG_")) %>% colnames()
ARG_indices <- match(ARG_cols, colnames(df))
ARG_range <- c(min(ARG_indices), max(ARG_indices))
#
VFG_cols <- df %>% dplyr::select(starts_with("VFG_")) %>% colnames()
VFG_indices <- match(VFG_cols, colnames(df))
VFG_range <- c(min(VFG_indices), max(VFG_indices))
#
MGE_cols <- df %>% dplyr::select(starts_with("MGE_")) %>% colnames()
MGE_indices <- match(MGE_cols, colnames(df))
MGE_range <- c(min(MGE_indices), max(MGE_indices))
#
pathogen_cols <- df %>% dplyr::select(starts_with("pathogen_")) %>% colnames()
pathogen_indices <- match(pathogen_cols, colnames(df))
pathogen_range <- c(min(pathogen_indices), max(pathogen_indices))
#
col_names <- colnames(df)
microbe_cols <- grep("^pathogen_", col_names)
arg_cols <- grep("^ARG_", col_names)
mge_cols <- grep("^MGE_", col_names)
vfg_cols <- grep("^VFG_", col_names)
#
Pathogens <- c(0,0,0,0)
VFG <- c(1,0,0,0)
MGE <- c(1,1,0,0)
ARG<- c(1,1,1,0)
path <- rbind(Pathogens,VFG,MGE,ARG)
blocks <- list(microbe_cols,vfg_cols, mge_cols,arg_cols )
modes <- rep("A", 4) 
pls <- plspm(df, path, blocks, modes = modes, boot.val = 1000)
print(pls)
summary(pls)
dev.off()
innerplot(pls, colpos = 'red', colneg = 'blue', show.values = TRUE, lcol = 'gray', box.lwd = 0)
#
inner_model <- pls$inner_model
inner_model
#
path_coefficients <- bind_rows(lapply(names(inner_model), function(name) {  data.frame(    Predictor = rownames(inner_model[[name]]),    Response = name,    Estimate = inner_model[[name]][, "Estimate"],    StdError = inner_model[[name]][, "Std. Error"],    tValue = inner_model[[name]][, "t value"],    pValue = inner_model[[name]][, "Pr(>|t|)"]  )})) %>%  filter(Predictor != "Intercept")  # 去掉 Intercept 信息
path_coefficients
# 
r_squared <- as.data.frame(pls$inner_summary) %>%  dplyr::select(Type, R2) %>%  filter(Type == "Endogenous") %>%  mutate(Response = rownames(.)) %>%  dplyr::select(Response, R2)
#
path_coefficients <- path_coefficients %>%  
  left_join(r_squared, by = "Response") %>%  
  arrange(Response, Predictor) %>%  
  mutate(Significance = ifelse(pValue < 0.001, "***",
                               ifelse(pValue < 0.01, "**",
                                      ifelse(pValue < 0.05, "*", "ns"))))
path_coefficients
# Predictor Response   Estimate   StdError    tValue       pValue        R2 Significance
# 1       MGE      ARG  0.6617792 0.09150150  7.232442 3.906297e-08 0.8986140          ***
#   2 Pathogens      ARG -0.1384607 0.09209294 -1.503488 1.428335e-01 0.8986140           ns
# 3       VFG      ARG  0.2435947 0.07684825  3.169814 3.422642e-03 0.8986140           **
#   4 Pathogens      MGE -0.6051949 0.14216063 -4.257120 1.691897e-04 0.6093750          ***
#   5       VFG      MGE  0.2421832 0.14216063  1.703588 9.815249e-02 0.6093750           ns
# 6 Pathogens      VFG -0.6292693 0.13529095 -4.651230 5.135851e-05 0.3959799          ***         ***
#
pls$gof
#0.2705643
#
pls$effects
pls_effects <-pls$effects
#
data <- pls_effects
melted_data <- melt(data, id.vars = "relationships")
custom_order <- c("ARG", "Pathogens", "VF", "MGE")
melted_data_ordered <- melted_data %>%
  mutate(target = gsub(".*->\\s*", "", relationships)) %>%
  arrange(match(target, custom_order)) %>%
  mutate(relationships = factor(relationships, levels = unique(relationships)))
head(melted_data_ordered)
#
dev.off()
ggplot(melted_data_ordered,aes(x = relationships, y = value, fill = variable)) +
  geom_col(position = position_dodge(width = 0.9), width = 0.9) +
  labs(x = "Relationships", y = "Coefficients") + theme_bw() +
  theme(text = element_text(size = 6, family = "serif"),
        axis.text.x = element_text(size = 9,angle = 45, hjust = 1, vjust = 1),
        panel.grid = element_blank(),
        legend.position = "top") +
  scale_fill_manual(values = c("direct" = "#008CB7", "indirect" = "#A5C98C", "total" = "#FFBD00"),name = "Effect Type")
ggsave("Figure.7D.pdf",width =4, height = 3)
####Figure 7E####
#
AMV.gene <- bind_rows(
  dataARG1 %>% dplyr::select(final_taxon,Library, GENE, RPKM, CONTIGS),
  dataVFG1 %>% dplyr::select(final_taxon,Library, GENE, RPKM, CONTIGS),
  dataMGE1 %>% dplyr::select(final_taxon,Library, GENE, RPKM, CONTIGS)) %>% distinct()
#
AMV <- AMV.gene %>%
  separate(final_taxon, into = c("prefix", "taxon_name"), sep = "_", extra = "merge", remove = FALSE) %>%
  dplyr::select(-prefix) %>% drop_na()
#
pathogen1 <- pathogen %>%
  dplyr::select(Library, P, C, O, F, G, S, RPM) %>%
  pivot_longer(
    cols = c(P, C, O, F, G, S),
    names_to = "taxon_level",
    values_to = "taxon_name") %>%
  group_by(Library, taxon_name, taxon_level) %>%
  summarise(RPM = sum(RPM, na.rm = TRUE), .groups = "drop")
#
AMV_longdata <- AMV %>% left_join(pathogen1, by = c("Library", "taxon_name")) %>% drop_na()
AMV_longdata1 <- AMV_longdata %>%
  mutate(taxon_combined = paste(tolower(taxon_level), taxon_name, sep = "_")) %>%
  dplyr::select(CONTIGS, Library, GENE, RPKM, taxon_combined, RPM, everything(), -taxon_name, -taxon_level)
#
AMV_widedata1 <- AMV_longdata1 %>%
  group_by(Library, taxon_combined) %>%
  summarise(RPM = mean(RPM, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = taxon_combined, values_from = RPM, values_fill = 0) %>%
  column_to_rownames("Library")
AMV_widedata2 <- AMV_longdata1 %>%
  group_by(Library, GENE) %>%
  summarise(RPKM = mean(RPKM, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = GENE, values_from = RPKM, values_fill = 0) %>%
  column_to_rownames("Library")
AMV_widedata3 <- AMV_widedata2 %>% dplyr::select(where(~ is.character(.) | sum(. > 0) >= 3))
AMV_widedata <- cbind(AMV_widedata1,AMV_widedata3)
library(psych)
cor <- corr.test(AMV_widedata, use = "pairwise",method="spearman",adjust="BH", alpha=.05,ci=FALSE)
cor.r <- data.frame(cor$r)
cor.p <- data.frame(cor$p)
colnames(cor.r) = rownames(cor.r)
colnames(cor.p) = rownames(cor.p)
knitr::kable(head(cor.r),caption = "cor.r")
cor.r$node1 = rownames(cor.r) 
cor.p$node1 = rownames(cor.p)
r = cor.r %>%  gather(key = "node2", value = "r", -node1) %>% data.frame()
p = cor.p %>% gather(key = "node2", value = "p", -node1) %>% data.frame()
cor.data <- merge(r,p,by=c("node1","node2"))
cor.data <- cor.data %>% filter(abs(r) >= 0.6, p <= 0.05, node1 != node2) %>%
  mutate(linetype = ifelse(r > 0,"positive","negative"),linesize = abs(r))

#
AMV.gene <- bind_rows(
  dataARG1 %>% dplyr::select(GENE, Type) %>% distinct(),
  dataVFG1 %>% dplyr::select(GENE, Type) %>% distinct(),
  dataMGE1 %>% dplyr::select(GENE, Type) %>% distinct()) %>% distinct()
taxon_data <- data.frame(GENE = AMV_longdata1$taxon_combined, Type = "Bacteria")
AMV_nodes <- rbind(AMV.gene, taxon_data) %>% distinct()
write.xlsx(AMV_nodes, "Figure.7E_nodes.xlsx")
#
AMV_nodes1 <- AMV_nodes %>% rename(node1 = GENE)
AMV_nodes2 <- AMV_nodes %>% rename(node2 = GENE)
cor.data2 <- cor.data %>% 
  inner_join(AMV_nodes1, by = "node1") %>% rename(linecolor1 = Type) %>%
  inner_join(AMV_nodes2, by = "node2") %>% rename(linecolor2 = Type) %>%
  mutate(across(starts_with("linecolor"), ~ case_when(
    . == "ARGs" ~ "#A6D854",
    . == "VFs" ~ "#FC8D62", 
    . == "MGEs" ~ "#E5C494",
    . == "Bacteria" ~ "#56B4E9",
    TRUE ~ .)))

write.xlsx(cor.data2, "Figure.7E_line.xlsx")
