library(openxlsx)
library(tidyverse)

setwd("E:/study/fdu/project/gutmicrobiota/total_code/meta_diff_mediation/")
rm(list=ls())
load(file="E:/study/fdu/project/gutmicrobiota/total_code/meta_diff_mediation/final_total_cova.Rdata")
load("E:/study/fdu/project/gutmicrobiota/total_code/meta_diff_mediation/total_reflection.Rdata")

fo_meta <- read.xlsx("E:/study/fdu/project/gutmicrobiota/total_code/meta_diff_mediation/1819随访代谢组NMR数据.xlsx",sheet=1)
base_meta <- read.xlsx("E:/study/fdu/project/gutmicrobiota/total_code/meta_diff_mediation/TIS904基线代谢组NMR数据.xlsx",sheet=1)

names(fo_meta) <- fo_meta[4,]
fo_meta <- fo_meta[-c(1:4),]
fo_meta <- fo_meta[,-c(2:7)]

names(base_meta) <- base_meta[4,]
base_meta <- base_meta[-c(1:4),]
base_meta <- base_meta[,-c(2:7)]

names(fo_meta)[1] <- "final_MRID"
names(base_meta)[1] <- "final_MRID"

meta <- bind_rows(base_meta,fo_meta) %>% 
  left_join(.,total_reflection[,c(2:4)], by =c("final_MRID"="final_MRID"))

meta <- meta[,c(1,357,358,2:356)]
meta <- meta %>% filter(!is.na(final_MRID))


#----------------------------{01 preprocessing}--------------------------------------------
meta[,c(4:358)] <- apply(meta[,c(4:358)],2,as.numeric)


meta[,c(4:358)] <- as.data.frame(lapply(meta[,c(4:358)], function(col) {
  if (is.numeric(col)) {
    if (any(!is.na(col))) {
      min_val <- min(col, na.rm = TRUE)
      col[is.na(col)] <- min_val * 0.5
    } else {
      col[is.na(col)] <- 0
    }
  }
  return(col)
}))


#IRN
normalization <- function(x){qnorm((rank(x,na.last="keep")-0.5)/sum(!is.na(x)))}

meta[,c(4:358)] <- apply(meta[,c(4:358)],2,normalization)


meta <- meta %>%
  dplyr::group_by(pureID) %>%
  filter(n() == 2,                # 要求每个样本有两次测量
         all(across(c(names(meta)[c(4:358)]), ~ !is.na(.x))),     # 要求两次测量的meta均非NA
         n_distinct(timepoint) == 2
  ) %>%ungroup()  

target_cols <- names(meta)[-c(1:3)] 

df_meta <- meta %>%
  group_by(pureID) %>%
  # 转换为宽格式（自动处理所有target_cols）
  pivot_wider(
    id_cols = pureID,
    names_from = timepoint,
    values_from = all_of(target_cols),
    names_glue = "{.value}_{timepoint}"  # 生成明确列名如 Shannon_baseline
  ) %>%
  # 批量计算差值（followup - baseline）
  mutate(
    across(
      ends_with("_followup"),
      ~ .x - get(sub("_followup", "_baseline", cur_column())),
      .names = "delta_{col}"
    ),
    .keep = "none"  # 自动删除所有原始列
  ) %>%
  # 清理列名（移除_followup后缀）
  rename_with(~ gsub("_followup", "", .x), starts_with("delta")) %>% as.data.frame()








#






# 1. 加载必要的包
library(dplyr)
library(tidyr)
library(purrr)

# ---------------------------------------------------------
# 2. 筛选满足配对条件的样本
# ---------------------------------------------------------
# 目标：只保留那些既有 baseline 又有 followup 的 pureID
paired_data <- meta %>%
  group_by(pureID) %>%
  # 逻辑过滤：timepoint 集合中必须同时包含这两个词
  filter(all(c("baseline", "followup") %in% timepoint)) %>%
  # 关键一步：按 ID 和时间点排序，确保 baseline 和 followup 的行在数据框里是交替成对出现的
  arrange(pureID, timepoint) %>%
  ungroup()

# 检查一下：总行数应该是参与者人数的 2 倍
message("筛选后的有效参与者人数：", length(unique(paired_data$pureID)))

# ---------------------------------------------------------
# 3. 准备统计数据
# ---------------------------------------------------------
# 提取所有代谢物的列名（从第 4 列开始到最后一列）
metabolite_names <- colnames(paired_data)[4:ncol(paired_data)]

# 将数据拆分为两个对齐的子集，方便进行向量化比较
# 因为之前做了 arrange(pureID, timepoint)，这两个子集的 pureID 顺序是完全一致的
df_baseline <- paired_data %>% filter(timepoint == "baseline")
df_followup <- paired_data %>% filter(timepoint == "followup")

# ---------------- --- --------------------------------------
# 4. 批量运行配对 Wilcoxon 检验
# ---------------------------------------------------------
analysis_results <- map_dfr(metabolite_names, function(metab) {
  
  # 提取两个时间点对应的数值向量
  x <- df_baseline[[metab]]
  y <- df_followup[[metab]]
  
  # 执行配对 Wilcoxon 符号秩检验
  # paired = TRUE 是核心参数
  test_res <- wilcox.test(x, y, paired = TRUE, exact = FALSE)
  
  # 返回单行结果
  data.frame(
    Metabolite = metab,
    Median_Baseline = median(x, na.rm = TRUE),
    Median_Followup = median(y, na.rm = TRUE),
    Diff_Median = median(y - x, na.rm = TRUE), # 计算中位数变化方向
    P_value = test_res$p.value
  )
})

# ---------------------------------------------------------
# 5. FDR 校正与结果导出
# ---------------------------------------------------------
final_results <- analysis_results %>%
  # 使用 Benjamini-Hochberg (FDR) 方法校正 P 值
  mutate(FDR = p.adjust(P_value, method = "fdr")) %>%
  # 按显著性排序
  arrange(P_value)

# 查看前 10 个最显著的代谢物
print(head(final_results, 10))

# 如果需要保存到 Excel/CSV

final_results_sig <- final_results %>% filter(FDR<0.05) 


write.csv(final_results, 
          "E:/study/fdu/project/gutmicrobiota/total_code/meta_diff_mediation/metabolites_paired_wilcoxon_results.csv", row.names = FALSE)

write.csv(final_results_sig, 
          "E:/study/fdu/project/gutmicrobiota/total_code/meta_diff_mediation/metabolites_paired_wilcoxon_results_sig.csv", row.names = FALSE)





meta_manu <- openxlsx::read.xlsx("E:/study/fdu/project/gutmicrobiota/data/metabolites_meaning_CLEAN.xlsx",sheet = 1)






library(openxlsx)
library(tidyverse)

setwd("E:/study/fdu/project/gutmicrobiota/total_code/meta_diff_mediation/")

sig_diff_meta <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/meta_diff_mediation/metabolites_paired_wilcoxon_results_sig.csv")
meta_type <- openxlsx::read.xlsx("E:/study/fdu/project/gutmicrobiota/total_code/meta_diff_mediation/metabolites_meaning_CLEAN.xlsx",sheet=1)

sig_diff_meta <- sig_diff_meta %>% 
  left_join(.,meta_type[,c("Metabolic.phenotypes","component")],
            by=c("Metabolite"="Metabolic.phenotypes"))



# library
library(ggplot2)
library(viridis)
library(hrbrthemes)

# create a dataset
specie <- c(rep("sorgho" , 3) , rep("poacee" , 3) , rep("banana" , 3) , rep("triticum" , 3) )
condition <- rep(c("normal" , "stress" , "Nitrogen") , 4)
value <- abs(rnorm(12 , 0 , 15))
data <- data.frame(specie,condition,value)

# Small multiple
ggplot(data, aes(fill=condition, y=value, x=specie)) + 
  geom_bar(position="stack", stat="identity") +
  scale_fill_viridis(discrete = T) +
  ggtitle("Studying 4 species..") +
  theme_ipsum() +
  xlab("")



library(dplyr)
library(tidyr)

df_plot <- sig_diff_meta %>%
  filter(!is.na(component)) %>% 
  filter(FDR < 0.05) %>%   # 强烈建议加这一行（科研规范）
  mutate(condition = ifelse(Median_Followup > Median_Baseline, "Up","Down"
  )) %>%
  group_by(component, condition) %>%
  summarise(value = n(), .groups = "drop")


df_plot <- df_plot %>%
  complete(component, condition, fill = list(value = 0))

# 添加排序：按总count从高到低排序component
df_plot <- df_plot %>%
  group_by(component) %>%
  mutate(total = sum(value)) %>%
  ungroup() %>%
  mutate(component = forcats::fct_reorder(component, total, .desc = TRUE))

library(ggplot2)
library(viridis)
library(hrbrthemes)

plt_meta_diff <- ggplot(df_plot, aes(fill = condition, y = value, x = component)) + 
  geom_bar(position = "stack", stat = "identity", width = 0.7) +
  
  scale_fill_viridis(discrete = TRUE, option = "D", direction = -1) +
  
  labs(
    title = "",
    x = "",
    y = "Count",
    fill = "variation"
  ) +
  
  theme_classic(base_size = 12) +
  theme(
    text = element_text(family = "sans"),  # 改成 sans（标准字体）
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "right",
    plot.title = element_text(face = "bold")
  );plt_meta_diff

ggsave(
  plot = plt_meta_diff,
  filename = "E:/study/fdu/project/gutmicrobiota/total_code/meta_diff_mediation/mediation/plt_meta_diff_0510.pdf",
  width = 5,
  height = 5
)


#----------------{mediation micro-meta-pheno}----------
library(tidyverse)
rm(list=ls())

meta_sig <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/meta_diff_mediation/metabolites_paired_wilcoxon_results_sig.csv") %>% 
  pull("Metabolite")



med_bac_dbcan2 <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/meta_diff_mediation/mediation/mediation_res_bac_func_dbcan2.csv") %>% 
  mutate(fdr = p.adjust(Total_p,method = "fdr")) %>% 
  filter(fdr<0.05) %>% 
  filter(mediator %in% meta_sig)

med_bac_merops <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/meta_diff_mediation/mediation/mediation_res_bac_func_merops.csv")%>% 
  mutate(fdr = p.adjust(Prop_Med,method = "fdr")) %>% 
  filter(fdr<0.05) %>% 
  filter(mediator %in% meta_sig)

med_eukko <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/meta_diff_mediation/mediation/mediation_res_Euk_KO.csv") %>% 
  mutate(fdr = p.adjust(Total_p,method = "fdr")) %>% 
  filter(fdr<0.05) %>% 
  filter(mediator %in% meta_sig)

med_virus <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/meta_diff_mediation/mediation/mediation_res_virus.csv") %>% 
  mutate(fdr = p.adjust(Prop_Med,method = "fdr")) %>% 
  filter(fdr<0.05) %>% 
  filter(mediator %in% meta_sig)

med_virusko <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/meta_diff_mediation/mediation/mediation_res_virus_KO.csv") %>% 
  mutate(fdr = p.adjust(Total_p,method = "fdr")) %>% 
  filter(fdr<0.05) %>% 
  filter(mediator %in% meta_sig)

med_ARGs <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/meta_diff_mediation/mediation/mediation_res_ARGs_mergas_RPKG.csv") %>% 
  mutate(fdr = p.adjust(Total_p,method = "fdr")) %>% 
  filter(fdr<0.05) %>% 
  filter(mediator %in% meta_sig)

med_all <- bind_rows(med_bac_dbcan2,med_bac_merops,med_eukko,med_virus,med_virusko,med_ARGs)


#plt med overview
library(tidyverse)
library(viridis)  # 用于颜色渐变

Anthropometrics <- c("BMI", "WH", "sbp", "dbp")
Lifestyle <- c("smoke", "drink", "tea", "exercise_hours_perweek")
cognitive_phenotypes <- c(
  "edu_final", "MMSE_totalscore", "MoCAtotal_score",
  "cognition", "ApoE.e4.carrier"
)

med_all <- med_all %>% 
  mutate(outcome_type = case_when(
    outcome %in% Anthropometrics ~ "Anthropometrics",
    outcome %in% Lifestyle ~ "Lifestyle",
    outcome %in% cognitive_phenotypes ~ "cognitive_phenotypes"
           )
           )

# 1. 数据处理：统计每个 microbiota_type-outcome 组合的显著关联个数 (fdr < 0.05)
heat_data <- med_all %>%
  filter(fdr < 0.05) %>%  # 过滤显著关联
  group_by(microbiota_type, outcome_type) %>%  # 按这两列分组
  summarise(count = n(), .groups = 'drop')  # 计数

# 2. 绘制热图
plt_heatmap <- ggplot(heat_data, aes(x = microbiota_type, y = outcome_type, fill = count)) +
  geom_tile(color = "white", linewidth = 0.5) +  # 热图块，白色边框
  
  scale_fill_viridis_c(option = "D", direction = -1, name = "Count") +  # 颜色渐变
  
  labs(
    title = "",
    x = "",
    y = ""
  ) +
  
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 8),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.position = "right"
  )

# 显示图
plt_heatmap

ggsave(plot = plt_heatmap,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/meta_diff_mediation/mediation/micro_pheno_med_overview_0510.pdf",
       w=3,
       h=3)


med_cog <- bind_rows(med_bac_dbcan2,med_bac_merops,med_eukko,med_virus,med_virusko) %>% 
  filter(outcome %in% c("MMSE_totalscore", "MoCAtotal_score"))


#



##sankey plot

library(ggsankey)
sankey_data <- med_cog%>%
  make_long(exposure,mediator,outcome)%>%
  mutate(node=factor(node,
                     levels = c(unique(med_cog$exposure),
                                unique(med_cog$mediator),
                                c("MMSE_totalscore", "MoCAtotal_score")) ))

sankeyplot <- ggplot(sankey_data,
                     aes(x = x,next_x = next_x,node = node,next_node = next_node,fill = node,color=node,label = node)) +
  geom_sankey(width = 0.6,smooth = 6,space = 6,na.rm = TRUE,position = "identity",
              flow.alpha = 0.3, flow.color="transparent",node.alpha=0.4,node.size=0.4) +
  geom_sankey_text(aes(label = node),width = 0.2, space = 6,position = "identity", 
                   size = 3, color = "black", hjust = 0.5) +
  theme_sankey(base_size = 12) +
  scale_fill_manual(values = setNames(grDevices::colorRampPalette(c("#3DB6B1","#1581BF","#F6B1CE"))(length(levels(sankey_data$node))),
                                      levels(sankey_data$node))) + 
  scale_color_manual(values = setNames(grDevices::colorRampPalette(c("#3DB6B1","#1581BF","#F6B1CE"))(length(levels(sankey_data$node))),
                                       levels(sankey_data$node))) + 
  theme(plot.title = element_text(hjust = 0.08),
        axis.title.x = element_blank(),
        axis.text.x = element_text(color = "black", size =12),
        legend.position = "none");sankeyplot




ggsave(sankeyplot,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/meta_diff_mediation/mediation/sankey_mediation_0510.pdf",
       w=7,
       h=5)






#med_ARGs
med_ARGs <- med_ARGs %>%
  filter(outcome %in% c("MMSE_totalscore", "MoCAtotal_score"))

library(ggsankey)
sankey_ARGs <- med_ARGs %>% 
  make_long(exposure,mediator,outcome)%>%
  mutate(node=factor(node,
                     levels = c(unique(med_ARGs$exposure),
                                unique(med_ARGs$mediator),
                                c("MMSE_totalscore", "MoCAtotal_score")) ))

sankey_ARGsplot <- ggplot(sankey_ARGs,
                     aes(x = x,next_x = next_x,node = node,next_node = next_node,fill = node,color=node,label = node)) +
  geom_sankey(width = 0.6,smooth = 6,space = 6,na.rm = TRUE,position = "identity",
              flow.alpha = 0.3, flow.color="transparent",node.alpha=0.4,node.size=0.4) +
  geom_sankey_text(aes(label = node),width = 0.2, space = 6,position = "identity", 
                   size = 3, color = "black", hjust = 0.5) +
  theme_sankey(base_size = 12) +
  scale_fill_manual(values = setNames(grDevices::colorRampPalette(c("#3DB6B1","#1581BF","#F6B1CE"))(length(levels(sankey_ARGs$node))),
                                      levels(sankey_ARGs$node))) + 
  scale_color_manual(values = setNames(grDevices::colorRampPalette(c("#3DB6B1","#1581BF","#F6B1CE"))(length(levels(sankey_ARGs$node))),
                                       levels(sankey_ARGs$node))) + 
  theme(plot.title = element_text(hjust = 0.08),
        axis.title.x = element_blank(),
        axis.text.x = element_text(color = "black", size =12),
        legend.position = "none");sankey_ARGsplot




ggsave(sankey_ARGsplot,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/meta_diff_mediation/mediation/sankey_ARGs_mediation_0423.pdf",
       w=8,
       h=8)






