#
rm(list=ls())
library(tidyverse)
setwd("E:/study/fdu/project/gutmicrobiota/total_code/age_group_spearman_diff")

#-------------{01 spearman between age and GM}--------------
load("E:/study/fdu/project/gutmicrobiota/data/clean_taxa/prevalance_cutoffed/all_cutoffed_clr_GM.Rdata")
load(file = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/001difference_cova.Rdata")

#sv
#1.至少在5对配对样本中存在
#2.全体样本中具有10%流行率
#fwrite(dsv_input,"E:/study/fdu/project/gutmicrobiota/total_code/01difference/dsv_input.csv") 
#fwrite(vsv_input,"E:/study/fdu/project/gutmicrobiota/total_code/01difference/vsv_input.csv") 


age_info <- left_join(total_reflection[,c(2:4)],total_cova[,c(1:3)],by=c("pureID"="MRID",
                                                                         "timepoint"="timepoint" ) )

library(dplyr)
library(tibble)

perm_spearman_age <- function(input_clr, age_info, nperm = 10000){
  
  # 数据整理
  tmp_input <- input_clr %>% 
    column_to_rownames(var = names(input_clr)[1]) %>%
    t() %>% as.data.frame() %>% 
    rownames_to_column(var = "sample") %>%
    as.data.frame()
  
  tmp_input <- left_join(tmp_input, age_info, by = c("sample" = "final_MRID"))
  
  # 去掉sample列
  feature_mat <- tmp_input %>%
    select(-sample, -age,-pureID,-timepoint) %>%
    as.matrix()
  
  age <- tmp_input$age
  
  # 原始 Spearman
  r_obs <- cor(feature_mat, age, method = "spearman", use = "pairwise.complete.obs")
  
  # permutation
  perm_cor <- replicate(nperm, {
    cor(feature_mat, sample(age), method = "spearman", use = "pairwise.complete.obs")
  })
  
  # permutation p value
  p_perm <- rowMeans(abs(perm_cor) >= abs(r_obs))
  
  # 普通 Spearman p value
  p_spear <- apply(feature_mat, 2, function(x){
    cor.test(x, age, method = "spearman")$p.value
  })
  
  # 输出结果
  result <- data.frame(
    feature = colnames(feature_mat),
    spearman_r = r_obs,
    spearman_p = p_spear,
    perm_p = p_perm
  )
  
  return(result)
}


library(parallel)
library(dplyr)
library(tibble)

perm_spearman_age_parallel <- function(input_clr, age_info, 
                                       nperm = 10000, 
                                       ncore = 8){
  
  library(dplyr)
  library(tibble)
  library(parallel)
  
  # ================================
  # 1. 数据整理
  # ================================
  tmp_input <- input_clr %>%
    column_to_rownames(var = names(input_clr)[1]) %>%
    t() %>%
    as.data.frame() %>%
    rownames_to_column(var = "sample")
  
  tmp_input <- left_join(tmp_input, age_info, 
                         by = c("sample" = "final_MRID"))
  
  feature_mat <- tmp_input %>%
    select(-sample, -age, -pureID, -timepoint) %>%
    mutate(across(everything(), as.numeric)) %>%
    as.matrix()
  
  age <- tmp_input$age
  
  # ================================
  # 2. 原始 Spearman
  # ================================
  r_obs <- apply(feature_mat, 2, function(x){
    cor(x, age, method = "spearman", use = "pairwise.complete.obs")
  })
  
  # ================================
  # 3. Windows 并行 permutation
  # ================================
  cl <- makeCluster(ncore)
  clusterExport(cl, c("feature_mat", "age"), envir = environment())
  
  perm_cor <- parLapply(cl, 1:nperm, function(i){
    age_perm <- sample(age)
    cor(feature_mat, age_perm, method = "spearman",
        use = "pairwise.complete.obs")
  })
  
  stopCluster(cl)
  
  perm_cor <- do.call(cbind, perm_cor)
  
  # ================================
  # 4. permutation p-value
  # ================================
  p_perm <- (rowSums(abs(perm_cor) >= abs(r_obs)) + 1) / (nperm + 1)
  
  # ================================
  # 5. Spearman p-value
  # ================================
  p_spear <- apply(feature_mat, 2, function(x){
    cor.test(x, age, method = "spearman")$p.value
  })
  
  # ================================
  # 6. 输出
  # ================================
  result <- data.frame(
    feature = colnames(feature_mat),
    spearman_r = r_obs,
    spearman_p = p_spear,
    perm_p = p_perm
  )
  
  return(result)
}

run_many_clr <- function(clr_list, age_info){
  
  res_list <- lapply(seq_along(clr_list), function(i){
    
    n <- names(clr_list)[i]
    if(is.null(n)) n <- paste0("dataset_", i)
    
    cat("Running:", n, "\n")
    
    perm_spearman_age_parallel(
      input_clr = clr_list[[i]],
      age_info = age_info,
      nperm = 10000,
      ncore = 8
    )
  })
  
  names(res_list) <- names(clr_list)
  return(res_list)
}

#result <- perm_spearman_age_parallel(
#  input_clr = bac_species_cutoffed_clr,
#  age_info = age_info,
#  nperm = 10000,
#  ncore = 8
#)

clr_list <- list(
  bac_species = bac_species_cutoffed_clr,
  EUK_species = EUK_species_cutoffed_clr,
  virus = virus_cutoffed_clr,
  bac_func_hmm = bac_func_hmm_cutoffed_clr,
  bac_func_dbcan2 = bac_func_dbcan2_cutoffed_clr,
  bac_func_merops = bac_func_merops_cutoffed_clr,
  Euk_KO = Euk_KO_cutoffed_clr,
  virus_KO = virus_KO_cutoffed_clr,
  ARGs = ARGs_mergas_RPKG_cutoffed_clr
)


result_list <- run_many_clr(clr_list=clr_list,age_info=age_info)


combined_df <- bind_rows(result_list, .id = "dataset")

dim(combined_df)

sig_GM_age <- combined_df %>% filter(perm_p < 0.05)

write.csv(combined_df,file = "E:/study/fdu/project/gutmicrobiota/total_code/age_group_spearman_diff/spearman_age_GM.csv",row.names = F)

save.image(file = "E:/study/fdu/project/gutmicrobiota/total_code/age_group_spearman_diff/spearman_age_GM.Rdata")


load(file = "E:/study/fdu/project/gutmicrobiota/total_code/age_group_spearman_diff/spearman_age_GM.Rdata")

range(age_info$age,na.rm = T)


combined_df <- combined_df %>%
  group_by(dataset) %>%                       # 按 dataset 分组
  mutate(spearman_p_BH = p.adjust(spearman_p, method = "BH")) %>%  # 对每组 P 值做 BH 矫正
  ungroup()                                  # 解除分组

gm_age_spearman <- combined_df %>% mutate(negativelog10p = -log10(spearman_p_BH)) %>% 
  mutate(colorgroup = factor( ifelse(negativelog10p < -log10(0.05), "none",
                                     dataset), levels = c("bac_species","EUK_species","virus",
                                                          "bac_func_hmm","bac_func_dbcan2","bac_func_merops",
                                                          "Euk_KO","virus_KO","ARGs","none") ) )

library(ggsci)
mypal <- pal_npg(alpha =1)(9);mypal

library("scales")
show_col(mypal)

gm_age_plt1 <- ggplot(data = gm_age_spearman,
                 aes(x = spearman_r,
                     y = negativelog10p)) + 
  geom_point(aes(colour = colorgroup,
                 fill = colorgroup), 
             alpha = 1, 
             #shape = 16,
             size = 2) + 
  geom_hline(yintercept = -log10(0.05),
             linetype = "dashed") + 
  geom_vline(xintercept = 0,
             linetype = "dashed") +
  #geom_label_repel(data = sig_il_genes,   
  #                 aes(label = symbol),
  #                 force = 2,
  #                 nudge_y = 1) +
  scale_colour_manual(breaks = c("bac_species","EUK_species","virus",
                                 "bac_func_hmm","bac_func_dbcan2","bac_func_merops",
                                 "Euk_KO","virus_KO","ARGs","none"),
                      values = c("#E64B35FF","#4DBBD5FF","#00A087FF","#3C5488FF","#F39B7FFF",
                                 "#8491B4FF","#91D1C2FF","#DC0000FF","#7E6148FF","grey"),
                      labels = c("Bacteria","Fungi","Virus",
                                 "Bacteria functions(hmm)","Bacteria functions(dbcan2)","Bacteria functions(merops)",
                                 "Fungi functions(KEGG)","Virus functions(KEGG)","ARGs","Not significant"),
                      guide = guide_legend(override.aes = list(size = 3))) + 
  scale_fill_manual(breaks = c("bac_species","EUK_species","virus",
                               "bac_func_hmm","bac_func_dbcan2","bac_func_merops",
                               "Euk_KO","virus_KO","ARGs","none"),
                    values = c("#E64B35FF","#4DBBD5FF","#00A087FF","#3C5488FF","#F39B7FFF",
                               "#8491B4FF","#91D1C2FF","#DC0000FF","#7E6148FF","grey"),
                    labels =  c("Bacteria","Fungi","Virus",
                                "Bacteria functions(hmm)","Bacteria functions(dbcan2)","Bacteria functions(merops)",
                                "Fungi functions(KEGG)","Virus functions(KEGG)","ARGs","Not significant"),
                    guide = "none")+
  scale_x_continuous(breaks = c(-0.3,-0.2,-0.1,0,0.1,0.2,0.3),     
                     limits = c(-0.3, 0.3)) +
  labs(title = "",
       x = "Spearman correlation",
       y = "-log10(permutated P-value)",
       colour = "") +
  theme_classic() + # Select theme with a white background  
  theme(plot.title = element_text(color = 'black',size = 12,  face = 'plain',hjust = 0.5),
        #panel.border = element_rect(colour = "black", fill = NA, size= 0.5),    
        panel.grid.minor = element_blank(),
        panel.grid.major = element_blank(),
        axis.title.x  = element_text(color = 'black',size = 12,  face = 'plain',hjust = 0.5),
        axis.title.y  = element_text(color = 'black',size = 12,  face = 'plain',hjust = 0.5)) ;gm_age_plt1



gm_age_spearman_top10 <- gm_age_spearman %>% 
  arrange(desc(abs(negativelog10p))) %>% 
  slice_head(n=10) 

library(ggrepel)
gm_age_plt2 <- gm_age_plt1+ geom_text_repel(data = gm_age_spearman_top10, 
                                          aes(x = spearman_r, 
                                              y = negativelog10p, 
                                              label = feature),
                                          size = 3,box.padding = unit(0.1, "lines"),
                                          point.padding = unit(0.8, "lines"), 
                                          segment.color = "black", 
                                          show.legend = FALSE);gm_age_plt2

ggsave(plot = gm_age_plt2 ,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/age_group_spearman_diff/gm_age_plt2.pdf",
       w=8,
       h=8)

library(dplyr)
library(ggplot2)

summary_table <- gm_age_spearman %>%
  mutate(sig = ifelse(perm_p < 0.05, "Significant", "Not significant")) %>%
  group_by(dataset, sig) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(dataset) %>%
  mutate(
    total = sum(n),
    prop = n / total,
    label = paste0(n, " (", round(prop*100, 1), "%)")
  ) %>%
  filter(sig == "Significant")

dataset_colors <- c(
  "bac_species" = "#E64B35FF",
  "EUK_species" = "#4DBBD5FF",
  "virus" = "#00A087FF",
  "bac_func_hmm" = "#3C5488FF",
  "bac_func_dbcan2" = "#F39B7FFF",
  "bac_func_merops" = "#8491B4FF",
  "Euk_KO" = "#91D1C2FF",
  "virus_KO" = "#DC0000FF",
  "ARGs" = "#7E6148FF"
)

# 注意：顺序要反过来，因为 coord_flip()
#summary_table$dataset <- factor(
#  summary_table$dataset,
#  levels = rev(c("bac_species","EUK_species","virus",
#                 "bac_func_hmm","bac_func_dbcan2","bac_func_merops",
#                 "Euk_KO","virus_KO","ARGs"))
#)

summary_table$dataset <- factor(
  summary_table$dataset,
  levels = summary_table %>%
    arrange(desc(n)) %>%   # 按数量从大到小
    pull(dataset) %>%
    rev()                  # 因为 coord_flip()，需要反转
)

gm_age_plt3 <- ggplot(summary_table,
       aes(x = dataset,
           y = n,
           fill = dataset)) +
  
  geom_bar(stat = "identity", width = 0.7) +
  
  geom_text(aes(label = label),
            hjust = -0.1,
            size = 4) +
  
  coord_flip() +
  
  scale_fill_manual(values = dataset_colors) +
  
  labs(x = "",
       y = "Number of significant features",
       fill = "") +
  
  theme_bw() +
  theme(legend.position = "none",
        axis.text.y = element_blank()) +
  
  expand_limits(y = max(summary_table$n) * 1.15)


ggsave(plot = gm_age_plt3 ,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/age_group_spearman_diff/gm_age_plt3.pdf",
       w=6,
       h=3)





#-------------{02 age group GM_diff}--------------
rm(list=ls())
library(tidyverse)
load("E:/study/fdu/project/gutmicrobiota/data/clean_taxa/prevalance_cutoffed/all_cutoffed_clr_GM.Rdata")
load(file = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/001difference_cova.Rdata")

library(dplyr)
library(tidyr)
library(exact2x2)

# 定义函数进行 Paired Wilcoxon Test
perform_paired_wilcox <- function(data, id_col, group_col, pair_col, vars_to_test) {
  results <- data.frame(Variable = character(), P_Value = numeric())  # 初始化空数据框
  
  for (var in vars_to_test) {
    # 提取对应变量的数据并重整
    test_data <- data %>%
      dplyr::select(c(id_col, group_col, pair_col, all_of(var)))
    
    
    # 修改后的 perform_paired_wilcox 内部代码
    wilcox_res <- wilcox.test(
      test_data[test_data[[group_col]] == "baseline", var, drop = TRUE], # 显式 drop 或使用 [[
      test_data[test_data[[group_col]] == "followup", var, drop = TRUE],
      paired = TRUE
    )
    
    # 保存结果到数据框
    results <- results %>%
      add_row(Variable = var, P_Value = wilcox_res$p.value)
  }
  return(results)
}


perform_paired_categorical_test <- function(data, id_col = "pureID", 
                                            group_col = "timepoint",
                                            vars_to_test,
                                            binarize_method = "presence") 
{
  library(tidyverse)
  library(exact2x2)
  # 初始化结果数据框
  results <- data.frame(
    Variable = character(),
    Method = character(),
    P_Value = numeric(),
    stringsAsFactors = FALSE
  )
  
  # 验证数据结构
  if (!all(c("baseline", "followup") %in% unique(data[[group_col]]))) {
    stop("必须包含baseline和followup两个时间点")
  }
  
  # 构建配对数据
  paired_data <- data %>%
    pivot_wider(
      id_cols = all_of(id_col),
      names_from = all_of(group_col),
      values_from = all_of(vars_to_test)
    )
  
  for (var in vars_to_test) {
    # 提取配对的基线-随访数据
    baseline_var <- paste0(var, "_baseline")
    followup_var <- paste0(var, "_followup")
    
    # 数据二值化处理
    if (binarize_method == "presence") {
      paired_data <- paired_data %>%
        mutate(
          !!baseline_var := ifelse(.data[[baseline_var]] > 0, 1, 0),
          !!followup_var := ifelse(.data[[followup_var]] > 0, 1, 0)
        )
    } else if (binarize_method == "median") {
      cutoff <- median(c(paired_data[[baseline_var]], paired_data[[followup_var]]))
      paired_data <- paired_data %>%
        mutate(
          !!baseline_var := ifelse(.data[[baseline_var]] > cutoff, 1, 0),
          !!followup_var := ifelse(.data[[followup_var]] > cutoff, 1, 0)
        )
    }
    
    # 生成配对列联表
    if( all(paired_data[[baseline_var]] == 0) & all(paired_data[[followup_var]] == 0) ){##all 0
      tbl <- matrix(c(length(paired_data[[baseline_var]]),0,0,0),nrow = 2)
      rownames(tbl) <- c("baseline_negative", "baseline_positive")
      colnames(tbl) <- c("followup_negative", "followup_positive")
    }else if( all(paired_data[[baseline_var]] == 1) & all(paired_data[[followup_var]] == 1) ){##all 1
      tbl <- matrix(c(0,0,0,length(paired_data[[baseline_var]])),nrow = 2)
      rownames(tbl) <- c("baseline_negative", "baseline_positive")
      colnames(tbl) <- c("followup_negative", "followup_positive")
    }else if( (!all(paired_data[[baseline_var]] == 0)) & all(paired_data[[followup_var]] == 0) ){
      tbl <- matrix(c(table(paired_data[[baseline_var]])[1],table(paired_data[[baseline_var]])[2],0,0),nrow = 2)
      rownames(tbl) <- c("baseline_negative", "baseline_positive")
      colnames(tbl) <- c("followup_negative", "followup_positive")
    }else if(all(paired_data[[baseline_var]] == 0) & (!all(paired_data[[followup_var]] == 0))){
      tbl <- matrix(c(table(paired_data[[followup_var]])[1],0,table(paired_data[[followup_var]])[2],0),nrow = 2)
      rownames(tbl) <- c("baseline_negative", "baseline_positive")
      colnames(tbl) <- c("followup_negative", "followup_positive")
    }else if((!all(paired_data[[baseline_var]] == 1)) & all(paired_data[[followup_var]] == 1)){
      tbl <- matrix(c(0,0,table(paired_data[[baseline_var]])[1],table(paired_data[[baseline_var]])[2]),nrow = 2)
      rownames(tbl) <- c("baseline_negative", "baseline_positive")
      colnames(tbl) <- c("followup_negative", "followup_positive")
    }else if(all(paired_data[[baseline_var]] == 1) & (!all(paired_data[[followup_var]] == 1))){
      tbl <- matrix(c(0,table(paired_data[[followup_var]])[1],0,table(paired_data[[followup_var]])[2]),nrow = 2)
      rownames(tbl) <- c("baseline_negative", "baseline_positive")
      colnames(tbl) <- c("followup_negative", "followup_positive")
    }else{
      tbl <- table(paired_data[[baseline_var]],paired_data[[followup_var]]) %>% as.matrix()
      rownames(tbl) <- c("baseline_negative", "baseline_positive")
      colnames(tbl) <- c("followup_negative", "followup_positive")
    }
    
    b_and_C = tbl[1,2] + tbl[2,1]
    
    # 自动选择检验方法
    if (b_and_C > 40 | b_and_C  == 40  ) {
      test_res <- mcnemar.test(x=tbl, correct = F)
      method <- "mcnemar.test"
    } else if( (b_and_C > 20 | b_and_C == 20) & (b_and_C < 40)  ) {
      test_res <- mcnemar.test(x=tbl, correct = T)
      method <- "mcnemar.test(correct)"
    }else if( b_and_C < 20 ){
      test_res <- mcnemar.exact(x=tbl, conf.level=.95)
      method <- "mcnemar.exact"
    }
    
    # 存储结果
    results <- rbind(results, data.frame(
      Variable = var,
      Method = method,
      P_Value = test_res$p.value
    ))
  }
  
  return(results)
}


get_paired_diff_abundance_presence <- function(clr_list, total_reflection, final_pairedid, id_col = "pureID", 
                                               group_col = "timepoint", pair_col = "sample") {
  
  removeColsAllNa <- function(x) x[, apply(x, 2, function(y) any(!is.na(y)))]
  
  all_results <- list()
  
  for (name in names(clr_list)) {
    cat("Processing:", name, "\n")
    
    # 转置、清理
    df <- clr_list[[name]] %>%
      column_to_rownames(var = names(clr_list[[name]])[1]) %>%
      t() %>%
      as.data.frame() %>%
      rownames_to_column(var = "sample") %>%
      filter(sample %in% final_pairedid) %>%
      left_join(total_reflection[, 2:4], by = c("sample" = "final_MRID"))
    
    df[,2:ncol(df)] <- removeColsAllNa(df[,2:ncol(df)])
    
    # feature 列
    vars_to_test <- clr_list[[name]][,1]
    
    # 保留每个 ID 只有两个时间点的样本
    df <- df %>%
      group_by(!!sym(id_col)) %>%
      filter(n_distinct(timepoint) == 2) %>%
      ungroup()
    
    df[,c(vars_to_test)] <- apply(df[,c(vars_to_test)],2,as.numeric)
    
    # 如果没有可测变量，跳过
    if (length(vars_to_test) == 0 | nrow(df) == 0) {
      cat("Skip", name, "- no valid variables or samples\n")
      next
    }
    
    # 调用已有函数
    cat_diff <- perform_paired_categorical_test(df, id_col = id_col, group_col = group_col, vars_to_test = vars_to_test)
    if(nrow(cat_diff) > 0){
      cat_diff$fdr <- p.adjust(cat_diff$P_Value, method = "fdr")
      cat_diff$sig <- ifelse(cat_diff$fdr < 0.05, 1, 0)
    }
    
    num_diff <- perform_paired_wilcox(df, id_col = id_col, group_col = group_col, pair_col = pair_col, vars_to_test = vars_to_test)
    if(nrow(num_diff) > 0){
      num_diff$fdr <- p.adjust(num_diff$P_Value, method = "fdr")
      num_diff$sig <- ifelse(num_diff$fdr < 0.05, 1, 0)
      num_diff$Method <- "paired_wilcox_test"
    }
    
    all_results[[name]] <- bind_rows(cat_diff, num_diff)
  }
  
  return(all_results)
}

clr_list <- list(
  bac_species = bac_species_cutoffed_clr,
  EUK_species = EUK_species_cutoffed_clr,
  virus = virus_cutoffed_clr,
  bac_func_hmm = bac_func_hmm_cutoffed_clr,
  bac_func_dbcan2 = bac_func_dbcan2_cutoffed_clr,
  bac_func_merops = bac_func_merops_cutoffed_clr,
  Euk_KO = Euk_KO_cutoffed_clr,
  virus_KO = virus_KO_cutoffed_clr,
  ARGs = ARGs_mergas_RPKG_cutoffed_clr
)

# 调用示例
results_list <- get_paired_diff_abundance_presence(clr_list = clr_list,
                                 total_reflection = total_reflection,
                                 final_pairedid = final_pairedid)

GM_paired_dff_all <- bind_rows(results_list, .id = "dataset")

GM_paired_dff_all <-GM_paired_dff_all %>% mutate(type = ifelse(Method == "paired_wilcox_test","abundance","presence")) 

write.csv(GM_paired_dff_all,
          "E:/study/fdu/project/gutmicrobiota/total_code/age_group_spearman_diff/GM_paired_dff_all.csv",row.names = F)


# 统计每个 dataset 在每个 type 下 sig 的比例
df_summary <- GM_paired_dff_all %>%
  group_by(dataset, type) %>%
  summarise(sig_ratio = mean(sig, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = dataset, values_from = sig_ratio, values_fill = 0)

library(fmsb)

data_for_radar <- df_summary %>%
  column_to_rownames("type") # 将 type 列转为行名，这是关键

# 2. 核心步骤：添加 fmsb 要求的 Max 和 Min 行
# 因为你的数据是比例 (sig_ratio)，所以最大值设为 1，最小值设为 0
radar_df <- rbind(
  rep(1, ncol(data_for_radar)), # 第一行：最大值 1
  rep(0, ncol(data_for_radar)), # 第二行：最小值 0
  data_for_radar                # 之后才是你的实际数据
)

# 定义颜色（根据你的 type 数量决定，假设你有 presence 和 abundance 两种）
colors_border <- c("#00AFBB", "#E7B800", "#FC4E07") # 边框颜色
colors_in     <- c(scales::alpha("#00AFBB", 0.3),   # 填充颜色（带透明度）
                   scales::alpha("#E7B800", 0.3), 
                   scales::alpha("#FC4E07", 0.3))


c("Bacteria","Fungi","Virus",
  "Bacteria functions(hmm)","Bacteria functions(dbcan2)","Bacteria functions(merops)",
  "Fungi functions(KEGG)","Virus functions(KEGG)","ARGs","Not significant")


names(radar_df) <- c("ARGs","Fungi","Fungi functions(KEGG)","Bacteria functions(dbcan2)","Bacteria functions(hmm)",
                     "Bacteria functions(merops)","Bacteria","Virus","Virus functions(KEGG)")


radar_df <- radar_df[,c("Bacteria","Fungi","Virus",
                        "Bacteria functions(hmm)","Bacteria functions(dbcan2)","Bacteria functions(merops)",
                        "Fungi functions(KEGG)","Virus functions(KEGG)","ARGs")]
# 绘图
radarchart(radar_df, 
           axistype = 1,          # 在中心轴显示刻度
           # 线的设置
           pcol = colors_border,  # 线条颜色
           pfcol = colors_in,     # 填充颜色
           plwd = 3,              # 线宽
           plty = 1,              # 线型（实线）
           # 网格设置
           cglcol = "grey",       # 网格线颜色
           cglty = 1,             # 网格线型
           axislabcol = "grey30", # 轴标签颜色
           cglwd = 0.8,           # 网格线宽
           # 刻度设置
           caxislabels = seq(0, 1, 0.25), # 刻度：0, 0.25, 0.5, 0.75, 1
           vlcex = 0.8,           # 顶点文字大小 (dataset 名字)
           title = ""
)

# 添加图例
legend(x = "bottomright", 
       legend = rownames(data_for_radar), 
       bty = "n", pch = 20, col = colors_border, 
       text.col = "grey10", cex = 1, pt.cex = 2)



##followup age group; list top 5 of each group
age_info <- left_join(total_reflection[,c(2:4)],total_cova[,c(1:3)],by=c("pureID"="MRID",
                                                                         "timepoint"="timepoint" ) )

fo_age_info <- age_info %>% filter(timepoint == "followup") %>% 
  filter(final_MRID %in% final_pairedid)

fo_age_info[which(is.na(fo_age_info$age)),]
fo_age_info[which(fo_age_info$final_MRID== "1903MR00637"),"age"] <- 62
fo_age_info[which(fo_age_info$final_MRID== "1903MR00964"),"age"] <- 65

range(fo_age_info$age)

#56-60
#61-65
#66-70


fo_age_info <- fo_age_info %>% mutate(fo_age_group = ifelse(age < 59, "56-58",
                                                         ifelse( age<62, "59-61",
                                                                 ifelse(age<65, "62-64",
                                                                        ifelse(age<68,"65-67","68-70")))))
                                                                       
table(fo_age_info $fo_age_group)
#56-60 61-65 66-70 
#55   216   122 

#56-58 59-61 62-64 65-67 68-70 
#22    69   126   137    39 

save.image(file="E:/study/fdu/project/gutmicrobiota/total_code/age_group_spearman_diff/ge group GM_diff_input.Rdata")

##-------------{02.01 subgroup age group GM_diff}--------------

foage_subgroup <- age_info[,c(1:3)] %>% filter(final_MRID %in% final_pairedid)
foage_subgroup <- left_join(foage_subgroup,fo_age_info[,c(2,5)],by=c("pureID"="pureID"))


# agesubgroup_56-58
results_list_56_58 <- get_paired_diff_abundance_presence(clr_list = clr_list,
                                                   total_reflection = total_reflection,
                                                   final_pairedid = foage_subgroup[which(foage_subgroup$fo_age_group == "56-58"),"final_MRID"])

GM_paired_dff_56_58 <- bind_rows(results_list_56_58, .id = "dataset")

GM_paired_dff_56_58 <- GM_paired_dff_56_58 %>% 
  mutate(type = ifelse(Method == "paired_wilcox_test","abundance","presence"),
         foage_group = "56_58") 

# agesubgroup_59-61
results_list_59_61 <- get_paired_diff_abundance_presence(clr_list = clr_list,
                                                         total_reflection = total_reflection,
                                                         final_pairedid = foage_subgroup[which(foage_subgroup$fo_age_group == "59-61"),"final_MRID"])

GM_paired_dff_59_61 <- bind_rows(results_list_59_61, .id = "dataset")

GM_paired_dff_59_61 <- GM_paired_dff_59_61 %>% 
  mutate(type = ifelse(Method == "paired_wilcox_test","abundance","presence"),
         foage_group = "59_61") 

# agesubgroup_62-64
results_list_62_64 <- get_paired_diff_abundance_presence(clr_list = clr_list,
                                                         total_reflection = total_reflection,
                                                         final_pairedid = foage_subgroup[which(foage_subgroup$fo_age_group == "62-64"),"final_MRID"])

GM_paired_dff_62_64 <- bind_rows(results_list_62_64, .id = "dataset")

GM_paired_dff_62_64 <- GM_paired_dff_62_64 %>% 
  mutate(type = ifelse(Method == "paired_wilcox_test","abundance","presence"),
         foage_group = "62_64") 

# agesubgroup_65-67
results_list_65_67 <- get_paired_diff_abundance_presence(clr_list = clr_list,
                                                         total_reflection = total_reflection,
                                                         final_pairedid = foage_subgroup[which(foage_subgroup$fo_age_group == "65-67"),"final_MRID"])

GM_paired_dff_65_67  <- bind_rows(results_list_65_67 , .id = "dataset")

GM_paired_dff_65_67  <- GM_paired_dff_65_67  %>% 
  mutate(type = ifelse(Method == "paired_wilcox_test","abundance","presence"),
         foage_group = "65_67") 

# agesubgroup_68-70 
results_list_68_70 <- get_paired_diff_abundance_presence(clr_list = clr_list,
                                                         total_reflection = total_reflection,
                                                         final_pairedid = foage_subgroup[which(foage_subgroup$fo_age_group == "68-70"),"final_MRID"])

GM_paired_dff_68_70  <- bind_rows(results_list_68_70 , .id = "dataset")

GM_paired_dff_68_70  <- GM_paired_dff_68_70  %>% 
  mutate(type = ifelse(Method == "paired_wilcox_test","abundance","presence"),
         foage_group = "68_70") 


GM_paired_diff_age_subgroup <- bind_rows(GM_paired_dff_56_58,
                                         GM_paired_dff_59_61,
                                         GM_paired_dff_62_64,
                                         GM_paired_dff_65_67,
                                         GM_paired_dff_68_70,)

save(GM_paired_diff_age_subgroup,
     file = "E:/study/fdu/project/gutmicrobiota/total_code/age_group_spearman_diff/GM_paired_diff_age_subgroup.Rdata")


rm(list=ls())
load( file = "E:/study/fdu/project/gutmicrobiota/total_code/age_group_spearman_diff/GM_paired_diff_age_subgroup.Rdata")
library(dplyr)
library(tidyr)

df_presence <- GM_paired_diff_age_subgroup %>%
  filter(type == "presence") %>%
  mutate(Status = ifelse(sig == 1, "Significant", "Unchanged"))


dataset_colors <- c(
  bac_species = "#E64B35",
  EUK_species = "#4DBBD5",
  virus = "#00A087",
  bac_func_hmm = "#3C5488",
  bac_func_dbcan2 = "#F39B7F",
  bac_func_merops = "#8491B4",
  Euk_KO = "#91D1C2",
  virus_KO = "#DC0000",
  ARGs = "#7E6148"
)

library(ggalluvial)
df_presence$foage_group <- factor(df_presence$foage_group,
                                  levels = c("56_58","59_61","62_64","65_67","68_70"))


df_presence[which(df_presence$dataset=="EUK_species"),c("Variable","foage_group","Status")]

df_sig_n <- df_presence %>%
  filter(dataset == "EUK_species") %>%
  group_by(foage_group, Status) %>%
  summarise(n = n(), .groups = "drop")

df_plot <- df_presence %>%
  filter(dataset == "EUK_species") %>%
  left_join(df_sig_n, by = c("foage_group","Status"))

ARGsplot <- ggplot(df_plot,
       aes(x = foage_group, stratum = Status, alluvium = Variable,
           fill = Status)) +
  
  scale_fill_manual(breaks = c("Significant","Unchanged"),
                    values = c("#7E6148FF","grey"), guide = "none") +
  
  geom_flow(stat = "alluvium", lode.guidance = "frontback") +
  geom_stratum() +
  
  # 在 Significant stratum 中间添加 n
  geom_text(
    stat = "stratum",
    aes(label = ifelse(Status == "Significant", n, "")),
    color = "white",
    angle = 0,
    size = 2
  ) +
  
  ylab("ARGs") +
  scale_x_discrete(labels = c("56-58","59-61","62-64","65-67","68-70")) +
  
  theme_minimal() +
  theme(
    legend.position = "bottom",
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.title.x = element_blank(),
    axis.text.y = element_blank()
  )



plot_alluvial_dataset <- function(df, dataset_name, ylab_name ,color_map,show_x_axis){
  
  library(dplyr)
  library(ggplot2)
  library(ggalluvial)
  
  # 统计每个年龄组 Significant 数量
  df_sig_n <- df %>%
    filter(dataset == dataset_name) %>%
    group_by(foage_group, Status) %>%
    summarise(n = n(), .groups = "drop")
  
  # 合并回绘图数据
  df_plot <- df %>%
    filter(dataset == dataset_name) %>%
    left_join(df_sig_n, by = c("foage_group","Status"))
  
  # 绘图
  p <- ggplot(df_plot,
              aes(x = foage_group,
                  stratum = Status,
                  alluvium = Variable,
                  fill = Status)) +
    
    scale_fill_manual(values = c(color_map, "grey"),
                      guide = "none") +
    
    geom_flow(stat = "alluvium", lode.guidance = "frontback") +
    geom_stratum() +
    
    # 在 Significant stratum 中间添加 n
    geom_text(
      stat = "stratum",
      aes(label = ifelse(Status == "Significant", n, "")),
      color = "white",
      angle = 0,
      size = 4
    ) +
    
    ylab(ylab_name) +
    
    scale_x_discrete(labels = c("56-58","59-61","62-64","65-67","68-70")) +
    
    theme_minimal() +
    theme(
      legend.position = "bottom",
      axis.text.x = element_text(angle = 45, hjust = 1),
      axis.title.x = element_blank(),
      axis.text.y = element_blank(),
      panel.grid = element_blank()
    )
  
  # 控制是否显示X轴
  if(show_x_axis){
    p <- p + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  }else{
    p <- p + theme(axis.text.x = element_blank(),
                   axis.ticks.x = element_blank())
  }
  return(p)
}


bac_species = "#E64B35",
EUK_species = "#4DBBD5",
virus = "#00A087",
bac_func_hmm = "#3C5488",
bac_func_dbcan2 = "#F39B7F",
bac_func_merops = "#8491B4",
Euk_KO = "#91D1C2",
virus_KO = "#DC0000",
ARGs = "#7E6148"

c("Bacteria","Fungi","Virus",
  "Bacteria functions(hmm)","Bacteria functions(dbcan2)","Bacteria functions(merops)",
  "Fungi functions(KEGG)","Virus functions(KEGG)","ARGs","Not significant")

#presence
bac_species_pres_plot <- plot_alluvial_dataset(df=df_presence, 
                                               dataset_name="bac_species",
                                               ylab_name ="Bacteria", 
                                               color_map="#E64B35",
                                               show_x_axis=FALSE);bac_species_pres_plot 
EUK_species_pres_plot <- plot_alluvial_dataset(df=df_presence, 
                                               dataset_name="EUK_species", 
                                               ylab_name ="Fungi", #均为不显著所以直接赋值grey
                                               color_map="grey",
                                               show_x_axis=FALSE);EUK_species_pres_plot
virus_pres_plot <- plot_alluvial_dataset(df=df_presence,
                                         dataset_name="virus",
                                         ylab_name ="virus",
                                         color_map="#00A087",
                                         show_x_axis=FALSE);virus_pres_plot

bac_func_hmm_pres_plot <- plot_alluvial_dataset(df=df_presence, 
                                                dataset_name="bac_func_hmm", 
                                                ylab_name = "Bacteria functions(hmm)",
                                                color_map="#3C5488",
                                                show_x_axis=FALSE);bac_func_hmm_pres_plot

bac_func_dbcan2_pres_plot <- plot_alluvial_dataset(df=df_presence,
                                                   dataset_name="bac_func_dbcan2",
                                                   ylab_name = "Bacteria functions(dbcan2)",
                                                   color_map="#F39B7F",
                                                   show_x_axis=FALSE);bac_func_dbcan2_pres_plot

bac_func_merops_pres_plot <- plot_alluvial_dataset(df=df_presence, 
                                                   dataset_name="bac_func_merops",
                                                   ylab_name = "Bacteria functions(merops)",
                                                   color_map="#8491B4",
                                                   show_x_axis=FALSE);bac_func_merops_pres_plot

Euk_KO_pres_plot <- plot_alluvial_dataset(df=df_presence, 
                                          dataset_name="Euk_KO",
                                          ylab_name = "Fungi functions(KEGG)",
                                          color_map="#91D1C2",
                                          show_x_axis=FALSE);Euk_KO_pres_plot

virus_KO_pres_plot <- plot_alluvial_dataset(df=df_presence,
                                            dataset_name="virus_KO", 
                                            ylab_name = "Virus functions(KEGG)",#均为不显著所以直接赋值grey
                                            color_map="grey",
                                            show_x_axis=FALSE);virus_KO_pres_plot 

ARGs_pres_plot <- plot_alluvial_dataset(df=df_presence, 
                                        dataset_name="ARGs", 
                                        ylab_name = "ARGs",
                                        color_map= "#7E6148",
                                        show_x_axis=TRUE);ARGs_pres_plot

library(patchwork)
final_GM_pres_plot <- wrap_plots(bac_species_pres_plot, EUK_species_pres_plot,
                                 virus_pres_plot,bac_func_hmm_pres_plot,
                                 bac_func_dbcan2_pres_plot,bac_func_merops_pres_plot ,
                                 Euk_KO_pres_plot,virus_KO_pres_plot,
                                 ARGs_pres_plot, ncol = 1);final_GM_pres_plot 


#abundance

df_abundance <- GM_paired_diff_age_subgroup %>%
  filter(type == "abundance") %>%
  mutate(Status = ifelse(sig == 1, "Significant", "Unchanged"))

bac_species_abun_plot <- plot_alluvial_dataset(df=df_abundance, 
                                               dataset_name="bac_species",
                                               ylab_name ="Bacteria", 
                                               color_map="#E64B35",
                                               show_x_axis=FALSE);bac_species_abun_plot 
EUK_species_abun_plot <- plot_alluvial_dataset(df=df_abundance,
                                               dataset_name="EUK_species", 
                                               ylab_name ="Fungi", #均为不显著所以直接赋值grey
                                               color_map="grey",
                                               show_x_axis=FALSE);EUK_species_abun_plot
virus_abun_plot <- plot_alluvial_dataset(df=df_abundance,
                                         dataset_name="virus",
                                         ylab_name ="virus",
                                         color_map="grey",
                                         show_x_axis=FALSE);virus_abun_plot

bac_func_hmm_abun_plot <- plot_alluvial_dataset(df=df_abundance,
                                                dataset_name="bac_func_hmm", 
                                                ylab_name = "Bacteria functions(hmm)",
                                                color_map="#3C5488",
                                                show_x_axis=FALSE);bac_func_hmm_abun_plot

bac_func_dbcan2_abun_plot <- plot_alluvial_dataset(df=df_abundance,
                                                   dataset_name="bac_func_dbcan2",
                                                   ylab_name = "Bacteria functions(dbcan2)",
                                                   color_map="#F39B7F",
                                                   show_x_axis=FALSE);bac_func_dbcan2_abun_plot

bac_func_merops_abun_plot <- plot_alluvial_dataset(df=df_abundance,
                                                   dataset_name="bac_func_merops",
                                                   ylab_name = "Bacteria functions(merops)",
                                                   color_map="#8491B4",
                                                   show_x_axis=FALSE);bac_func_merops_abun_plot

Euk_KO_abun_plot <- plot_alluvial_dataset(df=df_abundance,
                                          dataset_name="Euk_KO",
                                          ylab_name = "Fungi functions(KEGG)",
                                          color_map="grey",
                                          show_x_axis=FALSE);Euk_KO_abun_plot

virus_KO_abun_plot <- plot_alluvial_dataset(df=df_abundance,
                                            dataset_name="virus_KO", 
                                            ylab_name = "Virus functions(KEGG)",#均为不显著所以直接赋值grey
                                            color_map="#DC0000",
                                            show_x_axis=FALSE);virus_KO_abun_plot

ARGs_abun_plot <- plot_alluvial_dataset(df=df_abundance,
                                        dataset_name="ARGs", 
                                        ylab_name = "ARGs",
                                        color_map= "#7E6148",
                                        show_x_axis=TRUE);ARGs_abun_plot

save.image(file = "E:/study/fdu/project/gutmicrobiota/total_code/age_group_spearman_diff/GM_age_group_diff_pres_abun.Rdata")




