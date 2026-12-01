
#------------table1------------
setwd("E:/study/fdu/project/gutmicrobiota/total_code/table1/")
rm(list=ls())
library(tidyverse)
library(gtsummary)

load("E:/study/fdu/project/gutmicrobiota/total_code/table1/final_total_cova.Rdata")
load("E:/study/fdu/project/gutmicrobiota/data/001difference/00sampleinfo.Rdata")

names(total_cova)

total_cova$edu_final <- as.numeric(total_cova$edu_final)

library(dplyr)

total_cova <- total_cova %>%
  group_by(MRID) %>%
  mutate(
    # 插补 edu_final
    edu_final = ifelse(
      is.na(edu_final),
      if (any(!is.na(edu_final))) na.omit(edu_final)[1] else 0,
      edu_final
    ),
    # 插补 ApoE.e4.carrier
    ApoE.e4.carrier = ifelse(
      is.na(ApoE.e4.carrier),
      if (any(!is.na(ApoE.e4.carrier))) na.omit(ApoE.e4.carrier)[1] else 0,
      ApoE.e4.carrier
    )
  ) %>%
  ungroup()



# 建议先筛选出你要展示的列，避免表格过长
table1_data <- total_cova %>%
  select(timepoint, age, sex, edu_final,
         
         BMI, WH,sbp,dbp,
         smoke, drink,#tea, 
         exercise_hours_perweek, 
         
         #hPDI,FC1,FC2,FC3,FC4,
         
         HTD2, DM2,  antibiotics,#obesity,
         
         ALT,DBIL,CREA,UREA,                  
         UA,GLU,CH,TG,HDL,LDL,                  
         TB,CYS_C,
         
         MMSE_totalscore, MoCAtotal_score, #cognition, 
         ApoE.e4.carrier
         
         #NFL,GFAP,pTau.217,Abeta42_40,
         #reads
  )

# 生成表格
theme_gtsummary_compact() # 使用紧凑主题，更像论文格式

final_table <- table1_data %>%
  tbl_summary(
    by = timepoint, 
    statistic = list(
      # 1. 默认所有连续变量显示 mean (sd)
      all_continuous() ~ "{mean} ({sd})",
      
      # 2. 针对特定变量显示 median (IQR)
      # 使用 c() 同时选中这三个变量，{p25} 和 {p75} 分别代表 25% 和 75% 分位数
      c(MMSE_totalscore, MoCAtotal_score, edu_final) ~ "{median} ({p25}, {p75})",
      
      # 3. 分类变量保持不变
      all_categorical() ~ "{n} ({p}%)"
    ),
    digits = all_continuous() ~ 2,
    label = list(
      age ~ "Age, years",
      sex ~ "Male, n (%)",
      BMI ~ "BMI, kg/m²",
      exercise_hours_perweek ~ "Exercise, hours",
      # 建议在这里也给新变量加个中文或更规范的标签
      MMSE_totalscore ~ "MMSE, Score",
      MoCAtotal_score ~ "MoCA, Score",
      edu_final ~ "Education, years"
    ),
    missing = "no"
  ) %>%
  # 如果你希望中位数对应的变量使用非参数检验（如 Wilcoxon），可以这样指定：
  add_p(
    test = list(
      c(MMSE_totalscore, MoCAtotal_score, edu_final) ~ "wilcox.test",
      all_continuous() ~ "t.test"
    )
  ) %>%
  add_overall() %>%
  bold_labels() %>%
  modify_header(label = "**Characteristics**")



# 查看结果
final_table


# 导出到 Word
#final_table %>%
#  as_gt() %>%
#  gt::gtsave("Table1.docx")

# 或者直接转为 flex_table 导出
library(flextable)
final_table %>%
  as_flex_table() %>%
  save_as_docx(path = "Table1_final_all0408.docx")


load("E:/study/fdu/project/gutmicrobiota/data/001difference/00sampleinfo.Rdata")
pure_final_pairedid <- substr(final_pairedid, 5, nchar(final_pairedid))

total_cova_matched <- total_cova %>% filter(MRID %in% pure_final_pairedid)

total_cova_matched$edu_final <- as.numeric(total_cova_matched$edu_final)

# 保留 MRID（关键！！！）
table1_total_cova_matched <- total_cova_matched %>%
  select(MRID,   # ⚠️ 一定要保留
         timepoint, age, sex, edu_final,
         
         BMI, WH,sbp,dbp,
         smoke, drink,#tea, 
         exercise_hours_perweek, 
         
         #hPDI,FC1,FC2,FC3,FC4,
         
         HTD2, DM2,  antibiotics,#obesity,
         
         ALT,DBIL,CREA,UREA,                  
         UA,GLU,CH,TG,HDL,LDL,                  
         TB,CYS_C,
         
         MMSE_totalscore, MoCAtotal_score, #cognition, 
         ApoE.e4.carrier
         
         #NFL,GFAP,pTau.217,Abeta42_40,
         #reads
  )

# 生成 Table 1（配对检验版本）
theme_gtsummary_compact()


final_table1_total_cova_matched <- table1_total_cova_matched %>%
  tbl_summary(
    by = timepoint,
    include = -MRID,
    statistic = list(
      # 1. 默认设置：连续变量用 mean (sd)
      all_continuous() ~ "{mean} ({sd})",
      
      # 2. 特殊设置：这三个变量用 median (IQR)
      c(MMSE_totalscore, MoCAtotal_score, edu_final) ~ "{median} ({p25}, {p75})",
      
      # 3. 分类变量用 n (%)
      all_categorical() ~ "{n} ({p}%)"
    ),
    digits = all_continuous() ~ 2,
    label = list(
      age ~ "Age, years",
      sex ~ "Male, n (%)",
      BMI ~ "BMI, kg/m²",
      exercise_hours_perweek ~ "Exercise, hours",
      # 建议补充这些变量的 Label，让表格更美观
      MMSE_totalscore ~ "MMSE, Score",
      MoCAtotal_score ~ "MoCA, Score",
      edu_final ~ "Education, years"
    ),
    missing = "no"
  ) %>%
  add_p(
    group = MRID,
    test = list(
      # 这里的 paired.wilcox.test 非常适合中位数展示
      all_continuous() ~ "paired.wilcox.test",
      all_dichotomous() ~ "mcnemar.test"
    )
  ) %>%
  add_overall() %>%
  bold_labels() %>%
  modify_header(label = "**Characteristics**")


final_table1_total_cova_matched 



library(flextable)
final_table1_total_cova_matched  %>%
  as_flex_table() %>%
  save_as_docx(path = "Table1_matched0408.docx")


save.image("table1_0408.Rdata")











