#---------{00.01 data collection.R}------------
setwd("E:/study/fdu/project/gutmicrobiota/data/")
rm(list=ls())
library(tidyverse)
library(openxlsx)

##--------{00.00 compare seq reads}------------
rm(list=ls())
base_reads <- read.delim2("E:/study/fdu/project/gutmicrobiota/data/测序reads比较/base_qc_reads_collect.txt")
fo_reads <- read.delim2("E:/study/fdu/project/gutmicrobiota/data/测序reads比较/fo_qc_reads_collect.txt")

#base_reads_stats <- read.delim2("E:/study/fdu/project/gutmicrobiota/data/测序reads比较/base_clean_reads_stats.tsv")
#fo_reads_stats <- read.delim2("E:/study/fdu/project/gutmicrobiota/data/测序reads比较/fo_clean_reads_stats.tsv")

load("E:/study/fdu/project/gutmicrobiota/data/total_reflection.Rdata")
load("E:/study/fdu/project/gutmicrobiota/data/001difference/001difference2.Rdata")
total_reflection

base_reads[,c(2,3)] <- apply(base_reads[,c(2,3)],2,as.numeric)
fo_reads[,c(2,3)] <- apply(fo_reads[,c(2,3)],2,as.numeric)

final_base_reads <- base_reads %>%
  # 提取基础ID（去除末尾的_1/_2）
  mutate(ID = gsub("_\\d+$", "", Sample)) %>%
  # 计算总reads
  mutate(`Total.Reads` = `Unique.Reads` + `Duplicate.Reads`) %>%
  # 按基础ID分组求均值
  group_by(ID) %>%
  summarise(Average.Reads = mean(Total.Reads)) %>%
  # 重命名列（可选）
  rename(`Unique ID` = ID, `Mean Total Reads` = `Average.Reads`)


final_fo_reads <- fo_reads %>%
  # 提取基础ID（去除末尾的_1/_2）
  mutate(ID = gsub("_\\d+$", "", Sample)) %>%
  # 计算总reads
  mutate(`Total.Reads` = `Unique.Reads` + `Duplicate.Reads`) %>%
  # 按基础ID分组求均值
  group_by(ID) %>%
  summarise(Average.Reads = mean(Total.Reads)) %>%
  # 重命名列（可选）
  rename(`Unique ID` = ID, `Mean Total Reads` = `Average.Reads`)



final_fo_reads <- as.data.frame(final_fo_reads)
final_base_reads <- as.data.frame(final_base_reads)

final_total_reads <- bind_rows(final_fo_reads,final_base_reads)

final_total_reads$`Unique ID` <- gsub("-",".",final_total_reads$`Unique ID`)

final_total_reads$`Unique ID` <- ifelse(grepl("^[0-9]", final_total_reads$`Unique ID`), 
                                        paste0("X", final_total_reads$`Unique ID`), final_total_reads$`Unique ID`)

final_total_reads <- left_join(final_total_reads,total_reflection,
                               by = c("Unique ID"="rawid")) 
write.csv(final_total_reads[,c(1,3,4,5,2)],"E:/study/fdu/project/gutmicrobiota/data/测序reads比较/final_total_reads.csv",row.names = F )

final_total_reads <- final_total_reads %>% 
  filter(final_MRID %in% final_pairedid)

base_paired_reads <- final_total_reads %>% 
  filter(timepoint == "baseline") %>% 
  pull("Mean Total Reads")

fo_paired_reads <- final_total_reads %>% 
  filter(timepoint == "followup") %>% 
  pull("Mean Total Reads")

wilcox.test(base_paired_reads,
            fo_paired_reads,
            paired = T)

wilcox.test(final_total_reads[which(final_total_reads$timepoint == "baseline"),"Mean Total Reads"],
            final_total_reads[which(final_total_reads$timepoint == "followup"),"Mean Total Reads"],
            paired = T)

wilcox.test(final_base_reads$`Mean Total Reads`, #12593561
            final_fo_reads$`Mean Total Reads`    #15867095
            ) 

##-----------{01 bac }------------
RA <- read.delim("E:/study/fdu/project/gutmicrobiota/data/bac/bac_merged_RA.tsv")
rpkm <- read.delim("E:/study/fdu/project/gutmicrobiota/data/bac/bac_merged_rpkm.tsv")

taxa <- read.delim("E:/study/fdu/project/gutmicrobiota/data/bac/gtdbtk.bac120.summary.tsv")

colnames(RA) <- gsub("^X|\\_.*", "", colnames(RA))
colnames(rpkm) <- gsub("^X|\\_.*", "", colnames(rpkm))

RA <- left_join(RA,taxa[,c(1,2)],by=c("Genome"="user_genome")) 
RA <- RA[,c(1,1286,2:1285)]

###total 100
RA <- RA %>%
  separate(classification, into = c("domain", "phylum", "class", "order", "family", "genus", "species"), 
           sep = ";", fill = "right",
           remove=FALSE)

RA[,c(10:1293)] <-sweep(RA[,c(10:1293)], 2, colSums(RA[,c(10:1293)]), FUN = "/")

rpkm <- left_join(rpkm,taxa[,c(1,2)],by=c("Genome"="user_genome")) 
rpkm <- rpkm[,c(1,1286,2:1285)]

rpkm <- rpkm %>%
  separate(classification, 
           into = c("domain", "phylum", "class", "order", "family", "genus", "species"), 
           sep = ";", fill = "right",
           remove=FALSE)

write.csv(RA,file = "E:/study/fdu/project/gutmicrobiota/data/bac/raw_bac_relative_abundance.csv",row.names = F)
write.csv(rpkm,file = "E:/study/fdu/project/gutmicrobiota/data/bac/raw_bac_rpkm.csv",row.names = F)

write.csv(RA,file = "E:/study/fdu/project/gutmicrobiota/total_code/00datacollection/raw_bac_relative_abundance.csv",row.names = F)
write.csv(rpkm,file = "E:/study/fdu/project/gutmicrobiota/total_code/00datacollection/raw_bac_rpkm.csv",row.names = F)


RA %>% dplyr::filter(species == "s__") %>% pull(classification)

length(unique(taxa$classification)) #689
length(unique(RA$genus)) #277


##-----------{02 fungi }------------
species_full_kaijusummary <- read.delim("E:/study/fdu/project/gutmicrobiota/data/fungi/species_full_kaiju_summary.tsv")

species_full_kaijusummary <- species_full_kaijusummary %>% 
  filter( !is.na(taxon_id) ) %>% 
  filter(taxon_name != "Viruses")

length(unique(species_full_kaijusummary$taxon_name))   #398

##abundance of Euk contigs
EukRA <- read.delim("E:/study/fdu/project/gutmicrobiota/data/fungi/merged_Euk_RA.tsv")
Eukrpkm <- read.delim("E:/study/fdu/project/gutmicrobiota/data/fungi/merged_Euk_rpkm.tsv")

names(EukRA)[2] <- "RA"

species_full_kaijusummary$file_id <- sub(".*/(.*?)[.].*", "\\1", species_full_kaijusummary$file)
species_full_kaijusummary$ID <-  sub("eukcontigs", "", species_full_kaijusummary$file_id)

EukRA <- left_join(species_full_kaijusummary[,c(6,7,2:5)],EukRA,by=c("file_id"="Genome")) 
EukRA <- EukRA %>% 
  mutate(final_RA = percent * RA /100)

length(unique(EukRA$taxon_name))   #398

EukRA <- EukRA %>% filter( !is.na(taxon_id) & taxon_name != "Viruses" )

length(unique(EukRA$taxon_name))  #398

EukRA_long <- EukRA[,c(2,6,8)]
EukRA_wide <- pivot_wider(EukRA_long, names_from = taxon_name, values_from = final_RA) %>% as.data.frame()
rownames(EukRA_wide) <- EukRA_wide[,1]
EukRA_wide <- EukRA_wide[,-1]
EukRA_wide <- t(EukRA_wide)
EukRA_wide[is.na(EukRA_wide)] <- 0
EukRA_wide <- as.data.frame(EukRA_wide )

EukRA_wide <- EukRA_wide %>% rownames_to_column(var = "taxon_name") %>% as.data.frame()
EukRA_wide <- EukRA_wide %>%
  separate(taxon_name, into = c("phylum","class","order","family","genus","species"), 
           sep = ";")

EukRA_wide $phylum <- factor(EukRA_wide $phylum)
EukRA_wide $class <- factor(EukRA_wide $class)
EukRA_wide $order <- factor(EukRA_wide $order)
EukRA_wide $family <- factor(EukRA_wide $family)
EukRA_wide $genus <- factor(EukRA_wide $genus)
EukRA_wide $species <- factor(EukRA_wide $species)
# 转换为phylo对象（需确保无循环）
Euk_tree <- as.phylo(~phylum/class/order/family/genus/species, data = EukRA_wide)
# 保存为Newick文件
write.tree(Euk_tree, file = "E:/study/fdu/project/gutmicrobiota/data/fungi/Euk_taxonomy.newick")

write.csv(EukRA_wide,file = "E:/study/fdu/project/gutmicrobiota/data/fungi/raw_Euk_RA.csv",row.names = F)
write.csv(EukRA_wide,file = "E:/study/fdu/project/gutmicrobiota/total_code/00datacollection/raw_Euk_RA.csv",row.names = F)


##-----------{03 virus }------------
virus_KO <- read.delim("E:/study/fdu/project/gutmicrobiota/data/virus/base_KO_ID_relative_abundance.txt") %>% 
  bind_rows(., read.delim("E:/study/fdu/project/gutmicrobiota/data/virus/fo_KO_ID_relative_abundance.txt") )

virus_KO_metabolism <- read.delim("E:/study/fdu/project/gutmicrobiota/data/virus/base_total_KO_metabolism_relative_abundance.txt") %>% 
  bind_rows(.,read.delim("E:/study/fdu/project/gutmicrobiota/data/virus/fo_total_KO_metabolism_relative_abundance.txt"))

virus_family_RA <- read.delim("E:/study/fdu/project/gutmicrobiota/data/virus/base_total_virus_family_relative_abundance.txt") %>% 
  bind_rows(.,read.delim("E:/study/fdu/project/gutmicrobiota/data/virus/fo_total_virus_family_relative_abundance.txt") )


virus_KO_wide <- pivot_wider(virus_KO, names_from = KO, values_from = relative.abundance) %>% 
  as.data.frame()

virus_KO_metabolism_wide <- pivot_wider(virus_KO_metabolism, names_from = KO.metabolism, values_from = relative.abundance) %>% 
  as.data.frame()

virus_family_RA_wide <- pivot_wider(virus_family_RA, names_from = family, values_from = relative.abundance) %>% 
  as.data.frame()

length(unique(colnames(virus_KO_wide))) #440
length(unique(colnames(virus_KO_metabolism_wide))) #14
length(unique(colnames(virus_family_RA_wide))) #102

write.csv(virus_KO_wide,file = "E:/study/fdu/project/gutmicrobiota/data/virus/virus_KO_wide.csv",row.names = F)
write.csv(virus_KO_metabolism_wide,file = "E:/study/fdu/project/gutmicrobiota/data/virus/virus_KO_metabolism_wide.csv",row.names = F)
write.csv(virus_family_RA_wide,file = "E:/study/fdu/project/gutmicrobiota/data/virus/virus_family_RA_wide.csv",row.names = F)

write.csv(virus_KO_wide,file = "E:/study/fdu/project/gutmicrobiota/total_code/00datacollection/virus_KO_wide.csv",row.names = F)
write.csv(virus_KO_metabolism_wide,file = "E:/study/fdu/project/gutmicrobiota/total_code/00datacollection/virus_KO_metabolism_wide.csv",row.names = F)
write.csv(virus_family_RA_wide,file = "E:/study/fdu/project/gutmicrobiota/total_code/00datacollection/virus_family_RA_wide.csv",row.names = F)


##------{04 bac metabolic_gene}--------
rm(list=ls())
RA <- read.csv("E:/study/fdu/project/gutmicrobiota/data/bac/raw_bac_relative_abundance.csv")
RA <- RA[-1,]

RA$bins <- gsub("-",".",RA$Genome)
RA <- RA[,c(1294,10:1293)]

hmmhits <- openxlsx::read.xlsx("E:/study/fdu/project/gutmicrobiota/data/functional profile/METABOLIC_result.xlsx",sheet = 1)
dbcan2 <- openxlsx::read.xlsx("E:/study/fdu/project/gutmicrobiota/data/functional profile/METABOLIC_result.xlsx",sheet = 5)
merops <-  openxlsx::read.xlsx("E:/study/fdu/project/gutmicrobiota/data/functional profile/METABOLIC_result.xlsx",sheet = 6)


##hmmhits
subset_columns <- c(1:10, grep("\\.Hit\\.numbers", names(hmmhits)))
hmm_numbers <- hmmhits[, subset_columns]

hmm_numbers <- hmm_numbers %>%
  rename_with(~ gsub("\\.Hit\\.numbers", "", .)) %>%
  rename_with(~ gsub("^X", "", .))

any(duplicated(hmm_numbers[,c(1:10)]))
any(duplicated(hmm_numbers[,c(2,3)]))

hmm_numbers <- hmm_numbers %>% 
  mutate(gene_func = paste0(`Gene.abbreviation`, "(",Function,")"))

hmm_numbers <- hmm_numbers[,c(1634,11:1633)]

row.names(hmm_numbers) <- hmm_numbers[,1]
hmm_numbers <- hmm_numbers[,-1]

row.names(RA) <- RA[,1]
RA <- RA[,-1]
RA <- RA[names(hmm_numbers),]
RA <- as.matrix(RA)
hmm_numbers <- as.matrix(hmm_numbers)

hmm_profile <- hmm_numbers %*% RA 

hmm_profile  <- as.data.frame(hmm_profile ) %>% 
  rownames_to_column(var = "gene_function")

##dbcan2
subset_columns <- c(1, grep("\\.Hit\\.numbers", names(dbcan2)))
dbcan2 <- dbcan2[, subset_columns]
dbcan2<- dbcan2 %>%
  rename_with(~ gsub("\\.Hit\\.numbers", "", .)) %>%
  rename_with(~ gsub("^X", "", .))
any(duplicated(dbcan2[,1]))


row.names(dbcan2) <- dbcan2[,1]
dbcan2 <- dbcan2[,-1]
RA <- RA[names(dbcan2 ),]
dbcan2 <- as.matrix(dbcan2)
dbcan2_profile <- dbcan2 %*% RA 

dbcan2_profile <- as.data.frame(dbcan2_profile) %>% 
  rownames_to_column(var = "CAZyme_ID")

##merops 
subset_columns <- c(1, grep("\\.Hit\\.numbers", names(merops)))
merops  <- merops [, subset_columns]
merops <- merops  %>%
  rename_with(~ gsub("\\.Hit\\.numbers", "", .)) %>%
  rename_with(~ gsub("^X", "", .))
any(duplicated(merops [,1]))


row.names(merops) <- merops[,1]
merops <- merops[,-1]
RA <- RA[names(merops),]
merops <- as.matrix(merops)
merops_profile <- merops %*% RA 

merops_profile <- as.data.frame(merops_profile) %>% 
  rownames_to_column(var = "MEROPS_peptidase_ID")


openxlsx::write.xlsx(x=list("hmm_profile"=hmm_profile,
                            "dbcan2_profile"=dbcan2_profile,
                            "merops_profile"=merops_profile),
                     file = "E:/study/fdu/project/gutmicrobiota/data/functional profile/clean_functional_profiles.xlsx")

openxlsx::write.xlsx(x=list("hmm_profile"=hmm_profile,
                            "dbcan2_profile"=dbcan2_profile,
                            "merops_profile"=merops_profile),
                     file = "E:/study/fdu/project/gutmicrobiota/total_code/00datacollection/clean_functional_profiles.xlsx")


##------{05 MEGARES ARGs}--------
base_megares <- read.csv("E:/study/fdu/project/gutmicrobiota/data/MEGARESv2/baseline_megares_RPKG.csv")
fo_megares <- read.csv("E:/study/fdu/project/gutmicrobiota/data/MEGARESv2/followup_mergares_RPKG.csv")

megares <- merge(base_megares[,-1],fo_megares[,-1])
write.csv(megares,"E:/study/fdu/project/gutmicrobiota/data/MEGARESv2/total_mergares_RPKG.csv",row.names = F)

write.csv(megares,"E:/study/fdu/project/gutmicrobiota/total_code/00datacollection/total_mergares_RPKG.csv",row.names = F)


##------{06 Euk functions}--------
fungi_selected <- read.delim2("E:/study/fdu/project/gutmicrobiota/data/fungi/fungi_refseq.ko")
matched_funji <- read.delim2("E:/study/fdu/project/gutmicrobiota/data/fungi/match_fungi_KEGG.tsv")
fungi_selected <- fungi_selected[-1,-1]

fungi_selected_filtered <- fungi_selected %>%
  group_by(gene.name) %>%
  filter(score == max(score)) %>%
  ungroup()


fungi_KEGG <- left_join(matched_funji,fungi_selected_filtered,by=c("protein"="gene.name"))


EUkRA <- read.delim2("E:/study/fdu/project/gutmicrobiota/data/fungi/merged_Euk_RA.tsv") %>% 
  mutate(sample = sub("eukcontigs", "", Genome))


final_fungi_KEGG <- left_join(fungi_KEGG,EUkRA,by=c("sample"="sample"))

final_fungi_KEGG$pident <- as.numeric(final_fungi_KEGG$pident)
final_fungi_KEGG$RA... <- as.numeric(final_fungi_KEGG$RA...)

final_fungi_KEGG <-final_fungi_KEGG %>% 
  mutate(KO_RA = (pident/100) *(`RA...`/100) )


# 按 KO 汇总调整后的丰度
final_fungi_KEGG_total <- final_fungi_KEGG %>%
  group_by(sample,KO,`KO.definition`) %>%
  summarise(total_KO_abundance = sum(KO_RA))

# 将长数据转换为宽数据
wide_fungi_KEGG <- final_fungi_KEGG_total %>%
  pivot_wider(names_from = sample, 
              values_from = total_KO_abundance , 
              values_fill = list(total_abundance = 0))

wide_fungi_KEGG[, 3:1232][is.na(wide_fungi_KEGG[, 3:1232])] <- 0

wide_fungi_KEGG <- wide_fungi_KEGG %>% 
  filter(!is.na(KO))

write.csv(wide_fungi_KEGG,"E:/study/fdu/project/gutmicrobiota/data/fungi/final_fungi_KEGG.csv",row.names = F)
write.csv(wide_fungi_KEGG,"E:/study/fdu/project/gutmicrobiota/total_code/00datacollection/final_fungi_KEGG.csv",row.names = F)

##------{07 sv}--------


#----------------{00.01.08 plot data profile}------------
rm(list=ls())
bac <- read.csv("E:/study/fdu/project/gutmicrobiota/data/clean_taxa/bac_species.csv",check.names = F)
euk <- read.csv("E:/study/fdu/project/gutmicrobiota/data/clean_taxa/Euk_species.csv",check.names = F)
virus <- read.csv("E:/study/fdu/project/gutmicrobiota/data/clean_taxa/virus_family.csv",check.names = F)
bac_hmm <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/00normalized_data/bac_hmm.csv",check.names = F)
bac_dbcan2 <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/00normalized_data/bac_dbcan2.csv",check.names = F)
bac_merops <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/00normalized_data/bac_merops.csv",check.names = F)
euk_ko <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/00normalized_data/euk_ko.csv",check.names = F)
virus_ko <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/00normalized_data/virus_ko.csv",check.names = F)
mergares_RPKG <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/00normalized_data/mergares_RPKG.csv",check.names = F)

load("E:/study/fdu/project/gutmicrobiota/data/001difference/00sampleinfo.Rdata")

remove_all_na_cols <- function(df) {
  # 检查输入是否为数据框
  if (!is.data.frame(df)) {
    stop("输入必须是一个数据框")
  }
  
  # 判断哪些列不全为 NA
  non_na_cols <- colSums(!is.na(df)) > 0
  
  # 保留非全 NA 列，并确保返回的是数据框（即使只剩一列）
  return(df[, non_na_cols, drop = FALSE])
}
remove_zerorowscols<- function(x){
  clean_df <- x[rowSums(x != 0) > 0, ]
  clean_df<- clean_df[, colSums(clean_df != 0) > 0]
  return(clean_df)
}

#bac
base_bac <- bac %>% dplyr::select(c(names(bac)[9],final_baseid)) %>% 
  column_to_rownames(var = "species_name") %>% 
  filter(rowSums(across(everything(), ~ .x != 0)) > 0) %>% dim() 
#base_bac[1]
fo_bac <- bac %>% dplyr::select(c(names(bac)[9],final_foid)) %>% 
  column_to_rownames(var = "species_name") %>% 
  filter(rowSums(across(everything(), ~ .x != 0)) > 0) %>% dim() 
#fo_bac


#fungi
base_euk <- euk %>% dplyr::select(c(names(euk)[1],intersect(names(euk),final_baseid))) %>% 
  column_to_rownames(var = "species") %>% 
  filter(rowSums(across(everything(), ~ .x != 0)) > 0) %>% dim() 
#base_euk[1]
fo_euk <- euk %>% dplyr::select(c(names(euk)[1],intersect(names(euk),final_foid))) %>% 
  column_to_rownames(var = "species") %>% 
  filter(rowSums(across(everything(), ~ .x != 0)) > 0) %>% dim() 
#fo_euk[1]


#virus
base_virus <- virus %>% dplyr::select(c(names(virus)[1],intersect(names(virus),final_baseid))) %>% 
  column_to_rownames(var = "Final_family") %>% 
  filter(rowSums(across(everything(), ~ .x != 0)) > 0) %>% dim() 
#base_virus[1]
fo_virus <- virus %>% dplyr::select(c(names(virus)[1],intersect(names(virus),final_foid))) %>% 
  column_to_rownames(var = "Final_family") %>% 
  filter(rowSums(across(everything(), ~ .x != 0)) > 0) %>% dim() 
#fo_virus[1]

#bac_hmm
base_bac_hmm <- bac_hmm %>% dplyr::select(c(names(bac_hmm)[1],intersect(names(bac_hmm),final_baseid))) %>% 
  column_to_rownames(var = "gene_function") %>% 
  filter(rowSums(across(everything(), ~ .x != 0)) > 0) %>% dim() 
#base_bac_hmm[1]
fo_bac_hmm <- bac_hmm %>% dplyr::select(c(names(bac_hmm)[1],intersect(names(bac_hmm),final_foid))) %>% 
  column_to_rownames(var = "gene_function") %>% 
  filter(rowSums(across(everything(), ~ .x != 0)) > 0) %>% dim() 
#fo_bac_hmm[1]

#bac_dbcan2
base_bac_dbcan2 <- bac_dbcan2 %>% dplyr::select(c(names(bac_dbcan2)[1],intersect(names(bac_hmm),final_baseid))) %>% 
  column_to_rownames(var = "CAZyme_ID") %>% 
  filter(rowSums(across(everything(), ~ .x != 0)) > 0) %>% dim() 
#base_bac_dbcan2[1]
fo_bac_dbcan2 <- bac_dbcan2 %>% dplyr::select(c(names(bac_dbcan2)[1],intersect(names(bac_dbcan2),final_foid))) %>% 
  column_to_rownames(var = "CAZyme_ID") %>% 
  filter(rowSums(across(everything(), ~ .x != 0)) > 0) %>% dim() 
#fo_bac_dbcan2[1]

#bac_merops
base_bac_merops <- bac_merops %>% dplyr::select(c(names(bac_merops)[1],intersect(names(bac_merops),final_baseid))) %>% 
  column_to_rownames(var = "MEROPS_peptidase_ID") %>% 
  filter(rowSums(across(everything(), ~ .x != 0)) > 0) %>% dim() 
#base_bac_merops[1]
fo_bac_merops <- bac_merops %>% dplyr::select(c(names(bac_merops)[1],intersect(names(bac_merops),final_foid))) %>% 
  column_to_rownames(var = "MEROPS_peptidase_ID") %>% 
  filter(rowSums(across(everything(), ~ .x != 0)) > 0) %>% dim() 
#fo_bac_merops[1]

#euk_ko
base_euk_ko <- euk_ko %>% dplyr::select(c(names(euk_ko)[1],intersect(names(euk_ko),final_baseid))) %>% 
  column_to_rownames(var = "KO") %>% 
  filter(rowSums(across(everything(), ~ .x != 0)) > 0) %>% dim() 
#base_euk_ko[1]
fo_euk_ko <- euk_ko %>% dplyr::select(c(names(euk_ko)[1],intersect(names(euk_ko),final_foid))) %>% 
  column_to_rownames(var = "KO") %>% 
  filter(rowSums(across(everything(), ~ .x != 0)) > 0) %>% dim() 
#fo_euk_ko[1]

#virus_ko
base_virus_ko <- virus_ko %>% dplyr::select(c(names(virus_ko)[1],intersect(names(virus_ko),final_baseid))) %>% 
  column_to_rownames(var = "ID") %>% 
  filter(rowSums(across(everything(), ~ .x != 0)) > 0) %>% dim() 
#base_virus_ko[1]
fo_virus_ko <- virus_ko %>% dplyr::select(c(names(virus_ko)[1],intersect(names(virus_ko),final_foid))) %>% 
  column_to_rownames(var = "ID") %>% 
  filter(rowSums(across(everything(), ~ .x != 0)) > 0) %>% dim() 
#fo_virus_ko[1]

#mergares_RPKG
base_mergares_RPKG <- mergares_RPKG %>% dplyr::select(c(names(mergares_RPKG)[1],intersect(names(mergares_RPKG),final_baseid))) %>% 
  column_to_rownames(var = "MEGID") %>% 
  filter(rowSums(across(everything(), ~ .x != 0)) > 0) %>% dim() 
#base_mergares_RPKG[1]
fo_mergares_RPKG <- mergares_RPKG %>% dplyr::select(c(names(mergares_RPKG)[1],intersect(names(mergares_RPKG),final_foid))) %>% 
  column_to_rownames(var = "MEGID") %>% 
  filter(rowSums(across(everything(), ~ .x != 0)) > 0) %>% dim() 
#fo_mergares_RPKG[1]

feature_numbers <- data.frame(
  group = c("baseline","followup"),
  bacteria = c(base_bac[1]/dim(bac)[1],fo_bac[1]/dim(bac)[1]),
  fungi = c(base_euk[1]/dim(euk)[1],fo_euk[1]/dim(euk)[1]),
  virus = c(base_virus[1]/dim(virus)[1],fo_virus[1]/dim(virus)[1]),
  bac_hmm = c(base_bac_hmm[1]/dim(bac_hmm)[1],fo_bac_hmm[1]/dim(bac_hmm)[1]),
  bac_dbcan2 = c(base_bac_dbcan2[1]/dim(bac_dbcan2)[1],fo_bac_dbcan2[1]/dim(bac_dbcan2)[1]),
  bac_merops = c(base_bac_merops[1]/dim(bac_merops)[1],fo_bac_merops[1]/dim(bac_merops)[1]),
  euk_ko = c(base_euk_ko[1]/dim(euk_ko)[1],fo_euk_ko[1]/dim(euk_ko)[1]),
  virus_ko = c(base_virus_ko[1]/dim(virus_ko)[1],fo_virus_ko[1]/dim(virus_ko)[1]),
  mergares = c(base_mergares_RPKG[1]/dim(mergares_RPKG)[1],fo_mergares_RPKG[1]/dim(mergares_RPKG)[1])
)

library(ggradar)
brief_plt_feature_numbers <- ggradar(feature_numbers,group.colours = c("#7AC6D2","#3D90D7"),
                                     grid.max = 1.1,
                                     legend.position = "bottom",
                                     base.size = 3);brief_plt_feature_numbers

ggsave(plot = brief_plt_feature_numbers,
       filename = "E:/study/fdu/project/gutmicrobiota/data/brief_plt_feature_numbers.pdf",
       w=8,
       h=10)
ggsave(plot = brief_plt_feature_numbers,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/brief_plt_feature_numbers.pdf",
       w=8,
       h=10)

#----------{00.02 phylogenetic_tree}-------------
rm(list=ls())
library(ggtreeExtra)
library(ggtree)
library(phyloseq)
library(tidyverse)
library(ggsci)
library(ggnewscale)
library(ggtree)
library(tidytree)
library(treeio)
library(ggtreeExtra)
library(ggnewscale)

##-------{01 bac}-------
RA <- read.csv("E:/study/fdu/project/gutmicrobiota/data/bac/raw_bac_relative_abundance.csv")
RA[is.na(RA)] <- 0

#taxon and relative abundance
RA$row_mean <- apply(RA[, 10:1293], 1, mean)

quality <- read.delim("E:/study/fdu/project/gutmicrobiota/data/bac/checkM2_quality.tsv")


treefile <- "E:/study/fdu/project/gutmicrobiota/data/phylophlan/tree.tree"

dat1 <- RA[-1,c(1:9)]
dat1 <- left_join(dat1,quality[,c(1:3)],by=c("Genome"="Name"))
dat1 <- dat1 %>% 
  mutate(comple = ifelse(Completeness < 75, "Min:50~75",
                         ifelse(Completeness < 90, "Med:75~90", "Max:90~100")),
         conta = ifelse(Contamination < 0.05, "Min:0~5%","Med:5%~10%"),
         Completeness1 = "Completeness",
         contamination1 = "Compcontamination")

dat1$comple <- factor(dat1$comple,levels=c("Min:50~75","Med:75~90", "Max:90~100"))
dat1$conta <- factor(dat1$conta,levels = c("Med:5%~10%","Min:0~5%"))

rownames(dat1) <- dat1[,1]

dat2 <- RA[-1,c(1,1294)]
rownames(dat2) <- dat2[,1]
dat2 <- left_join(dat2,dat1[,c(1:9)])

tree <- read.tree(treefile)


pal <- pal_uchicago("dark")(9)
scales::show_col(pal)

highlight_nodes <- which(tree$tip.label %in% dat1$Genome)
highlight_data <- data.frame(
  node = highlight_nodes,
  color = dat1$phylum[match(tree$tip.label[highlight_nodes], dat1$Genome)]
)


p <-  ggtree(tree, branch.length = 'none',  size=0.05, color="grey",#  linetype="dotted",
             layout = 'fan', open.angle = 90) +  
  xlim(0, 100)+
  geom_hilight(data = highlight_data, mapping = aes(node = node, fill = color),
               alpha = 1,extendto=60) +
  scale_fill_manual(values = c("#616530FF","#767676FF","#CC8214FF",
                               "#800000FF","#0F425CFF","#9A5324FF",
                               "#642822FF",
                               "#3E3E23FF","#350E20FF","#0073C2FF",
                               "#EFC000FF","#868686FF"),
                    guide=guide_legend(title = "Phylum"))+
  geom_nodepoint(color="grey", size=0.8)+ 
  new_scale_fill() + # 新的颜色比例尺
  geom_fruit(data = dat1, geom = geom_tile, 
             mapping = aes(y = Genome, x = Completeness1,  fill = comple),
             #color = "white", 
             offset = 0.05,     # 控制环状热图距树的距离
             width = 3    # 控制环状热图的宽度占比
  ) +
  scale_fill_manual(values = c("#a6bddb","#3690c0","#045a8d"),
                    guide=guide_legend(title = "Completeness")) +
  new_scale_fill() +
  geom_fruit(data=dat1, geom=geom_tile,
             mapping=aes(y=Genome, x=contamination1, fill=conta),
             offset = 0.04,     # 控制环状热图距树的距离
             width = 3    # 控制环状热图的宽度占比
  ) +
  scale_fill_manual(values=c("#436850","#12372A"),
                    guide=guide_legend(title = "Contamination"))+
  new_scale_fill() +
  geom_fruit(data=dat2, geom=geom_bar,
             mapping=aes(y=Genome, x=row_mean, fill=phylum),
             pwidth=0.38, 
             orientation="y", 
             stat="identity",
  ) +
  scale_fill_manual(values = c("#616530FF","#767676FF","#CC8214FF",
                               "#800000FF","#0F425CFF","#9A5324FF",
                               "#642822FF",
                               "#3E3E23FF","#350E20FF","#0073C2FF",
                               "#EFC000FF","#868686FF"),
                    guide=guide_legend(title = "Phylum"))+
  theme(legend.key.size = unit(8,"pt"))

p

ggsave(plot = p,
       filename = "E:/study/fdu/project/gutmicrobiota/data/bac_phylogenetic_tree.pdf",
       h=12,
       w=10)

ggsave(plot = p,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/00phylogenetic_tree/bac_phylogenetic_tree.pdf",
       h=12,
       w=10)

#save.image("E:/study/fdu/project/gutmicrobiota/data/1phylogenetic_tree.Rdata")
#save.image("E:/study/fdu/project/gutmicrobiota/total_code/00phylogenetic_tree/00phylogenetic_tree.Rdata")


##---------------{02 euk}-------------- 
#euk_tree <- read.tree("E:/study/fdu/project/gutmicrobiota/data/fungi/Euk_taxonomy.newick")

EukRA_wide <- read.csv("E:/study/fdu/project/gutmicrobiota/data/fungi/raw_Euk_RA.csv",check.names = F)

get_prevalence <- function(x){
  library(tidyverse)
  rownames(x) <- x[,1]
  x <- x[, -1]
  binary_matrix <- ifelse(x > 0, 1, 0)
  prevalence <- rowSums(binary_matrix) / ncol(binary_matrix)
  result_df <- data.frame(
    Variable = rownames(x),
    Prevalence = prevalence
  ) %>%  mutate(inclusion = ifelse(Prevalence > 0.1 ,1,0))
  return(result_df)
}
EukRA_wide[,7:1132] <- apply(EukRA_wide[,7:1132],2,as.numeric)
Euk_prevalence <- get_prevalence(EukRA_wide[,-c(1:5)])

eukdata1 <- left_join(EukRA_wide[,1:6],Euk_prevalence,by=c("species"="Variable"))
eukdata1 <- eukdata1 %>% 
  mutate(prevalence = factor(case_when(
    Prevalence < 0.05 ~ "0~5%",
    (Prevalence > 0.05 | Prevalence == 0.05) & Prevalence <0.1  ~ "5~10%",
    (Prevalence > 0.1 | Prevalence == 0.1) & Prevalence <0.2  ~ "10~20%",
  ),levels= c("0~5%","5~10%","10~20%") ))

eukdata2 <- EukRA_wide 
eukdata2$row_mean <- apply(eukdata2[, 7:1132], 1, mean)

eukdata2 <- eukdata2 %>% dplyr::select(c(1:6,ncol(eukdata2))) %>% 
  filter(species %in% eukdata1$species)

eukdata1 <- eukdata1 %>% 
  mutate(family = ifelse(is.na(family),paste0("uknown",genus,"_family"),family),
         order = ifelse(is.na(order),paste0("uknown",family,"_order"),order),
         class = ifelse(is.na(class),paste0("uknown",order,"_class"),class))

eukdata1$phylum <- factor(eukdata1$phylum)
eukdata1$class <- factor(eukdata1$class)
eukdata1$order <- factor(eukdata1$order)
eukdata1$family <- factor(eukdata1$family)
eukdata1$genus <- factor(eukdata1$genus)
eukdata1$species <- factor(eukdata1$species)

# 转换为phylo对象（需确保无循环）
Euk_tree <- as.phylo(~phylum/class/order/family/genus/species, data = eukdata1)
# 保存为Newick文件
write.tree(Euk_tree, file = "E:/study/fdu/project/gutmicrobiota/data/fungi/Euk_taxonomy_speciestotal.newick")

eukhighlight_nodes <- which(Euk_tree$tip.label %in% eukdata1$species)
eukhighlight_data <- data.frame(
  node = eukhighlight_nodes,
  color = eukdata1$phylum[match(Euk_tree$tip.label[eukhighlight_nodes], eukdata1$species)]
)

pal <- pal_futurama()(12)
scales::show_col(pal)

eukdata1$Prevalence1 <- "Prevalence"

eukp <-  ggtree(Euk_tree, branch.length = 'none',  size=0.05, color="grey",#  linetype="dotted",
             layout = 'fan', open.angle = 90) +  
  #xlim(0, 100)+
  geom_hilight(data = eukhighlight_data, mapping = aes(node = node, fill = color),
               alpha = 1,extendto=6) +
  scale_fill_manual(values = c("#FF6F00FF","#C71000FF","#008EA0FF","#8A4198FF","#5A9599FF",
                               "#FF6348FF"),
                    guide=guide_legend(title = "Phylum"))+
  geom_nodepoint(color="grey", size=0.8)+ 
  new_scale_fill() + # 新的颜色比例尺
  geom_fruit(data = eukdata1, geom = geom_tile, 
             mapping = aes(y = species, x = Prevalence1,  fill = prevalence),
             #color = "white", 
             offset = 0.05,     # 控制环状热图距树的距离
             width = 0.5    # 控制环状热图的宽度占比
  ) +
  scale_fill_manual(values = c("#E8C999","#EA7362","#B74242"),
                    guide=guide_legend(title = "Prevalence")) +
  new_scale_fill() +
  geom_fruit(data=eukdata2, geom=geom_bar,
             mapping=aes(y=species, x=row_mean, fill=phylum),
             pwidth=0.5, 
             offset = 0.1,
             orientation="y", 
             stat="identity",
  ) +
  scale_fill_manual(values = c("#FF6F00FF","#C71000FF","#008EA0FF","#8A4198FF","#5A9599FF",
                               "#FF6348FF"),
                    guide=guide_legend(title = "Phylum"))+
  theme(legend.key.size = unit(8,"pt"))
eukp
ggsave(plot = eukp,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/00phylogenetic_tree/euk_phylogenetic_tree.pdf",
       h=12,
       w=10)

##--------------{03 virus}--------------
virus<- read.csv("E:/study/fdu/project/gutmicrobiota/data/virus/total_virus_wide_classification_RA.csv",check.names = F)

virus[,8:1254] <- apply(virus[,8:1254],2,as.numeric)

length(unique(virus$Final_family))
#unique(virus$Final_family[duplicated(virus$Final_family)])

virus_prevalence <- get_prevalence(virus[,-c(1:6)])

virusdata1 <- left_join(virus[,c(1:7)],virus_prevalence,by=c("Final_family"="Variable"))
virusdata1 <- virusdata1 %>% 
  mutate(prevalence = factor(case_when(
    Prevalence < 0.05 ~ "0~5%",
    (Prevalence > 0.05 | Prevalence == 0.05) & Prevalence <0.1  ~ "5~10%",
    (Prevalence > 0.1 | Prevalence == 0.1) & Prevalence <0.2  ~ "10~20%",
    (Prevalence > 0.2 | Prevalence == 0.2) & Prevalence <0.5  ~ "20~50%",
    (Prevalence > 0.5 | Prevalence == 0.5)   ~ "50~100%"
  ),levels= c("0~5%","5~10%","10~20%","20~50%","50~100%") ))


virusdata2 <- virus 
virusdata2$row_mean <- apply(virusdata2[, 8:1254], 1, mean)
virusdata2 <- virusdata2 %>% as.data.frame() %>% dplyr::select(c(7,ncol(virusdata2))) %>% 
  filter(Final_family %in% virusdata1$Final_family)

virusdata1 <- left_join(virusdata1 ,virusdata2,by=c("Final_family"="Final_family"))

virusdata1 <- virusdata1 %>% 
  mutate(Order = ifelse(is.na(Order),paste0("uknown_",Final_family),Order),
         Class = ifelse(is.na(Class),paste0("uknown",Order),Class),
         Phylum = ifelse(is.na(Phylum),"unassigned",Phylum),
         Kingdom = ifelse(is.na(Kingdom),paste0("uknown",Phylum),Kingdom),
         Realm =  ifelse(is.na(Realm),paste0("uknown",Kingdom),Realm))

virusdata1$Realm <- factor(virusdata1$Realm)
virusdata1$Kingdom <- factor(virusdata1$Kingdom)
virusdata1$Phylum <- factor(virusdata1$Phylum)
virusdata1$Class <- factor(virusdata1$Class)
virusdata1$Order <- factor(virusdata1$Order)
virusdata1$Final_family <- factor(virusdata1$Final_family)

virusdata1 <- virusdata1 %>% as.data.frame()
virusdata1 <- virusdata1[,-6]
virusdata2 <- virusdata1

# 转换为phylo对象（需确保无循环）
virus_tree <- as.phylo(~Realm/Kingdom/Phylum/Class/Order/Final_family, data = virusdata1)
# 保存为Newick文件
write.tree(virus_tree, file = "E:/study/fdu/project/gutmicrobiota/data/virus/virus_taxonomy_familytotal.newick")

virushighlight_nodes <- which(virus_tree$tip.label %in% virusdata1$Final_family)
virushighlight_data <- data.frame(
  node = virushighlight_nodes,
  color = virusdata1$Phylum[match(virus_tree$tip.label[virushighlight_nodes], virusdata1$Final_family)]
)

virusdata1$Prevalence1 <- "Prevalence"
virusdata2$Phylum1 <- virusdata2$Phylum

virusp <-  ggtree(virus_tree, branch.length = 'none',  size=0.05, color="grey",#  linetype="dotted",
                layout = 'fan', open.angle = 90) +  
  #xlim(0, 100)+
  geom_hilight(data = virushighlight_data, mapping = aes(node = node, fill = color),
               alpha = 1,extendto=6) +
  scale_fill_manual(values = c("#FED439FF","#8A9197FF","#D2AF81FF","#FD7446FF",
                                 "#D5E4A2FF","#197EC0FF","#F05C3BFF","#46732EFF","#71D0F5FF",
                                 "#370335FF","#075149FF","#C80813FF","#91331FFF","#1A9993FF",
                                 "#003C67FF"
  ),
                    guide=guide_legend(title = "Phylum"))+
  geom_nodepoint(color="grey", size=0.8)+ 
  new_scale_fill() + # 新的颜色比例尺
  geom_fruit(data = virusdata1, geom = geom_tile, 
             mapping = aes(y = Final_family, x = Prevalence1,  fill = prevalence),
             #color = "white", 
             offset = 0.05,     # 控制环状热图距树的距离
             width = 0.5    # 控制环状热图的宽度占比
  ) +
  scale_fill_manual(values = c("#E8C999","#EA7362","#B74242","#8E1616","#5C2626"),
                    guide=guide_legend(title = "Prevalence")) +
  new_scale_fill() +
  geom_fruit(data=virusdata2, geom=geom_bar,
             mapping=aes(y=Final_family, x=row_mean, fill=Phylum),
             pwidth=0.5, 
             offset = 0.1,
             orientation="y", 
             stat="identity",
  ) +
  scale_fill_manual(values = c("#FED439FF","#8A9197FF","#D2AF81FF","#FD7446FF",
                               "#D5E4A2FF","#197EC0FF","#F05C3BFF","#46732EFF","#71D0F5FF",
                               "#370335FF","#075149FF","#C80813FF","#91331FFF","#1A9993FF",
                               "#003C67FF"),
                    guide=guide_legend(title = "Phylum"))+
  theme(legend.key.size = unit(8,"pt"))
virusp
ggsave(plot = virusp,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/00phylogenetic_tree/virus_phylogenetic_tree.pdf",
       h=12,
       w=10)

save.image("E:/study/fdu/project/gutmicrobiota/data/1phylogenetic_tree.Rdata")
save.image("E:/study/fdu/project/gutmicrobiota/total_code/00phylogenetic_tree/00phylogenetic_tree.Rdata")


##-------{sample reflection}----------
rm(list=ls())
total_reflection <- read.csv("E:/study/fdu/project/gutmicrobiota/data/total_reflection.csv")
##-------{01.0 bac+euk brief}-------
RA <- read.csv("E:/study/fdu/project/gutmicrobiota/data/bac/raw_bac_relative_abundance.csv")
RA[is.na(RA)] <- 0
RA <- RA[-1,]
colnames(RA)[10:1293] <- total_reflection$final_MRID[match(colnames(RA)[10:1293], total_reflection$rawid)]

Euk <- read.csv("E:/study/fdu/project/gutmicrobiota/data/fungi/raw_Euk_RA.csv")
colnames(Euk)[7:1132] <- total_reflection$final_MRID[match(colnames(Euk)[7:1132] , total_reflection$rawid)]

total_bac_RA <- RA[,10:1293] %>% 
  colSums(., na.rm = TRUE) %>% 
  as.data.frame() %>% mutate(composition = "Bacteria")
names(total_bac_RA)[1] <- "RA"
total_bac_RA <- total_bac_RA %>% rownames_to_column(var="final_MRID")

total_euk_RA <- Euk[,7:1132] %>% 
  colSums(., na.rm = TRUE) %>% 
  as.data.frame() %>% mutate(composition = "Fungi")
names(total_euk_RA)[1] <- "RA"
total_euk_RA <- total_euk_RA %>% rownames_to_column(var="final_MRID")

total_bac_euk_RA <- bind_rows(total_bac_RA,total_euk_RA)

baselineid <- as.vector(total_reflection[which(total_reflection$timepoint=="baseline"),"final_MRID"])
followid <- as.vector(total_reflection[which(total_reflection$timepoint=="followup"),"final_MRID"])
pairedid <-  as.vector(total_reflection[which(total_reflection$paired==1),"final_MRID"])

total_bac_euk_RA <- total_bac_euk_RA %>% 
  mutate(timepoint = ifelse(final_MRID %in% baselineid, "baseline","followup"))

bac_euk_mean <- total_bac_euk_RA %>%
  group_by(timepoint, composition) %>%
  summarise(mean_RA = mean(RA, na.rm = TRUE), .groups = 'drop') %>% 
  as.data.frame()

bac_euk_mean_input <- bac_euk_mean %>%
  group_by(timepoint) %>%
  mutate(final_RA = mean_RA / sum(mean_RA)) %>%
  ungroup()

bac_euk_mean_input$timepoint <- factor(bac_euk_mean_input$timepoint,
                                       levels = c("followup","baseline"))
bac_euk_mean_input$composition <- factor(bac_euk_mean_input$composition,
                                       levels = c("Fungi","Bacteria"))

brief_bac_euk_plot <- ggplot(bac_euk_mean_input, aes(x = timepoint, y=final_RA, fill = composition)) + 
  geom_bar(stat = "identity",color = "black")+
  scale_fill_manual(values = c("#48A6A7","#006A71"),
                    guide=guide_legend(title = "composition"))+
  labs(x="",
       y="Relative abundance" )+
  theme(axis.title.x = element_blank())+
  theme_bw()+coord_flip()

ggsave(plot=brief_bac_euk_plot,
       filename = "E:/study/fdu/project/gutmicrobiota/data/brief_bac_euk_plot.pdf",
       h=1,
       w=4)

ggsave(plot=brief_bac_euk_plot,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/00phylogenetic_tree/brief_bac_euk_plot.pdf",
       h=1,
       w=4)

##-------{01.1 bac}-------
RA <- read.csv("E:/study/fdu/project/gutmicrobiota/data/bac/raw_bac_relative_abundance.csv")
RA[is.na(RA)] <- 0
RA <- RA[-1,]
colnames(RA)[10:1293] <- total_reflection$final_MRID[match(colnames(RA)[10:1293], total_reflection$rawid)]

TSSpreprocess <- function(input, cols) {
  # 参数检查
  if (!all(cols %in% colnames(input))) {
    stop("指定的列不全存在于数据框中！")
  }
  
  # 提取样本列并转置为矩阵格式
  sample_matrix <- as.matrix(input[, cols])
  
  # 计算每个样本（列）的总和
  col_totals <- colSums(sample_matrix)
  
  # 执行TSS标准化：每个样本值除以该样本总和
  normalized <- t(t(sample_matrix) / col_totals)
  
  # 回写标准化数据
  input[, cols] <- normalized
  return(input)
}

normalized_RA <- TSSpreprocess(RA,names(RA)[10:1293])

baselineid <- as.vector(total_reflection[which(total_reflection$timepoint=="baseline"),"final_MRID"])
followid <- as.vector(total_reflection[which(total_reflection$timepoint=="followup"),"final_MRID"])
pairedid <-  as.vector(total_reflection[which(total_reflection$paired==1),"final_MRID"])


baseline_bac <- normalized_RA[,c("Genome","classification","domain",
                      "phylum","class","order","family",
                      "genus","species",baselineid)]
baseline_bac[,10:ncol(baseline_bac)] <- apply(baseline_bac[,10:ncol(baseline_bac)],2,
                                              as.numeric)
baseline_bac$row_mean <- rowMeans(baseline_bac[, 10:ncol(baseline_bac)], na.rm = TRUE)

follow_bac <- normalized_RA[,c("Genome","classification","domain",
                    "phylum","class","order","family",
                    "genus","species",followid)]

follow_bac[,10:ncol(follow_bac)] <- apply(follow_bac[,10:ncol(follow_bac)],2,
                                              as.numeric)
follow_bac$row_mean <- rowMeans(follow_bac[, 10:ncol(follow_bac)], na.rm = TRUE)


base_mean <- baseline_bac[,c("phylum","row_mean")] %>%
  group_by(phylum) %>%
  summarise(baseline = sum(row_mean)) %>%
  ungroup()

follow_mean <- follow_bac[,c("phylum","row_mean")] %>%
  group_by(phylum) %>%
  summarise(followup = sum(row_mean)) %>%
  ungroup()

bac_mean <- left_join(base_mean,follow_mean)

bac_mean$phylum <- factor(bac_mean$phylum)

# 将数据从宽格式转换为长格式
long_bac <- bac_mean %>%
  pivot_longer(cols = c(baseline, followup), 
               names_to = "timepoint", 
               values_to = "relative_abundance")

long_bac$phylum <- factor(long_bac$phylum)

library(ggplot2)
bac_percent <- ggplot(long_bac, aes(x = timepoint, y=relative_abundance, fill = phylum)) + 
  geom_bar(stat = "identity",color = "black")+
  scale_fill_manual(values = c("#616530FF","#767676FF","#CC8214FF",
                               "#800000FF","#0F425CFF","#9A5324FF",
                               "#642822FF",
                               "#3E3E23FF","#350E20FF","#0073C2FF",
                               "#EFC000FF","#868686FF"),
                    guide=guide_legend(title = "Phylum"))+
  labs(x="",y="relative abundance")+
  theme_bw()+
  theme(axis.title.x = element_blank(),
        axis.text.x = element_text(angle = 30,hjust = 1))

ggsave(plot=bac_percent,
       filename = "E:/study/fdu/project/gutmicrobiota/data/bac_percent.pdf",
       h=4,
       w=3)

ggsave(plot=bac_percent,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/00phylogenetic_tree/bac_percent.pdf",
       h=4,
       w=3)

##-------{02 euk}-------
Euk <- read.csv("E:/study/fdu/project/gutmicrobiota/data/fungi/raw_Euk_RA.csv")
colnames(Euk)[7:1132] <- total_reflection$final_MRID[match(colnames(Euk)[7:1132] , total_reflection$rawid)]

normalized_euk <- TSSpreprocess(Euk,names(Euk)[7:1132])

baseline_euk <- normalized_euk[,c("phylum","class","order","family","genus","species",
                                 intersect(baselineid,names(normalized_euk)[7:1132]))]
baseline_euk[, 7:ncol(baseline_euk)] <- apply(baseline_euk[, 7:ncol(baseline_euk)],2,as.numeric) 
baseline_euk$row_mean <- apply(baseline_euk[, 7:ncol(baseline_euk)], 1, mean)

followup_euk <- normalized_euk[,c("phylum","class","order","family","genus","species",
                                 intersect(followid,names(normalized_euk)[7:1132]))]
followup_euk[, 7:ncol(followup_euk)] <- apply(followup_euk[, 7:ncol(followup_euk)],2,as.numeric) 
followup_euk$row_mean <- apply(followup_euk[, 7:ncol(followup_euk)], 1, mean)

base_euk_mean <- baseline_euk[,c("phylum","row_mean")] %>%
  group_by(phylum) %>%
  summarise(baseline = sum(row_mean)) %>%
  ungroup()

followup_euk_mean <- followup_euk[,c("phylum","row_mean")] %>%
  group_by(phylum) %>%
  summarise(followup = sum(row_mean)) %>%
  ungroup()

euk_mean <- left_join(base_euk_mean ,followup_euk_mean)

euk_mean$phylum <- factor(euk_mean$phylum)

# 将数据从宽格式转换为长格式
long_euk <- euk_mean %>%
  pivot_longer(cols = c(baseline, followup), 
               names_to = "timepoint", 
               values_to = "relative_abundance")

long_euk$phylum <- factor(long_euk$phylum)


pal <- pal_futurama()(12)
scales::show_col(pal)

euk_percent <- ggplot(long_euk, aes(x = timepoint, y=relative_abundance, fill = phylum)) + 
  geom_bar(stat = "identity",color = "black")+
  scale_fill_manual(values = c("#FF6F00FF","#C71000FF","#008EA0FF","#8A4198FF","#5A9599FF",
                               "#FF6348FF"),
                    guide=guide_legend(title = "Phylum"))+
  labs(x="",y="relative abundance")+
  theme_bw()+
  theme(axis.title.x = element_blank(),
        axis.text.x = element_text(angle = 30,hjust = 1))

ggsave(plot=euk_percent,
       filename = "E:/study/fdu/project/gutmicrobiota/data/euk_percent.pdf",
       h=4,
       w=3)

ggsave(plot=euk_percent,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/00phylogenetic_tree/euk_percent.pdf",
       h=4,
       w=3)

##-------{03 virus}-------
virus_taxonomic <- read.delim2("E:/study/fdu/project/gutmicrobiota/data/virus/final_total_classification.txt",header = F)
virus_taxonomic <- virus_taxonomic %>% 
  separate(V2,into = 
             c("Realm","Kingdom","Phylum","Class","Order",
               "Family","genus","species"), sep = ";",remove = F) %>% 
  dplyr::select(c(3:10)) %>% distinct()

virus_taxonomic_phylum_family <- virus_taxonomic %>% 
  dplyr::select(c("Realm","Kingdom","Phylum","Class","Order","Family")) %>% 
  distinct() %>% 
  mutate(tmp_label = case_when(
    Family!="NA" ~ Family,
    (Family == "NA") & (Order != "NA") ~ paste0(Order,".NA"),
    (Family == "NA") & (Order== "NA") & (Class != "NA") ~ paste0(Class,".NA.NA"),
    (Family == "NA") & (Order== "NA") & (Class == "NA") & 
      ( (Realm != "NA") | (Kingdom != "NA") | (Phylum != "NA") ) ~ "NA.NA.NA",
    (Family == "NA") & (Order== "NA") & (Class == "NA") & 
      (Phylum == "NA") & (Kingdom == "NA") & (Realm == "NA") ~ "unassigned",
  ))

#taxonomic all unassigned
virus_taxonomic_phylum_family <- virus_taxonomic_phylum_family %>% 
  filter(tmp_label != "NA.NA.NA")

#RA virus unassigned and NA.NA.NA合并 
virus <- read.csv("E:/study/fdu/project/gutmicrobiota/data/virus/virus_family_RA_wide.csv")
rownames(virus) <- virus[,1]
virus <- virus[,-1]
virus <- t(virus) %>% as.data.frame()

virus <- virus %>% rownames_to_column(var = "Final_family")
virus[is.na(virus)] <- 0

virus_unassigned <- virus %>% filter(Final_family %in% c("NA.NA.NA","unassigned"))
virus_unassigned <- colSums(virus_unassigned[,-1]) %>% t() %>% as.data.frame()
rownames(virus_unassigned) <- "unassigned"
virus_unassigned <- virus_unassigned %>% rownames_to_column(var = "Final_family")
virus <- virus %>% filter(! Final_family %in% c("NA.NA.NA","unassigned"))
virus <- bind_rows(virus,virus_unassigned)

virus <- left_join(virus,virus_taxonomic_phylum_family,by=c("Final_family"="tmp_label"))
write.csv(virus,"E:/study/fdu/project/gutmicrobiota/data/virus/virus_family_RA_wide1.csv",row.names = F)
virus <- read.csv("E:/study/fdu/project/gutmicrobiota/data/virus/virus_family_RA_wide1.csv")

colnames(virus)[2:1248] <- total_reflection$final_MRID[match(colnames(virus)[2:1248], total_reflection$rawid)]

virus <- virus[,c(1249:1254,1,2:1248)]

write.csv(virus,"E:/study/fdu/project/gutmicrobiota/data/virus/total_virus_wide_classification_RA.csv",row.names = F)

baseline_virus <- virus[,c("Phylum",intersect(baselineid,names(virus)[2:ncol(virus)]))]

baseline_virus$row_mean <- apply(baseline_virus[, 2:ncol(baseline_virus)], 1, mean)

followup_virus <- virus[,c("Phylum",intersect(followid,names(virus)[2:ncol(virus)]))]

followup_virus$row_mean <- apply(followup_virus[, 2:ncol(followup_virus)], 1, mean)

baseline_virus_mean <- baseline_virus[,c("Phylum","row_mean")] %>%
  group_by(Phylum) %>%
  summarise(baseline = sum(row_mean)) %>%
  ungroup()

followup_virus_mean <- followup_virus[,c("Phylum","row_mean")] %>%
  group_by(Phylum) %>%
  summarise(followup = sum(row_mean)) %>%
  ungroup()

virus_mean <- left_join(baseline_virus_mean ,followup_virus_mean)
virus_mean[which(is.na(virus_mean$Phylum)),"Phylum"] <- "unassigned"

virus_mean$Phylum <- factor(virus_mean$Phylum)

# 将数据从宽格式转换为长格式
long_virus <- virus_mean %>%
  pivot_longer(cols = c(baseline, followup), 
               names_to = "timepoint", 
               values_to = "relative_abundance")

long_virus$Phylum <- factor(long_virus$Phylum)

pal <- pal_jco()(10)
pal <- pal_simpsons()(16)
scales::show_col(pal)

virus_percent <- ggplot(long_virus, aes(x = timepoint, y=relative_abundance, fill = Phylum)) + 
  geom_bar(stat = "identity",color = "black")+
  scale_fill_manual(values = c("#FED439FF","#8A9197FF","#D2AF81FF","#FD7446FF",
                               "#D5E4A2FF","#197EC0FF","#F05C3BFF","#46732EFF","#71D0F5FF",
                               "#370335FF","#075149FF","#C80813FF","#91331FFF","#1A9993FF",
                               "#003C67FF"
  ),
  guide=guide_legend(title = "Phylum"))+
  labs(x="",y="relative abundance")+
  theme_bw()+
  theme(axis.title.x = element_blank(),
        axis.text.x = element_text(angle = 30,hjust = 1)) 

ggsave(plot=virus_percent ,
       filename = "E:/study/fdu/project/gutmicrobiota/data/virus_percent.pdf",
       h=4,
       w=3)

ggsave(plot=virus_percent ,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/00phylogenetic_tree/virus_percent.pdf",
       h=4,
       w=3)

save.image("E:/study/fdu/project/gutmicrobiota/data/data_overview.Rdata")
save.image("E:/study/fdu/project/gutmicrobiota/total_code/00phylogenetic_tree/data_overview.Rdata")

##-----------{00.03 clean all taxonomic levels profiles}------------
##--------{00.03.01 bac}----------------
species <- RA[,c(2,10:ncol(RA))]
library(dplyr)
library(tidyr)
library(dplyr)

# 假设数据框名称为 species
bac_species <- species %>%
  group_by(classification) %>%            # 按 classification 列分组
  summarise(across(everything(), sum),    # 对所有其他列求和
            .groups = "drop")             # 移除分组信息，返回未分组数据框

bac_species <- bac_species %>% 
  separate(classification,into = c("Kingdom",
                                   "phylum","class","order","family",
                                   "genus","species"), sep = ";",remove = F)
bac_species <- bac_species %>% 
  mutate(species_name = ifelse(species != "s__",  species,
                               ifelse( genus != "g__", paste0("unknown","(",genus,")"),
                                       paste0("unknown","(",family,")"))))
bac_species <- bac_species[,c(1:8,ncol(bac_species),9:ncol(bac_species)-1)]
TSSpreprocess <- function(input, cols) {
  # 参数检查
  if (!all(cols %in% colnames(input))) {
    stop("指定的列不全存在于数据框中！")
  }
  
  # 提取样本列并转置为矩阵格式
  sample_matrix <- as.matrix(input[, cols])
  
  # 计算每个样本（列）的总和
  col_totals <- colSums(sample_matrix)
  
  # 执行TSS标准化：每个样本值除以该样本总和
  normalized <- t(t(sample_matrix) / col_totals)
  
  # 回写标准化数据
  input[, cols] <- normalized
  return(input)
}

bac_species <- TSSpreprocess(bac_species,names(bac_species)[11:1294])

write.csv(bac_species,"E:/study/fdu/project/gutmicrobiota/data/clean_taxa/bac_species.csv",row.names = F)
write.csv(bac_species,"E:/study/fdu/project/gutmicrobiota/total_code/00phylogenetic_tree/bac_species.csv",row.names = F)

##--------{00.03.02 funji}----------------
Euk_species <- Euk[,-(1:5)]
Euk_species <- Euk_species %>%
  group_by(species) %>%            # 按 classification 列分组
  summarise(across(everything(), sum),    # 对所有其他列求和
            .groups = "drop")             # 移除分组信息，返回未分组数据框

TSSpreprocess <- function(input, cols) {
  # 参数检查
  if (!all(cols %in% colnames(input))) {
    stop("指定的列不全存在于数据框中！")
  }
  
  # 提取样本列并转置为矩阵格式
  sample_matrix <- as.matrix(input[, cols])
  
  # 计算每个样本（列）的总和
  col_totals <- colSums(sample_matrix)
  
  # 执行TSS标准化：每个样本值除以该样本总和
  normalized <- t(t(sample_matrix) / col_totals)
  
  # 回写标准化数据
  input[, cols] <- normalized
  return(input)
}

Euk_species <- TSSpreprocess(Euk_species,names(Euk_species)[2:ncol(Euk_species)])


write.csv(Euk_species,"E:/study/fdu/project/gutmicrobiota/data/clean_taxa/Euk_species.csv",row.names = F)
write.csv(Euk_species,"E:/study/fdu/project/gutmicrobiota/total_code/00phylogenetic_tree/Euk_species.csv",row.names = F)


##--------{00.03.03 virus}----------------

virus <- virus[,-c(1:6)]
TSSpreprocess <- function(input, cols) {
  # 参数检查
  if (!all(cols %in% colnames(input))) {
    stop("指定的列不全存在于数据框中！")
  }
  
  # 提取样本列并转置为矩阵格式
  sample_matrix <- as.matrix(input[, cols])
  
  # 计算每个样本（列）的总和
  col_totals <- colSums(sample_matrix)
  
  # 执行TSS标准化：每个样本值除以该样本总和
  normalized <- t(t(sample_matrix) / col_totals)
  
  # 回写标准化数据
  input[, cols] <- normalized
  return(input)
}
virus <- TSSpreprocess(virus,names(virus)[2:ncol(virus)])

write.csv(virus,"E:/study/fdu/project/gutmicrobiota/data/clean_taxa/virus_family.csv",row.names = F)
write.csv(virus,"E:/study/fdu/project/gutmicrobiota/total_code/00phylogenetic_tree/virus_family.csv",row.names = F)


#---------{01 difference.R}------------
rm(list=ls())
setwd("E:/study/fdu/project/gutmicrobiota/data/001difference")
library(tidyverse)
library(openxlsx)
library(vegan)
library(reshape)


##-------{01.01taxa  diversity}-------
##-------{01 taxa diversity}-------
##-----------{data avaliability}-------------
longitudinal_missing <- openxlsx::read.xlsx("E:/study/fdu/project/gutmicrobiota/data/demongraphic/longitudinal_demographic.xlsx",sheet = 1) %>% 
  filter(!is.na(MRID)) %>% 
  dplyr::select(c("MRID","timepoint"))

#baseline followup 
#     904      793

total_reflection <- read.csv("E:/study/fdu/project/gutmicrobiota/data/total_reflection.csv")
total_reflection <- total_reflection[,-1]

##metadf "1303MR00501" "1303MR00502" 改为 "1403MR00501" "1403MR00502"
total_reflection[which(total_reflection$final_MRID == "1303MR00501"),"final_MRID"] <- "1403MR00501"
total_reflection[which(total_reflection$final_MRID == "1403MR00501"),"baseline_demographic"] <- "baseline_demographic"
total_reflection[which(total_reflection$final_MRID == "1403MR00501"),"both_demographic"] <- 1

total_reflection[which(total_reflection$final_MRID == "1303MR00502"),"final_MRID"] <- "1403MR00502"
total_reflection[which(total_reflection$final_MRID == "1403MR00502"),"baseline_demographic"] <- "baseline_demographic"
total_reflection[which(total_reflection$final_MRID == "1403MR00502"),"both_demographic"] <- 1

###
total_reflection[which(total_reflection$final_MRID == "1703MR00866"),"timepoint"] <- "baseline"
total_reflection[which(total_reflection$final_MRID == "1703MR00870"),"timepoint"] <- "baseline"
total_reflection[which(total_reflection$final_MRID == "1703MR00871"),"timepoint"] <- "baseline"
#table(total_reflection$baseline_demographic)

initial_baseid <- total_reflection %>% filter(baseline_demographic == "baseline_demographic") %>% pull(final_MRID)
initial_foid <- total_reflection %>% filter(followup_demographic == "followup_demographic") %>% pull(final_MRID)
initial_pairedid <- total_reflection %>% filter(both_demographic == 1) %>% pull(final_MRID)
#base 658
#fo 577
#paired 403(806)


#base "1703MR00867" "1703MR00868" "1703MR00869"
#fo  "1703MR00866" "1703MR00870" "1703MR00871"
total_reflection[which(total_reflection$final_MRID == "1703MR00867"),"timepoint"] <- "baseline"
total_reflection[which(total_reflection$final_MRID == "1703MR00868"),"timepoint"] <- "baseline"
total_reflection[which(total_reflection$final_MRID == "1703MR00869"),"timepoint"] <- "baseline"


tmp_total_reflection <- total_reflection[,c("final_MRID","pureID","timepoint")] %>% 
  mutate(metagenomics = 1)

bac_species <- read.csv("E:/study/fdu/project/gutmicrobiota/data/clean_taxa/bac_species.csv",check.names = F)
Euk_species <- read.csv("E:/study/fdu/project/gutmicrobiota/data/clean_taxa/Euk_species.csv",check.names = F)
virus <- read.csv("E:/study/fdu/project/gutmicrobiota/data/clean_taxa/virus_family.csv",check.names = F)
bac_species <- bac_species[,-c(1:8,10)]


#bac_func_hmm
bac_func_hmm <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/00normalized_data/bac_hmm.csv",check.names = F)
row.names(bac_func_hmm) <- bac_func_hmm[,1] 
bac_func_hmm <- bac_func_hmm[,-1] 
bac_func_hmm <- t(bac_func_hmm)
bac_func_hmm <- bac_func_hmm %>% 
  as.data.frame() %>% 
  rownames_to_column(var="final_MRID")

bac_func_hmm <- left_join(bac_func_hmm,total_reflection[,c(2,3,4)],by=c("final_MRID"="final_MRID"))
bac_func_hmm <- bac_func_hmm[,c(1,318,317,2:316)] 
bac_func_hmm <- bac_func_hmm[,-c(2,3)]
rownames(bac_func_hmm) <-bac_func_hmm$final_MRID 
bac_func_hmm <- bac_func_hmm[,-1]
bac_func_hmm <- t(bac_func_hmm)
bac_func_hmm <- bac_func_hmm %>% as.data.frame() %>% rownames_to_column(var="HMM")


#bac_func_dbcan2
bac_func_dbcan2 <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/00normalized_data/bac_dbcan2.csv",check.names = F)
row.names(bac_func_dbcan2) <- bac_func_dbcan2[,1] 
bac_func_dbcan2<- bac_func_dbcan2[,-1] 
bac_func_dbcan2 <- t(bac_func_dbcan2)
bac_func_dbcan2 <- bac_func_dbcan2 %>% 
  as.data.frame() %>% 
  rownames_to_column(var="final_MRID")

bac_func_dbcan2 <- left_join(bac_func_dbcan2,total_reflection[,c(2,3,4)],by=c("final_MRID"="final_MRID"))
bac_func_dbcan2 <- bac_func_dbcan2[,c(1,172,171,2:170)]

bac_func_dbcan2 <- bac_func_dbcan2[,-c(2,3)]
rownames(bac_func_dbcan2) <-bac_func_dbcan2$final_MRID 
bac_func_dbcan2 <- bac_func_dbcan2[,-1]
bac_func_dbcan2 <- t(bac_func_dbcan2)
bac_func_dbcan2 <- bac_func_dbcan2 %>% as.data.frame() %>% rownames_to_column(var="dbcan2")




#bac_func_merops
bac_func_merops <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/00normalized_data/bac_merops.csv",check.names = F)
row.names(bac_func_merops) <- bac_func_merops[,1] 
bac_func_merops <- bac_func_merops[,-1] 
bac_func_merops <- t(bac_func_merops)
bac_func_merops <- bac_func_merops %>% 
  as.data.frame() %>% 
  rownames_to_column(var="final_MRID")

bac_func_merops <- left_join(bac_func_merops,total_reflection[,c(2,3,4)],by=c("final_MRID"="final_MRID"))
bac_func_merops <- bac_func_merops[,c(1,193,192,2:191)]
bac_func_merops <- bac_func_merops[,-c(2,3)]
rownames(bac_func_merops) <-bac_func_merops$final_MRID 
bac_func_merops <- bac_func_merops[,-1]
bac_func_merops <- t(bac_func_merops)
bac_func_merops <- bac_func_merops %>% as.data.frame() %>% rownames_to_column(var="merops")




#euk_ko
Euk_KEGG <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/00normalized_data/euk_ko.csv",check.names = F)
KEGG_defination <- Euk_KEGG[,c(1,2)] %>% 
  distinct()

Euk_KEGG <- Euk_KEGG[,c(1,3:ncol(Euk_KEGG))]
Euk_KEGG <- Euk_KEGG %>% t() %>% as.data.frame()
Euk_KEGG <- Euk_KEGG %>% rownames_to_column(var="ID")
names(Euk_KEGG) <- Euk_KEGG[1,]
Euk_KEGG <- Euk_KEGG[-1,]
Euk_KO <- left_join(Euk_KEGG,total_reflection[,c(2,3,4)],
                    by=c("KO"="final_MRID"))
Euk_KO <- Euk_KO[,c(1,3712:3713,2:3711)]
Euk_KO <- Euk_KO[,-c(2,3)]
rownames(Euk_KO) <-Euk_KO$KO
Euk_KO <- Euk_KO[,-1]
Euk_KO <- t(Euk_KO)
Euk_KO <- Euk_KO %>% as.data.frame() %>% rownames_to_column(var="euk_KO")
Euk_KO[,-1] <- apply(Euk_KO[,-1],2,as.numeric)


#virus_ko
virus_KO <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/00normalized_data/virus_ko.csv",check.names = F)
virus_KO[is.na(virus_KO)] <- 0

virus_KO <- virus_KO %>% column_to_rownames(var="ID") %>% 
  t() %>% as.data.frame() %>% 
  rownames_to_column(var="ID") %>% as.data.frame()

virus_KO <- left_join(virus_KO,total_reflection[,c(2,3,4)],by=c("ID"="final_MRID"))
virus_KO <- virus_KO[,c(1,441,442,2:440)]
names(virus_KO)[1] <- "final_MRID"
virus_KO <- virus_KO[,-c(2,3)]
rownames(virus_KO) <-virus_KO$final_MRID
virus_KO <- virus_KO[,-1]
virus_KO <- t(virus_KO)
virus_KO <- virus_KO %>% as.data.frame() %>% rownames_to_column(var="virus_KO")


#ARGs_mergas_RPKG
ARGs_mergas_RPKG <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/00normalized_data/mergares_RPKG.csv",check.names = F)
ARGs_mergas_RPKG[is.na(ARGs_mergas_RPKG)] <- 0
ARGs_mergas_RPKG <- ARGs_mergas_RPKG[,-c(2:5)]
row.names(ARGs_mergas_RPKG) <- ARGs_mergas_RPKG[,1]
ARGs_mergas_RPKG <- ARGs_mergas_RPKG[,-1]
ARGs_mergas_RPKG <- t(ARGs_mergas_RPKG)
ARGs_mergas_RPKG <- ARGs_mergas_RPKG %>% 
  as.data.frame() %>% 
  rownames_to_column(var="ID")

ARGs_mergas_RPKG <- left_join(ARGs_mergas_RPKG,total_reflection[,c(2,3,4)],by=c("ID"="final_MRID"))
ARGs_mergas_RPKG <- ARGs_mergas_RPKG[,c(1,3670,3671,2:3669)]

ARGs_mergas_RPKG <- ARGs_mergas_RPKG %>% 
  filter(!is.na(pureID) )
names(ARGs_mergas_RPKG)[1] <- "final_MRID"
row.names(ARGs_mergas_RPKG) <- ARGs_mergas_RPKG$final_MRID
ARGs_mergas_RPKG <- ARGs_mergas_RPKG[,-c(1:3)]

ARGs_mergas_RPKG <- t(ARGs_mergas_RPKG)
ARGs_mergas_RPKG <- ARGs_mergas_RPKG %>% as.data.frame() %>% rownames_to_column(var="ARGs_mergas_RPKG")



remove_all_na_cols <- function(df) {
  # 检查输入是否为数据框
  if (!is.data.frame(df)) {
    stop("输入必须是一个数据框")
  }
  
  # 判断哪些列不全为 NA
  non_na_cols <- colSums(!is.na(df)) > 0
  
  # 保留非全 NA 列，并确保返回的是数据框（即使只剩一列）
  return(df[, non_na_cols, drop = FALSE])
}
remove_zerorowscols<- function(x){
  clean_df <- x[rowSums(x != 0) > 0, ]
  clean_df<- clean_df[, colSums(clean_df != 0) > 0]
  return(clean_df)
}

bac_species <- remove_all_na_cols(bac_species)
bac_species <- remove_zerorowscols(bac_species)
Euk_species  <- remove_zerorowscols(Euk_species)
virus  <- remove_zerorowscols(virus)

bac_func_hmm <- remove_all_na_cols(bac_func_hmm)
bac_func_dbcan2 <- remove_all_na_cols(bac_func_dbcan2)
bac_func_merops <- remove_all_na_cols(bac_func_merops)

Euk_KO <- remove_all_na_cols(Euk_KO)
virus_KO <- remove_all_na_cols(virus_KO)
ARGs_mergas_RPKG <- remove_all_na_cols(ARGs_mergas_RPKG)



included_id <- names(bac_species)[c(2:1274)]
setdiff(included_id,total_reflection$final_MRID)
setdiff(total_reflection$final_MRID,included_id)
## "1703MR00695" "1303MR00499" "1403MR00501" "1403MR00502" "1303MR00071" 
## "1403MR00572""1903MR00845" "1903MR00932" "1903MR00040" 
## "1903MR00175" "1903MR00386" "1903MR00495" "1903MR00533"
remove_low_quality_id <- c("1703MR00695","1303MR00499","1403MR00501","1403MR00502",
                           "1303MR00071","1403MR00572","1903MR00845","1903MR00932",
                           "1903MR00040","1903MR00175","1903MR00386","1903MR00495",
                           "1903MR00533")

total_reflection <- total_reflection %>% 
  filter(!final_MRID %in% remove_low_quality_id )

final_baseid <- total_reflection %>% filter(baseline_demographic == "baseline_demographic") %>% pull(final_MRID)
final_foid <- total_reflection %>% filter(followup_demographic == "followup_demographic") %>% pull(final_MRID)
final_pairedid <- total_reflection %>% 
  filter(final_MRID %in% c(final_baseid,final_foid)) %>% 
  filter(both_demographic == 1) %>% 
  group_by(pureID) %>%                # 按 Value 分组
  filter(n() >= 2) %>%               # 仅保留频数 >= 2 的行
  ungroup() %>%                           # 取消分组
  pull(final_MRID)
#base 652
#fo 570
#paired 393(786)


longitudinal_missing <- longitudinal_missing %>% 
  left_join(.,tmp_total_reflection,by=c("MRID"="pureID",
                                        "timepoint"="timepoint"))

longitudinal_missing <- longitudinal_missing %>% 
  mutate(low_quality_metagenomics = ifelse(final_MRID %in% remove_low_quality_id,
                                           1,0))

base_avaiable <- longitudinal_missing %>% filter(timepoint == "baseline" &
                                                   metagenomics == 1 &
                                                   low_quality_metagenomics == 0)

fo_avaiable <- longitudinal_missing %>% filter(timepoint == "followup" &
                                                   metagenomics == 1 &
                                                   low_quality_metagenomics == 0)

length(intersect(base_avaiable$MRID,fo_avaiable$MRID))


dim(longitudinal_missing[which( (longitudinal_missing$timepoint == "baseline") &  (longitudinal_missing$metagenomics == 1)),])
dim(longitudinal_missing[which( (longitudinal_missing$timepoint == "followup") &  (longitudinal_missing$metagenomics == 1)),])

final_baseid <- final_baseid         #652
final_foid <- fo_avaiable$final_MRID #566
final_pairedid <- final_pairedid     #393对

write.csv(longitudinal_missing,"E:/study/fdu/project/gutmicrobiota/total_code/longitudinal_data_aviablity.csv",row.names = F)

save(total_reflection,final_baseid,final_foid,final_pairedid,
     file = "E:/study/fdu/project/gutmicrobiota/data/001difference/00sampleinfo.Rdata")

get_prevalence <- function(x){
  library(tidyverse)
  rownames(x) <- x[,1]
  x <- x[, -1]
  binary_matrix <- ifelse(x > 0, 1, 0)
  prevalence <- rowSums(binary_matrix) / ncol(binary_matrix)
  result_df <- data.frame(
    Variable = rownames(x),
    Prevalence = prevalence
  ) %>%  mutate(inclusion = ifelse(Prevalence > 0.1 ,1,0))
  return(result_df)
}

bac_prevalence <- get_prevalence(bac_species) #351
Euk_prevalence <- get_prevalence(Euk_species) #11
virus_prevalence <- get_prevalence(virus)  #17

bac_func_hmm_prevalence <- get_prevalence(bac_func_hmm)  #180
bac_func_dbcan2_prevalence <- get_prevalence(bac_func_dbcan2)  #157
bac_func_merops_prevalence <- get_prevalence(bac_func_merops)  #174

Euk_KO_prevalence <- get_prevalence(Euk_KO)  #72
virus_KO_prevalence <- get_prevalence(virus_KO)  #19
ARGs_mergas_RPKG_prevalence <- get_prevalence(ARGs_mergas_RPKG)  #1422


openxlsx::write.xlsx(x=list("bac_prevalence"=bac_prevalence,
                            "Euk_prevalence"=Euk_prevalence,
                            "virus_prevalence"=virus_prevalence),
                     file = "E:/study/fdu/project/gutmicrobiota/data/001difference/microbiota_prevalance.xlsx"
)

openxlsx::write.xlsx(x=list("bac_prevalence"=bac_prevalence,
                            "Euk_prevalence"=Euk_prevalence,
                            "virus_prevalence"=virus_prevalence),
                     file = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/microbiota_prevalance.xlsx"
)


openxlsx::write.xlsx(x=list("bac_prevalence"=bac_prevalence,
                            "Euk_prevalence"=Euk_prevalence,
                            "virus_prevalence"=virus_prevalence,
                            "bac_func_hmm_prevalence"=bac_func_hmm_prevalence,
                            "bac_func_dbcan2_prevalence"=bac_func_dbcan2_prevalence,
                            "bac_func_merops_prevalence"=bac_func_merops_prevalence,
                            "Euk_KO_prevalence"=Euk_KO_prevalence,
                            "virus_KO_prevalence"=virus_KO_prevalence,
                            "ARGs_mergas_RPKG_prevalence"=ARGs_mergas_RPKG_prevalence 
                            ),
                     file = "E:/study/fdu/project/gutmicrobiota/data/clean_taxa/prevalance_cutoffed/microbiota_all_prevalance.xlsx"
)


#bac_clr
bac_species_cutoffed <- bac_species %>% filter(species_name %in% c(bac_prevalence[which(bac_prevalence$inclusion == 1),"Variable"]))
bac_species_cutoffed_clr <- data.frame(
  species_name = bac_species_cutoffed$species_name,
  sweep(
    log(as.matrix(bac_species_cutoffed[,-1]) + 1e-6),
    2,
    colMeans(log(as.matrix(bac_species_cutoffed[,-1]) + 1e-6)),
    "-"
  ),
  check.names = FALSE
)
colSums(bac_species_cutoffed_clr[,-1])


#euk_clr
EUK_species_cutoffed <- Euk_species %>% filter(species %in% c(Euk_prevalence[which(Euk_prevalence$inclusion == 1),"Variable"]))
EUK_species_cutoffed_clr <- data.frame(
  species_name = EUK_species_cutoffed$species,
  sweep(
    log(as.matrix(EUK_species_cutoffed[,-1]) + 1e-6),
    2,
    colMeans(log(as.matrix(EUK_species_cutoffed[,-1]) + 1e-6)),
    "-"
  ),
  check.names = FALSE
)
colSums(EUK_species_cutoffed_clr[,-1])


#virus_clr
virus_cutoffed <- virus %>% filter(Final_family %in% c(virus_prevalence[which(virus_prevalence$inclusion == 1),"Variable"]))
virus_cutoffed_clr <- data.frame(
  species_name = virus_cutoffed$Final_family,
  sweep(
    log(as.matrix(virus_cutoffed[,-1]) + 1e-6),
    2,
    colMeans(log(as.matrix(virus_cutoffed[,-1]) + 1e-6)),
    "-"
  ),
  check.names = FALSE
)
colSums(virus_cutoffed_clr[,-1])


#bac_func_hmm_clr
bac_func_hmm_cutoffed <- bac_func_hmm %>% filter(HMM %in% c(bac_func_hmm_prevalence[which(bac_func_hmm_prevalence$inclusion == 1),"Variable"]))
bac_func_hmm_cutoffed_clr <- data.frame(
  species_name = bac_func_hmm_cutoffed$HMM,
  sweep(
    log(as.matrix(bac_func_hmm_cutoffed[,-1]) + 1e-6),
    2,
    colMeans(log(as.matrix(bac_func_hmm_cutoffed[,-1]) + 1e-6)),
    "-"
  ),
  check.names = FALSE
)
colSums(bac_func_hmm_cutoffed_clr[,-1])

#bac_func_merops_clr
bac_func_merops_cutoffed <- bac_func_merops %>% filter(merops %in% c(bac_func_merops_prevalence[which(bac_func_merops_prevalence$inclusion == 1),"Variable"]))
bac_func_merops_cutoffed_clr <- data.frame(
  species_name = bac_func_merops_cutoffed$merops,
  sweep(
    log(as.matrix(bac_func_merops_cutoffed[,-1]) + 1e-6),
    2,
    colMeans(log(as.matrix(bac_func_merops_cutoffed[,-1]) + 1e-6)),
    "-"
  ),
  check.names = FALSE
)
colSums(bac_func_merops_cutoffed_clr[,-1])

#Euk_KO_clr
Euk_KO_cutoffed <- Euk_KO %>% filter(euk_KO %in% c(Euk_KO_prevalence[which(Euk_KO_prevalence$inclusion == 1),"Variable"]))
Euk_KO_cutoffed_clr <- data.frame(
  species_name = Euk_KO_cutoffed$euk_KO,
  sweep(
    log(as.matrix(Euk_KO_cutoffed[,-1]) + 1e-6),
    2,
    colMeans(log(as.matrix(Euk_KO_cutoffed[,-1]) + 1e-6)),
    "-"
  ),
  check.names = FALSE
)
colSums(Euk_KO_cutoffed_clr[,-1])

#virus_KO_clr
virus_KO_cutoffed <- virus_KO %>% filter(virus_KO %in% c(virus_KO_prevalence[which(virus_KO_prevalence$inclusion == 1),"Variable"]))
virus_KO_cutoffed_clr <- data.frame(
  species_name = virus_KO_cutoffed$virus_KO,
  sweep(
    log(as.matrix(virus_KO_cutoffed[,-1]) + 1e-6),
    2,
    colMeans(log(as.matrix(virus_KO_cutoffed[,-1]) + 1e-6)),
    "-"
  ),
  check.names = FALSE
)
colSums(virus_KO_cutoffed_clr[,-1])


#virus_KO_clr
ARGs_mergas_RPKG_cutoffed <- ARGs_mergas_RPKG %>% filter(ARGs_mergas_RPKG %in% c(ARGs_mergas_RPKG_prevalence[which(ARGs_mergas_RPKG_prevalence$inclusion == 1),"Variable"]))
ARGs_mergas_RPKG_cutoffed_clr <- data.frame(
  species_name = ARGs_mergas_RPKG_cutoffed$ARGs_mergas_RPKG,
  sweep(
    log(as.matrix(ARGs_mergas_RPKG_cutoffed[,-1]) + 1e-6),
    2,
    colMeans(log(as.matrix(ARGs_mergas_RPKG_cutoffed[,-1]) + 1e-6)),
    "-"
  ),
  check.names = FALSE
)
colSums(ARGs_mergas_RPKG_cutoffed_clr[,-1])

openxlsx::write.xlsx(x=list("bac_species_cutoffed_clr"=bac_species_cutoffed_clr,
                            "EUK_species_cutoffed_clr"=EUK_species_cutoffed_clr,
                            "virus_cutoffed_clr"=virus_cutoffed_clr,
                            "bac_func_hmm_cutoffed_clr"=bac_func_hmm_cutoffed_clr,
                            "bac_func_dbcan2_cutoffed_clr"=bac_func_dbcan2_cutoffed_clr,
                            "bac_func_merops_cutoffed_clr"=bac_func_merops_cutoffed_clr,
                            "Euk_KO_cutoffed_clr"=Euk_KO_cutoffed_clr,
                            "virus_KO_cutoffed_clr"=virus_KO_cutoffed_clr,
                            "ARGs_mergas_RPKG_cutoffed_clr"=ARGs_mergas_RPKG_cutoffed_clr 
),
file = "E:/study/fdu/project/gutmicrobiota/data/clean_taxa/prevalance_cutoffed/microbiota_all_cutoffed_clr.xlsx"
)

save(bac_species_cutoffed_clr,EUK_species_cutoffed_clr,virus_cutoffed_clr,
     bac_func_hmm_cutoffed_clr,bac_func_dbcan2_cutoffed_clr,bac_func_merops_cutoffed_clr,
     Euk_KO_cutoffed_clr,virus_KO_cutoffed_clr,ARGs_mergas_RPKG_cutoffed_clr,
     
     total_reflection,
     final_baseid,final_foid,final_pairedid,
     file = "E:/study/fdu/project/gutmicrobiota/data/clean_taxa/prevalance_cutoffed/all_cutoffed_clr_GM.Rdata")

save.image(file = "E:/study/fdu/project/gutmicrobiota/data/clean_taxa/prevalance_cutoffed/GM_all_cutoffed_clr_prevalance.Rdata")

#-------{0000 time_interval}-----------
rm(list=ls())
library(tidyverse)
load( file = "E:/study/fdu/project/gutmicrobiota/data/001difference/00sampleinfo.Rdata")

baseline_time <- readxl::read_excel("E:/study/fdu/project/gutmicrobiota/data/demongraphic/TIS904基线/流行病学调查.xlsx",sheet = 1)
followup_time <- readxl::read_excel("E:/study/fdu/project/gutmicrobiota/data/demongraphic/18+19随访/Taizhou Imaging Study-1819 Follow up .xlsx",sheet = 1)

baseline_time <- baseline_time[,c(1,2)]
followup_time <- followup_time[,c(2,5)]
followup_time <- followup_time %>% filter(!is.na(MRID))


convert_dates <- function(date_vec) {
  result <- sapply(date_vec, function(x) {
    # 如果是纯数字，按Excel日期转换
    if (grepl("^[0-9]+$", x)) {
      as.Date(as.numeric(x), origin = "1899-12-30")
    } else {
      # 否则按字符日期转换
      as.Date(x, format = "%Y/%m/%d")
    }
  })
  return(as.Date(result, origin = "1970-01-01"))
}

# 应用转换函数
baseline_time$baseline_Date_converted <- convert_dates(baseline_time$baseline_Date)

followup_time$调查年月日 <- as.Date(as.numeric(followup_time$调查年月日), origin = "1899-12-30")

names(followup_time)[2] <- "fo_date"

baseline_time$MRID <- substr(baseline_time$ID, 5, 11)
names(baseline_time)[3] <- "base_date" 


time_interval <- left_join(baseline_time[,c(4,3)],followup_time)


library(lubridate)

time_interval <- time_interval %>%
  mutate(
    month_diff = interval(base_date, fo_date) %/% months(1)
  )

time20 <- openxlsx::read.xlsx("E:/study/fdu/project/gutmicrobiota/total_code/cox_reg/2020-22调查日期.xlsx",sheet = 1)
time22 <- openxlsx::read.xlsx("E:/study/fdu/project/gutmicrobiota/total_code/cox_reg/2020-22调查日期.xlsx",sheet = 2)


time20$`2020调查日期` <- convert_dates(time20$`2020调查日期`)
time22$`2022调查时间` <- convert_dates(time22$`2022调查时间`)

time20$MRID <- str_sub(time20$ID, 5, 11)
time22$MRID <- str_sub(time22$编号, 5, 11)

names(time20)[2] <- "20date"
names(time22)[2] <- "22date"

time_interval_final <- left_join(time_interval[,c(1:3)],
                                 time20[,c(2,3)],by=c("MRID"="MRID")) %>% 
  left_join(.,time22[,c(2,3)],by=c("MRID"="MRID"))


time_interval_final <- time_interval_final %>%
  mutate(
    base_fo_diff = interval(base_date, fo_date) %/% months(1),
    base_20_diff = interval(base_date, `20date`) %/% months(1),
    base_22_diff = interval(base_date, `22date`) %/% months(1),
    fo_20_diff = interval(fo_date, `20date`) %/% months(1),
    fo_22_diff = interval(fo_date, `22date`) %/% months(1)
  )

write.csv(time_interval_final,"E:/study/fdu/project/gutmicrobiota/total_code/cox_reg/time_interval_for_cox.csv",row.names = F)


##------{01.01bac}------
###------{01.01.01 bac_alpha}------
library(vegan)
library(reshape)

Alpha_diversity_index <- function(x) {
  H <- diversity(x)
  Shannon <- diversity(x, index = 'shannon')
  Simpson <- diversity(x, index = 'simpson')
  S <- specnumber(x) ## rowSums(x > 0) does the same...
  J <- H/log(S)
  data_ggplot=data.frame(Shannon= Shannon , Simpson=Simpson, species_richness = S , Pielou_evenness =J)
  return(data_ggplot)
}


row.names(bac_species) <- bac_species[,1]
bac_species <- bac_species[,c(2:ncol(bac_species))]
bac_species <- t(bac_species) %>% as.data.frame()

row.names(Euk_species) <- Euk_species[,1]
Euk_species <- Euk_species[,-1]
Euk_species <- t(Euk_species)

row.names(virus) <- virus[,1]
virus <- virus[,-1]
virus <- t(virus)

bac_alpha_diversity <- Alpha_diversity_index(bac_species )
euk_alpha_diversity <- Alpha_diversity_index(Euk_species )
virus_alpha_diversity <- Alpha_diversity_index(virus )



###------{01.01.01 bac_beta}------
bray_beta_diversity <- function(x,total_reflection,method = "bray") {
  message("method = 'bray' for taxonomic features; 'canberra' for sv  ")
  library(vegan)
  x <- as.data.frame(x)
  x$rawid <- rownames(x)
  x$rawid <-sub("^X", "", x$rawid)
  
  base_taxa <- x %>% filter(rawid %in% final_baseid) %>% 
    select(-rawid)
  
  base_beta_diversity <- vegdist(base_taxa, method = method)
  
  followup_taxa <- x %>% filter(rawid %in% final_foid ) %>% 
    select(-rawid)
  followup_beta_diversity <- vegdist(followup_taxa, method = method)
  
  paired_taxa <-  x %>% filter(rawid %in% final_pairedid) %>% 
    select(-rawid)
  paired_beta_diversity <- vegdist(paired_taxa, method = method)
  
  result <- list(base_beta_diversity,followup_beta_diversity,paired_beta_diversity)
  return(result)
}

bac_bray <- bray_beta_diversity(bac_species,total_reflection)

Euk_bray <- bray_beta_diversity(Euk_species,total_reflection)

virus_bray <- bray_beta_diversity(virus,total_reflection)


###---------{01.01.01 bac plot}----------
get_plot_alpha_diversity <- function(x){
  x$ID <- sub("^X", "", row.names(x))
  x <- left_join(x,total_reflection[,c(2,3,6,7,8)],
                 by=c("ID"="final_MRID"))
  baseline <- x %>% filter(baseline_demographic == "baseline_demographic") %>% 
    select(c(5,6,1:4,)) %>% filter(ID %in% final_pairedid)
  baseline$group <- "baseline"
  
  followup <- x %>% filter(followup_demographic == "followup_demographic") %>% 
    select(c(5,6,1:4,)) %>% filter(ID %in% final_pairedid)
  followup$group <- "followup"

  #alpha_diversity <- bind_rows(baseline,followup,paired)
  alpha_diversity <- bind_rows(baseline,followup)
  alpha_diversity <- alpha_diversity %>%
    group_by(pureID) %>%          # 按A列分组
    filter(n() == 2) %>%     # 保留出现次数为2的组内所有行
    ungroup()                # 取消分组（可选）
  
  #alpha_diversity$group <- factor(alpha_diversity$group,
  #                                levels = c("baseline (n=652)","followup (n=570)",
  #                                           "paired (n=393)")) 
  alpha_diversity$group <- factor(alpha_diversity$group,
                                  levels = c("baseline",
                                             "followup")) 
  
  return(alpha_diversity)
}


####---------{01.01.01 bac plot Shannon}----------
bac_plot_alpha_diversity <- get_plot_alpha_diversity (bac_alpha_diversity)


library(rstatix)
stat.test <- bac_plot_alpha_diversity %>% 
  wilcox_test(Shannon~group,paired = T)

per_wilcox_intra_test <- function(data,
                                  id_col = "pureID",
                                  group_col = "group",
                                  baseline_label = "baseline",
                                  followup_label = "followup",
                                  vars = c("Shannon", "Simpson", "species_richness", "Pielou_evenness"),
                                  n_perm = 1000,
                                  seed = 123) {
  set.seed(seed)
  
  # 保证数据完整
  data <- data[!is.na(data[[group_col]]) & !is.na(data[[id_col]]), ]
  
  # 转换为宽表（每个 pureID 一行，baseline 和 followup 各一列）
  wide <- data %>%
    dplyr::select(all_of(c(id_col, group_col, vars))) %>%
    tidyr::pivot_wider(
      names_from = all_of(group_col),
      values_from = all_of(vars)
    ) %>%
    tidyr::drop_na()  # 去除不成对的样本
  
  if (nrow(wide) < 2) stop("样本量不足或配对不完整，请检查 pureID 与 group 列")
  
  # baseline 与 followup 数据矩阵
  base <- as.data.frame(wide[, paste0(vars, "_", baseline_label)])
  fup  <- as.data.frame(wide[, paste0(vars, "_", followup_label)])
  colnames(base) <- colnames(fup) <- vars
  n <- nrow(base)
  
  # 初始化结果表
  result <- data.frame(matrix(NA, nrow = length(vars), ncol = 7))
  colnames(result) <- c("variable", "base_mean", "fup_mean", "delta_mean",
                        "wilcox_p", "p_perm", "FDR")
  result$variable <- vars
  
  # 真实 Wilcoxon 检验
  for (i in seq_along(vars)) {
    x <- base[[i]]
    y <- fup[[i]]
    diff <- y - x
    result[i, "base_mean"]  <- mean(x, na.rm = TRUE)
    result[i, "fup_mean"]   <- mean(y, na.rm = TRUE)
    result[i, "delta_mean"] <- mean(diff, na.rm = TRUE)
    result[i, "wilcox_p"]   <- tryCatch(
      wilcox.test(diff, mu = 0, exact = FALSE)$p.value,
      error = function(e) NA
    )
  }
  
  # permutation test：符号翻转法
  perm_p <- matrix(NA, nrow = length(vars), ncol = n_perm)
  rownames(perm_p) <- vars
  
  for (b in seq_len(n_perm)) {
    if (b %% 100 == 0) message("Permutation ", b, "/", n_perm)
    signs <- sample(c(1, -1), n, replace = TRUE)
    for (j in seq_along(vars)) {
      diff_perm <- (fup[[j]] - base[[j]]) * signs
      perm_p[j, b] <- tryCatch(
        wilcox.test(diff_perm, mu = 0, exact = FALSE)$p.value,
        error = function(e) NA
      )
    }
  }
  
  # 经验 p 值计算
  p_perm <- sapply(seq_along(vars), function(j) mean(perm_p[j, ] <= result[j, "wilcox_p"], na.rm = TRUE))
  result$p_perm <- p_perm
  
  # FDR 校正
  result$FDR <- p.adjust(result$p_perm, method = "fdr")
  
  # 排序输出
  result <- result[order(result$p_perm), ]
  
  return(result)
}

permutation_stat.test <- per_wilcox_intra_test(
  bac_plot_alpha_diversity ,
  id_col = "pureID",
  group_col = "group",
  baseline_label = "baseline",
  followup_label = "followup",
  vars = c("Shannon", "Simpson", "species_richness", "Pielou_evenness"),
  n_perm = 1000
)
permutation_stat.test 



stat.test <- stat.test %>% add_y_position()

wilcoxp <- stat.test %>% 
  mutate(sig =case_when(
    p > 0.05 ~ "ns",
    p < 0.001 ~ "***",
    p < 0.01 ~ "**",
    p < 0.05 ~ "*",
  ))
bac_shanno_wilcoxp  <- wilcoxp 
library(ggpubr)
library(ggplot2)
library(hrbrthemes)
bac_shanno <- ggplot(bac_plot_alpha_diversity,aes(x=group, y=Shannon)) +
  geom_violin(width=0.8,aes(x=group, y=Shannon,color=group),size=0.8, inherit.aes = FALSE ) +
  geom_boxplot(width=0.2,color=c("#7AC6D2","#05339C"),size=0.8, alpha=1) +
  scale_color_manual(values = c("#7AC6D2","#05339C")) +
  stat_pvalue_manual(bac_shanno_wilcoxp , label = "{sig}",size = 4) +
  theme_classic() +
  theme(
    legend.position="none",
    axis.text.x=element_text(size=10,color="black",hjust=1,angle = 30),
    axis.title.y =element_text(size=10,color="black",hjust=0.5)
    #plot.title = element_text(size=15)
  ) +xlab("") ;bac_shanno 



library(gghalves)
final_bac_Shannon <- ggplot(bac_plot_alpha_diversity,aes(x=group, y=Shannon)) +
  geom_half_violin(side = "r",width=0.5,
                   aes(x=group, y=Shannon,fill=group,color=group),size=1)+
  geom_half_boxplot(side = "r",size=1,width=0.16,
                    aes(x=group, y=Shannon,fill=group),
                    center = F, errorbar.draw = FALSE,outlier.color = NA)+
  geom_half_point(side = "l",size=0.2,width=0.2,
                  aes(x=group, y=Shannon,fill=group,color=group))+
  scale_color_manual(values = c("#7AC6D2","#05339C"))+
  scale_fill_manual(values = c("#7AC6D2","#05339C"))+
  stat_pvalue_manual(bac_shanno_wilcoxp, label = "{sig}",size = 4) +
  theme_classic()+
  theme(
    legend.position="none",
    axis.text.x=element_text(size=10,color="black",hjust=1,angle = 30),
    axis.title.y =element_text(size=10,color="black",hjust=0.5)
    #plot.title = element_text(size=15)
  ) +xlab("") ;final_bac_Shannon 

ggsave(plot = final_bac_Shannon,
       filename = "E:/study/fdu/project/gutmicrobiota/data/001difference/final_bac_Shannon.pdf",
       w= 5,
       h= 6)

ggsave(plot = final_bac_Shannon,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/final_bac_Shannon.pdf",
       w= 5,
       h= 6)

####---------{01.01.01 bac plot Simpson}----------
stat.test <- bac_plot_alpha_diversity %>% 
  wilcox_test(Simpson~group)
stat.test <- stat.test %>% add_y_position()

wilcoxp <- stat.test %>% 
  mutate(sig =case_when(
    p > 0.05 ~ "ns",
    p < 0.001 ~ "***",
    p < 0.01 ~ "**",
    p < 0.05 ~ "*",
  ))
bac_Simpson <- ggplot(bac_plot_alpha_diversity,aes(x=group, y=Simpson)) +
  geom_violin(width=0.8,aes(x=group, y=Simpson,color=group),size=0.8, inherit.aes = FALSE ) +
  geom_boxplot(width=0.2,color=c("#6baed6","#05339C"),size=0.8, alpha=1) +
  scale_color_manual(values = c("#6baed6","#05339C")) +
  stat_pvalue_manual(wilcoxp, label = "{sig}",size = 4) +
  theme_classic() +
  theme(
    legend.position="none",
    axis.text.x=element_text(size=10,color="black",hjust=1,angle = 30),
    axis.title.y =element_text(size=10,color="black",hjust=0.5)
    #plot.title = element_text(size=15)
  ) +xlab("") ;bac_Simpson

####---------{01.01.01 bac plot species_richness}----------
stat.test <- bac_plot_alpha_diversity %>% 
  wilcox_test(species_richness~group)
stat.test <- stat.test %>% add_y_position()

wilcoxp <- stat.test %>% 
  mutate(sig =case_when(
    p > 0.05 ~ "ns",
    p < 0.001 ~ "***",
    p < 0.01 ~ "**",
    p < 0.05 ~ "*",
  ))

bac_species_richness <- ggplot(bac_plot_alpha_diversity,aes(x=group, y=species_richness)) +
  geom_violin(width=1.0,aes(x=group, y=species_richness,color=group),size=1, inherit.aes = FALSE ) +
  geom_boxplot(width=0.2,color=c("#6baed6","#05339C"),size=1, alpha=1) +
  scale_color_manual(values = c("#6baed6","#05339C") ) +
  stat_pvalue_manual(wilcoxp, label = "{sig}",size = 4) +
  theme_classic() +
  theme(
    legend.position="none",
    axis.text.x=element_text(size=10,color="black",hjust=1,angle = 30),
    axis.title.y =element_text(size=10,color="black",hjust=0.5)
    #plot.title = element_text(size=15)
  ) +xlab(""); bac_species_richness 


####---------{01.01.01 bac plot Pielou_evenness}----------
stat.test <- bac_plot_alpha_diversity %>% 
  wilcox_test(Pielou_evenness~group)
stat.test <- stat.test %>% add_y_position()

wilcoxp <- stat.test %>% 
  mutate(sig =case_when(
    p > 0.05 ~ "ns",
    p < 0.001 ~ "***",
    p < 0.01 ~ "**",
    p < 0.05 ~ "*",
  ))

bac_Pielou_evenness <- ggplot(bac_plot_alpha_diversity,aes(x=group, y=Pielou_evenness)) +
  geom_violin(width=0.8,aes(x=group, y=Pielou_evenness,color=group),size=0.8, inherit.aes = FALSE ) +
  geom_boxplot(width=0.2,color=c("#6baed6","#05339C"),size=0.8, alpha=1) +
  scale_color_manual(values = c("#6baed6","#05339C")) +
  stat_pvalue_manual(wilcoxp, label = "{sig}",size = 4) +
  theme_classic() +
  theme(
    legend.position="none",
    axis.text.x=element_text(size=10,color="black",hjust=1,angle = 30),
    axis.title.y =element_text(size=10,color="black",hjust=0.5)
    #plot.title = element_text(size=15)
  ) +xlab("") ;bac_Pielou_evenness

plot_bac_alpha_diversity <- ggarrange(bac_shanno,bac_Simpson,bac_species_richness,bac_Pielou_evenness,
                                      ncol = 2,nrow = 2)

library(extrafont)
ggsave(plot = plot_bac_alpha_diversity,
       filename = "E:/study/fdu/project/gutmicrobiota/data/001difference/bac_alpha_diversity.pdf",
       w= 5,
       h= 6)

ggsave(plot = plot_bac_alpha_diversity,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/bac_alpha_diversity.pdf",
       w= 5,
       h= 6)


###---------{01.02.01  Euk plot}----------
####---------{01.02.02 Euk plot Shanno}----------
Euk_plot_alpha_diversity <- get_plot_alpha_diversity(euk_alpha_diversity)

library(rstatix)
stat.test <- Euk_plot_alpha_diversity %>% 
  wilcox_test(Shannon~group)


per_wilcox_intra_test <- function(data,
                                  id_col = "pureID",
                                  group_col = "group",
                                  baseline_label = "baseline",
                                  followup_label = "followup",
                                  vars = c("Shannon", "Simpson", "species_richness", "Pielou_evenness"),
                                  n_perm = 1000,
                                  seed = 123) {
  set.seed(seed)
  
  # 保证数据完整
  data <- data[!is.na(data[[group_col]]) & !is.na(data[[id_col]]), ]
  
  # 转换为宽表（每个 pureID 一行，baseline 和 followup 各一列）
  wide <- data %>%
    dplyr::select(all_of(c(id_col, group_col, vars))) %>%
    tidyr::pivot_wider(
      names_from = all_of(group_col),
      values_from = all_of(vars)
    ) %>%
    tidyr::drop_na()  # 去除不成对的样本
  
  if (nrow(wide) < 2) stop("样本量不足或配对不完整，请检查 pureID 与 group 列")
  
  # baseline 与 followup 数据矩阵
  base <- as.data.frame(wide[, paste0(vars, "_", baseline_label)])
  fup  <- as.data.frame(wide[, paste0(vars, "_", followup_label)])
  colnames(base) <- colnames(fup) <- vars
  n <- nrow(base)
  
  # 初始化结果表
  result <- data.frame(matrix(NA, nrow = length(vars), ncol = 7))
  colnames(result) <- c("variable", "base_mean", "fup_mean", "delta_mean",
                        "wilcox_p", "p_perm", "FDR")
  result$variable <- vars
  
  # 真实 Wilcoxon 检验
  for (i in seq_along(vars)) {
    x <- base[[i]]
    y <- fup[[i]]
    diff <- y - x
    result[i, "base_mean"]  <- mean(x, na.rm = TRUE)
    result[i, "fup_mean"]   <- mean(y, na.rm = TRUE)
    result[i, "delta_mean"] <- mean(diff, na.rm = TRUE)
    result[i, "wilcox_p"]   <- tryCatch(
      wilcox.test(diff, mu = 0, exact = FALSE)$p.value,
      error = function(e) NA
    )
  }
  
  # permutation test：符号翻转法
  perm_p <- matrix(NA, nrow = length(vars), ncol = n_perm)
  rownames(perm_p) <- vars
  
  for (b in seq_len(n_perm)) {
    if (b %% 100 == 0) message("Permutation ", b, "/", n_perm)
    signs <- sample(c(1, -1), n, replace = TRUE)
    for (j in seq_along(vars)) {
      diff_perm <- (fup[[j]] - base[[j]]) * signs
      perm_p[j, b] <- tryCatch(
        wilcox.test(diff_perm, mu = 0, exact = FALSE)$p.value,
        error = function(e) NA
      )
    }
  }
  
  # 经验 p 值计算
  p_perm <- sapply(seq_along(vars), function(j) mean(perm_p[j, ] <= result[j, "wilcox_p"], na.rm = TRUE))
  result$p_perm <- p_perm
  
  # FDR 校正
  result$FDR <- p.adjust(result$p_perm, method = "fdr")
  
  # 排序输出
  result <- result[order(result$p_perm), ]
  
  return(result)
}

permutation_stat.test <- per_wilcox_intra_test(
  Euk_plot_alpha_diversity,
  id_col = "pureID",
  group_col = "group",
  baseline_label = "baseline",
  followup_label = "followup",
  vars = c("Shannon", "Simpson", "species_richness", "Pielou_evenness"),
  n_perm = 1000
)
permutation_stat.test 

#> permutation_stat.test 
#variable base_mean  fup_mean   delta_mean     wilcox_p p_perm   FDR
#1          Shannon 2.0463810 1.7880112 -0.258369866 1.580318e-05  0.000 0.000
#2          Simpson 0.8362504 0.7883857 -0.047864685 2.299284e-05  0.000 0.000
#3 species_richness 9.8085106 7.8723404 -1.936170213 2.645879e-05  0.000 0.000
#4  Pielou_evenness 0.9948100 0.9963183  0.001508387 1.199649e-02  0.011 0.011






stat.test <- stat.test %>% add_y_position()
wilcoxp <- stat.test %>% 
  mutate(sig =case_when(
    p > 0.05 ~ "ns",
    p < 0.001 ~ "***",
    p < 0.01 ~ "**",
    p < 0.05 ~ "*",
  ))
euk_shanno_wilcoxp  <- wilcoxp 
library(ggpubr)
library(ggplot2)
library(hrbrthemes)
Euk_shanno <- ggplot(Euk_plot_alpha_diversity,aes(x=group, y=Shannon)) +
  geom_violin(width=0.8,aes(x=group, y=Shannon,color=group),size=0.8, inherit.aes = FALSE ) +
  geom_boxplot(width=0.2,color=c("#6baed6","#05339C"),size=0.8,alpha=1) +
  scale_color_manual(values = c("#6baed6","#05339C")) +
  stat_pvalue_manual(wilcoxp, label = "{sig}",size = 4) +
  theme_classic() +
  theme(
    legend.position="none",
    axis.text.x=element_text(size=10,color="black",hjust=1,angle = 30),
    axis.title.y =element_text(size=10,color="black",hjust=0.5)
    #plot.title = element_text(size=15)
  ) +xlab("") ;Euk_shanno

library(gghalves)
final_euk_Shannon <- ggplot(Euk_plot_alpha_diversity,aes(x=group, y=Shannon))  +
  geom_half_violin(side = "r",width=0.5,
                   aes(x=group, y=Shannon,fill=group,color=group),size=1)+
  geom_half_boxplot(side = "r",size=1,width=0.16,
                    aes(x=group, y=Shannon,fill=group),
                    center = F, errorbar.draw = FALSE,outlier.color = NA)+
  geom_half_point(side = "l",size=0.2,width=0.2,
                  aes(x=group, y=Shannon,fill=group,color=group))+
  scale_color_manual(values = c("#6baed6","#05339C"))+
  scale_fill_manual(values = c("#6baed6","#05339C"))+
  stat_pvalue_manual(euk_shanno_wilcoxp , label = "{sig}",size = 4) +
  theme_classic()+
  theme(
    legend.position="none",
    axis.text.x=element_text(size=10,color="black",hjust=1,angle = 30),
    axis.title.y =element_text(size=10,color="black",hjust=0.5)
    #plot.title = element_text(size=15)
  ) +xlab("") 

ggsave(plot = final_euk_Shannon ,
       filename = "E:/study/fdu/project/gutmicrobiota/data/001difference/final_euk_Shannon.pdf",
       w= 5,
       h= 6)

ggsave(plot = final_euk_Shannon ,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/final_euk_Shannon.pdf",
       w= 5,
       h= 6)


####---------{01.02.02 Euk plot Simpson}----------
library(rstatix)
stat.test <- Euk_plot_alpha_diversity %>% 
  wilcox_test(Simpson~group)
stat.test <- stat.test %>% add_y_position()
wilcoxp <- stat.test %>% 
  mutate(sig =case_when(
    p > 0.05 ~ "ns",
    p < 0.001 ~ "***",
    p < 0.01 ~ "**",
    p < 0.05 ~ "*",
  ))

library(ggpubr)
library(ggplot2)
library(hrbrthemes)
Euk_Simpson <- ggplot(Euk_plot_alpha_diversity,aes(x=group, y=Simpson)) +
  geom_violin(width=0.8,aes(x=group, y=Simpson,color=group),size=0.8, inherit.aes = FALSE ) +
  geom_boxplot(width=0.2,color=c("#6baed6","#05339C"),size=0.8, alpha=1) +
  scale_color_manual(values = c("#6baed6","#05339C")) +
  stat_pvalue_manual(wilcoxp, label = "{sig}",size = 4) +
  theme_classic() +
  theme(
    legend.position="none",
    axis.text.x=element_text(size=10,color="black",hjust=1,angle = 30),
    axis.title.y =element_text(size=10,color="black",hjust=0.5)
    #plot.title = element_text(size=15)
  ) +xlab("") ;Euk_Simpson


####---------{01.02.03 Euk plot species_richness}----------
library(rstatix)
stat.test <- Euk_plot_alpha_diversity %>% 
  wilcox_test(species_richness~group)
stat.test <- stat.test %>% add_y_position()
wilcoxp <- stat.test %>% 
  mutate(sig =case_when(
    p > 0.05 ~ "ns",
    p < 0.001 ~ "***",
    p < 0.01 ~ "**",
    p < 0.05 ~ "*",
  ))
library(ggpubr)
library(ggplot2)
library(hrbrthemes)
Euk_species_richness <- ggplot(Euk_plot_alpha_diversity,aes(x=group, y=species_richness)) +
  geom_violin(width=0.8,aes(x=group, y=species_richness,color=group),size=0.8, inherit.aes = FALSE ) +
  geom_boxplot(width=0.2,color=c("#6baed6","#05339C"),size=0.8, alpha=1) +
  scale_color_manual(values = c("#6baed6","#05339C")) +
  stat_pvalue_manual(wilcoxp, label = "{sig}",size = 4) +
  theme_classic() +
  theme(
    legend.position="none",
    axis.text.x=element_text(size=10,color="black",hjust=1,angle = 30),
    axis.title.y =element_text(size=10,color="black",hjust=0.5)
    #plot.title = element_text(size=15)
  ) +xlab("") ;Euk_species_richness


####---------{01.02.04 Euk plot Pielou_evenness}----------
library(rstatix)
stat.test <- Euk_plot_alpha_diversity %>% 
  wilcox_test(Pielou_evenness~group)
stat.test <- stat.test %>% add_y_position()
wilcoxp <- stat.test %>% 
  mutate(sig =case_when(
    p > 0.05 ~ "ns",
    p < 0.001 ~ "***",
    p < 0.01 ~ "**",
    p < 0.05 ~ "*",
  ))
library(ggpubr)
library(ggplot2)
library(hrbrthemes)
Euk_Pielou_evenness <- ggplot(Euk_plot_alpha_diversity,aes(x=group, y=Pielou_evenness)) +
  geom_violin(width=0.8,aes(x=group, y=Pielou_evenness,color=group),size=0.8, inherit.aes = FALSE ) +
  geom_boxplot(width=0.2,color=c("#6baed6","#05339C"),size=0.8, alpha=1) +
  scale_color_manual(values = c("#6baed6","#05339C")) +
  stat_pvalue_manual(wilcoxp, label = "{sig}",size = 4) +
  theme_classic() +
  theme(
    legend.position="none",
    axis.text.x=element_text(size=10,color="black",hjust=1,angle = 30),
    axis.title.y =element_text(size=10,color="black",hjust=0.5)
    #plot.title = element_text(size=15)
  ) +xlab("") ;Euk_Pielou_evenness

plot_Euk_alpha_diversity <- ggarrange(Euk_shanno,Euk_Simpson,
                                      Euk_species_richness,
                                      Euk_Pielou_evenness,
                                      ncol = 2,nrow = 2)

ggsave(plot = plot_Euk_alpha_diversity,
       filename = "E:/study/fdu/project/gutmicrobiota/data/001difference/Euk_alpha_diversity.pdf",
       w= 4,
       h= 5)
ggsave(plot = plot_Euk_alpha_diversity,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/Euk_alpha_diversity.pdf",
       w= 4,
       h= 5)


###---------{01.03.01  Virus plot}----------
####---------{01.03.01 Virus plot Shanno}----------
virus_plot_alpha_diversity <- get_plot_alpha_diversity(virus_alpha_diversity)

library(rstatix)
stat.test <- virus_plot_alpha_diversity %>% 
  wilcox_test(Shannon~group)

library(dplyr)
library(tidyr)

per_wilcox_intra_test <- function(data,
                                  id_col = "pureID",
                                  group_col = "group",
                                  baseline_label = "baseline",
                                  followup_label = "followup",
                                  vars = c("Shannon", "Simpson", "species_richness", "Pielou_evenness"),
                                  n_perm = 1000,
                                  seed = 123) {
  set.seed(seed)
  
  # 保证数据完整
  data <- data[!is.na(data[[group_col]]) & !is.na(data[[id_col]]), ]
  
  # 转换为宽表（每个 pureID 一行，baseline 和 followup 各一列）
  wide <- data %>%
    dplyr::select(all_of(c(id_col, group_col, vars))) %>%
    tidyr::pivot_wider(
      names_from = all_of(group_col),
      values_from = all_of(vars)
    ) %>%
    tidyr::drop_na()  # 去除不成对的样本
  
  if (nrow(wide) < 2) stop("样本量不足或配对不完整，请检查 pureID 与 group 列")
  
  # baseline 与 followup 数据矩阵
  base <- as.data.frame(wide[, paste0(vars, "_", baseline_label)])
  fup  <- as.data.frame(wide[, paste0(vars, "_", followup_label)])
  colnames(base) <- colnames(fup) <- vars
  n <- nrow(base)
  
  # 初始化结果表
  result <- data.frame(matrix(NA, nrow = length(vars), ncol = 7))
  colnames(result) <- c("variable", "base_mean", "fup_mean", "delta_mean",
                        "wilcox_p", "p_perm", "FDR")
  result$variable <- vars
  
  # 真实 Wilcoxon 检验
  for (i in seq_along(vars)) {
    x <- base[[i]]
    y <- fup[[i]]
    diff <- y - x
    result[i, "base_mean"]  <- mean(x, na.rm = TRUE)
    result[i, "fup_mean"]   <- mean(y, na.rm = TRUE)
    result[i, "delta_mean"] <- mean(diff, na.rm = TRUE)
    result[i, "wilcox_p"]   <- tryCatch(
      wilcox.test(diff, mu = 0, exact = FALSE)$p.value,
      error = function(e) NA
    )
  }
  
  # permutation test：符号翻转法
  perm_p <- matrix(NA, nrow = length(vars), ncol = n_perm)
  rownames(perm_p) <- vars
  
  for (b in seq_len(n_perm)) {
    if (b %% 100 == 0) message("Permutation ", b, "/", n_perm)
    signs <- sample(c(1, -1), n, replace = TRUE)
    for (j in seq_along(vars)) {
      diff_perm <- (fup[[j]] - base[[j]]) * signs
      perm_p[j, b] <- tryCatch(
        wilcox.test(diff_perm, mu = 0, exact = FALSE)$p.value,
        error = function(e) NA
      )
    }
  }
  
  # 经验 p 值计算
  p_perm <- sapply(seq_along(vars), function(j) mean(perm_p[j, ] <= result[j, "wilcox_p"], na.rm = TRUE))
  result$p_perm <- p_perm
  
  # FDR 校正
  result$FDR <- p.adjust(result$p_perm, method = "fdr")
  
  # 排序输出
  result <- result[order(result$p_perm), ]
  
  return(result)
}

permutation_stat.test <- per_wilcox_intra_test(
  virus_plot_alpha_diversity,
  id_col = "pureID",
  group_col = "group",
  baseline_label = "baseline",
  followup_label = "followup",
  vars = c("Shannon", "Simpson", "species_richness", "Pielou_evenness"),
  n_perm = 1000
)
permutation_stat.test 
# permutation_stat.test 
#variable base_mean  fup_mean  delta_mean     wilcox_p p_perm   FDR
#1          Shannon 0.5122930 0.4619332 -0.05035977 0.0001397839  0.000 0.000
#2          Simpson 0.2171931 0.1947165 -0.02247669 0.0004873169  0.000 0.000
#3 species_richness 8.3333333 7.6393443 -0.69398907 0.0006220346  0.000 0.000
#4  Pielou_evenness 0.2551988 0.2444407 -0.01075807 0.0417900897  0.037 0.037

stat.test

stat.test <- stat.test %>% add_y_position()
wilcoxp <- stat.test %>% 
  mutate(sig =case_when(
    p > 0.05 ~ "ns",
    p < 0.001 ~ "***",
    p < 0.01 ~ "**",
    p < 0.05 ~ "*",
  )) 
virus_shanno_wilcoxp  <- wilcoxp 
library(ggpubr)
library(ggplot2)
library(hrbrthemes)
library(ggtech)
virus_shanno <- ggplot(virus_plot_alpha_diversity,aes(x=group, y=Shannon)) +
  geom_violin(width=0.8,aes(x=group, y=Shannon,color=group),size=0.8, inherit.aes = FALSE ) +
  geom_boxplot(width=0.2,color=c("#6baed6","#05339C"), size=0.8,alpha=1) +
  scale_color_manual(values = c("#6baed6","#05339C")) +
  stat_pvalue_manual(wilcoxp, label = "{sig}",size = 4) +
  theme_classic() +
  theme(
    legend.position="none",
    axis.text.x=element_text(size=10,color="black",hjust=1,angle = 30),
    axis.title.y =element_text(size=10,color="black",hjust=0.5)
    #plot.title = element_text(size=15)
  ) +xlab("") ;virus_shanno 

library(gghalves)
final_virus_Shannon <- ggplot(virus_plot_alpha_diversity,aes(x=group, y=Shannon)) +
  geom_half_violin(side = "r",width=0.5,
                   aes(x=group, y=Shannon,fill=group,color=group),size=1)+
  geom_half_boxplot(side = "r",size=1,width=0.16,
                    aes(x=group, y=Shannon,fill=group),
                    center = F, errorbar.draw = FALSE,outlier.color = NA)+
  geom_half_point(side = "l",size=0.2,width=0.2,
                  aes(x=group, y=Shannon,fill=group,color=group))+
  scale_color_manual(values = c("#6baed6","#05339C"))+
  scale_fill_manual(values = c("#6baed6","#05339C"))+
  stat_pvalue_manual(wilcoxp, label = "{sig}",size = 4) +
  theme_classic()+
  theme(
    legend.position="none",
    axis.text.x=element_text(size=10,color="black",hjust=0.5,angle = 0),
    axis.title.y =element_text(size=10,color="black",hjust=0.5)
    #plot.title = element_text(size=15)
  ) +xlab("") 

ggsave(plot = final_virus_Shannon ,
       filename = "E:/study/fdu/project/gutmicrobiota/data/001difference/final_virus_Shannon.pdf",
       w= 5,
       h= 6)

ggsave(plot = final_virus_Shannon ,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/final_virus_Shannon.pdf",
       w= 5,
       h= 6)



####---------{01.03.02 Virus plot Simpson}----------
library(rstatix)
stat.test <- virus_plot_alpha_diversity %>% 
  wilcox_test(Simpson~group)
stat.test <- stat.test %>% add_y_position()
wilcoxp <- stat.test %>% 
  mutate(sig =case_when(
    p > 0.05 ~ "ns",
    p < 0.001 ~ "***",
    p < 0.01 ~ "**",
    p < 0.05 ~ "*",
  )) 
library(ggpubr)
library(ggplot2)
library(hrbrthemes)
library(ggtech)
virus_Simpson <- ggplot(virus_plot_alpha_diversity,aes(x=group, y=Simpson)) +
  geom_violin(width=0.8,aes(x=group, y=Simpson,color=group),size=0.8, inherit.aes = FALSE ) +
  geom_boxplot(width=0.2,color=c("#6baed6","#05339C"), size=0.8,alpha=1) +
  scale_color_manual(values = c("#6baed6","#05339C")) +
  stat_pvalue_manual(wilcoxp, label = "{sig}",size = 4) +
  theme_classic() +
  theme(
    legend.position="none",
    axis.text.x=element_text(size=10,color="black",hjust=1,angle = 30),
    axis.title.y =element_text(size=10,color="black",hjust=0.5)
    #plot.title = element_text(size=15)
  ) +xlab("") ;virus_Simpson 

####---------{01.03.02 Virus plot species_richness}----------
library(rstatix)
stat.test <- virus_plot_alpha_diversity %>% 
  wilcox_test(species_richness~group)
stat.test <- stat.test %>% add_y_position()
wilcoxp <- stat.test %>% 
  mutate(sig =case_when(
    p > 0.05 ~ "ns",
    p < 0.001 ~ "***",
    p < 0.01 ~ "**",
    p < 0.05 ~ "*",
  )) 
library(ggpubr)
library(ggplot2)
library(hrbrthemes)
library(ggtech)
virus_species_richness <- ggplot(virus_plot_alpha_diversity,aes(x=group, y=species_richness)) +
  geom_violin(width=0.8,aes(x=group, y=species_richness,color=group),size=0.8, inherit.aes = FALSE ) +
  geom_boxplot(width=0.2,color=c("#6baed6","#05339C"), size=0.8,alpha=1) +
  scale_color_manual(values = c("#6baed6","#05339C")) +
  stat_pvalue_manual(wilcoxp, label = "{sig}",size = 4) +
  theme_classic() +
  theme(
    legend.position="none",
    axis.text.x=element_text(size=10,color="black",hjust=1,angle = 30),
    axis.title.y =element_text(size=10,color="black",hjust=0.5)
    #plot.title = element_text(size=15)
  ) +xlab("") ;virus_Simpson 

####---------{01.03.02 Virus plot Pielou_evenness}----------

library(rstatix)
stat.test <- virus_plot_alpha_diversity %>% 
  wilcox_test(Pielou_evenness~group)
stat.test <- stat.test %>% add_y_position()
wilcoxp <- stat.test %>% 
  mutate(sig =case_when(
    p > 0.05 ~ "ns",
    p < 0.001 ~ "***",
    p < 0.01 ~ "**",
    p < 0.05 ~ "*",
  ))   
library(ggpubr)
library(ggplot2)
library(hrbrthemes)
library(ggtech)
virus_Pielou_evenness <- ggplot(virus_plot_alpha_diversity,aes(x=group, y=Pielou_evenness)) +
  geom_violin(width=0.8,aes(x=group, y=Pielou_evenness,color=group),size=0.8, inherit.aes = FALSE ) +
  geom_boxplot(width=0.2,color=c("#6baed6","#05339C"), size=0.8,alpha=1) +
  scale_color_manual(values = c("#6baed6","#05339C")) +
  stat_pvalue_manual(wilcoxp, label = "{sig}",size = 4) +
  theme_classic() +
  theme(
    legend.position="none",
    axis.text.x=element_text(size=10,color="black",hjust=1,angle = 30),
    axis.title.y =element_text(size=10,color="black",hjust=0.5)
    #plot.title = element_text(size=15)
  ) +xlab("") ;virus_Pielou_evenness 

plot_virus_alpha_diversity <- ggarrange(virus_shanno,virus_Simpson,
                                        virus_species_richness,
                                        virus_Pielou_evenness,
                                        ncol = 2,nrow = 2)

ggsave(plot = plot_virus_alpha_diversity,
       filename = "E:/study/fdu/project/gutmicrobiota/data/001difference/virus_alpha_diversity.pdf",
       w= 4,
       h= 5)

ggsave(plot = plot_virus_alpha_diversity,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/virus_alpha_diversity.pdf",
       w= 4,
       h= 5)



###---------{01.04  bac+euk+Virus shannon total}----------
bac_shanno_wilcoxp$group1 <- "baseline\n(bacteria)"
bac_shanno_wilcoxp$group2 <- "followup\n(bacteria)"

euk_shanno_wilcoxp$group1 <- "baseline\n(fungi)"
euk_shanno_wilcoxp$group2 <- "followup\n(fungi)"

virus_shanno_wilcoxp$group1 <- "baseline\n(virus)"
virus_shanno_wilcoxp$group2 <- "followup\n(virus)"

GM_shanno_wilcoxp_total <- bind_rows(bac_shanno_wilcoxp,euk_shanno_wilcoxp,virus_shanno_wilcoxp)

bac_plot_alpha_diversity_shannon_total <- bac_plot_alpha_diversity %>% 
  mutate(G=ifelse(group == "baseline","baseline\n(bacteria)","followup\n(bacteria)")) %>% 
  dplyr::select(c("ID","pureID","Shannon","G"))
euk_plot_alpha_diversity_shannon_total <- Euk_plot_alpha_diversity %>% 
  mutate(G=ifelse(group == "baseline","baseline\n(fungi)","followup\n(fungi)")) %>% 
  dplyr::select(c("ID","pureID","Shannon","G"))
virus_plot_alpha_diversity_shannon_total <- virus_plot_alpha_diversity %>% 
  mutate(G=ifelse(group == "baseline","baseline\n(virus)","followup\n(virus)")) %>% 
  dplyr::select(c("ID","pureID","Shannon","G"))

GM_plot_alpha_diversity_shannon_total <- bind_rows(bac_plot_alpha_diversity_shannon_total,
                                                   euk_plot_alpha_diversity_shannon_total,
                                                   virus_plot_alpha_diversity_shannon_total)

GM_plot_alpha_diversity_shannon_total$G <- factor(GM_plot_alpha_diversity_shannon_total$G,
                                                  levels = c("baseline\n(bacteria)",
                                                             "followup\n(bacteria)",
                                                             "baseline\n(fungi)",
                                                             "followup\n(fungi)",
                                                             "baseline\n(virus)",
                                                             "followup\n(virus)"))

library(gghalves)
final_GM_Shannon <- ggplot(GM_plot_alpha_diversity_shannon_total,aes(x=G, y=Shannon)) +
  geom_half_violin(side = "r",width=1.5,
                   aes(x=G, y=Shannon,fill=G,color=G),size=1)+
  geom_half_boxplot(side = "r",size=0.5,width=0.2,
                    aes(x=G, y=Shannon,fill=G),
                    center = F, errorbar.draw = FALSE,outlier.color = NA)+
  geom_half_point(side = "l",size=0.2,width=0.2,
                  aes(x=G, y=Shannon,fill=G,color=G))+
  scale_color_manual(values = c("#7AC6D2","#3D90D7",
                                "#7AC6D2","#3D90D7",
                                "#7AC6D2","#3D90D7"))+
  scale_fill_manual(values = c("#7AC6D2","#3D90D7",
                               "#7AC6D2","#3D90D7",
                               "#7AC6D2","#3D90D7"))+
  stat_pvalue_manual(GM_shanno_wilcoxp_total, label = "{sig}",size = 4) +
  theme_classic()+
  theme(
    legend.position="none",
    axis.text.x=element_text(size=10,color="black",hjust=0.5,angle = 0),
    axis.title.y =element_text(size=10,color="black",hjust=0.5)
    #plot.title = element_text(size=15)
  ) +xlab("") 

final_GM_Shannon 

ggsave(plot = final_GM_Shannon,
       filename = "E:/study/fdu/project/gutmicrobiota/data/001difference/final_GM_Shannon_total.pdf",
       w= 8,
       h= 4)

ggsave(plot = final_GM_Shannon,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/final_GM_Shannon_total.pdf",
       w= 8,
       h= 4)


ggarrange(final_bac_Shannon,final_euk_Shannon,final_virus_Shannon,
          ncol = 3,nrow = 1)

final_GM_Shannon_clean <- ggarrange(bac_shanno,Euk_shanno,virus_shanno,
                                    ncol = 3,nrow = 1)

ggsave(plot = final_GM_Shannon_clean,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/figures1022/final_GM_Shannon_clean.pdf",
       w= 7,
       h= 3)

ggsave(plot = final_GM_Shannon_clean,
       filename = "E:/study/fdu/project/gutmicrobiota/data/001difference/final_GM_Shannon_clean.pdf",
       w= 7,
       h= 3)


ggsave(plot = final_GM_Shannon_clean,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/final_GM_Shannon_clean.pdf",
       w= 7,
       h= 3)

save.image("E:/study/fdu/project/gutmicrobiota/total_code/01difference/001difference_final_GM_alpha_diversity.Rdata")
save.image("E:/study/fdu/project/gutmicrobiota/data/001difference/001difference_final_GM_alpha_diversity.Rdata")


###---------{01.04  alpha diversity age trendency plot}----------
rm(list=ls())
load("E:/study/fdu/project/gutmicrobiota/data/001difference/001difference2.Rdata")
load("E:/study/fdu/project/gutmicrobiota/data/001difference/001difference_cova.Rdata")
range(total_cova$age,na.rm = T)

age_group <- total_cova %>% dplyr::select(c("MRID","timepoint","age")) %>% 
  mutate(age_group = factor(case_when(
    age < 60 ~ "< 60",
    ( (60 < age | age == 60) & (age <65))~"60 ~ 65",
    ( (65 < age | age == 65) & (age <70 | age == 70))~"65 ~ 70",
  ),levels = c("< 60","60 ~ 65","65 ~ 70")))

bac_alpha_diversity <- bac_alpha_diversity %>% rownames_to_column(var = "final_MRID") 
bac_alpha_diversity$final_MRID <- gsub("X","",bac_alpha_diversity$final_MRID)
bac_alpha_diversity <- left_join(bac_alpha_diversity,total_reflection[,c(1:4)],by=("final_MRID"="final_MRID")) %>%
  dplyr::select(c( "final_MRID", "pureID","timepoint","Shannon","Simpson","species_richness","Pielou_evenness"))


euk_alpha_diversity <- euk_alpha_diversity %>% rownames_to_column(var = "final_MRID") 
euk_alpha_diversity$final_MRID <- gsub("X","",euk_alpha_diversity$final_MRID)
euk_alpha_diversity <- left_join(euk_alpha_diversity,total_reflection[,c(1:4)],by=("final_MRID"="final_MRID")) %>%
  dplyr::select(c( "final_MRID", "pureID","timepoint","Shannon","Simpson","species_richness","Pielou_evenness"))


virus_alpha_diversity <- virus_alpha_diversity %>% rownames_to_column(var = "final_MRID") 
virus_alpha_diversity$final_MRID <- gsub("X","",virus_alpha_diversity$final_MRID)
virus_alpha_diversity <- left_join(virus_alpha_diversity,total_reflection[,c(1:4)],by=("final_MRID"="final_MRID")) %>%
  dplyr::select(c( "final_MRID", "pureID","timepoint","Shannon","Simpson","species_richness","Pielou_evenness")) 

##bac
bac_alpha_total <-  left_join(bac_alpha_diversity,age_group,
                              by = c("pureID" = "MRID",
                                     "timepoint" = "timepoint")) %>%
  na.omit()

bac_shannon_trend <- left_join(bac_alpha_diversity,age_group,
                                       by = c("pureID" = "MRID",
                                              "timepoint" = "timepoint")) %>%
  na.omit() %>% 
  group_by(timepoint, age_group) %>%
  summarise(median_shannon = median(Shannon, na.rm = TRUE), .groups = 'drop')

plot_bac_shannon_trend <- ggplot(bac_shannon_trend, aes(x = age_group, y = median_shannon, 
                              group = timepoint, color = timepoint)) +
  geom_line(size = 1) +          # 添加连线
  geom_point(size = 3) +         # 添加点
  labs(x = "", y = "Shannon", color = "Timepoint") +
  theme_minimal(base_size = 14)+
  scale_color_manual(values = c('#508C9B',"#134B70"))


bac_Simpson_trend <- left_join(bac_alpha_diversity,age_group,
                               by = c("pureID" = "MRID",
                                      "timepoint" = "timepoint")) %>%
  na.omit() %>% 
  group_by(timepoint, age_group) %>%
  summarise(median_Simpson = median(Simpson, na.rm = TRUE), .groups = 'drop')

plot_bac_Simpson_trend <- ggplot(bac_Simpson_trend, aes(x = age_group, y = median_Simpson, 
                                                        group = timepoint, color = timepoint)) +
  geom_line(size = 1) +          # 添加连线
  geom_point(size = 3) +         # 添加点
  labs(x = "", y = "Simpson", color = "Timepoint") +
  theme_minimal(base_size = 14)+
  scale_color_manual(values = c('#508C9B',"#134B70"))


bac_species_richness_trend <- left_join(bac_alpha_diversity,age_group,
                               by = c("pureID" = "MRID",
                                      "timepoint" = "timepoint")) %>%
  na.omit() %>% 
  group_by(timepoint, age_group) %>%
  summarise(median_species_richness = median(species_richness, na.rm = TRUE), .groups = 'drop')

plot_bac_species_richness_trend <- ggplot(bac_species_richness_trend, aes(x = age_group, y = median_species_richness, 
                                                        group = timepoint, color = timepoint)) +
  geom_line(size = 1) +          # 添加连线
  geom_point(size = 3) +         # 添加点
  labs(x = "", y = "species_richness", color = "Timepoint") +
  theme_minimal(base_size = 14)+
  scale_color_manual(values = c('#508C9B',"#134B70"))


bac_Pielou_evenness_trend <- left_join(bac_alpha_diversity,age_group,
                                        by = c("pureID" = "MRID",
                                               "timepoint" = "timepoint")) %>%
  na.omit() %>% 
  group_by(timepoint, age_group) %>%
  summarise(median_Pielou_evenness = median(Pielou_evenness, na.rm = TRUE), .groups = 'drop')

plot_bac_Pielou_evenness_trend <- ggplot(bac_Pielou_evenness_trend, aes(x = age_group, y = median_Pielou_evenness, 
                                                                          group = timepoint, color = timepoint)) +
  geom_line(size = 1) +          # 添加连线
  geom_point(size = 3) +         # 添加点
  labs(x = "", y = "Pielou_evenness", color = "Timepoint") +
  theme_minimal(base_size = 14)+
  scale_color_manual(values = c('#508C9B',"#134B70"))


plot_bac_shannon_trend
plot_bac_Simpson_trend 
plot_bac_species_richness_trend
plot_bac_Pielou_evenness_trend

plot_bac_alpha_diversity_trend <- ggarrange(plot_bac_shannon_trend,plot_bac_Simpson_trend ,
                                            plot_bac_species_richness_trend,
                                            plot_bac_Pielou_evenness_trend,
                                            ncol = 2,nrow = 2,
                                            common.legend = T)

##euk
euk_alpha_total <-  left_join(euk_alpha_diversity,age_group,
                              by = c("pureID" = "MRID",
                                     "timepoint" = "timepoint")) %>%
  na.omit()

euk_shannon_trend <- left_join(euk_alpha_diversity,age_group,
                               by = c("pureID" = "MRID",
                                      "timepoint" = "timepoint")) %>%
  na.omit() %>% 
  group_by(timepoint, age_group) %>%
  summarise(median_shannon = median(Shannon, na.rm = TRUE), .groups = 'drop')

plot_euk_shannon_trend <- ggplot(euk_shannon_trend, aes(x = age_group, y = median_shannon, 
                                                        group = timepoint, color = timepoint)) +
  geom_line(size = 1) +          # 添加连线
  geom_point(size = 3) +         # 添加点
  labs(x = "", y = "Shannon", color = "Timepoint") +
  theme_minimal(base_size = 14)+
  scale_color_manual(values = c('#508C9B',"#134B70"))


euk_Simpson_trend <- left_join(euk_alpha_diversity,age_group,
                               by = c("pureID" = "MRID",
                                      "timepoint" = "timepoint")) %>%
  na.omit() %>% 
  group_by(timepoint, age_group) %>%
  summarise(median_Simpson = median(Simpson, na.rm = TRUE), .groups = 'drop')

plot_euk_Simpson_trend <- ggplot(euk_Simpson_trend, aes(x = age_group, y = median_Simpson, 
                                                        group = timepoint, color = timepoint)) +
  geom_line(size = 1) +          # 添加连线
  geom_point(size = 3) +         # 添加点
  labs(x = "", y = "Simpson", color = "Timepoint") +
  theme_minimal(base_size = 14)+
  scale_color_manual(values = c('#508C9B',"#134B70"))


euk_species_richness_trend <- left_join(euk_alpha_diversity,age_group,
                                        by = c("pureID" = "MRID",
                                               "timepoint" = "timepoint")) %>%
  na.omit() %>% 
  group_by(timepoint, age_group) %>%
  summarise(median_species_richness = median(species_richness, na.rm = TRUE), .groups = 'drop')

plot_euk_species_richness_trend <- ggplot(euk_species_richness_trend, aes(x = age_group, y = median_species_richness, 
                                                                          group = timepoint, color = timepoint)) +
  geom_line(size = 1) +          # 添加连线
  geom_point(size = 3) +         # 添加点
  labs(x = "", y = "species_richness", color = "Timepoint") +
  theme_minimal(base_size = 14)+
  scale_color_manual(values = c('#508C9B',"#134B70"))


euk_Pielou_evenness_trend <- left_join(euk_alpha_diversity,age_group,
                                       by = c("pureID" = "MRID",
                                              "timepoint" = "timepoint")) %>%
  na.omit() %>% 
  group_by(timepoint, age_group) %>%
  summarise(median_Pielou_evenness = median(Pielou_evenness, na.rm = TRUE), .groups = 'drop')

plot_euk_Pielou_evenness_trend <- ggplot(euk_Pielou_evenness_trend, aes(x = age_group, y = median_Pielou_evenness, 
                                                                        group = timepoint, color = timepoint)) +
  geom_line(size = 1) +          # 添加连线
  geom_point(size = 3) +         # 添加点
  labs(x = "", y = "Pielou_evenness", color = "Timepoint") +
  theme_minimal(base_size = 14)+
  scale_color_manual(values = c('#508C9B',"#134B70"))


plot_euk_shannon_trend
plot_euk_Simpson_trend 
plot_euk_species_richness_trend
plot_euk_Pielou_evenness_trend

plot_euk_alpha_diversity_trend <- ggarrange(plot_euk_shannon_trend,
                                            plot_euk_Simpson_trend ,
                                            plot_euk_species_richness_trend,
                                            plot_euk_Pielou_evenness_trend,
                                            ncol = 2,nrow = 2,
                                            common.legend = T)

##virus 
virus_alpha_total <-  left_join(virus_alpha_diversity,age_group,
                              by = c("pureID" = "MRID",
                                     "timepoint" = "timepoint")) %>%
  na.omit()

virus_shannon_trend <- left_join(virus_alpha_diversity,age_group,
                               by = c("pureID" = "MRID",
                                      "timepoint" = "timepoint")) %>%
  na.omit() %>% 
  group_by(timepoint, age_group) %>%
  summarise(median_shannon = median(Shannon, na.rm = TRUE), .groups = 'drop')

plot_virus_shannon_trend <- ggplot(virus_shannon_trend, aes(x = age_group, y = median_shannon, 
                                                        group = timepoint, color = timepoint)) +
  geom_line(size = 1) +          # 添加连线
  geom_point(size = 3) +         # 添加点
  labs(x = "", y = "Shannon", color = "Timepoint") +
  theme_minimal(base_size = 14)+
  scale_color_manual(values = c('#508C9B',"#134B70"))


virus_Simpson_trend <- left_join(virus_alpha_diversity,age_group,
                               by = c("pureID" = "MRID",
                                      "timepoint" = "timepoint")) %>%
  na.omit() %>% 
  group_by(timepoint, age_group) %>%
  summarise(median_Simpson = median(Simpson, na.rm = TRUE), .groups = 'drop')

plot_virus_Simpson_trend <- ggplot(virus_Simpson_trend, aes(x = age_group, y = median_Simpson, 
                                                        group = timepoint, color = timepoint)) +
  geom_line(size = 1) +          # 添加连线
  geom_point(size = 3) +         # 添加点
  labs(x = "", y = "Simpson", color = "Timepoint") +
  theme_minimal(base_size = 14)+
  scale_color_manual(values = c('#508C9B',"#134B70"))


virus_species_richness_trend <- left_join(virus_alpha_diversity,age_group,
                                        by = c("pureID" = "MRID",
                                               "timepoint" = "timepoint")) %>%
  na.omit() %>% 
  group_by(timepoint, age_group) %>%
  summarise(median_species_richness = median(species_richness, na.rm = TRUE), .groups = 'drop')

plot_virus_species_richness_trend <- ggplot(virus_species_richness_trend, aes(x = age_group, y = median_species_richness, 
                                                                          group = timepoint, color = timepoint)) +
  geom_line(size = 1) +          # 添加连线
  geom_point(size = 3) +         # 添加点
  labs(x = "", y = "species_richness", color = "Timepoint") +
  theme_minimal(base_size = 14)+
  scale_color_manual(values = c('#508C9B',"#134B70"))


virus_Pielou_evenness_trend <- left_join(virus_alpha_diversity,age_group,
                                       by = c("pureID" = "MRID",
                                              "timepoint" = "timepoint")) %>%
  na.omit() %>% 
  group_by(timepoint, age_group) %>%
  summarise(median_Pielou_evenness = median(Pielou_evenness, na.rm = TRUE), .groups = 'drop')

plot_virus_Pielou_evenness_trend <- ggplot(virus_Pielou_evenness_trend, aes(x = age_group, y = median_Pielou_evenness, 
                                                                        group = timepoint, color = timepoint)) +
  geom_line(size = 1) +          # 添加连线
  geom_point(size = 3) +         # 添加点
  labs(x = "", y = "Pielou_evenness", color = "Timepoint") +
  theme_minimal(base_size = 14)+
  scale_color_manual(values = c('#508C9B',"#134B70"))


plot_virus_shannon_trend
plot_virus_Simpson_trend 
plot_virus_species_richness_trend
plot_virus_Pielou_evenness_trend

plot_virus_alpha_diversity_trend <- ggarrange(plot_virus_shannon_trend,
                                            plot_virus_Simpson_trend ,
                                            plot_virus_species_richness_trend,
                                            plot_virus_Pielou_evenness_trend,
                                            ncol = 2,nrow = 2,
                                            common.legend = T)


##------{01.02 beta diversity}----------
###--------{01.02.01 beta bac}--------
rm(list=ls())
load("E:/study/fdu/project/gutmicrobiota/data/001difference/001difference_final_GM_alpha_diversity.Rdata")
bac_base_bray <- data.frame( BC= as.vector(as.numeric(bac_bray[[1]])),
                             group = "baseline")

bac_fo_bray <- data.frame( BC= as.vector(as.numeric(bac_bray[[2]])),
                           group = "followup")

bac_paired_BC <- as.matrix(bac_bray[[3]])


bac_direct_paired <- bac_species %>%
  rownames_to_column(var = "samples") %>% 
  left_join(.,total_reflection[,c("final_MRID","pureID")],by=c("samples"="final_MRID")) %>%
  dplyr::select(c("samples","pureID")) %>%
  filter(samples %in% final_pairedid) %>% 
  group_by(pureID) %>%
  mutate(sample_num = paste0("sample", row_number())) %>%
  ungroup() %>%
  pivot_wider(
    id_cols = pureID,
    names_from = sample_num,
    values_from = samples
  ) %>% 
  filter(!is.na(pureID) & !is.na(sample1) & !is.na(sample2))
  
#bac_direct_paired <- bac_species[,c("samples","pureID")] %>%
#  group_by(pureID) %>%
#  mutate(sample_num = paste0("sample", row_number())) %>%
#  ungroup() %>%
#  pivot_wider(
#    id_cols = pureID,
#    names_from = sample_num,
#    values_from = samples
#  )

bac_direct_paired$distance <- bac_paired_BC[as.matrix(bac_direct_paired[,c(2,3)])]


bac_paired_bray <- data.frame( BC= as.vector(bac_direct_paired$distance),
                               group = "paired")

bac_BC <- bind_rows(bac_base_bray,bac_fo_bray,bac_paired_bray)

perm_wilcox_pairwise <- function(data, value_col, group_col, n_perm = 1000, seed = 123) {
  set.seed(seed)
  
  # 获取所有组
  groups <- unique(data[[group_col]])
  
  # 两两组合
  comb <- combn(groups, 2, simplify = FALSE)
  
  res_list <- lapply(comb, function(g) {
    dat <- data[data[[group_col]] %in% g, ]
    dat <- dat[complete.cases(dat[, c(value_col, group_col)]), ]
    
    x <- dat[[value_col]][dat[[group_col]] == g[1]]
    y <- dat[[value_col]][dat[[group_col]] == g[2]]
    
    # 真实 Wilcoxon p 值
    p_obs <- wilcox.test(x, y, paired = FALSE)$p.value
    
    # permutation p 值
    combined <- dat[[value_col]]
    groups_vec <- dat[[group_col]]
    perm_p <- numeric(n_perm)
    
    for (i in seq_len(n_perm)) {
      permuted_group <- sample(groups_vec)
      perm_x <- combined[permuted_group == g[1]]
      perm_y <- combined[permuted_group == g[2]]
      perm_p[i] <- tryCatch(
        wilcox.test(perm_x, perm_y, paired = FALSE)$p.value,
        error = function(e) NA
      )
    }
    
    p_perm <- mean(perm_p <= p_obs, na.rm = TRUE)
    
    data.frame(
      group1 = g[1],
      group2 = g[2],
      p_obs = p_obs,
      p_perm = p_perm
    )
  })
  
  # 合并结果
  res <- do.call(rbind, res_list)
  
  # FDR 校正
  res$FDR <- p.adjust(res$p_perm, method = "fdr")
  
  return(res)
}

perm_stat.test_bac <- perm_wilcox_pairwise(
  data = bac_BC,
  value_col = "BC",
  group_col = "group",
  n_perm = 1000
)

#> perm_stat.test_bac
#group1               group2        p_obs p_perm   FDR
#1 baseline\n(bacteria) followup\n(bacteria) 0.000000e+00  0.000 0.000
#2 baseline\n(bacteria)   paired\n(bacteria) 4.981688e-44  0.000 0.000
#3 followup\n(bacteria)   paired\n(bacteria) 6.044605e-02  0.054 0.054

perm_stat.test_euk <- perm_wilcox_pairwise(
  data = Euk_BC,
  value_col = "BC",
  group_col = "group",
  n_perm = 1000
)

#> perm_stat.test_euk 
#group1            group2         p_obs p_perm   FDR
#1 baseline\n(fungi) followup\n(fungi) 9.448001e-234  0.000 0.000
#2 baseline\n(fungi)   paired\n(fungi)  7.961626e-01  0.785 0.785
#3 followup\n(fungi)   paired\n(fungi)  6.864541e-02  0.060 0.090

perm_stat.test_virus <- perm_wilcox_pairwise(
  data = virus_BC,
  value_col = "BC",
  group_col = "group",
  n_perm = 1000
)

#> perm_stat.test_virus
#group1            group2        p_obs p_perm   FDR
#1 baseline\n(virus) followup\n(virus) 0.000000e+00  0.000 0.000
#2 baseline\n(virus)   paired\n(virus) 1.027595e-05  0.000 0.000
#3 followup\n(virus)   paired\n(virus) 6.285033e-03  0.003 0.003


stat.test <- bac_BC %>% 
  wilcox_test(BC~group)
stat.test <- stat.test %>% add_y_position()
stat.test <- stat.test[c(1,3,2),]

wilcoxp <- stat.test 
bac_BC_wilcoxp <- wilcoxp
library(ggpubr)
library(ggplot2)
library(hrbrthemes)
library(ggtech)
bac_BC_plot <- ggplot(bac_BC,aes(x=group, y=BC)) +
  geom_violin(width=0.8,aes(x=group, y=BC,color=group),size=0.8, inherit.aes = FALSE ) +
  geom_boxplot(width=0.2,color=c("#6baed6","#05339C","#FE7743"), size=0.8,alpha=1) +
  scale_color_manual(values = c("#6baed6","#05339C","#FE7743")) +
  stat_pvalue_manual(bac_BC_wilcoxp, label = "{p.adj.signif}",size = 4) +
  theme_classic() +
  theme(
    legend.position="none",
    axis.text.x=element_text(size=10,color="black",hjust=1,angle = 30),
    axis.title.y =element_text(size=10,color="black",hjust=0.5)
    #plot.title = element_text(size=15)
  ) +xlab("") ;bac_BC_plot 

ggsave(plot = bac_BC_plot ,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/figures1022/bac_BC_plot.pdf",
       w=4,
       h=5)

ggsave(plot = bac_BC_plot ,
       filename = "E:/study/fdu/project/gutmicrobiota/data/001difference/bac_beta_diversity.pdf",
       w=4,
       h=5)

ggsave(plot = bac_BC_plot ,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/bac_beta_diversity.pdf",
       w=4,
       h=5)

###--------{01.02.02 beta Euk}--------
Euk_base_bray <- data.frame( BC= as.vector(as.numeric(Euk_bray[[1]])),
                             group = "baseline")

Euk_fo_bray <- data.frame( BC= as.vector(as.numeric(Euk_bray[[2]])),
                           group = "followup")

Euk_paired_BC <- as.matrix(Euk_bray[[3]])

Euk_direct_paired <- Euk_species %>%
  as.data.frame() %>% 
  rownames_to_column(var = "samples") %>% 
  left_join(.,total_reflection[,c("final_MRID","pureID")],by=c("samples"="final_MRID")) %>%
  dplyr::select(c("samples","pureID")) %>%
  filter(samples %in% final_pairedid) %>% 
  group_by(pureID) %>%
  mutate(sample_num = paste0("sample", row_number())) %>%
  ungroup() %>%
  pivot_wider(
    id_cols = pureID,
    names_from = sample_num,
    values_from = samples
  ) %>% 
  filter(!is.na(pureID) & !is.na(sample1) & !is.na(sample2))

Euk_direct_paired$distance <- Euk_paired_BC[as.matrix(Euk_direct_paired[,c(2,3)])]


Euk_paired_bray <- data.frame( BC= as.vector(Euk_direct_paired$distance),
                               group = "paired")

Euk_BC <- bind_rows(Euk_base_bray,Euk_fo_bray,Euk_paired_bray)


stat.test <- Euk_BC %>% 
  wilcox_test(BC~group)
stat.test <- stat.test %>% add_y_position()
stat.test <- stat.test[c(1,3,2),]

wilcoxp <- stat.test 
Euk_BC_wilcoxp <- wilcoxp
library(ggpubr)
library(ggplot2)
library(hrbrthemes)
library(ggtech)
Euk_BC_plot <- ggplot(Euk_BC,aes(x=group, y=BC)) +
  geom_violin(width=0.8,aes(x=group, y=BC,color=group),size=0.8, inherit.aes = FALSE ) +
  geom_boxplot(width=0.2,color=c("#6baed6","#05339C","#FE7743"), size=0.8,alpha=1) +
  scale_color_manual(values = c("#6baed6","#05339C","#FE7743")) +
  stat_pvalue_manual(Euk_BC_wilcoxp, label = "{p.adj.signif}",size = 4) +
  theme_classic() +
  theme(
    legend.position="none",
    axis.text.x=element_text(size=10,color="black",hjust=1,angle = 30),
    axis.title.y =element_text(size=10,color="black",hjust=0.5)
    #plot.title = element_text(size=15)
  ) +xlab("") ;Euk_BC_plot

ggsave(plot = Euk_BC_plot ,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/figures1022/Euk_BC_plot.pdf",
       w=4,
       h=5)

ggsave(plot = Euk_BC_plot ,
       filename = "E:/study/fdu/project/gutmicrobiota/data/001difference/Euk_beta_diversity.pdf",
       w=4,
       h=5)

ggsave(plot = Euk_BC_plot ,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/Euk_beta_diversity.pdf",
       w=4,
       h=5)

###--------{01.02.03 beta virus}--------
virus_base_bray <- data.frame( BC= as.vector(as.numeric(virus_bray[[1]])),
                               group = "baseline")

virus_fo_bray <- data.frame( BC= as.vector(as.numeric(virus_bray[[2]])),
                             group = "followup")

virus_paired_bray <- data.frame( BC= as.vector(as.numeric(virus_bray[[3]])),
                                 group = "paired")

virus_paired_BC <- as.matrix(virus_bray[[3]])

virus_direct_paired <- virus %>%
  as.data.frame() %>% 
  rownames_to_column(var = "samples") %>% 
  left_join(.,total_reflection[,c("final_MRID","pureID")],by=c("samples"="final_MRID")) %>%
  dplyr::select(c("samples","pureID")) %>%
  filter(samples %in% final_pairedid) %>% 
  group_by(pureID) %>%
  mutate(sample_num = paste0("sample", row_number())) %>%
  ungroup() %>%
  pivot_wider(
    id_cols = pureID,
    names_from = sample_num,
    values_from = samples
  ) %>% 
  filter(!is.na(pureID) & !is.na(sample1) & !is.na(sample2))

virus_direct_paired$distance <- virus_paired_BC[as.matrix(virus_direct_paired[,c(2,3)])]


virus_paired_bray <- data.frame( BC= as.vector(virus_direct_paired$distance),
                               group = "paired")


virus_BC <- bind_rows(virus_base_bray,virus_fo_bray,virus_paired_bray)


stat.test <- virus_BC %>% 
  wilcox_test(BC~group)
stat.test <- stat.test %>% add_y_position()
stat.test <- stat.test[c(1,3,2),]

wilcoxp <- stat.test 
virus_BC_wilcoxp <- wilcoxp

library(ggpubr)
library(ggplot2)
library(hrbrthemes)
library(ggtech)
virus_BC_plot <- ggplot(virus_BC,aes(x=group, y=BC)) +
  geom_violin(width=0.8,aes(x=group, y=BC,color=group),size=0.8, inherit.aes = FALSE ) +
  geom_boxplot(width=0.2,color=c("#6baed6","#05339C","#FE7743"), size=0.8,alpha=1) +
  scale_color_manual(values = c("#6baed6","#05339C","#FE7743")) +
  stat_pvalue_manual(virus_BC_wilcoxp, label = "{p.adj.signif}",size = 4) +
  theme_classic() +
  theme(
    legend.position="none",
    axis.text.x=element_text(size=10,color="black",hjust=1,angle = 30),
    axis.title.y =element_text(size=10,color="black",hjust=0.5)
    #plot.title = element_text(size=15)
  ) +xlab("") ;virus_BC_plot 

ggsave(plot = virus_BC_plot,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/figures1022/virus_BC_plot.pdf",
       w=4,
       h=5)

ggsave(plot = virus_BC_plot,
       filename = "E:/study/fdu/project/gutmicrobiota/data/001difference/virus_beta_diversity.pdf",
       w=4,
       h=5)

ggsave(plot = virus_BC_plot,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/virus_beta_diversity.pdf",
       w=4,
       h=5)

###--------{01.02.04 bac+euk+virus beta total}--------

GM_BC_wilcoxp_total <- bind_rows(bac_BC_wilcoxp,
                                     Euk_BC_wilcoxp,
                                     virus_BC_wilcoxp)



GM_BC_total <- bind_rows(bac_BC,Euk_BC,virus_BC)

GM_BC_total$group <- factor(GM_BC_total$group ,
                            levels = c("baseline\n(bacteria)",
                                       "followup\n(bacteria)",
                                       "paired\n(bacteria)",
                                       "baseline\n(fungi)",
                                       "followup\n(fungi)",
                                       "paired\n(fungi)",
                                       "baseline\n(virus)",
                                       "followup\n(virus)",
                                       "paired\n(virus)"))

library(gghalves)
final_GM_BC <- ggplot(GM_BC_total,aes(x=group, y=BC)) +
  geom_half_violin(side = "r",width=0.2,
                   aes(x=group, y=BC,fill=group,color=group),size=1)+
  geom_half_point(side = "l",size=0.05,width=0.05,
                  aes(x=group, y=BC,fill=group,color=group))+
  geom_half_boxplot(side = "r",size=0.5,width=0.1,
                    aes(x=group, y=BC,fill=group),
                    center = F, errorbar.draw = FALSE,outlier.color = NA)+
  scale_color_manual(values = c("#7AC6D2","#3D90D7","#BF3131",
                                "#7AC6D2","#3D90D7","#BF3131",
                                "#7AC6D2","#3D90D7","#BF3131"))+
  scale_fill_manual(values = c("#7AC6D2","#3D90D7","#BF3131",
                               "#7AC6D2","#3D90D7","#BF3131",
                               "#7AC6D2","#3D90D7","#BF3131"))+
  stat_pvalue_manual(GM_BC_wilcoxp_total, label = "{p.adj.signif}",size = 4) +
  theme_classic()+
  theme(
    legend.position="none",
    axis.text.x=element_text(size=10,color="black",hjust=0.5,angle = 0),
    axis.title.y =element_text(size=10,color="black",hjust=0.5)
    #plot.title = element_text(size=15)
  ) +xlab("") 

#ggsave(plot = final_GM_BC ,
#       filename = "E:/study/fdu/project/gutmicrobiota/data/001difference/final_GM_BC_total.pdf",
#       w= 8,
#       h= 4)

#ggsave(plot = final_GM_BC ,
#       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/final_GM_BC_total.pdf",
#       w= 8,
#       h= 4)



final_GM_bac_BC <- ggplot(bac_BC,aes(x=group, y=BC)) +
  geom_half_violin(side = "r",width=0.2,
                   aes(x=group, y=BC,fill=group,color=group),size=1)+
  geom_half_point(side = "l",size=0.1,width=0.05,
                  aes(x=group, y=BC,fill=group,color=group))+
  geom_half_boxplot(side = "r",size=0.5,width=0.1,
                    aes(x=group, y=BC,fill=group),
                    center = F, errorbar.draw = FALSE,outlier.color = NA)+
  scale_color_manual(values = c("#7AC6D2","#3D90D7","#BF3131",
                                "#7AC6D2","#3D90D7","#BF3131",
                                "#7AC6D2","#3D90D7","#BF3131"))+
  scale_fill_manual(values = c("#7AC6D2","#3D90D7","#BF3131",
                               "#7AC6D2","#3D90D7","#BF3131",
                               "#7AC6D2","#3D90D7","#BF3131"))+
  stat_pvalue_manual(bac_BC_wilcoxp, label = "{p.adj.signif}",size = 4) +
  theme_classic()+
  theme(
    legend.position="none",
    axis.text.x=element_text(size=10,color="black",hjust=0.5,angle = 0),
    axis.title.y =element_text(size=10,color="black",hjust=0.5)
    #plot.title = element_text(size=15)
  ) +xlab("") ;final_GM_bac_BC


final_GM_euk_BC <- ggplot(Euk_BC,aes(x=group, y=BC)) +
  geom_half_violin(side = "r",width=0.3,
                   aes(x=group, y=BC,fill=group,color=group),size=1)+
  geom_half_point(side = "l",size=0.1,width=0.05,
                  aes(x=group, y=BC,fill=group,color=group))+
  geom_half_boxplot(side = "r",size=0.5,width=0.1,
                    aes(x=group, y=BC,fill=group),
                    center = F, errorbar.draw = FALSE,outlier.color = NA)+
  scale_color_manual(values = c("#7AC6D2","#3D90D7","#BF3131",
                                "#7AC6D2","#3D90D7","#BF3131",
                                "#7AC6D2","#3D90D7","#BF3131"))+
  scale_fill_manual(values = c("#7AC6D2","#3D90D7","#BF3131",
                               "#7AC6D2","#3D90D7","#BF3131",
                               "#7AC6D2","#3D90D7","#BF3131"))+
  stat_pvalue_manual(Euk_BC_wilcoxp, label = "{p.adj.signif}",size = 4) +
  theme_classic()+
  theme(
    legend.position="none",
    axis.text.x=element_text(size=10,color="black",hjust=0.5,angle = 0),
    axis.title.y =element_text(size=10,color="black",hjust=0.5)
    #plot.title = element_text(size=15)
  ) +xlab("") ;final_GM_euk_BC


final_GM_virus_BC <- ggplot(virus_BC,aes(x=group, y=BC)) +
  geom_half_violin(side = "r",width=0.3,
                   aes(x=group, y=BC,fill=group,color=group),size=1)+
  geom_half_point(side = "l",size=0.1,width=0.05,
                  aes(x=group, y=BC,fill=group,color=group))+
  geom_half_boxplot(side = "r",size=0.5,width=0.1,
                    aes(x=group, y=BC,fill=group),
                    center = F, errorbar.draw = FALSE,outlier.color = NA)+
  scale_color_manual(values = c("#7AC6D2","#3D90D7","#BF3131",
                                "#7AC6D2","#3D90D7","#BF3131",
                                "#7AC6D2","#3D90D7","#BF3131"))+
  scale_fill_manual(values = c("#7AC6D2","#3D90D7","#BF3131",
                               "#7AC6D2","#3D90D7","#BF3131",
                               "#7AC6D2","#3D90D7","#BF3131"))+
  stat_pvalue_manual(virus_BC_wilcoxp, label = "{p.adj.signif}",size = 4) +
  theme_classic()+
  theme(
    legend.position="none",
    axis.text.x=element_text(size=10,color="black",hjust=0.5,angle = 0),
    axis.title.y =element_text(size=10,color="black",hjust=0.5)
    #plot.title = element_text(size=15)
  ) +xlab("") ;final_GM_virus_BC 



final_GM_BC_total <- ggarrange(final_GM_bac_BC,final_GM_euk_BC,final_GM_virus_BC ,
                                      ncol = 3,nrow = 1)


library(extrafont)
ggsave(plot = final_GM_BC_total,
       filename = "E:/study/fdu/project/gutmicrobiota/data/001difference/final_GM_BC_total.pdf",
       w= 8,
       h= 4)

ggsave(plot = final_GM_BC_total,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/final_GM_BC_total.pdf",
       w= 8,
       h= 4)

final_GM_BC_clean <- ggarrange(bac_BC_plot,Euk_BC_plot,virus_BC_plot,
                               ncol = 3,nrow = 1)

ggsave(plot = final_GM_BC_clean,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/figures1022/final_GM_BC_clean.pdf",
       w= 7,
       h= 3)

ggsave(plot = final_GM_BC_clean,
       filename = "E:/study/fdu/project/gutmicrobiota/data/001difference/final_GM_BC_clean.pdf",
       w= 7,
       h= 3)

ggsave(plot = final_GM_BC_clean,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/final_GM_BC_clean.pdf",
       w= 7,
       h= 3)



save.image("E:/study/fdu/project/gutmicrobiota/total_code/01difference/001difference_final_GM_alpha_diversity.Rdata")
save.image("E:/study/fdu/project/gutmicrobiota/data/001difference/001difference_final_GM_alpha_diversity.Rdata")


###--------{01.02.04 alpha beta correlation}--------
####bac
tmp_bac_alpha_diversity <- bac_alpha_diversity %>% rownames_to_column(var = "samples")

bac_alpha_beta <- left_join(bac_direct_paired,tmp_bac_alpha_diversity,by=c("sample1"="samples") )

bac_alpha_beta_cor <- cor.test(bac_alpha_beta$Shannon, bac_alpha_beta$distance,method = "spearman")

# r= -0.3107963 ; p = 3.743e-10
# 绘制图形
plot_base_bac_alpha_beta <- ggplot(bac_alpha_beta, aes(x = Shannon, y = distance)) +
  geom_point(shape = 21, color = "#FE7743", fill = "white", size = 3, 
             stroke = 0.8,alpha = 1) +  # 圆心白色
  geom_smooth(method = "lm", se = TRUE, color = "#05339C", fill = "#D4EBF8") +  # 线性趋势线（带置信区间）
  labs(title = "Bacteria",
       x = "Baseline Shannon index",
       y = "BC distance between paired samples") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.09))) + # 给上方留空间
  annotate(
    "text", x = min(bac_alpha_beta$Shannon), y = max(bac_alpha_beta$distance), 
    label = paste0("R = ", round(bac_alpha_beta_cor$estimate, 2), "\nP = ", format.pval(bac_alpha_beta_cor$p.value, digits = 2)),
    hjust = 0, vjust = 1, color = "black", size = 3
  ) +
  theme_classic()+
  theme(
    plot.title = element_text(size=20,hjust=0.5)
  )   ;plot_base_bac_alpha_beta


ggsave(plot = plot_base_bac_alpha_beta,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/figures1022/plot_base_bac_alpha_beta.pdf",
       w= 3,
       h= 3)

ggsave(plot = plot_base_bac_alpha_beta,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/bac_base_alpha_beta.pdf",
       w= 3,
       h= 3)

####euk
tmp_euk_alpha_diversity <- euk_alpha_diversity %>% rownames_to_column(var = "samples")

euk_alpha_beta <- left_join(Euk_direct_paired,tmp_euk_alpha_diversity,by=c("sample1"="samples") )

euk_alpha_beta_cor <- cor.test(euk_alpha_beta$Shannon, euk_alpha_beta$distance,method = "spearman")


# 绘制图形
plot_base_euk_alpha_beta <-  ggplot(euk_alpha_beta, aes(x = Shannon, y = distance)) +
  geom_point(shape = 21, color = "#FE7743", fill = "white", size = 3, 
             stroke = 0.8,alpha = 1) +  # 圆心白色
  geom_smooth(method = "lm", se = TRUE, color = "#05339C", fill = "#D4EBF8")+  # 线性趋势线（带置信区间）
  labs(title = "Fungi",
       x = "Baseline Shannon index",
       y = "BC distance between paired samples") +  scale_y_continuous(expand = expansion(mult = c(0.05, 0.09))) + # 给上方留空间
  annotate(
    "text", x = min(bac_alpha_beta$Shannon), y = max(bac_alpha_beta$distance), 
    label = paste0("R = ", round(euk_alpha_beta_cor$estimate, 2), "\nP = ", format.pval(euk_alpha_beta_cor$p.value, digits = 2)),
    hjust = 0, vjust = 1, color = "black", size = 3
  ) +
  theme_classic()+
  theme(
    plot.title = element_text(size=20,hjust=0.5)
  )   ;plot_base_euk_alpha_beta


ggsave(plot = plot_base_euk_alpha_beta,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/figures1022/plot_base_euk_alpha_beta.pdf",
       w= 3,
       h= 3)

ggsave(plot = plot_base_euk_alpha_beta,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/euk_base_alpha_beta.pdf",
       w= 3,
       h= 3)

####virus
tmp_virus_alpha_diversity <- virus_alpha_diversity %>% rownames_to_column(var = "samples")

virus_alpha_beta <- left_join(virus_direct_paired,tmp_virus_alpha_diversity,by=c("sample1"="samples") )

virus_alpha_beta_cor <- cor.test(virus_alpha_beta$Shannon, virus_alpha_beta$distance,method = "spearman")
#0.5350343  p-value < 2.2e-16

# 绘制图形
plot_base_virus_alpha_beta <- ggplot(virus_alpha_beta, aes(x = Shannon, y = distance)) +
  geom_point(shape = 21, color = "#FE7743", fill = "white", size = 3, 
             stroke = 0.8,alpha = 1) +  # 圆心白色
  geom_smooth(method = "lm", se = TRUE, color = "#05339C", fill = "#D4EBF8")+ # 线性趋势线（带置信区间）
  labs(title = "Virus",
       x = "Baseline Shannon index",
       y = "BC distance between paired samples") +
  annotate(
    "text", x = min(bac_alpha_beta$Shannon), y = max(bac_alpha_beta$distance), 
    label = paste0("R = ", round(virus_alpha_beta_cor$estimate, 2), "\nP = ", format.pval(virus_alpha_beta_cor$p.value, digits = 2)),
    hjust = 0, vjust = 1, color = "black", size = 3
  ) +
  theme_classic()+
  theme(
    plot.title = element_text(size=20,hjust=0.5)
  )   ;plot_base_virus_alpha_beta 

ggsave(plot = plot_base_virus_alpha_beta,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/figures1022/plot_base_virus_alpha_beta.pdf",
       w= 3,
       h= 3)

ggsave(plot = plot_base_virus_alpha_beta,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/virus_base_alpha_beta.pdf",
       w= 3,
       h= 3)

final_base_GM_alpha_beta <- ggarrange(plot_base_bac_alpha_beta,
                               plot_base_euk_alpha_beta,
                               plot_base_virus_alpha_beta ,
                               ncol = 3,nrow = 1)
final_base_GM_alpha_beta
library(extrafont)

ggsave(plot = final_base_GM_alpha_beta,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/figures1022/final_base_GM_alpha_beta.pdf",
       w= 8,
       h= 3)

ggsave(plot = final_base_GM_alpha_beta,
       filename = "E:/study/fdu/project/gutmicrobiota/data/001difference/final_base_GM_alpha_beta.pdf",
       w= 8,
       h= 3)

ggsave(plot = final_base_GM_alpha_beta,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/final_base_GM_alpha_beta.pdf",
       w= 8,
       h= 3)


save.image("E:/study/fdu/project/gutmicrobiota/total_code/01difference/001difference_final_GM_alpha_diversity.Rdata")
save.image("E:/study/fdu/project/gutmicrobiota/data/001difference/001difference_final_GM_alpha_diversity.Rdata")



###--------{01.02.04 bac_fungi_virus_all_functions paired samples beta correlation}--------
rm(list=ls())
load("E:/study/fdu/project/gutmicrobiota/total_code/01difference/001difference_final_GM_alpha_diversity.Rdata")
TSSpreprocess <- function(input, cols) {
  # 参数检查
  if (!all(cols %in% colnames(input))) {
    stop("指定的列不全存在于数据框中！")
  }
  
  # 提取样本列并转置为矩阵格式
  sample_matrix <- as.matrix(input[, cols])
  
  # 计算每个样本（列）的总和
  col_totals <- colSums(sample_matrix)
  
  # 执行TSS标准化：每个样本值除以该样本总和
  normalized <- t(t(sample_matrix) / col_totals)
  
  # 回写标准化数据
  input[, cols] <- normalized
  return(input)
}

bac_hmm <- openxlsx::read.xlsx("E:/study/fdu/project/gutmicrobiota/data/clean_taxa/clean_functional_profiles.xlsx",sheet = 1,check.names = F)
bac_dbcan2 <- openxlsx::read.xlsx("E:/study/fdu/project/gutmicrobiota/data/clean_taxa/clean_functional_profiles.xlsx",sheet = 2,check.names = F)
bac_merops <- openxlsx::read.xlsx("E:/study/fdu/project/gutmicrobiota/data/clean_taxa/clean_functional_profiles.xlsx",sheet = 3,check.names = F)
euk_ko <- read.csv("E:/study/fdu/project/gutmicrobiota/data/clean_taxa/final_fungi_KEGG.csv",check.names = F)
virus_ko <- read.csv("E:/study/fdu/project/gutmicrobiota/data/clean_taxa/virus_KO_wide.csv",check.names = F)
mergares_RPKG <- read.csv("E:/study/fdu/project/gutmicrobiota/data/clean_taxa/total_mergares_RPKG.csv")

bac_hmm <- TSSpreprocess(bac_hmm,names(bac_hmm)[2:1285])
bac_dbcan2 <- TSSpreprocess(bac_dbcan2,names(bac_dbcan2)[2:1285])
bac_merops <- TSSpreprocess(bac_merops,names(bac_merops)[2:1285])
euk_ko <- TSSpreprocess(euk_ko,names(euk_ko)[3:1232])

rownames(virus_ko) <- virus_ko[,1]
virus_ko <- virus_ko[,-1]
virus_ko <- t(virus_ko) %>% as.data.frame() %>% 
  rownames_to_column(var="ID")
virus_ko[is.na(virus_ko)] <- 0
virus_ko <- TSSpreprocess(virus_ko,names(virus_ko)[2:1219])

mergares_RPKG <- TSSpreprocess(mergares_RPKG,names(mergares_RPKG)[6:1290])

colnames(bac_hmm)[2:1285] <- total_reflection$final_MRID[match(colnames(bac_hmm)[2:1285], total_reflection$rawid)]
colnames(bac_dbcan2)[2:1285] <- total_reflection$final_MRID[match(colnames(bac_dbcan2)[2:1285], total_reflection$rawid)]
colnames(bac_merops)[2:1285] <- total_reflection$final_MRID[match(colnames(bac_merops)[2:1285], total_reflection$rawid)]

colnames(euk_ko) <- make.names(colnames(euk_ko))
colnames(euk_ko)[3:1232] <- total_reflection$final_MRID[match(colnames(euk_ko)[3:1232], total_reflection$rawid)]

colnames(virus_ko) <- make.names(colnames(virus_ko))
colnames(virus_ko)[2:1219] <- total_reflection$final_MRID[match(colnames(virus_ko)[2:1219], total_reflection$rawid)]

colnames(mergares_RPKG) <- make.names(colnames(mergares_RPKG))
colnames(mergares_RPKG)[6:1290] <- total_reflection$final_MRID[match(colnames(mergares_RPKG)[6:1290], total_reflection$rawid)]


bac_species <- t(bac_species) %>% as.data.frame() %>% 
  rownames_to_column(var="ID") 
Euk_species <- t(Euk_species) %>% as.data.frame() %>% 
  rownames_to_column(var="ID") 
virus <- t(virus) %>% as.data.frame() %>% 
  rownames_to_column(var="ID") 

bac_hmm <- bac_hmm[, !is.na(colnames(bac_hmm))]
bac_dbcan2 <- bac_dbcan2[, !is.na(colnames(bac_dbcan2))]
bac_merops <- bac_merops[, !is.na(colnames(bac_merops))]
euk_ko <- euk_ko[, !is.na(colnames(euk_ko))]
virus_ko <- virus_ko[, !is.na(colnames(virus_ko))]
mergares_RPKG <- mergares_RPKG[, !is.na(colnames(mergares_RPKG))]

write.csv(bac_species,"E:/study/fdu/project/gutmicrobiota/total_code/00normalized_data/bac_species.csv",row.names = F)
write.csv(Euk_species,"E:/study/fdu/project/gutmicrobiota/total_code/00normalized_data/Euk_species.csv",row.names = F)
write.csv(virus,"E:/study/fdu/project/gutmicrobiota/total_code/00normalized_data/virus.csv",row.names = F)
write.csv(bac_hmm,"E:/study/fdu/project/gutmicrobiota/total_code/00normalized_data/bac_hmm.csv",row.names = F)
write.csv(bac_dbcan2,"E:/study/fdu/project/gutmicrobiota/total_code/00normalized_data/bac_dbcan2.csv",row.names = F)
write.csv(bac_merops,"E:/study/fdu/project/gutmicrobiota/total_code/00normalized_data/bac_merops.csv",row.names = F)
write.csv(euk_ko,"E:/study/fdu/project/gutmicrobiota/total_code/00normalized_data/euk_ko.csv",row.names = F)
write.csv(virus_ko,"E:/study/fdu/project/gutmicrobiota/total_code/00normalized_data/virus_ko.csv",row.names = F)
write.csv(mergares_RPKG,"E:/study/fdu/project/gutmicrobiota/total_code/00normalized_data/mergares_RPKG.csv",row.names = F)



rownames(bac_hmm) <- bac_hmm[,1]
bac_hmm <- bac_hmm[,-1]

rownames(bac_dbcan2) <- bac_dbcan2[,1]
bac_dbcan2 <- bac_dbcan2[,-1]

rownames(bac_merops) <- bac_merops[,1]
bac_merops <- bac_merops[,-1]

rownames(euk_ko) <- euk_ko[,1]
euk_ko <- euk_ko[,-c(1,2)]

rownames(virus_ko) <- virus_ko[,1]
virus_ko <- virus_ko[,-1]

rownames(mergares_RPKG) <- mergares_RPKG[,1]
mergares_RPKG <- mergares_RPKG[,-c(1:5)]


#bac_bray <- bray_beta_diversity(bac_species,total_reflection)
#Euk_bray <- bray_beta_diversity(Euk_species,total_reflection)
#virus_bray <- bray_beta_diversity(virus,total_reflection)
get_beta_diversity <- function(x,total_reflection,method = "bray") {
  message("method = 'bray' for taxonomic features; 'canberra' for gene/kegg  ")
  library(vegan)
  x <- as.data.frame(x)
  x$rawid <- rownames(x)
  x$rawid <-sub("^X", "", x$rawid)
  
  base_taxa <- x %>% filter(rawid %in% final_baseid) %>% 
    dplyr::select(-rawid)
  
  base_beta_diversity <- vegdist(base_taxa, method = method)
  
  followup_taxa <- x %>% filter(rawid %in% final_foid ) %>% 
    dplyr::select(-rawid)
  followup_beta_diversity <- vegdist(followup_taxa, method = method)
  
  paired_taxa <-  x %>% filter(rawid %in% final_pairedid) %>% 
    dplyr::select(-rawid)
  paired_beta_diversity <- vegdist(paired_taxa, method = method)
  
  result <- list(base_beta_diversity,followup_beta_diversity,paired_beta_diversity)
  return(result)
}

bac_hmm_BC <- get_beta_diversity(t(bac_hmm),total_reflection,method = "bray")
bac_dbcan2_BC <- get_beta_diversity(t(bac_dbcan2),total_reflection,method = "bray")
bac_merops_BC <- get_beta_diversity(t(bac_merops),total_reflection,method = "bray")
euk_ko_BC <- get_beta_diversity(t(euk_ko),total_reflection,method = "bray")
virus_ko_BC <- get_beta_diversity(t(virus_ko),total_reflection,method = "bray")
mergares_RPKG_BC <- get_beta_diversity(t(mergares_RPKG),total_reflection,method = "bray")


get_paired_distance <- function(data,beta,total_reflection){
  tmp_paired_beta <- as.matrix(beta[[3]])
  tmp_direct_paired <- data %>%
    t() %>% 
    as.data.frame() %>% 
    rownames_to_column(var = "samples") %>% 
    left_join(.,total_reflection[,c("final_MRID","pureID")],by=c("samples"="final_MRID")) %>%
    dplyr::select(c("samples","pureID")) %>%
    filter(samples %in% final_pairedid) %>% 
    group_by(pureID) %>%
    mutate(sample_num = paste0("sample", row_number())) %>%
    ungroup() %>%
    pivot_wider(
      id_cols = pureID,
      names_from = sample_num,
      values_from = samples
    ) %>% 
    filter(!is.na(pureID) & !is.na(sample1) & !is.na(sample2))
  
  tmp_direct_paired$distance <- tmp_paired_beta[as.matrix(tmp_direct_paired[,c(2,3)])]
  return(tmp_direct_paired)
  }


bac_hmm_direct_paired <- get_paired_distance(bac_hmm,bac_hmm_BC,total_reflection)
bac_dbcan2_direct_paired <- get_paired_distance(bac_dbcan2,bac_dbcan2_BC,total_reflection)
bac_merops_direct_paired <- get_paired_distance(bac_merops,bac_merops_BC,total_reflection)
euk_ko_direct_paired <- get_paired_distance(euk_ko,euk_ko_BC,total_reflection)
virus_ko_direct_paired <- get_paired_distance(virus_ko,virus_ko_BC,total_reflection)
mergares_RPKG_direct_paired <- get_paired_distance(mergares_RPKG,mergares_RPKG_BC,total_reflection)

bac_direct_paired
Euk_direct_paired
virus_direct_paired

bac_alpha_diversity
euk_alpha_diversity
virus_alpha_diversity


base_alpha_beta_diversity_total_input <- bac_direct_paired %>% 
  rename("bac_BC"="distance") %>% 
  left_join(.,Euk_direct_paired[,c(2,4)],by=c("sample1"="sample1")) %>% 
  rename("fungi_BC"="distance") %>%  
  left_join(.,virus_direct_paired[,c(2,4)],by=c("sample1"="sample1")) %>% 
  rename("virus_BC"="distance") %>% 
  left_join(.,bac_hmm_direct_paired[,c(2,4)],by=c("sample1"="sample1")) %>% 
  rename("bac_hmm_BC"="distance") %>% 
  left_join(.,bac_dbcan2_direct_paired[,c(2,4)],by=c("sample1"="sample1")) %>% 
  rename("bac_dbcan2_BC"="distance") %>% 
  left_join(.,bac_merops_direct_paired[,c(2,4)],by=c("sample1"="sample1")) %>% 
  rename("bac_merops_BC"="distance") %>% 
  left_join(.,euk_ko_direct_paired[,c(2,4)],by=c("sample1"="sample1")) %>% 
  rename("funji_ko_BC"="distance") %>% 
  left_join(.,virus_ko_direct_paired[,c(2,4)],by=c("sample1"="sample1")) %>% 
  rename("virus_ko_BC"="distance") %>% 
  left_join(.,mergares_RPKG_direct_paired[,c(2,4)],by=c("sample1"="sample1")) %>% 
  rename("mergares_BC"="distance") %>% 
  mutate(baseid = ifelse(sample1 %in% final_baseid,sample1,
                         ifelse(sample2 %in% final_baseid,sample2,NA))) %>% 
  left_join(.,bac_alpha_diversity %>% rownames_to_column(var = "ID"),
            by=c("baseid"="ID")) %>% 
  rename("bac_Shannon"="Shannon",
         "bac_Simpson"="Simpson",
         "bac_species_richness"="species_richness",
         "bac_Pielou_evenness"="Pielou_evenness") %>% 
  left_join(.,euk_alpha_diversity %>% rownames_to_column(var = "ID"),
            by=c("baseid"="ID")) %>% 
  rename("fungi_Shannon"="Shannon",
         "fungi_Simpson"="Simpson",
         "fungi_species_richness"="species_richness",
         "fungi_Pielou_evenness"="Pielou_evenness") %>% 
  left_join(.,virus_alpha_diversity %>% rownames_to_column(var = "ID"),
            by=c("baseid"="ID")) %>% 
  rename("virus_Shannon"="Shannon",
         "virus_Simpson"="Simpson",
         "virus_species_richness"="species_richness",
         "virus_Pielou_evenness"="Pielou_evenness")

source("E:/study/self-improvement/program/Rfunctions_code/simple_correlation.R")
base_alpha_beta_diversity_total_input <- base_alpha_beta_diversity_total_input[,c(13,1:3,4:12,
                                                                                  14:25)]

base_alpha_beta_diversity_total_input[,c(5:25)] <- apply(base_alpha_beta_diversity_total_input[,c(5:25)],2,as.numeric)

base_alpha_beta_diversity_total_output1 <- correlation(as.matrix(base_alpha_beta_diversity_total_input[,c(5:25)]),
                                                      type="spearman") %>% 
  filter( ( row %in% names(base_alpha_beta_diversity_total_input)[5:13] & column %in% names(base_alpha_beta_diversity_total_input)[14:25]  )    ) %>% 
  mutate(fdr=p.adjust(p,method="fdr"))

base_alpha_beta_diversity_total_output1 <- base_alpha_beta_diversity_total_output1 %>% 
  mutate(sig = case_when(
    fdr <0.0001 ~ "***",
    fdr<0.001 ~ "**",
    fdr < 0.05 ~ "*",
    fdr > 0.05 | fdr == 0.05 ~ ""
  ))

base_alpha_beta_diversity_total_plt1 <- ggplot(data = base_alpha_beta_diversity_total_output1, aes(row, column))+
  geom_tile(aes(fill = cor))+
  scale_fill_gradient2(midpoint = 0,
                       low = '#273F4F',
                       mid="white",
                       high = '#FE7743',
                       name = 'Coeffcient')+
  #   geom_text(aes(label=stars, color=value), size=8) + scale_colour_gradient(low="grey30", high="white", guide="none") +
  geom_text(aes(label=sig), color="black", size=3) + 
  scale_y_discrete(position = "left")+
  #scale_x_discrete(limits = c("M11","M10","M9","M8","M7","M6","M5","M4","M3","M2","M1"))+
  labs(y=NULL, x=NULL, fill="estimate") + 
  ggtitle("Association between alpha- and beta-diversity indices")+
  theme_minimal()  + 
  theme(axis.text.x=element_text(angle = 30, hjust = 1,size = 10),
        axis.text.y=element_text(angle = 0, hjust = 0.5,size = 8)) ;base_alpha_beta_diversity_total_plt1





base_alpha_beta_diversity_total_output2 <- correlation(as.matrix(base_alpha_beta_diversity_total_input[,c(5:25)]),
                                                       type="spearman") %>% 
  filter( ( row %in% names(base_alpha_beta_diversity_total_input)[5:13] & column %in% names(base_alpha_beta_diversity_total_input)[5:13]  )    ) %>% 
  mutate(fdr=p.adjust(p,method="fdr")) %>% 
  mutate(sig = case_when(
    fdr <0.0001 ~ "***",
    fdr<0.001 ~ "**",
    fdr < 0.05 ~ "*",
    fdr > 0.05 | fdr == 0.05 ~ ""
  ))

base_alpha_beta_diversity_total_output2$row <- factor(base_alpha_beta_diversity_total_output2$row,
                                                      levels = c("bac_BC","fungi_BC","virus_BC",
                                                                 "bac_hmm_BC","bac_dbcan2_BC","bac_merops_BC",
                                                                 "funji_ko_BC","virus_ko_BC"))
 

base_alpha_beta_diversity_total_output2$column <- factor(base_alpha_beta_diversity_total_output2$column,
                                                      levels = rev(c("fungi_BC","virus_BC",
                                                                 "bac_hmm_BC","bac_dbcan2_BC","bac_merops_BC",
                                                                 "funji_ko_BC","virus_ko_BC","mergares_BC")))
 
base_alpha_beta_diversity_total_plt2 <- ggplot(data = base_alpha_beta_diversity_total_output2, aes(row, column))+
  geom_tile(aes(fill = cor))+
  scale_fill_gradient2(midpoint = 0,
                       low = '#273F4F',
                       mid="white",
                       high = '#FE7743',
                       name = 'Coeffcient')+
  #   geom_text(aes(label=stars, color=value), size=8) + scale_colour_gradient(low="grey30", high="white", guide="none") +
  geom_text(aes(label=sig), color="black", size=3) + 
  scale_y_discrete(position = "left")+
  #scale_x_discrete(limits = c("M11","M10","M9","M8","M7","M6","M5","M4","M3","M2","M1"))+
  labs(y=NULL, x=NULL, fill="estimate") + 
  ggtitle("")+
  theme_minimal()  + 
  theme(panel.grid.major=element_blank(),
        axis.text.x=element_text(angle = 30, hjust = 1,size = 10),
        axis.text.y=element_text(angle = 0, hjust = 0.5,size = 8)) ; base_alpha_beta_diversity_total_plt2



base_alpha_beta_diversity_total_output3 <- correlation(as.matrix(base_alpha_beta_diversity_total_input[,c(5:25)]),
                                                       type="spearman") %>% 
  filter( ( row %in% names(base_alpha_beta_diversity_total_input)[14:25] & column %in% names(base_alpha_beta_diversity_total_input)[14:25]  )    ) %>% 
  mutate(fdr=p.adjust(p,method="fdr")) %>% 
  mutate(sig = case_when(
    fdr <0.0001 ~ "***",
    fdr<0.001 ~ "**",
    fdr < 0.05 ~ "*",
    fdr > 0.05 | fdr == 0.05 ~ ""
  ))


base_alpha_beta_diversity_total_output3$row <- factor(base_alpha_beta_diversity_total_output3$row,
                                                      levels = c("virus_species_richness","virus_Simpson","virus_Shannon",
                                                                 "fungi_Pielou_evenness","fungi_species_richness","fungi_Simpson","fungi_Shannon",
                                                                 "bac_Pielou_evenness","bac_species_richness","bac_Simpson","bac_Shannon"))


base_alpha_beta_diversity_total_output3$column <- factor(base_alpha_beta_diversity_total_output3$column,
                                                         levels = c("virus_Pielou_evenness","virus_species_richness","virus_Simpson","virus_Shannon",
                                                                        "fungi_Pielou_evenness","fungi_species_richness","fungi_Simpson","fungi_Shannon",
                                                                        "bac_Pielou_evenness","bac_species_richness","bac_Simpson"))

base_alpha_beta_diversity_total_plt3 <- ggplot(data = base_alpha_beta_diversity_total_output3, aes(row, column))+
  geom_tile(aes(fill = cor))+
  scale_fill_gradient2(midpoint = 0,
                       low = '#273F4F',
                       mid="white",
                       high = '#FE7743',
                       name = 'Coeffcient')+
  #   geom_text(aes(label=stars, color=value), size=8) + scale_colour_gradient(low="grey30", high="white", guide="none") +
  geom_text(aes(label=sig), color="black", size=3) + 
  scale_y_discrete(position = "right")+
  #scale_x_discrete(limits = c("M11","M10","M9","M8","M7","M6","M5","M4","M3","M2","M1"))+
  labs(y=NULL, x=NULL, fill="estimate") + 
  ggtitle("")+
  theme_minimal()  + 
  theme(panel.grid.major=element_blank(),
        axis.text.x=element_text(angle = 30, hjust = 1,size = 10),
        axis.text.y=element_text(angle = 0, hjust = 0.5,size = 8)) ; base_alpha_beta_diversity_total_plt3

library(ggpubr)
final_GM_alpha_beta_total_plt <- ggarrange(base_alpha_beta_diversity_total_plt2,base_alpha_beta_diversity_total_plt3,
          ncol = 2,nrow = 1,common.legend = T)

ggsave(plot = final_GM_alpha_beta_total_plt,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/final_GM_alpha_beta_total_plt.pdf",
       w=7,
       h=3)

ggsave(plot = base_alpha_beta_diversity_total_plt1,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/final_base_alpha_beta_diversity_plt1.pdf",
       w=4,
       h=3)

ggsave(plot = base_alpha_beta_diversity_total_plt2,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/final_base_alpha_beta_diversity_plt2.pdf",
       w=4,
       h=3)

ggsave(plot = base_alpha_beta_diversity_total_plt3,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/final_base_alpha_beta_diversity_plt3.pdf",
       w=5,
       h=3)




total_alpha <- bac_alpha_diversity %>% 
  rename("bac_Shannon"="Shannon",
         "bac_Simpson"="Simpson",
         "bac_species_richness"="species_richness",
         "bac_Pielou_evenness"="Pielou_evenness") %>% 
  rownames_to_column(var = "ID") %>% 
  left_join(.,euk_alpha_diversity %>% rownames_to_column(var = "ID"),
            by=c("ID"="ID")) %>% 
  rename("fungi_Shannon"="Shannon",
         "fungi_Simpson"="Simpson",
         "fungi_species_richness"="species_richness",
         "fungi_Pielou_evenness"="Pielou_evenness") %>%
  left_join(.,virus_alpha_diversity %>% rownames_to_column(var = "ID"),
            by=c("ID"="ID")) %>% 
  rename("virus_Shannon"="Shannon",
         "virus_Simpson"="Simpson",
         "virus_species_richness"="species_richness",
         "virus_Pielou_evenness"="Pielou_evenness")
  
alpha_diversity_total <- correlation(as.matrix(total_alpha[,c(2:13)]),
                                                       type="spearman") %>% 
  mutate(fdr=p.adjust(p,method="fdr")) %>% 
  mutate(sig = case_when(
    fdr <0.0001 ~ "***",
    fdr<0.001 ~ "**",
    fdr < 0.05 ~ "*",
    fdr > 0.05 | fdr == 0.05 ~ ""
  ))

alpha_diversity_total$row <- factor(alpha_diversity_total$row,
                                    levels = rev(c("bac_Shannon","bac_Simpson","bac_species_richness",
                                                   "bac_Pielou_evenness","fungi_Shannon","fungi_Simpson",
                                                   "fungi_species_richness","fungi_Pielou_evenness","virus_Shannon",
                                                   "virus_Simpson","virus_species_richness")))


alpha_diversity_total$column <- factor(alpha_diversity_total$column,
                                    levels = c("virus_Pielou_evenness","virus_species_richness","virus_Simpson",
                                               "virus_Shannon","fungi_Pielou_evenness","fungi_species_richness",
                                               "fungi_Simpson","fungi_Shannon","bac_Pielou_evenness",
                                                   "bac_species_richness","bac_Simpson"))




alpha_diversity_total_plt4 <- ggplot(data = alpha_diversity_total, aes(row, column))+
  geom_tile(aes(fill = cor))+
  scale_fill_gradient2(midpoint = 0,
                       low = '#273F4F',
                       mid="white",
                       high = '#FE7743',
                       name = 'Coeffcient')+
  #   geom_text(aes(label=stars, color=value), size=8) + scale_colour_gradient(low="grey30", high="white", guide="none") +
  geom_text(aes(label=sig), color="black", size=3) + 
  scale_y_discrete(position = "left")+
  #scale_x_discrete(limits = c("M11","M10","M9","M8","M7","M6","M5","M4","M3","M2","M1"))+
  labs(y=NULL, x=NULL, fill="estimate") + 
  ggtitle("")+
  theme_minimal()  + 
  theme(axis.text.x=element_text(angle = 30, hjust = 1,size = 10),
        axis.text.y=element_text(angle = 0, hjust = 0.5,size = 8)) ;alpha_diversity_total_plt4

ggsave(plot = alpha_diversity_total_plt4,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/final_alpha_diversity_total_plt4.pdf",
       w=5,
       h=3)

save.image("E:/study/fdu/project/gutmicrobiota/total_code/01difference/001difference_final_GM_alpha_beta_total0422.Rdata")


###----------------------{01.02.05 alpha adjusting reads }---------------------------------
rm(list=ls())
library(tidyverse)
library(maaslin3)  
library(openxlsx)
load("E:/study/fdu/project/gutmicrobiota/total_code/01difference/001difference_final_GM_alpha_beta_total0422.Rdata")
total_reads <- read.csv("E:/study/fdu/project/gutmicrobiota/data/测序reads比较/final_total_reads.csv")
load("E:/study/fdu/project/gutmicrobiota/total_code/01difference/001difference_cova.Rdata")
names(total_reads)[5] <- "reads"
final_cova <- left_join(total_cova,total_reads[,2:5],
                        by=c("MRID"="pureID","timepoint"="timepoint"))

paired_bac_alpha_diversity <- bac_alpha_diversity %>% rownames_to_column(var = "final_MRID") %>% 
  left_join(.,total_reflection[,c(1:4)],by=("final_MRID"="final_MRID")) %>%
  dplyr::select(c( "final_MRID", "pureID","timepoint","Shannon","Simpson","species_richness","Pielou_evenness")) %>%
  filter(final_MRID %in% final_pairedid) %>%
  dplyr::group_by(pureID) %>%
  filter(n() == 2,                # 要求每个样本有两次测量
         all(across(c(Shannon, Simpson, species_richness, Pielou_evenness), ~ !is.na(.x))),     # 要求两次测量的Shannon均非NA
         n_distinct(timepoint) == 2
  ) %>%ungroup()

paired_euk_alpha_diversity <- euk_alpha_diversity %>% rownames_to_column(var = "final_MRID") %>% 
  left_join(.,total_reflection[,c(1:4)],by=("final_MRID"="final_MRID")) %>%
  dplyr::select(c( "final_MRID", "pureID","timepoint","Shannon","Simpson","species_richness","Pielou_evenness")) %>%
  filter(final_MRID %in% final_pairedid) %>%
  dplyr::group_by(pureID) %>%
  filter(n() == 2,                # 要求每个样本有两次测量
         all(across(c(Shannon, Simpson, species_richness, Pielou_evenness), ~ !is.na(.x))),     # 要求两次测量的Shannon均非NA
         n_distinct(timepoint) == 2
  ) %>%ungroup()

paired_virus_alpha_diversity <- virus_alpha_diversity %>% rownames_to_column(var = "final_MRID") %>% 
  left_join(.,total_reflection[,c(1:4)],by=("final_MRID"="final_MRID")) %>%
  dplyr::select(c( "final_MRID", "pureID","timepoint","Shannon","Simpson","species_richness","Pielou_evenness")) %>%
  filter(final_MRID %in% final_pairedid) %>%
  dplyr::group_by(pureID) %>%
  filter(n() == 2,                # 要求每个样本有两次测量
         all(across(c(Shannon, Simpson, species_richness, Pielou_evenness), ~ !is.na(.x))),     # 要求两次测量的Shannon均非NA
         n_distinct(timepoint) == 2
  ) %>%ungroup()

input_list <- list(paired_bac_alpha_diversity,
                   paired_euk_alpha_diversity,
                   paired_virus_alpha_diversity)

input_str <- c("bac_alpha_diversity","euk_alpha_diversity","virus_alpha_diversity")

for (i in 1:length(input_list)){
    # 创建对应的输出目录
    output_dir <- paste0("E:/study/fdu/project/gutmicrobiota/total_code/maaslin3_alpha_diversity_timepoint","/",input_str[i])
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    tmp <- input_list[i] %>% as.data.frame()
    total_data <- left_join(tmp,final_cova,
                              by = c("pureID" = "MRID",
                                     "timepoint" = "timepoint"))
      
    total_data$pureID <- factor(total_data$pureID)
    total_data$timepoint <- factor(total_data$timepoint,
                                     labels=c("baseline", "followup"),
                                     levels=c("baseline", "followup"))
      
    rownames(total_data) <- total_data[,1]  
      
    total_data <- total_data %>% 
        filter(!is.na(timepoint))
      
    microbe_input <- total_data[,c(4:ncol(tmp))]
    metadata_input<-  total_data[,c(1:3,(ncol(tmp)+1):ncol(total_data))]
      
      
    formula_str <- paste0("~  timepoint  + (1|pureID)")
    #formula_str <- as.formula(paste0("~ ", var, " + timepoint + (1|pureID)"))
      
    maaslin3 <- maaslin3(input_data = microbe_input,
                           input_metadata = metadata_input,
                           output = output_dir,
                           formula = formula_str,
                           normalization = 'TSS',
                           transform = 'LOG',
                           augment = TRUE,
                           standardize = TRUE,
                           max_significance = 0.1,
                           median_comparison_abundance = TRUE,
                           median_comparison_prevalence = TRUE,
                           max_pngs = 100,
                           cores = 3,
                           plot_summary_plot= TRUE,
                           save_models = TRUE)
      
    message( paste0("Completed analysis for: ", paste0(input_str[i]) ) ) 
}   
for (i in 1:length(input_list)){
  # 创建对应的输出目录
  output_dir <- paste0("E:/study/fdu/project/gutmicrobiota/total_code/maaslin3_alpha_diversity_timepoint_reads","/",input_str[i])
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  tmp <- input_list[i] %>% as.data.frame()
  total_data <- left_join(tmp,final_cova,
                          by = c("pureID" = "MRID",
                                 "timepoint" = "timepoint"))
  
  total_data$pureID <- factor(total_data$pureID)
  total_data$timepoint <- factor(total_data$timepoint,
                                 labels=c("baseline", "followup"),
                                 levels=c("baseline", "followup"))
  
  rownames(total_data) <- total_data[,1]  
  
  total_data <- total_data %>% 
    filter(!is.na(reads))
  
  microbe_input <- total_data[,c(4:ncol(tmp))]
  metadata_input<-  total_data[,c(1:3,(ncol(tmp)+1):ncol(total_data))]
  
  
  formula_str <- paste0("~  timepoint  + (1|pureID)")
  #formula_str <- as.formula(paste0("~ ", var, " + timepoint + (1|pureID)"))
  
  maaslin3 <- maaslin3(input_data = microbe_input,
                       input_metadata = metadata_input,
                       output = output_dir,
                       formula = formula_str,
                       normalization = 'TSS',
                       transform = 'LOG',
                       augment = TRUE,
                       standardize = TRUE,
                       max_significance = 0.1,
                       median_comparison_abundance = TRUE,
                       median_comparison_prevalence = TRUE,
                       max_pngs = 100,
                       cores = 3,
                       plot_summary_plot= TRUE,
                       save_models = TRUE)
  
  message( paste0("Completed analysis for: ", paste0(input_str[i]) ) ) 
}   

save.image("E:/study/fdu/project/gutmicrobiota/total_code/01difference/01.02.05alpha_adjusting_reads.Rdata")
##-------{01.02 for paired samples single fearures difference}-------
###-------{01.02.01  single fearures difference_paired wilcox test}-------
rm(list=ls())
library(tidyverse)
load("E:/study/fdu/project/gutmicrobiota/total_code/01difference/001difference_final_GM_alpha_beta_total0422.Rdata")
####----------{01.02.01 bac_species}-------------
bac_species <- bac_species %>% column_to_rownames(var="ID") %>% t() %>% 
  as.data.frame() %>% rownames_to_column(var = "samples") %>% 
  left_join(.,total_reflection[,c(2,3,4)],by=c("samples"="final_MRID")) %>% 
  dplyr::select(c(1,691,692,2:690)) %>% 
  filter(samples %in% final_pairedid)

removeColsAllNa  <- function(x){x[, apply(x, 2, function(y) any(!is.na(y)))]}
#removeColsFewNonZero <- function(x) {x[, apply(x, 2, function(y) sum(y > 0.000001) >= 3)]}

bac_species[,c(4:ncol(bac_species))] <- removeColsAllNa(bac_species[,c(4:ncol(bac_species))])

# 检查每个样本 ID 对应的时间点数量
missing_timepoints <- bac_species%>%
  group_by(pureID) %>%
  summarise(timepoint_count = n_distinct(timepoint)) %>%
  filter(timepoint_count != 2)  # 筛选时间点数不为 2 的样本

print(missing_timepoints) # 0

# 定义函数进行 Paired Wilcoxon Test
perform_paired_wilcox <- function(data, id_col, group_col, pair_col, vars_to_test) {
  results <- data.frame(Variable = character(), P_Value = numeric())  # 初始化空数据框
  
  for (var in vars_to_test) {
    # 提取对应变量的数据并重整
    test_data <- data %>%
      dplyr::select(c(id_col, group_col, pair_col, all_of(var)))
    
    
    # 进行 Wilcoxon 检验
    wilcox_res <- wilcox.test(
      test_data[which(test_data$"timepoint" == "baseline"),var],
      test_data[which(test_data$"timepoint" == "followup"),var],
      paired = TRUE)
    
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

bac_taxa_categorical_diff <- perform_paired_categorical_test(bac_species, id_col = "pureID", 
                                       group_col = "timepoint", 
                                       vars_to_test = colnames(bac_species)[4:ncol(bac_species)],
                                       binarize_method = "presence")

bac_taxa_categorical_diff$fdr <- p.adjust(bac_taxa_categorical_diff$P_Value ,method = "fdr")
bac_taxa_categorical_diff <- bac_taxa_categorical_diff %>% 
  mutate(sig = ifelse(fdr < 0.05,1,0))
table(bac_taxa_categorical_diff$sig)
#  0   1 
#532 157 

bac_taxa_diff <- perform_paired_wilcox(bac_species, id_col = "pureID", 
                                       group_col = "timepoint", 
                                       pair_col = "samples", 
                                       vars_to_test = colnames(bac_species)[4:ncol(bac_species)])

bac_taxa_diff$fdr <- p.adjust(bac_taxa_diff$P_Value ,method = "fdr")
bac_taxa_diff <- bac_taxa_diff %>% 
  mutate(sig = ifelse(fdr < 0.05,1,0))
table(bac_taxa_diff$sig)
#  0   1 
#498 163 

####----------{01.02.02 Euk_species}-------------
Euk_species <- Euk_species %>% 
  column_to_rownames(var="ID") %>% t() %>% 
  as.data.frame() %>% rownames_to_column(var = "samples") %>% 
  left_join(.,total_reflection[,c(2,3,4)],by=c("samples"="final_MRID")) %>% 
  dplyr::select(c(1,401,400,2:399)) %>% 
    filter(samples %in% final_pairedid)

Euk_species [,c(4:ncol(Euk_species))] <- removeColsAllNa(Euk_species[,c(4:ncol(Euk_species))])

missing_timepoints <- Euk_species %>%
  group_by(pureID) %>%
  summarise(timepoint_count = n_distinct(timepoint)) %>%
  filter(timepoint_count != 2)  # 筛选时间点数不为 2 的样本

print(missing_timepoints) # 0

Euk_species <- Euk_species %>% 
  filter(!pureID  %in% missing_timepoints$pureID)


Euk_taxa_categorical_diff <- perform_paired_categorical_test(Euk_species, id_col = "pureID", 
                                                             group_col = "timepoint", 
                                                             vars_to_test = colnames(Euk_species)[4:ncol(Euk_species)],
                                                             binarize_method = "presence")

Euk_taxa_categorical_diff$fdr <- p.adjust(Euk_taxa_categorical_diff$P_Value ,method = "fdr")
Euk_taxa_categorical_diff <- Euk_taxa_categorical_diff %>% 
  mutate(sig = ifelse(fdr < 0.05,1,0))
table(Euk_taxa_categorical_diff$sig)
#    0   1 
# 398

Euk_taxa_diff <- perform_paired_wilcox(Euk_species, id_col = "pureID", 
                                       group_col = "timepoint", 
                                       pair_col = "samples", 
                                       vars_to_test = colnames(Euk_species)[4:ncol(Euk_species)])

Euk_taxa_diff$fdr <- p.adjust(Euk_taxa_diff$P_Value ,method = "fdr")
Euk_taxa_diff <- Euk_taxa_diff %>% 
  mutate(sig = ifelse(fdr < 0.05,1,0))
table(Euk_taxa_diff$sig)
#  0   1 
#357   1 

####----------{01.02.03 virus_species}-------------
virus <- virus %>% 
  column_to_rownames(var="ID") %>% t() %>% 
  as.data.frame() %>% rownames_to_column(var = "samples") %>%
  left_join(.,total_reflection[,c(2,3,4)],by=c("samples"="final_MRID"))
virus <- virus[,c(1,ncol(virus),ncol(virus)-1,2:(ncol(virus)-2))] %>% 
  filter(samples %in% final_pairedid)


virus[,c(4:ncol(virus))] <- removeColsAllNa(virus[,c(4:ncol(virus))])

missing_timepoints <- virus %>%
  group_by(pureID) %>%
  summarise(timepoint_count = n_distinct(timepoint)) %>%
  filter(timepoint_count != 2)  # 筛选时间点数不为 2 的样本

print(missing_timepoints) # 0

virus <- virus %>% 
  filter(!pureID  %in% missing_timepoints$pureID)


virus_taxa_categorical_diff <- perform_paired_categorical_test(virus, id_col = "pureID", 
                                                               group_col = "timepoint", 
                                                               vars_to_test = colnames(virus)[4:ncol(virus)],
                                                               binarize_method = "presence")

virus_taxa_categorical_diff$fdr <- p.adjust(virus_taxa_categorical_diff$P_Value ,method = "fdr")
virus_taxa_categorical_diff <- virus_taxa_categorical_diff %>% 
  mutate(sig = ifelse(fdr < 0.05,1,0))
table(virus_taxa_categorical_diff$sig)
#    0   1 
#   97  3 


virus_taxa_diff <- perform_paired_wilcox(virus, id_col = "pureID", 
                                         group_col = "timepoint", 
                                         pair_col = "samples", 
                                         vars_to_test = colnames(virus)[4:ncol(virus)])

virus_taxa_diff$fdr <- p.adjust(virus_taxa_diff$P_Value ,method = "fdr")
virus_taxa_diff <- virus_taxa_diff %>% 
  mutate(sig = ifelse(fdr < 0.05,1,0))
table(virus_taxa_diff$sig)

# 0  1 
#88  4

####----------{01.02.04 bac_function}-------------
bac_func_hmm <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/00normalized_data/bac_hmm.csv",check.names = F)

row.names(bac_func_hmm) <- bac_func_hmm[,1] 
bac_func_hmm <- bac_func_hmm[,-1] 
bac_func_hmm <- t(bac_func_hmm)
bac_func_hmm <- bac_func_hmm %>% 
  as.data.frame() %>% 
  rownames_to_column(var="final_MRID")

bac_func_hmm <- left_join(bac_func_hmm,total_reflection[,c(2,3,4)],by=c("final_MRID"="final_MRID"))
bac_func_hmm <- bac_func_hmm[,c(1,318,317,2:316)] %>% 
  filter(final_MRID %in% final_pairedid)


bac_func_hmm[,c(4:ncol(bac_func_hmm))] <- removeColsAllNa(bac_func_hmm[,c(4:ncol(bac_func_hmm))])
#bac_func_hmm[,c(4:ncol(bac_func_hmm))] <- removeColsFewNonZero(bac_func_hmm[,c(4:ncol(bac_func_hmm))])

removeZeroColumns <- function(data) {
  # 检查输入是否为数据框
  if (!is.data.frame(data)) {
    stop("Input must be a data frame.")
  }
  
  # 计算每列是否全为0
  non_zero_cols <- colSums(data != 0, na.rm = TRUE) > 0
  
  # 过滤掉全为0的列
  filtered_data <- data[, non_zero_cols, drop = FALSE]
  
  return(filtered_data)
}
bac_func_hmm[,c(4:ncol(bac_func_hmm))] <- removeZeroColumns(bac_func_hmm[,c(4:ncol(bac_func_hmm))])


missing_timepoints <- bac_func_hmm %>%
  group_by(pureID) %>%
  summarise(timepoint_count = n_distinct(timepoint)) %>%
  filter(timepoint_count != 2)  # 筛选时间点数不为 2 的样本

print(missing_timepoints) # 0

#bac_func_hmm <- bac_func_hmm %>% 
#  filter(!pureID  %in% missing_timepoints$pureID)

bac_func_hmm_categorical_diff <- perform_paired_categorical_test(bac_func_hmm, id_col = "pureID", 
                                                                 group_col = "timepoint", 
                                                                 vars_to_test = colnames(bac_func_hmm)[4:ncol(bac_func_hmm)],
                                                                 binarize_method = "presence")

bac_func_hmm_categorical_diff$fdr <- p.adjust(bac_func_hmm_categorical_diff$P_Value ,method = "fdr")
bac_func_hmm_categorical_diff <- bac_func_hmm_categorical_diff %>% 
  mutate(sig = ifelse(fdr < 0.05,1,0))
table(bac_func_hmm_categorical_diff$sig)
#    0   1 
# 280  35 



bac_func_hmm_diff <- perform_paired_wilcox(bac_func_hmm, id_col = "pureID", 
                                           group_col = "timepoint", 
                                           pair_col = "final_MRID", 
                                           vars_to_test = colnames(bac_func_hmm)[4:ncol(bac_func_hmm)])

bac_func_hmm_diff $fdr <- p.adjust(bac_func_hmm_diff $P_Value ,method = "fdr")

bac_func_hmm_diff<- bac_func_hmm_diff %>% 
  mutate(sig = ifelse(fdr < 0.05,1,0))
table(bac_func_hmm_diff$sig)
#  0   1 
#225  90

#dbcan2
bac_func_dbcan2 <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/00normalized_data/bac_dbcan2.csv",check.names = F)
row.names(bac_func_dbcan2) <- bac_func_dbcan2[,1] 
bac_func_dbcan2<- bac_func_dbcan2[,-1] 
bac_func_dbcan2 <- t(bac_func_dbcan2)
bac_func_dbcan2 <- bac_func_dbcan2 %>% 
  as.data.frame() %>% 
  rownames_to_column(var="final_MRID")

bac_func_dbcan2 <- left_join(bac_func_dbcan2,total_reflection[,c(2,3,4)],by=c("final_MRID"="final_MRID"))
bac_func_dbcan2 <- bac_func_dbcan2[,c(1,172,171,2:170)]
bac_func_dbcan2 <- bac_func_dbcan2 %>% filter(final_MRID %in% final_pairedid)

bac_func_dbcan2[,c(4:ncol(bac_func_dbcan2))] <- removeColsAllNa(bac_func_dbcan2[,c(4:ncol(bac_func_dbcan2))])
bac_func_dbcan2[,c(4:ncol(bac_func_dbcan2))] <- removeZeroColumns(bac_func_dbcan2[,c(4:ncol(bac_func_dbcan2))])


missing_timepoints <- bac_func_dbcan2 %>%
  group_by(pureID) %>%
  summarise(timepoint_count = n_distinct(timepoint)) %>%
  filter(timepoint_count != 2)  # 筛选时间点数不为 2 的样本

print(missing_timepoints) # 0

#bac_func_hmm <- bac_func_hmm %>% 
#  filter(!pureID  %in% missing_timepoints$pureID)

bac_func_dbcan2_categorical_diff <- perform_paired_categorical_test(bac_func_dbcan2, id_col = "pureID", 
                                                                 group_col = "timepoint", 
                                                                 vars_to_test = colnames(bac_func_dbcan2)[4:ncol(bac_func_dbcan2)],
                                                                 binarize_method = "presence")

bac_func_dbcan2_categorical_diff$fdr <- p.adjust(bac_func_dbcan2_categorical_diff$P_Value ,method = "fdr")
bac_func_dbcan2_categorical_diff <- bac_func_dbcan2_categorical_diff %>% 
  mutate(sig = ifelse(fdr < 0.05,1,0))
table(bac_func_dbcan2_categorical_diff$sig)
#  0   1 
#154  15 

bac_func_dbcan2_diff <- perform_paired_wilcox(bac_func_dbcan2, id_col = "pureID", 
                                              group_col = "timepoint", 
                                              pair_col = "final_MRID", 
                                              vars_to_test = colnames(bac_func_dbcan2)[4:ncol(bac_func_dbcan2)])

bac_func_dbcan2_diff $fdr <- p.adjust(bac_func_dbcan2_diff $P_Value ,method = "fdr")

bac_func_dbcan2_diff<- bac_func_dbcan2_diff %>% 
  mutate(sig = ifelse(fdr < 0.05,1,0))
table(bac_func_dbcan2_diff$sig) 
#  0   1 
# 46 123 



#merops
bac_func_merops <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/00normalized_data/bac_merops.csv",check.names = F)
row.names(bac_func_merops) <- bac_func_merops[,1] 
bac_func_merops <- bac_func_merops[,-1] 
bac_func_merops <- t(bac_func_merops)
bac_func_merops <- bac_func_merops %>% 
  as.data.frame() %>% 
  rownames_to_column(var="final_MRID")

bac_func_merops <- left_join(bac_func_merops,total_reflection[,c(2,3,4)],by=c("final_MRID"="final_MRID"))
bac_func_merops <- bac_func_merops[,c(1,193,192,2:191)]
bac_func_merops <- bac_func_merops %>% filter(final_MRID %in% final_pairedid)

bac_func_merops[,c(4:ncol(bac_func_merops))] <- removeColsAllNa(bac_func_merops[,c(4:ncol(bac_func_merops))])
bac_func_merops[,c(4:ncol(bac_func_merops))] <- removeZeroColumns(bac_func_merops[,c(4:ncol(bac_func_merops))])


missing_timepoints <- bac_func_merops %>%
  group_by(pureID) %>%
  summarise(timepoint_count = n_distinct(timepoint)) %>%
  filter(timepoint_count != 2)  # 筛选时间点数不为 2 的样本

print(missing_timepoints) # 0

#bac_func_hmm <- bac_func_hmm %>% 
#  filter(!pureID  %in% missing_timepoints$pureID)

bac_func_merops_categorical_diff <- perform_paired_categorical_test(bac_func_merops, id_col = "pureID", 
                                                                    group_col = "timepoint", 
                                                                    vars_to_test = colnames(bac_func_merops)[4:ncol(bac_func_merops)],
                                                                    binarize_method = "presence")

bac_func_merops_categorical_diff$fdr <- p.adjust(bac_func_merops_categorical_diff$P_Value ,method = "fdr")
bac_func_merops_categorical_diff <- bac_func_merops_categorical_diff %>% 
  mutate(sig = ifelse(fdr < 0.05,1,0))
table(bac_func_merops_categorical_diff$sig)
#  0   1 
#158  32

bac_func_merops_diff <- perform_paired_wilcox(bac_func_merops, id_col = "pureID", 
                                              group_col = "timepoint", 
                                              pair_col = "final_MRID", 
                                              vars_to_test = colnames(bac_func_merops)[4:ncol(bac_func_merops)])

bac_func_merops_diff $fdr <- p.adjust(bac_func_merops_diff $P_Value ,method = "fdr")

bac_func_merops_diff<- bac_func_merops_diff %>% 
  mutate(sig = ifelse(fdr < 0.05,1,0))
table(bac_func_merops_diff$sig)
# 0  1 
#99 91 

####----------{01.02.05 Euk_function}-------------
Euk_KEGG <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/00normalized_data/euk_ko.csv",check.names = F)
KEGG_defination <- Euk_KEGG[,c(1,2)] %>% 
  distinct()

Euk_KEGG <- Euk_KEGG[,c(1,3:ncol(Euk_KEGG))]
Euk_KEGG <- Euk_KEGG %>% t() %>% as.data.frame()
Euk_KEGG <- Euk_KEGG %>% rownames_to_column(var="ID")
names(Euk_KEGG) <- Euk_KEGG[1,]
Euk_KEGG <- Euk_KEGG[-1,]
Euk_KO <- left_join(Euk_KEGG,total_reflection[,c(2,3,4)],
                    by=c("KO"="final_MRID"))
Euk_KO <- Euk_KO[,c(1,3712:3713,2:3711)]

names(Euk_KO)[1] <- "final_MRID"
Euk_KO <- Euk_KO %>% filter(final_MRID %in% final_pairedid)


Euk_KO[,c(4:ncol(Euk_KO))] <- removeColsAllNa(Euk_KO[,c(4:ncol(Euk_KO))])
Euk_KO[,c(4:ncol(Euk_KO))] <- removeZeroColumns(Euk_KO[,c(4:ncol(Euk_KO))])


missing_timepoints <- Euk_KO %>%
  group_by(pureID) %>%
  summarise(timepoint_count = n_distinct(timepoint)) %>%
  filter(timepoint_count != 2)  # 筛选时间点数不为 2 的样本

print(missing_timepoints) # 0

Euk_KO <- Euk_KO %>% 
  filter(!pureID  %in% missing_timepoints$pureID)
Euk_KO[,c(4:ncol(Euk_KO))] <- apply(Euk_KO[,c(4:ncol(Euk_KO))],2,as.numeric)

Euk_KO_categorical_diff <- perform_paired_categorical_test(Euk_KO, id_col = "pureID", 
                                                                    group_col = "timepoint", 
                                                                    vars_to_test = colnames(Euk_KO)[4:ncol(Euk_KO)],
                                                                    binarize_method = "presence")

Euk_KO_categorical_diff$fdr <- p.adjust(Euk_KO_categorical_diff$P_Value ,method = "fdr")
Euk_KO_categorical_diff <- Euk_KO_categorical_diff %>% 
  mutate(sig = ifelse(fdr < 0.05,1,0))
table(Euk_KO_categorical_diff$sig)
#   0    1
#3709    1 

Euk_KO_diff <- perform_paired_wilcox(Euk_KO, id_col = "pureID", 
                                       group_col = "timepoint", 
                                       pair_col = "final_MRID", 
                                       vars_to_test = colnames(Euk_KO)[4:ncol(Euk_KO)])

Euk_KO_diff$fdr <- p.adjust(Euk_KO_diff$P_Value ,method = "fdr")

Euk_KO_diff <- Euk_KO_diff %>% 
  mutate(sig = ifelse(fdr < 0.05,1,0))
table(Euk_KO_diff$sig)
#0


####----------{01.02.06 virus_KO}-------------
virus_KO <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/00normalized_data/virus_ko.csv",check.names = F)
virus_KO[is.na(virus_KO)] <- 0

virus_KO <- virus_KO %>% column_to_rownames(var="ID") %>% 
  t() %>% as.data.frame() %>% 
  rownames_to_column(var="ID") %>% as.data.frame()

virus_KO <- left_join(virus_KO,total_reflection[,c(2,3,4)],by=c("ID"="final_MRID"))
virus_KO <- virus_KO[,c(1,441,442,2:440)]
names(virus_KO)[1] <- "final_MRID"
virus_KO <- virus_KO %>% filter(final_MRID %in% final_pairedid)

virus_KO[,c(4:ncol(virus_KO))] <- removeColsAllNa(virus_KO[,c(4:ncol(virus_KO))])
virus_KO[,c(4:ncol(virus_KO))] <- removeZeroColumns(virus_KO[,c(4:ncol(virus_KO))])


missing_timepoints <- virus_KO %>%
  group_by(pureID) %>%
  summarise(timepoint_count = n_distinct(timepoint)) %>%
  filter(timepoint_count != 2)  # 筛选时间点数不为 2 的样本

print(missing_timepoints) # 0

virus_KO <- virus_KO %>% 
  filter(!pureID  %in% missing_timepoints$pureID)


virus_KO_categorical_diff <- perform_paired_categorical_test(virus_KO, id_col = "pureID", 
                                                           group_col = "timepoint", 
                                                           vars_to_test = colnames(virus_KO)[4:ncol(virus_KO)],
                                                           binarize_method = "presence")

virus_KO_categorical_diff$fdr <- p.adjust(virus_KO_categorical_diff$P_Value ,method = "fdr")
virus_KO_categorical_diff <- virus_KO_categorical_diff %>% 
  mutate(sig = ifelse(fdr < 0.05,1,0))
table(virus_KO_categorical_diff$sig)
#  0   1 
#427  12 

virus_KO_diff <- perform_paired_wilcox(virus_KO, id_col = "pureID", 
                                       group_col = "timepoint", 
                                       pair_col = "final_MRID", 
                                       vars_to_test = colnames(virus_KO)[4:ncol(virus_KO)])

virus_KO_diff $fdr <- p.adjust(virus_KO_diff $P_Value ,method = "fdr")

virus_KO_diff <- virus_KO_diff  %>% 
  mutate(sig = ifelse(fdr < 0.05,1,0))
table(virus_KO_diff$sig)
# 0   1 
#425  13 

####----------{01.02.07 ARGs paired samples}-------------
ARGs_mergas_RPKG <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/00normalized_data/mergares_RPKG.csv",check.names = F)
ARGs_mergas_RPKG[is.na(ARGs_mergas_RPKG)] <- 0
ARGs_mergas_RPKG <- ARGs_mergas_RPKG[,-c(2:5)]
row.names(ARGs_mergas_RPKG) <- ARGs_mergas_RPKG[,1]
ARGs_mergas_RPKG <- ARGs_mergas_RPKG[,-1]
ARGs_mergas_RPKG <- t(ARGs_mergas_RPKG)
ARGs_mergas_RPKG <- ARGs_mergas_RPKG %>% 
  as.data.frame() %>% 
  rownames_to_column(var="ID")


ARGs_mergas_RPKG <- left_join(ARGs_mergas_RPKG,total_reflection[,c(2,3,4)],by=c("ID"="final_MRID"))
ARGs_mergas_RPKG <- ARGs_mergas_RPKG[,c(1,3670,3671,2:3669)]

ARGs_mergas_RPKG <- ARGs_mergas_RPKG %>% 
  filter(!is.na(pureID) )
names(ARGs_mergas_RPKG)[1] <- "final_MRID"
row.names(ARGs_mergas_RPKG) <- ARGs_mergas_RPKG$final_MRID
ARGs_mergas_RPKG <- ARGs_mergas_RPKG %>% filter(final_MRID %in% final_pairedid)

ARGs_mergas_RPKG[,c(4:ncol(ARGs_mergas_RPKG))] <- removeColsAllNa(ARGs_mergas_RPKG[,c(4:ncol(ARGs_mergas_RPKG))])
ARGs_mergas_RPKG[,c(4:ncol(ARGs_mergas_RPKG))] <- removeZeroColumns(ARGs_mergas_RPKG[,c(4:ncol(ARGs_mergas_RPKG))])


missing_timepoints <- ARGs_mergas_RPKG %>%
  group_by(pureID) %>%
  summarise(timepoint_count = n_distinct(timepoint)) %>%
  filter(timepoint_count != 2)  # 筛选时间点数不为 2 的样本

print(missing_timepoints) # 0

ARGs_mergas_RPKG<- ARGs_mergas_RPKG %>% 
  filter(!pureID  %in% missing_timepoints$pureID)


ARGs_mergas_RPKG_categorical_diff <- perform_paired_categorical_test(ARGs_mergas_RPKG, id_col = "pureID", 
                                                             group_col = "timepoint", 
                                                             vars_to_test = colnames(ARGs_mergas_RPKG)[4:ncol(ARGs_mergas_RPKG)],
                                                             binarize_method = "presence")

ARGs_mergas_RPKG_categorical_diff$fdr <- p.adjust(ARGs_mergas_RPKG_categorical_diff$P_Value ,method = "fdr")
ARGs_mergas_RPKG_categorical_diff <- ARGs_mergas_RPKG_categorical_diff %>% 
  mutate(sig = ifelse(fdr < 0.05,1,0))
table(ARGs_mergas_RPKG_categorical_diff$sig)
#  0   1 
#3152  516 

ARGs_mergas_RPKG_diff <- perform_paired_wilcox(ARGs_mergas_RPKG, id_col = "pureID", 
                                               group_col = "timepoint", 
                                               pair_col = "final_MRID", 
                                               vars_to_test = colnames(ARGs_mergas_RPKG)[4:ncol(ARGs_mergas_RPKG)])

ARGs_mergas_RPKG_diff$fdr <- p.adjust(ARGs_mergas_RPKG_diff$P_Value ,method = "fdr")

ARGs_mergas_RPKG_diff <- ARGs_mergas_RPKG_diff  %>% 
  mutate(sig = ifelse(fdr < 0.05,1,0))
table(ARGs_mergas_RPKG_diff$sig)
#   0    1 
# 3266  401 


openxlsx::write.xlsx(x=list("bac_taxa_diff"=bac_taxa_diff,
                            "Euk_taxa_diff"=Euk_taxa_diff,
                            "virus_taxa_diff"=virus_taxa_diff,
                            "bac_func_hmm_diff"=bac_func_hmm_diff,
                            "bac_func_dbcan2_diff"=bac_func_dbcan2_diff,
                            "bac_func_merops_diff"=bac_func_merops_diff,
                            "Euk_KO_diff"=Euk_KO_diff,
                            "virus_KO_diff"=virus_KO_diff,
                            "ARGs_mergas_RPKG_diff"=ARGs_mergas_RPKG_diff),
           file = "E:/study/fdu/project/gutmicrobiota/data/001difference/single_features_differences.xlsx")

openxlsx::write.xlsx(x=list("bac_taxa_diff"=bac_taxa_diff,
                  "Euk_taxa_diff"=Euk_taxa_diff,
                  "virus_taxa_diff"=virus_taxa_diff,
                  "bac_func_hmm_diff"=bac_func_hmm_diff,
                  "bac_func_dbcan2_diff"=bac_func_dbcan2_diff,
                  "bac_func_merops_diff"=bac_func_merops_diff,
                  "Euk_KO_diff"=Euk_KO_diff,
                  "virus_KO_diff"=virus_KO_diff,
                  "ARGs_mergas_RPKG_diff"=ARGs_mergas_RPKG_diff),
           file = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/single_features_differences.xlsx")



openxlsx::write.xlsx(x=list("bac_taxa"=bac_taxa_categorical_diff,
                            "Euk_taxa"=Euk_taxa_categorical_diff,
                            "virus_taxa"=virus_taxa_categorical_diff,
                            "bac_func_hmm"=bac_func_hmm_categorical_diff,
                            "bac_func_dbcan2"=bac_func_dbcan2_categorical_diff,
                            "bac_func_merops"=bac_func_merops_categorical_diff,
                            "Euk_KO"=Euk_KO_categorical_diff,
                            "virus_KO"=virus_KO_categorical_diff,
                            "ARGs_mergas_RPKG"=ARGs_mergas_RPKG_categorical_diff),
                     file = "E:/study/fdu/project/gutmicrobiota/data/001difference/single_features_categorical_differences.xlsx")

openxlsx::write.xlsx(x=list("bac_taxa"=bac_taxa_categorical_diff,
                            "Euk_taxa"=Euk_taxa_categorical_diff,
                            "virus_taxa"=virus_taxa_categorical_diff,
                            "bac_func_hmm"=bac_func_hmm_categorical_diff,
                            "bac_func_dbcan2"=bac_func_dbcan2_categorical_diff,
                            "bac_func_merops"=bac_func_merops_categorical_diff,
                            "Euk_KO"=Euk_KO_categorical_diff,
                            "virus_KO"=virus_KO_categorical_diff,
                            "ARGs_mergas_RPKG"=ARGs_mergas_RPKG_categorical_diff),
                     file = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/single_features_categorical_differences.xlsx")


####----------{01.02.08 plot single features in paired samples}-------------
single_features_plt_input <- data.frame(GM=c("bacteria","fungi","virus",
                                             "bac_func_hmm","bac_func_dbcan2","bac_func_merops",
                                             "fungi_ko","virus_ko","ARGs"),
                                        num=c(163,1,4,90,123,91,0,13,401))

plt_single_features <- ggplot(single_features_plt_input) +
  # Make custom panel grid
  geom_hline(
    aes(yintercept = y), 
    data.frame(y = c(0:3) * 100),
    color = "lightgrey"
  ) + 
  # Add bars to represent the cumulative track lengths
  # str_wrap(region, 5) wraps the text so each line has at most 5 characters
  # (but it doesn't break long words!)
  geom_col(
    aes(
      x = reorder(GM, num),
      y = num,
      fill = num
    ),
    position = "dodge2",
    show.legend = TRUE,
    alpha = .9
  ) +
  
  # Add dots to represent the mean gain
  geom_point(
    aes(
      x = reorder(GM, num),
      y = num
    ),
    size = 3,
    color = "gray12"
  ) +
  
  # Lollipop shaft for mean gain per region
  geom_segment(
    aes(
      x = reorder(GM, num),
      y = 0,
      xend = reorder(GM, num),
      yend = 300
    ),
    linetype = "dashed",
    color = "gray12"
  ) + 
  geom_segment(
    aes(
      x = reorder(GM, num),
      y = 0,
      xend = reorder(GM, num),
      yend = 400
    ),
    linetype = "dashed",
    color = "gray12"
  ) +
  
  # Make it circular!
  coord_polar()+
  # Annotate custom scale inside plot
  annotate(
    x = 9.7, 
    y = 110, 
    label = "100", 
    geom = "text", 
    color = "gray12"
  ) +
  annotate(
    x = 9.7, 
    y = 210, 
    label = "200", 
    geom = "text", 
    color = "gray12"
  ) +
  annotate(
    x = 9.7, 
    y =310, 
    label = "300", 
    geom = "text", 
    color = "gray12"
  ) +
    annotate(
      x = 9.7, 
      y =410, 
      label = "400", 
      geom = "text", 
      color = "gray12"
    ) +
    
  # Scale y axis so bars don't start in the center
  scale_y_continuous(
    limits = c(-150, 500),
    expand = c(0, 0),
    breaks = c(0, 100, 200, 300,400)
  ) + 
  # New fill and legend title for number of tracks per region
  scale_fill_gradientn(
    "Amount of Features",
    colours = c( "#6C5B7B","#C06C84","#F67280","#F8B195")
  ) +
  # Make the guide for the fill discrete
  guides(
    fill = guide_colorsteps(
      barwidth = 15, barheight = .5, title.position = "top", 
      title.hjust = .5
    )
  ) +
  theme(
    # Remove axis ticks and text
    axis.title = element_blank(),
    axis.ticks = element_blank(),
    axis.text.y = element_blank(),
    # Use gray text for the region names
    axis.text.x = element_text(color = "gray12", size = 12),
    # Move the legend to the bottom
    legend.position = "bottom",
  )+
  # Customize general theme
  theme(
    
    # Set default color and font family for the text
    text = element_text(color = "gray12"),
    
    # Customize the text in the title, subtitle, and caption
    plot.title = element_text(face = "bold", size = 25, hjust = 0.05),
    plot.subtitle = element_text(size = 14, hjust = 0.05),
    plot.caption = element_text(size = 10, hjust = .5),
    
    # Make the background white and remove extra grid lines
    panel.background = element_rect(fill = "white", color = "white"),
    panel.grid = element_blank(),
    panel.grid.major.x = element_blank()
  ) ;plt_single_features

ggsave(plot = plt_single_features,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/plt_single_dif_features.pdf",
       w=4,
       h=5)

##for radar plt
final_single_features_plt_input <- data.frame(
  group=c("presence","relative abundance"),
  `Bacteria(taxa)` = c(157/689,163/689),
  `Fungi(taxa)` = c(0,1/398),
  `Virus(taxa)` = c(3/100,4/100),
  `Bacteria(function_hmm)` = c(35/315,90/315),
  `Bacteria(function_dbcan2)`  = c(15/169,123/169),
  `Bacteria(function_merops)` = c(32/190,91/190),
  `Fungi(function_KEGG)`=c(1/3710,0),
  `virus(function_KEGG)`=c(12/438,13/438),
  `ARGs`=c(516/3668,401/3668))


library(ggradar)
plt_ab_ra <- ggradar(final_single_features_plt_input,
                     base.size = 2,
                     legend.position = "bottom");plt_ab_ra

ggsave(plot = plt_ab_ra,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/plt_single_dif_features_total.pdf",
       w=8,
       h=10)

save.image("E:/study/fdu/project/gutmicrobiota/data/001difference/001difference02singlefeature_difference.Rdata")
save.image("E:/study/fdu/project/gutmicrobiota/total_code/01difference/001difference02singlefeature_difference.Rdata")

# 查看结果



###-------{01.02.02  total structure, bray curtis for taxa,ko,gene, cazyme,pathway ;  Canberra distance for sv}-------
####-----------{01.02.02.01 bac structure}-----------
rm(list=ls())
load("E:/study/fdu/project/gutmicrobiota/total_code/01difference/001difference_final_GM_alpha_beta_total0422.Rdata")
library(tidyverse)
library(vegan)

bac_species <- as.data.frame(bac_species)

paired_bac_species <- bac_species %>% 
  dplyr::select(c("ID",final_pairedid))
  
rownames(paired_bac_species) <- paired_bac_species[,1]
paired_bac_species <- paired_bac_species[,-1] %>% t() %>% as.data.frame()

# 删除全是0的行
paired_bac_species <- paired_bac_species[rowSums(paired_bac_species != 0) > 0, ]
# 删除全是0的列
paired_bac_species<- paired_bac_species[, colSums(paired_bac_species != 0) > 0]



paired_bac_species_beta_diversity <- vegdist(paired_bac_species, method = "bray",na.rm = T)

bac_group <- bac_species%>% 
  dplyr::select(c("ID",final_pairedid)) %>% 
  column_to_rownames(var = "ID") %>% 
  t() %>% as.data.frame() %>% rownames_to_column(var = "ID") %>% 
  left_join(.,total_reflection[,c("final_MRID","pureID","timepoint")],by=c("ID"="final_MRID"))

row.names(bac_group) <- bac_group[,1]
bac_group$timepoint <- factor(bac_group$timepoint,
                              levels = c("baseline","followup"))
bac_group$timepoint <- factor(bac_group$pureID)
paired_bac_matrix <- bac_group[,-c(1,(ncol(bac_group)-1),ncol(bac_group))]
set.seed(123)
bac_timepoint <- adonis2(paired_bac_matrix ~ timepoint,  
                         data = bac_group, permutations = 1000, 
                         method="bray");bac_timepoint

bac_timepoint_paired <- pairwiseAdonis::pairwise.adonis2(paired_bac_matrix ~ timepoint, 
                                                  data = bac_group, 
                                                  strata = 'pureID',
                                                  nperm = 1000);bac_timepoint_paired
# displayed the highest determination coefficients
#bac_adonis <- paste0("adonis R2: ",round(bac_timepoint$baseline_vs_followup$R2[1],2), 
#                        "; P-value: ", bac_timepoint$baseline_vs_followup$`Pr(>F)`[1])
bac_adonis <- paste0("adonis2 R2: ",sprintf("%.3g", signif(bac_timepoint$R2[1], 3)), 
                     "; P-value: <0.001")
bac_adonis


paired_bac_species_beta_diversity  <- paired_bac_species_beta_diversity  %>% 
  cmdscale(k = 2, eig = T) #pcoa
mds_point <- data.frame(paired_bac_species_beta_diversity $points)  
eig <- paired_bac_species_beta_diversity $eig

# 箭头(可选)
#fit <- envfit(paired_bac_species_beta_diversity , paired_bac_species, permutations = 1000)   # 为节约时间，改成10次
#fit_val <- scores(fit, display = c("vectors"))
#fit_val <- fit_val*ordiArrowMul(fit_val,fill=.2)  # 缩放箭头
#fit_val <- cbind(fit_val,fit$vectors$r)
#fit_val <- fit_val[order(-fit_val[,3]),] # 对矩阵进行排序

mds_point <- mds_point %>% 
  rownames_to_column(var = "ID")

mds_point <- left_join(mds_point,total_reflection[,c(2:4)],by=c("ID"="final_MRID"))


library(ggrepel)
library(ggExtra)
bac_paired_distance1 <- ggplot(mds_point, aes(X1, X2, color = timepoint)) +
  geom_point(size = 1.5, alpha = 1) +
  scale_color_manual(values = c("#7AC6D2","#3D90D7"))+
  geom_line(aes(group = pureID), color = "gray50", alpha = 0.1) + 
  labs(x = paste("PCoA 1 (", format(100*eig[1]/sum(eig), digits = 4), "%)",sep = ""), 
       y = paste("PCoA 2 (", format(100*eig[2]/sum(eig), digits = 4), "%)",sep = ""),
       caption = bac_adonis) + 
  theme_bw() + 
  theme(text = element_text(size=12), aspect.ratio = 1)+
  stat_ellipse(data=mds_point,
               geom = "polygon",
               level=0.9, 
               linetype = 1, 
               linewidth=0.5, 
               aes(fill=timepoint), 
               alpha=0.3,
               show.legend = T)+
  scale_fill_manual(values=c("#7AC6D2","#3D90D7"))+
  theme(legend.position="bottom");bac_paired_distance1

bac_paired_distance2 <- ggMarginal(
  bac_paired_distance1,
  type = "histogram",
  margins='both',
  size=3.5,
  groupColour=F,
  groupFill=T
);bac_paired_distance2


ggsave(plot = bac_paired_distance2,
       filename = "E:/study/fdu/project/gutmicrobiota/data/001difference/bac_paired_distance.pdf",
       w= 8,
       h= 10)

ggsave(plot = bac_paired_distance2,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/bac_paired_distance.pdf",
       w= 8,
       h= 10)

####-----------{01.02.02.02 euk structure}-----------
Euk_species <- as.data.frame(Euk_species)

paired_Euk_species <- Euk_species %>% 
  dplyr::select(c("ID",intersect(names(Euk_species),final_pairedid)))
rownames(paired_Euk_species) <- paired_Euk_species[,1]
paired_Euk_species  <- paired_Euk_species[,-1] %>% t() %>% as.data.frame()
# 删除全是0的行
paired_Euk_species  <- paired_Euk_species[rowSums(paired_Euk_species != 0) > 0, ]
# 删除全是0的列
paired_Euk_species <- paired_Euk_species[, colSums(paired_Euk_species != 0) > 0]


paired_Euk_species_beta_diversity <- vegdist(paired_Euk_species, method = "bray",na.rm = T)

euk_group <- Euk_species%>% 
  dplyr::select(c("ID",intersect(names(Euk_species),final_pairedid))) %>% 
  column_to_rownames(var = "ID") %>% 
  t() %>% as.data.frame() %>% rownames_to_column(var = "ID") %>% 
  left_join(.,total_reflection[,c("final_MRID","pureID","timepoint")],by=c("ID"="final_MRID"))

row.names(euk_group) <- euk_group[,1]
euk_group$timepoint <- factor(euk_group$timepoint,
                              levels = c("baseline","followup"))
paired_euk_matrix <- euk_group[,-c(1,(ncol(euk_group)-1),ncol(euk_group))]
set.seed(123)
euk_timepoint <- adonis2(paired_euk_matrix ~ timepoint,  
                         data = euk_group, permutations = 1000, 
                         method="bray");euk_timepoint

euk_timepoint_pairwise <- pairwiseAdonis::pairwise.adonis2(paired_euk_matrix ~ timepoint, 
                                                  data = euk_group, 
                                                  strata = 'pureID',
                                                  nperm = 1000)
#bac_adonis <- paste0("adonis R2: ",round(bac_timepoint$R2[1],2), 
#                        "; P-value: ", bac_timepoint$`Pr(>F)`[1])
euk_adonis <- paste0("adonis R2: ",sprintf("%.3g", signif(euk_timepoint$R2[1], 3)), 
                     "; P-value: <0.001")
euk_adonis


paired_Euk_species_beta_diversity  <- paired_Euk_species_beta_diversity  %>% 
  cmdscale(k = 2, eig = T)
mds_point <- data.frame(paired_Euk_species_beta_diversity$points)  
eig <- paired_Euk_species_beta_diversity$eig

mds_point <- mds_point %>% 
  rownames_to_column(var = "ID")

mds_point <- left_join(mds_point,total_reflection[,c(2:4)],by=c("ID"="final_MRID"))


library(ggExtra)
euk_paired_distance1 <- ggplot(mds_point, aes(X1, X2, color = timepoint)) +
  geom_point(size = 1.5, alpha = 1) +
  scale_color_manual(values = c("#7AC6D2","#3D90D7"))+
  geom_line(aes(group = pureID), color = "gray50", alpha = 0.1) + 
  labs(x = paste("PCoA 1 (", format(100*eig[1]/sum(eig), digits = 4), "%)",sep = ""), 
       y = paste("PCoA 2 (", format(100*eig[2]/sum(eig), digits = 4), "%)",sep = ""),
       caption = euk_adonis) + 
  theme_bw() + 
  theme(text = element_text(size=12), aspect.ratio = 1)+
  stat_ellipse(data=mds_point,
               geom = "polygon",
               level=0.9, 
               linetype = 1, 
               linewidth=0.5, 
               aes(fill=timepoint), 
               alpha=0.3,
               show.legend = T)+
  scale_fill_manual(values=c("#7AC6D2","#3D90D7"))+
  theme(legend.position="bottom");euk_paired_distance1

euk_paired_distance2 <- ggMarginal(
  euk_paired_distance1,
  type = "histogram",
  margins='both',
  size=3.5,
  groupColour=F,
  groupFill=T
);euk_paired_distance2


ggsave(plot = euk_paired_distance2,
       filename = "E:/study/fdu/project/gutmicrobiota/data/001difference/euk_paired_distance.pdf",
       w= 8,
       h= 10)
ggsave(plot = euk_paired_distance2,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/euk_paired_distance.pdf",
       w= 8,
       h= 10)

####-----------{01.02.02.03 virus structure}-----------
virus <- as.data.frame(virus)

paired_virus_family <- virus %>% 
  dplyr::select(c("ID",intersect(names(virus),final_pairedid)))
rownames(paired_virus_family) <- paired_virus_family[,1]
paired_virus_family  <- paired_virus_family[,-1] %>% t() %>% as.data.frame()
# 删除全是0的行
paired_virus_family <- paired_virus_family[rowSums(paired_virus_family != 0) > 0, ]
# 删除全是0的列
paired_virus_family <- paired_virus_family[, colSums(paired_virus_family != 0) > 0]


paired_virus_family_beta_diversity <- vegdist(paired_virus_family, method = "bray",na.rm = T)

virus_group <- virus%>% 
  dplyr::select(c("ID",intersect(names(virus),final_pairedid))) %>% 
  column_to_rownames(var = "ID") %>% 
  t() %>% as.data.frame() %>% rownames_to_column(var = "ID") %>% 
  left_join(.,total_reflection[,c("final_MRID","pureID","timepoint")],by=c("ID"="final_MRID"))

row.names(virus_group) <- virus_group[,1]
virus_group$timepoint <- factor(virus_group$timepoint,
                              levels = c("baseline","followup"))
paired_virus_matrix <- virus_group[,-c(1,(ncol(virus_group)-1),ncol(virus_group))]
set.seed(123)
virus_timepoint <- adonis2(paired_virus_matrix ~ timepoint,  
                         data = virus_group, permutations = 1000, 
                         method="bray");virus_timepoint

virus_timepoint_pairwise <- pairwiseAdonis::pairwise.adonis2(paired_euk_matrix ~ timepoint, 
                                                           data = virus_group, 
                                                           strata = 'pureID',
                                                           nperm = 1000)
#bac_adonis <- paste0("adonis R2: ",round(bac_timepoint$R2[1],2), 
#                        "; P-value: ", bac_timepoint$`Pr(>F)`[1])
virus_adonis <- paste0("adonis R2: ",sprintf("%.3g", signif(virus_timepoint$R2[1], 3)), 
                     "; P-value: ",sprintf("%.3g", signif(virus_timepoint$`Pr(>F)`[1], 3)))
virus_adonis



paired_virus_family_beta_diversity  <- paired_virus_family_beta_diversity  %>% 
  cmdscale(k = 2, eig = T)
mds_point <- data.frame(paired_virus_family_beta_diversity$points)  
eig <- paired_virus_family_beta_diversity$eig

mds_point <- mds_point %>% 
  rownames_to_column(var = "ID")

mds_point <- left_join(mds_point,total_reflection[,c(2:4)],by=c("ID"="final_MRID"))


library(ggExtra)
virus_paired_distance1 <- ggplot(mds_point, aes(X1, X2, color = timepoint)) +
  geom_point(size = 1.5, alpha = 1) +
  scale_color_manual(values = c("#7AC6D2","#3D90D7"))+
  geom_line(aes(group = pureID), color = "gray50", alpha = 0.1) + 
  labs(x = paste("PCoA 1 (", format(100*eig[1]/sum(eig), digits = 4), "%)",sep = ""), 
       y = paste("PCoA 2 (", format(100*eig[2]/sum(eig), digits = 4), "%)",sep = ""),
       caption = virus_adonis) + 
  theme_bw() + 
  theme(text = element_text(size=12), aspect.ratio = 1)+
  stat_ellipse(data=mds_point,
               geom = "polygon",
               level=0.9, 
               linetype = 1, 
               linewidth=0.5, 
               aes(fill=timepoint), 
               alpha=0.3,
               show.legend = T)+
  scale_fill_manual(values=c("#7AC6D2","#3D90D7"))+
  theme(legend.position="bottom");virus_paired_distance1

virus_paired_distance2 <- ggMarginal(
  virus_paired_distance1,
  type = "histogram",
  margins='both',
  size=3.5,
  groupColour=F,
  groupFill=T
);virus_paired_distance2


ggsave(plot = virus_paired_distance2,
       filename = "E:/study/fdu/project/gutmicrobiota/data/001difference/virus_paired_distance.pdf",
       w= 8,
       h= 10)

ggsave(plot = virus_paired_distance2,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/virus_paired_distance.pdf",
       w= 8,
       h= 10)

####-----------{01.02.02.04 bac  gene level distance}-----------
##dbcan2
bac_dbcan2 <- as.data.frame(bac_dbcan2)

paired_bac_dbcan2 <- bac_dbcan2 %>% 
  dplyr::select(c(intersect(names(bac_dbcan2),final_pairedid)))

paired_bac_dbcan2  <- paired_bac_dbcan2 %>% t() %>% as.data.frame()
# 删除全是0的行
paired_bac_dbcan2 <- paired_bac_dbcan2[rowSums(paired_bac_dbcan2 != 0) > 0, ]
# 删除全是0的列
paired_bac_dbcan2 <- paired_bac_dbcan2[, colSums(paired_bac_dbcan2 != 0) > 0]

paired_bac_dbcan2_beta_diversity <- vegdist(paired_bac_dbcan2, method = "bray",na.rm = T)

bac_dbcan2_group <- bac_dbcan2 %>% 
  dplyr::select(c(intersect(names(bac_dbcan2),final_pairedid))) %>% 
  t() %>% as.data.frame() %>% rownames_to_column(var = "ID") %>% 
  left_join(.,total_reflection[,c("final_MRID","pureID","timepoint")],by=c("ID"="final_MRID"))

row.names(bac_dbcan2_group) <- bac_dbcan2_group[,1]
bac_dbcan2_group$timepoint <- factor(bac_dbcan2_group$timepoint,
                                levels = c("baseline","followup"))
paired_bac_dbcan2_matrix <- bac_dbcan2_group[,-c(1,(ncol(bac_dbcan2_group)-1),
                                                 ncol(bac_dbcan2_group))]
set.seed(123)
bac_dbcan2_timepoint <- adonis2(paired_bac_dbcan2_matrix ~ timepoint,  
                           data = bac_dbcan2_group, permutations = 1000, 
                           method="bray");bac_dbcan2_timepoint

bac_dbcan2_timepoint_pairwise <- pairwiseAdonis::pairwise.adonis2(paired_bac_dbcan2_matrix ~ timepoint, 
                                                             data = bac_dbcan2_group, 
                                                             strata = 'pureID',
                                                             nperm = 1000)
#bac_adonis <- paste0("adonis R2: ",round(bac_timepoint$R2[1],2), 
#                        "; P-value: ", bac_timepoint$`Pr(>F)`[1])
#bac_dbcan2_timepoint <- paste0("adonis R2: ",sprintf("%.3g", signif(bac_dbcan2_timepoint$R2[1], 3)), 
#                       "; P-value: ",sprintf("%.3g", signif(bac_dbcan2_timepoint$`Pr(>F)`[1], 3)))
bac_dbcan2_adonis <- paste0("adonis R2: ",sprintf("%.3g", signif(bac_dbcan2_timepoint$R2[1], 3)), 
                               "; P-value: <0.001")
bac_dbcan2_adonis 


paired_bac_dbcan2_beta_diversity  <- paired_bac_dbcan2_beta_diversity  %>% 
  cmdscale(k = 2, eig = T)
mds_point <- data.frame(paired_bac_dbcan2_beta_diversity$points)  
eig <- paired_bac_dbcan2_beta_diversity$eig

mds_point <- mds_point %>% 
  rownames_to_column(var = "ID")

mds_point <- left_join(mds_point,total_reflection[,c(2:4)],by=c("ID"="final_MRID"))


library(ggExtra)
bac_dbcan2_paired_distance1 <- ggplot(mds_point, aes(X1, X2, color = timepoint)) +
  geom_point(size = 1.5, alpha = 1) +
  scale_color_manual(values = c("#7AC6D2","#3D90D7"))+
  geom_line(aes(group = pureID), color = "gray50", alpha = 0.1) + 
  labs(x = paste("PCoA 1 (", format(100*eig[1]/sum(eig), digits = 4), "%)",sep = ""), 
       y = paste("PCoA 2 (", format(100*eig[2]/sum(eig), digits = 4), "%)",sep = ""),
       caption = bac_dbcan2_adonis) + 
  theme_bw() + 
  theme(text = element_text(size=12), aspect.ratio = 1)+
  stat_ellipse(data=mds_point,
               geom = "polygon",
               level=0.9, 
               linetype = 1, 
               linewidth=0.5, 
               aes(fill=timepoint), 
               alpha=0.3,
               show.legend = T)+
  scale_fill_manual(values=c("#7AC6D2","#3D90D7"))+
  theme(legend.position="bottom");bac_dbcan2_paired_distance1 

bac_dbcan2_paired_distance2 <- ggMarginal(
  bac_dbcan2_paired_distance1 ,
  type = "histogram",
  margins='both',
  size=3.5,
  groupColour=F,
  groupFill=T
);bac_dbcan2_paired_distance2

ggsave(plot = bac_dbcan2_paired_distance2,
       filename = "E:/study/fdu/project/gutmicrobiota/data/001difference/bac_func_dbcan2_paired_distance.pdf",
       w= 8,
       h= 10)

ggsave(plot = bac_dbcan2_paired_distance2,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/bac_func_dbcan2_paired_distance.pdf",
       w= 8,
       h= 10)

##hmm
bac_hmm <- as.data.frame(bac_hmm)

paired_bac_hmm <- bac_hmm %>% 
  dplyr::select(c(intersect(names(bac_dbcan2),final_pairedid)))

paired_bac_hmm  <- paired_bac_hmm %>% t() %>% as.data.frame()
# 删除全是0的行
paired_bac_hmm <- paired_bac_hmm[rowSums(paired_bac_hmm != 0) > 0, ]
# 删除全是0的列
paired_bac_hmm <- paired_bac_hmm[, colSums(paired_bac_hmm != 0) > 0]

paired_bac_hmm_beta_diversity <- vegdist(paired_bac_hmm, method = "bray",na.rm = T)


bac_hmm_group <- bac_hmm %>% 
  dplyr::select(c(intersect(names(bac_hmm),final_pairedid))) %>% 
  t() %>% as.data.frame() %>% rownames_to_column(var = "ID") %>% 
  left_join(.,total_reflection[,c("final_MRID","pureID","timepoint")],by=c("ID"="final_MRID"))

row.names(bac_hmm_group) <- bac_hmm_group[,1]
bac_hmm_group$timepoint <- factor(bac_hmm_group$timepoint,
                                     levels = c("baseline","followup"))
paired_bac_hmm_matrix <- bac_hmm_group[,-c(1,(ncol(bac_hmm_group)-1),
                                                 ncol(bac_hmm_group))]
set.seed(123)
bac_hmm_timepoint <- adonis2(paired_bac_hmm_matrix ~ timepoint,  
                                data = bac_hmm_group, permutations = 1000, 
                                method="bray");bac_hmm_timepoint

bac_hmm_timepoint_pairwise <- pairwiseAdonis::pairwise.adonis2(paired_bac_hmm_matrix ~ timepoint, 
                                                               data = bac_hmm_group, 
                                                               strata = 'pureID',
                                                               nperm = 1000)
#bac_adonis <- paste0("adonis R2: ",round(bac_timepoint$R2[1],2), 
#                        "; P-value: ", bac_timepoint$`Pr(>F)`[1])
#bac_dbcan2_timepoint <- paste0("adonis R2: ",sprintf("%.3g", signif(bac_dbcan2_timepoint$R2[1], 3)), 
#                       "; P-value: ",sprintf("%.3g", signif(bac_dbcan2_timepoint$`Pr(>F)`[1], 3)))
bac_hmm_adonis <- paste0("adonis R2: ",sprintf("%.3g", signif(bac_hmm_timepoint$R2[1], 3)), 
                            "; P-value: <0.001")
bac_hmm_adonis 


paired_bac_hmm_beta_diversity  <- paired_bac_hmm_beta_diversity  %>% 
  cmdscale(k = 2, eig = T)
mds_point <- data.frame(paired_bac_hmm_beta_diversity$points)  
eig <- paired_bac_hmm_beta_diversity$eig

mds_point <- mds_point %>% 
  rownames_to_column(var = "ID")

mds_point <- left_join(mds_point,total_reflection[,c(2:4)],by=c("ID"="final_MRID"))


library(ggExtra)
bac_hmm_paired_distance1 <- ggplot(mds_point, aes(X1, X2, color = timepoint)) +
  geom_point(size = 1.5, alpha = 1) +
  scale_color_manual(values = c("#7AC6D2","#3D90D7"))+
  geom_line(aes(group = pureID), color = "gray50", alpha = 0.1) + 
  labs(x = paste("PCoA 1 (", format(100*eig[1]/sum(eig), digits = 4), "%)",sep = ""), 
       y = paste("PCoA 2 (", format(100*eig[2]/sum(eig), digits = 4), "%)",sep = ""),
       caption = bac_hmm_adonis) + 
  theme_bw() + 
  theme(text = element_text(size=12), aspect.ratio = 1)+
  stat_ellipse(data=mds_point,
               geom = "polygon",
               level=0.9, 
               linetype = 1, 
               linewidth=0.5, 
               aes(fill=timepoint), 
               alpha=0.3,
               show.legend = T)+
  scale_fill_manual(values=c("#7AC6D2","#3D90D7"))+
  theme(legend.position="bottom");bac_hmm_paired_distance1 

bac_hmm_paired_distance2 <- ggMarginal(
  bac_hmm_paired_distance1 ,
  type = "histogram",
  margins='both',
  size=3.5,
  groupColour=F,
  groupFill=T
);bac_hmm_paired_distance2

ggsave(plot = bac_hmm_paired_distance2,
       filename = "E:/study/fdu/project/gutmicrobiota/data/001difference/bac_func_hmm_paired_distance.pdf",
       w= 8,
       h= 10)

ggsave(plot = bac_hmm_paired_distance2,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/bac_func_hmm_paired_distance.pdf",
       w= 8,
       h= 10)


##merops
bac_merops <- as.data.frame(bac_merops)

paired_bac_merops <- bac_merops %>% 
  dplyr::select(c(intersect(names(bac_merops),final_pairedid)))

paired_bac_merops  <- paired_bac_merops %>% t() %>% as.data.frame()
# 删除全是0的行
paired_bac_merops <- paired_bac_merops[rowSums(paired_bac_merops != 0) > 0, ]
# 删除全是0的列
paired_bac_merops <- paired_bac_merops[, colSums(paired_bac_merops != 0) > 0]

paired_bac_merops_beta_diversity <- vegdist(paired_bac_merops, method = "bray",na.rm = T)

bac_merops_group <- bac_merops %>% 
  dplyr::select(c(intersect(names(bac_merops),final_pairedid))) %>% 
  t() %>% as.data.frame() %>% rownames_to_column(var = "ID") %>% 
  left_join(.,total_reflection[,c("final_MRID","pureID","timepoint")],by=c("ID"="final_MRID"))

row.names(bac_merops_group) <- bac_merops_group[,1]
bac_merops_group$timepoint <- factor(bac_merops_group$timepoint,
                                  levels = c("baseline","followup"))
paired_bac_merops_matrix <- bac_merops_group[,-c(1,(ncol(bac_merops_group)-1),
                                           ncol(bac_merops_group))]
set.seed(123)
bac_merops_timepoint <- adonis2(paired_bac_merops_matrix ~ timepoint,  
                             data = bac_merops_group, permutations = 1000, 
                             method="bray");bac_merops_timepoint

bac_hmm_timepoint_pairwise <- pairwiseAdonis::pairwise.adonis2(paired_bac_hmm_matrix ~ timepoint, 
                                                               data = bac_hmm_group, 
                                                               strata = 'pureID',
                                                               nperm = 1000)
#bac_adonis <- paste0("adonis R2: ",round(bac_timepoint$R2[1],2), 
#                        "; P-value: ", bac_timepoint$`Pr(>F)`[1])
#bac_dbcan2_timepoint <- paste0("adonis R2: ",sprintf("%.3g", signif(bac_dbcan2_timepoint$R2[1], 3)), 
#                       "; P-value: ",sprintf("%.3g", signif(bac_dbcan2_timepoint$`Pr(>F)`[1], 3)))
bac_merops_adonis <- paste0("adonis R2: ",sprintf("%.3g", signif(bac_merops_timepoint$R2[1], 3)), 
                         "; P-value: <0.001")
bac_merops_adonis 


paired_bac_merops_beta_diversity  <- paired_bac_merops_beta_diversity  %>% 
  cmdscale(k = 2, eig = T)
mds_point <- data.frame(paired_bac_merops_beta_diversity$points)  
eig <- paired_bac_merops_beta_diversity$eig


mds_point <- mds_point %>% 
  rownames_to_column(var = "ID")

mds_point <- left_join(mds_point,total_reflection[,c(2:4)],by=c("ID"="final_MRID"))


library(ggExtra)
bac_merops_paired_distance1 <- ggplot(mds_point, aes(X1, X2, color = timepoint)) +
  geom_point(size = 1.5, alpha = 1) +
  scale_color_manual(values = c("#7AC6D2","#3D90D7"))+
  geom_line(aes(group = pureID), color = "gray50", alpha = 0.1) + 
  labs(x = paste("PCoA 1 (", format(100*eig[1]/sum(eig), digits = 4), "%)",sep = ""), 
       y = paste("PCoA 2 (", format(100*eig[2]/sum(eig), digits = 4), "%)",sep = ""),
       caption = bac_merops_adonis) + 
  theme_bw() + 
  theme(text = element_text(size=12), aspect.ratio = 1)+
  stat_ellipse(data=mds_point,
               geom = "polygon",
               level=0.9, 
               linetype = 1, 
               linewidth=0.5, 
               aes(fill=timepoint), 
               alpha=0.3,
               show.legend = T)+
  scale_fill_manual(values=c("#7AC6D2","#3D90D7"))+
  theme(legend.position="bottom");bac_merops_paired_distance1 

bac_merops_paired_distance2 <- ggMarginal(
  bac_merops_paired_distance1 ,
  type = "histogram",
  margins='both',
  size=3.5,
  groupColour=F,
  groupFill=T
);bac_merops_paired_distance2

ggsave(plot = bac_merops_paired_distance2,
       filename = "E:/study/fdu/project/gutmicrobiota/data/001difference/bac_func_merops_paired_distance.pdf",
       w= 8,
       h= 10)

ggsave(plot = bac_merops_paired_distance2,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/bac_func_merops_paired_distance.pdf",
       w= 8,
       h= 10)

####-----------{01.02.02.05 Euk  gene level distance}-----------
euk_ko <- as.data.frame(euk_ko)

paired_euk_ko <- euk_ko %>% 
  dplyr::select(c(intersect(names(euk_ko),final_pairedid)))

paired_euk_ko  <- paired_euk_ko %>% t() %>% as.data.frame()
# 删除全是0的行
paired_euk_ko <- paired_euk_ko[rowSums(paired_euk_ko != 0) > 0, ]
# 删除全是0的列
paired_euk_ko <- paired_euk_ko[, colSums(paired_euk_ko != 0) > 0]

paired_euk_ko_beta_diversity <- vegdist(paired_euk_ko, method = "bray",na.rm = T)


euk_ko_group <- euk_ko %>% 
  dplyr::select(c(intersect(names(euk_ko),final_pairedid))) %>% 
  t() %>% as.data.frame() %>% rownames_to_column(var = "ID") %>% 
  left_join(.,total_reflection[,c("final_MRID","pureID","timepoint")],by=c("ID"="final_MRID"))

row.names(euk_ko_group) <- euk_ko_group[,1]
euk_ko_group$timepoint <- factor(euk_ko_group$timepoint,
                                     levels = c("baseline","followup"))
paired_euk_ko_matrix <- euk_ko_group[,-c(1,(ncol(euk_ko_group)-1),
                                                 ncol(euk_ko_group))]
set.seed(123)
euk_ko_timepoint <- adonis2(paired_euk_ko_matrix ~ timepoint,  
                                data = euk_ko_group, permutations = 1000, 
                                method="bray");euk_ko_timepoint

euk_ko_timepoint_pairwise <- pairwiseAdonis::pairwise.adonis2(paired_euk_ko_matrix ~ timepoint, 
                                                              data = euk_ko_group, 
                                                              strata = 'pureID',
                                                              nperm = 1000)
#bac_adonis <- paste0("adonis R2: ",round(bac_timepoint$R2[1],2), 
#                        "; P-value: ", bac_timepoint$`Pr(>F)`[1])
#bac_dbcan2_timepoint <- paste0("adonis R2: ",sprintf("%.3g", signif(bac_dbcan2_timepoint$R2[1], 3)), 
#                       "; P-value: ",sprintf("%.3g", signif(bac_dbcan2_timepoint$`Pr(>F)`[1], 3)))
euk_ko_adonis <- paste0("adonis R2: ",sprintf("%.3g", signif(euk_ko_timepoint$R2[1], 3)), 
                            "; P-value: <0.001")
euk_ko_adonis 

paired_euk_ko_beta_diversity  <- paired_euk_ko_beta_diversity  %>% 
  cmdscale(k = 2, eig = T)
mds_point <- data.frame(paired_euk_ko_beta_diversity$points)  
eig <- paired_euk_ko_beta_diversity$eig

mds_point <- mds_point %>% 
  rownames_to_column(var = "ID")

mds_point <- left_join(mds_point,total_reflection[,c(2:4)],by=c("ID"="final_MRID"))


library(ggExtra)
euk_ko_paired_distance1 <- ggplot(mds_point, aes(X1, X2, color = timepoint)) +
  geom_point(size = 1.5, alpha = 1) +
  scale_color_manual(values = c("#7AC6D2","#3D90D7"))+
  geom_line(aes(group = pureID), color = "gray50", alpha = 0.1) + 
  labs(x = paste("PCoA 1 (", format(100*eig[1]/sum(eig), digits = 4), "%)",sep = ""), 
       y = paste("PCoA 2 (", format(100*eig[2]/sum(eig), digits = 4), "%)",sep = ""),
       caption = euk_ko_adonis) + 
  theme_bw() + 
  theme(text = element_text(size=12), aspect.ratio = 1)+
  stat_ellipse(data=mds_point,
               geom = "polygon",
               level=0.9, 
               linetype = 1, 
               linewidth=0.5, 
               aes(fill=timepoint), 
               alpha=0.3,
               show.legend = T)+
  scale_fill_manual(values=c("#7AC6D2","#3D90D7"))+
  theme(legend.position="bottom");euk_ko_paired_distance1 

euk_ko_paired_distance2 <- ggMarginal(
  euk_ko_paired_distance1 ,
  type = "histogram",
  margins='both',
  size=3.5,
  groupColour=F,
  groupFill=T
);euk_ko_paired_distance2

ggsave(plot = euk_ko_paired_distance2,
       filename = "E:/study/fdu/project/gutmicrobiota/data/001difference/Euk_KO_paired_distance.pdf",
       w= 8,
       h= 10)

ggsave(plot = euk_ko_paired_distance2,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/Euk_KO_paired_distance.pdf",
       w= 8,
       h= 10)


####-----------{01.02.02.06 virus  gene level distance}-----------
##virus KO
virus_ko <- as.data.frame(virus_ko)
paired_virus_ko <- virus_ko %>% 
  dplyr::select(c(intersect(names(virus_ko),final_pairedid)))

paired_virus_ko  <- paired_virus_ko %>% t() %>% as.data.frame()
# 删除全是0的行
paired_virus_ko <- paired_virus_ko[rowSums(paired_virus_ko != 0) > 0, ]
# 删除全是0的列
paired_virus_ko <- paired_virus_ko[, colSums(paired_virus_ko != 0) > 0]

paired_virus_ko_beta_diversity <- vegdist(paired_virus_ko, method = "bray",na.rm = T)

virus_ko_group <- virus_ko %>% 
  dplyr::select(c(intersect(names(virus_ko),final_pairedid))) %>% 
  t() %>% as.data.frame() %>% rownames_to_column(var = "ID") %>% 
  left_join(.,total_reflection[,c("final_MRID","pureID","timepoint")],by=c("ID"="final_MRID"))

row.names(virus_ko_group) <- virus_ko_group[,1]
virus_ko_group$timepoint <- factor(virus_ko_group$timepoint,
                                 levels = c("baseline","followup"))
paired_virus_ko_matrix <- virus_ko_group[,-c(1,(ncol(virus_ko_group)-1),
                                         ncol(virus_ko_group))]
set.seed(123)
virus_ko_timepoint <- adonis2(paired_virus_ko_matrix ~ timepoint,  
                            data = virus_ko_group, permutations = 1000, 
                            method="bray");virus_ko_timepoint

virus_ko_timepoint_pairwise <- pairwiseAdonis::pairwise.adonis2(paired_virus_ko_matrix ~ timepoint, 
                                                              data = virus_ko_group, 
                                                              strata = 'pureID',
                                                              nperm = 1000)
#bac_adonis <- paste0("adonis R2: ",round(bac_timepoint$R2[1],2), 
#                        "; P-value: ", bac_timepoint$`Pr(>F)`[1])
#bac_dbcan2_timepoint <- paste0("adonis R2: ",sprintf("%.3g", signif(bac_dbcan2_timepoint$R2[1], 3)), 
#                       "; P-value: ",sprintf("%.3g", signif(bac_dbcan2_timepoint$`Pr(>F)`[1], 3)))
virus_ko_adonis <- paste0("adonis R2: ",sprintf("%.3g", signif(virus_ko_timepoint$R2[1], 3)), 
                        "; P-value: <0.001")
virus_ko_adonis 


paired_virus_ko_beta_diversity  <- paired_virus_ko_beta_diversity  %>% 
  cmdscale(k = 2, eig = T)
mds_point <- data.frame(paired_virus_ko_beta_diversity$points)  
eig <- paired_virus_ko_beta_diversity$eig

mds_point <- mds_point %>% 
  rownames_to_column(var = "ID")

mds_point <- left_join(mds_point,total_reflection[,c(2:4)],by=c("ID"="final_MRID"))


library(ggExtra)
virus_ko_paired_distance1 <- ggplot(mds_point, aes(X1, X2, color = timepoint)) +
  geom_point(size = 1.5, alpha = 1) +
  scale_color_manual(values = c("#7AC6D2","#3D90D7"))+
  geom_line(aes(group = pureID), color = "gray50", alpha = 0.1) + 
  labs(x = paste("PCoA 1 (", format(100*eig[1]/sum(eig), digits = 4), "%)",sep = ""), 
       y = paste("PCoA 2 (", format(100*eig[2]/sum(eig), digits = 4), "%)",sep = ""),
       caption = virus_ko_adonis) + 
  theme_bw() + 
  theme(text = element_text(size=12), aspect.ratio = 1)+
  stat_ellipse(data=mds_point,
               geom = "polygon",
               level=0.9, 
               linetype = 1, 
               linewidth=0.5, 
               aes(fill=timepoint), 
               alpha=0.3,
               show.legend = T)+
  scale_fill_manual(values=c("#7AC6D2","#3D90D7"))+
  theme(legend.position="bottom");virus_ko_paired_distance1 

virus_ko_paired_distance2 <- ggMarginal(
  virus_ko_paired_distance1  ,
  type = "histogram",
  margins='both',
  size=3.5,
  groupColour=F,
  groupFill=T
);virus_ko_paired_distance2

ggsave(plot = virus_ko_paired_distance2,
       filename = "E:/study/fdu/project/gutmicrobiota/data/001difference/virus_KO_paired_distance.pdf",
       w= 8,
       h= 10)

ggsave(plot = virus_ko_paired_distance2,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/virus_KO_paired_distance.pdf",
       w= 8,
       h= 10)

####-------{01.02.02.07 ARGs mergares}-------
mergares_RPKG <- as.data.frame(mergares_RPKG)

paired_mergares_RPKG <- mergares_RPKG %>% 
  dplyr::select(c(intersect(names(mergares_RPKG),final_pairedid)))

paired_mergares_RPKG  <- paired_mergares_RPKG %>% t() %>% as.data.frame()
# 删除全是0的行
paired_mergares_RPKG <- paired_mergares_RPKG[rowSums(paired_mergares_RPKG != 0) > 0, ]
# 删除全是0的列
paired_mergares_RPKG <- paired_mergares_RPKG[, colSums(paired_mergares_RPKG != 0) > 0]

paired_mergares_RPKG_beta_diversity <- vegdist(paired_mergares_RPKG, method = "bray",na.rm = T)

mergares_RPKG_group <- mergares_RPKG %>% 
  dplyr::select(c(intersect(names(mergares_RPKG),final_pairedid))) %>% 
  t() %>% as.data.frame() %>% rownames_to_column(var = "ID") %>% 
  left_join(.,total_reflection[,c("final_MRID","pureID","timepoint")],by=c("ID"="final_MRID"))

row.names(mergares_RPKG_group) <- mergares_RPKG_group[,1]
mergares_RPKG_group$timepoint <- factor(mergares_RPKG_group$timepoint,
                                 levels = c("baseline","followup"))
paired_mergares_RPKG_matrix <- mergares_RPKG_group[,-c(1,(ncol(mergares_RPKG_group)-1),
                                         ncol(mergares_RPKG_group))]
set.seed(123)
mergares_RPKG_timepoint <- adonis2(paired_mergares_RPKG_matrix ~ timepoint,  
                            data = mergares_RPKG_group, permutations = 1000, 
                            method="bray");mergares_RPKG_timepoint

mergares_RPKG_timepoint_pairwise <- pairwiseAdonis::pairwise.adonis2(paired_mergares_RPKG_matrix ~ timepoint, 
                                                              data = mergares_RPKG_group, 
                                                              strata = 'pureID',
                                                              nperm = 1000)
#bac_adonis <- paste0("adonis R2: ",round(bac_timepoint$R2[1],2), 
#                        "; P-value: ", bac_timepoint$`Pr(>F)`[1])
#bac_dbcan2_timepoint <- paste0("adonis R2: ",sprintf("%.3g", signif(bac_dbcan2_timepoint$R2[1], 3)), 
#                       "; P-value: ",sprintf("%.3g", signif(bac_dbcan2_timepoint$`Pr(>F)`[1], 3)))
mergares_RPKG_adonis <- paste0("adonis R2: ",sprintf("%.3g", signif(mergares_RPKG_timepoint$R2[1], 3)), 
                        "; P-value: <0.001")
mergares_RPKG_adonis 

paired_mergares_RPKG_beta_diversity  <- paired_mergares_RPKG_beta_diversity  %>% 
  cmdscale(k = 2, eig = T)
mds_point <- data.frame(paired_mergares_RPKG_beta_diversity$points)  
eig <- paired_mergares_RPKG_beta_diversity$eig

mds_point <- mds_point %>% 
  rownames_to_column(var = "ID")

mds_point <- left_join(mds_point,total_reflection[,c(2:4)],by=c("ID"="final_MRID"))


library(ggExtra)
mergares_RPKG_paired_distance1 <- ggplot(mds_point, aes(X1, X2, color = timepoint)) +
  geom_point(size = 1.5, alpha = 1) +
  scale_color_manual(values = c("#7AC6D2","#3D90D7"))+
  geom_line(aes(group = pureID), color = "gray50", alpha = 0.1) + 
  labs(x = paste("PCoA 1 (", format(100*eig[1]/sum(eig), digits = 4), "%)",sep = ""), 
       y = paste("PCoA 2 (", format(100*eig[2]/sum(eig), digits = 4), "%)",sep = ""),
       caption = mergares_RPKG_adonis) + 
  theme_bw() + 
  theme(text = element_text(size=12), aspect.ratio = 1)+
  stat_ellipse(data=mds_point,
               geom = "polygon",
               level=0.9, 
               linetype = 1, 
               linewidth=0.5, 
               aes(fill=timepoint), 
               alpha=0.3,
               show.legend = T)+
  scale_fill_manual(values=c("#7AC6D2","#3D90D7"))+
  theme(legend.position="bottom");mergares_RPKG_paired_distance1 

mergares_RPKG_paired_distance2 <- ggMarginal(
  mergares_RPKG_paired_distance1  ,
  type = "histogram",
  margins='both',
  size=3.5,
  groupColour=F,
  groupFill=T
);mergares_RPKG_paired_distance2

ggsave(plot = mergares_RPKG_paired_distance2 ,
       filename = "E:/study/fdu/project/gutmicrobiota/data/001difference/ARGs_mergas_RPKG_paired_distance.pdf",
       w= 8,
       h= 10)

ggsave(plot = mergares_RPKG_paired_distance2 ,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/ARGs_mergas_RPKG_paired_distance.pdf",
       w= 8,
       h= 10)

##pairedwise.adnosis2
#bac
set.seed(123)
bac_timepoint_paired <- pairwiseAdonis::pairwise.adonis2(paired_bac_matrix ~ timepoint, 
                                                         data = bac_group, 
                                                         strata = 'pureID',
                                                         nperm = 1000);bac_timepoint_paired
#euk
set.seed(123)
euk_timepoint_pairwise <- pairwiseAdonis::pairwise.adonis2(paired_euk_matrix ~ timepoint, 
                                                           data = euk_group, 
                                                           strata = 'pureID',
                                                           nperm = 1000);euk_timepoint_pairwise 
#virus
set.seed(123)
virus_timepoint_pairwise <- pairwiseAdonis::pairwise.adonis2(paired_virus_matrix ~ timepoint, 
                                                             data = virus_group, 
                                                             strata = 'pureID',
                                                             nperm = 1000);virus_timepoint_pairwise
#bac_dbcan2
set.seed(123)
bac_dbcan2_timepoint_pairwise <- pairwiseAdonis::pairwise.adonis2(paired_bac_dbcan2_matrix ~ timepoint, 
                                                                  data = bac_dbcan2_group, 
                                                                  strata = 'pureID',
                                                                  nperm = 1000);bac_dbcan2_timepoint_pairwise
#bac_hmm
set.seed(123)
bac_hmm_timepoint_pairwise <- pairwiseAdonis::pairwise.adonis2(paired_bac_hmm_matrix ~ timepoint, 
                                                               data = bac_hmm_group, 
                                                               strata = 'pureID',
                                                               nperm = 1000);bac_hmm_timepoint_pairwise
#bac_merops
set.seed(123)
bac_merops_timepoint_pairwise <- pairwiseAdonis::pairwise.adonis2(paired_bac_merops_matrix ~ timepoint, 
                                                               data = bac_merops_group, 
                                                               strata = 'pureID',
                                                               nperm = 1000);bac_merops_timepoint_pairwise

#euk_ko
set.seed(123)
euk_ko_timepoint_pairwise <- pairwiseAdonis::pairwise.adonis2(paired_euk_ko_matrix ~ timepoint, 
                                                              data = euk_ko_group, 
                                                              strata = 'pureID',
                                                              nperm = 1000);euk_ko_timepoint_pairwise

#virus_ko
set.seed(123)
virus_ko_timepoint_pairwise <- pairwiseAdonis::pairwise.adonis2(paired_virus_ko_matrix ~ timepoint, 
                                                                data = virus_ko_group, 
                                                                strata = 'pureID',
                                                                nperm = 1000);virus_ko_timepoint_pairwise

#mergares_RPKG
set.seed(123)
mergares_RPKG_timepoint_pairwise <- pairwiseAdonis::pairwise.adonis2(paired_mergares_RPKG_matrix ~ timepoint, 
                                                                     data = mergares_RPKG_group, 
                                                                     strata = 'pureID',
                                                                     nperm = 1000);mergares_RPKG_timepoint_pairwise

save.image("E:/study/fdu/project/gutmicrobiota/data/001difference/001difference3.Rdata")
save.image("E:/study/fdu/project/gutmicrobiota/total_code/01difference/001difference3.Rdata")



###-------{01.03  Procrustes Analysis}------------------------
rm(list=ls())
load("E:/study/fdu/project/gutmicrobiota/total_code/01difference/001difference_final_GM_alpha_beta_total0422.Rdata")
library(tidyverse)
library(vegan)

# preprocess
bac_species <- bac_species %>% column_to_rownames(var = "ID") %>% as.data.frame()
Euk_species <- Euk_species %>% column_to_rownames(var = "ID") %>% as.data.frame()
virus <- virus %>% column_to_rownames(var = "ID") %>% as.data.frame()

feature_list <- c("bac","fungi","virus",
                  "bac_hmm","bac_dbcan2","bac_merops",
                  "fungi_ko","virus_ko","ARGs")
data_list <- list(bac_species,Euk_species,virus,
                  bac_dbcan2,bac_hmm,bac_merops,
                  euk_ko,virus_ko,mergares_RPKG)

Procrustes_res <- data.frame()
#loop
for(i in 1:length(feature_list)){
  for(j in 1:length(feature_list)){
    if(i != j){
      tmp1 <- data_list[i] %>% as.data.frame()
      tmp2 <- data_list[j] %>% as.data.frame()
      
      samples <- c(intersect(names(tmp1),names(tmp2)))
      
      tmp1 <- tmp1 %>% 
        dplyr::select(c(samples)) %>% t() %>% as.data.frame()
      tmp2 <- tmp2 %>% 
        dplyr::select(c(samples)) %>% t() %>% as.data.frame()
      
      # 删除全是0的行
      tmp1 <- tmp1[rowSums(tmp1 != 0) > 0, ]
      # 删除全是0的列
      tmp1 <- tmp1[, colSums(tmp1 != 0) > 0]
      
      # 删除全是0的行
      tmp2 <- tmp1[rowSums(tmp2 != 0) > 0, ]
      # 删除全是0的列
      tmp2 <- tmp1[, colSums(tmp2 != 0) > 0]
      
      tmp1.dist <- vegdist(tmp1, method = "bray",na.rm = T)
      tmp2.dist <- vegdist(tmp2, method = "bray",na.rm = T)
      
      tmp1.mds <- monoMDS(tmp1.dist)
      tmp2.mds <- monoMDS(tmp2.dist)
      
      set.seed(123)
      tmp_pro <- protest(tmp1.mds,tmp2.mds, permutations = 999)
      
      tmp_res <- data.frame( feature1=feature_list[i],
                             feature2=feature_list[j],
                             "M2"= tmp_pro$ss,
                             "p"= tmp_pro$signif)
      Procrustes_res <- bind_rows(Procrustes_res,tmp_res)
    }
  }
}

Procrustes_res$BH <- p.adjust(Procrustes_res$p,method = "BH")

Procrustes_res <- Procrustes_res %>%
  mutate( sig = case_when(
    BH <0.0001 & M2 < 0.3  ~ "***",
    BH <0.001 & M2 < 0.3 ~ "**",
    BH < 0.05 & M2 < 0.3 ~ "*",
    TRUE ~ ""
  ))

Procrustes_res$feature1 <- factor(Procrustes_res$feature1,
                                       levels = c("bac","bac_hmm","bac_dbcan2","bac_merops",
                                                  "fungi","fungi_ko","virus","virus_ko",
                                                  "ARGs"))

Procrustes_res$feature2 <- factor(Procrustes_res$feature2,
                                       levels = c("bac","bac_hmm","bac_dbcan2","bac_merops",
                                                  "fungi","fungi_ko","virus","virus_ko",
                                                  "ARGs"))


Procrustes_plt <- ggplot(data = Procrustes_res, aes(feature1, feature2))+
  geom_tile(aes(fill = M2))+
  scale_fill_gradient2(midpoint = 0.3,
                       low = '#D34C26',
                       mid="white",
                       high = '#ADCCC7',
                       name = 'M2')+
  #   geom_text(aes(label=stars, color=value), size=8) + scale_colour_gradient(low="grey30", high="white", guide="none") +
  geom_text(aes(label=sig), color="black", size=3) + 
  scale_y_discrete(position = "left")+
  #scale_x_discrete(limits = c("M11","M10","M9","M8","M7","M6","M5","M4","M3","M2","M1"))+
  labs(y=NULL, x=NULL, fill="M2") + 
  ggtitle("")+
  theme_minimal()  + 
  theme(panel.grid.major=element_blank(),
        axis.text.x=element_text(angle = 30, hjust = 1,size = 10),
        axis.text.y=element_text(angle = 0, hjust = 0.5,size = 8)) ; Procrustes_plt

ggsave(plot = Procrustes_plt,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/Procrustes_plt.pdf",
       h=3,
       w=3.5)

write.csv(Procrustes_res,
          "E:/study/fdu/project/gutmicrobiota/total_code/01difference/Procrustes_res.csv",
          row.names = F)

save.image("E:/study/fdu/project/gutmicrobiota/total_code/01difference/Procrustes_res.Rdata")









###-------{01.04  sv preprocess and similarity}------------------------
rm(list=ls())
library(tidyverse)
#sv preprocess
dsv <- data.table::fread("E:/study/fdu/project/gutmicrobiota/data/sv/final_dsgv.csv")%>% 
  as.data.frame() 
vsv <- data.table::fread("E:/study/fdu/project/gutmicrobiota/data/sv/final_vsgv.csv") %>%
  as.data.frame() 

humgut <- data.table::fread("E:/study/fdu/project/gutmicrobiota/data/sv/HumGut.tsv") %>% 
  as.data.frame() %>% dplyr::select(c("gtdbtk_organism_name","ncbi_organism_name","genome_file")) %>% 
  mutate(genomeID = gsub(".fna.gz","",genome_file))

load("E:/study/fdu/project/gutmicrobiota/data/001difference/00sampleinfo.Rdata")

total_reflection$rawid <- gsub("^X","",total_reflection$rawid)
total_reflection$rawid <- gsub("\\.","-",total_reflection$rawid)

dsv <- left_join(dsv,total_reflection[,1:4],by=c("V1"="rawid"))
vsv <- left_join(vsv,total_reflection[,1:4],by=c("V1"="rawid"))

dsv <- dsv[,c(103941,103942,103943,2:103940)]
vsv <- vsv[,c(61087,61088,61089,2:61086)]


bac_prevalence <- openxlsx::read.xlsx("E:/study/fdu/project/gutmicrobiota/data/001difference/microbiota_prevalance.xlsx",sheet = 1) 

length(intersect(unique(humgut$gtdbtk_organism_name),bac_prevalence$Variable))

pair_labels <- total_reflection %>% 
  dplyr::select(c(2,3)) %>% 
  filter(final_MRID %in% final_pairedid) %>% 
  group_by(pureID) %>%
  mutate(sample_num = paste0("sample", row_number())) %>%
  ungroup() %>%
  pivot_wider(
    id_cols = pureID,
    names_from = sample_num,
    values_from = final_MRID
  ) %>% 
  filter(!is.na(pureID) & !is.na(sample1) & !is.na(sample2))

#1.至少在5对配对样本中存在
#2.全体样本中具有10%流行率
sv_filter <- function(dt, 
                        id_vars = c("final_MRID", "pureID", "timepoint"),
                        min_pairs = 5, 
                        min_prevalence = 0.1) {
  # 参数验证
  if (!is.data.table(dt)) stop("Input must be a data.table")
  if (!all(id_vars %in% names(dt))) stop("Missing required ID columns")
  
  # 内存优化：使用引用操作避免数据复制
  long_dt <- melt(
    dt,
    id.vars = id_vars,
    variable.name = "var",
    value.name = "value",
    variable.factor = FALSE  # 避免生成因子变量节省内存
  )
  
  # 有效性标记（直接修改列避免副本）
  long_dt[, is_valid := fifelse(value == 0 | is.na(value), 0L, 1L)]
  
  # 条件1：配对有效性计算（使用按引用分组计算）
  pair_valid <- long_dt[
    , .(both_valid = all(is_valid == 1L)), 
    by = .(var, pureID)
  ][
    , .(valid_pairs = sum(both_valid)), 
    by = var
  ]
  
  # 条件2：全体样本流行率（使用快速聚合）
  overall_prevalence <- long_dt[
    , .(prevalence = mean(is_valid == 1L)), 
    by = var
  ]
  
  # 合并结果并筛选（使用键加速合并）
  setkeyv(pair_valid, "var")
  setkeyv(overall_prevalence, "var")
  
  result <- pair_valid[overall_prevalence, nomatch = 0][
    valid_pairs >= min_pairs & prevalence >= min_prevalence
  ][
    order(-valid_pairs, -prevalence)
  ]
  
  # 清理中间对象（重要！释放内存）
  rm(long_dt)
  gc()
  
  return(result)
}

library(data.table)
setDT(dsv)
setDT(vsv)
dsv.prevalence <- sv_filter(dsv,
                            id_vars = c("final_MRID", "pureID", "timepoint"),
                            min_pairs = 5, 
                            min_prevalence = 0.1)

vsv.prevalence <- sv_filter(vsv, 
                            id_vars = c("final_MRID", "pureID", "timepoint"),
                            min_pairs = 5, 
                            min_prevalence = 0.1)
  
fwrite(dsv.prevalence,"E:/study/fdu/project/gutmicrobiota/total_code/01difference/dsv_prevalence.csv") 
fwrite(vsv.prevalence,"E:/study/fdu/project/gutmicrobiota/total_code/01difference/vsv_prevalence.csv") 


vsv_need <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/01difference/vsv_prevalence.csv") %>% 
  filter(prevalence > 0.1) %>% 
  tidyr::separate(  col = var,         # 要拆分的列
                    into = c("genomeID", "location"),  # 新列名
                    sep = ":",             # 分隔符
                    remove = FALSE         # 保留原始列
                    ) %>% 
  left_join(.,humgut[,c(1,2,4)],by=c("genomeID"="genomeID"))

dsv_need <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/01difference/dsv_prevalence.csv") %>% 
  filter(prevalence > 0.1) %>% 
  tidyr::separate(  col = var,         # 要拆分的列
                    into = c("genomeID", "location"),  # 新列名
                    sep = ":",             # 分隔符
                    remove = FALSE         # 保留原始列
  ) %>% 
  left_join(.,humgut[,c(1,2,4)],by=c("genomeID"="genomeID"))


length(unique(vsv_need$ncbi_organism_name))
unique(vsv_need$ncbi_organism_name)
unique(vsv_need$gtdbtk_organism_name) #24

length(unique(dsv_need$ncbi_organism_name))
unique(dsv_need$ncbi_organism_name)
unique(dsv_need$gtdbtk_organism_name) #12

unique(c(dsv_need$gtdbtk_organism_name,vsv_need$gtdbtk_organism_name))
intersect(unique(c(dsv_need$gtdbtk_organism_name,vsv_need$gtdbtk_organism_name)),bac_prevalence$Variable)

dsv_input <- dsv[, c("final_MRID", "pureID", "timepoint",dsv_need$var), with = FALSE]
vsv_input <- vsv[, c("final_MRID", "pureID", "timepoint",vsv_need$var), with = FALSE]

fwrite(dsv_input,"E:/study/fdu/project/gutmicrobiota/total_code/01difference/dsv_input.csv") 
fwrite(vsv_input,"E:/study/fdu/project/gutmicrobiota/total_code/01difference/vsv_input.csv") 

save.image(file = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/svprofile.Rdata")


##--------------{brief profile}--------------------------------
rm(list=ls())
library(tidyverse)
dsv_input <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/01difference/dsv_input.csv")
vsv_input <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/01difference/vsv_input.csv")
load("E:/study/fdu/project/gutmicrobiota/data/001difference/00sampleinfo.Rdata")
humgut <- data.table::fread("E:/study/fdu/project/gutmicrobiota/data/sv/HumGut.tsv") %>% 
  as.data.frame() %>% dplyr::select(c("gtdbtk_organism_name","ncbi_organism_name","genome_file")) %>% 
  mutate(genomeID = gsub(".fna.gz","",genome_file))
vsv_need <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/01difference/vsv_prevalence.csv") %>% 
  filter(prevalence > 0.1) %>% 
  tidyr::separate(  col = var,         # 要拆分的列
                    into = c("genomeID", "location"),  # 新列名
                    sep = ":",             # 分隔符
                    remove = FALSE         # 保留原始列
  ) %>% 
  left_join(.,humgut[,c(1,2,4)],by=c("genomeID"="genomeID"))

dsv_need <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/01difference/dsv_prevalence.csv") %>% 
  filter(prevalence > 0.1) %>% 
  tidyr::separate(  col = var,         # 要拆分的列
                    into = c("genomeID", "location"),  # 新列名
                    sep = ":",             # 分隔符
                    remove = FALSE         # 保留原始列
  ) %>% 
  left_join(.,humgut[,c(1,2,4)],by=c("genomeID"="genomeID"))

unique(vsv_need$gtdbtk_organism_name) #24
unique(dsv_need$gtdbtk_organism_name) #12
intersect(unique(vsv_need$gtdbtk_organism_name),unique(dsv_need$gtdbtk_organism_name)) #12

vsv_need <- vsv_need %>% 
  mutate(final_organism_name = ifelse(grepl("g__",gtdbtk_organism_name),ncbi_organism_name,gtdbtk_organism_name),
         location_num = 1 + str_count(location, ";"))
vsv_need$final_organism_name <- gsub("^s__","",vsv_need$final_organism_name)

dsv_need <- dsv_need %>% 
  mutate(final_organism_name = ifelse(grepl("g__",gtdbtk_organism_name),ncbi_organism_name,gtdbtk_organism_name),
         location_num = 1 + str_count(location, ";"))
dsv_need$final_organism_name <- gsub("^s__","",dsv_need$final_organism_name)

dsv_input[is.na(dsv_input)] <- 0
vsv_input[is.na(vsv_input)] <- 0

sv_need <- vsv_need[,c("final_organism_name","location_num")] %>% mutate(sv = "vsv") %>% 
  bind_rows(.,dsv_need[,c("final_organism_name","location_num")] %>% mutate(sv = "dsv") ) %>% 
  group_by(final_organism_name, sv) %>%
  summarise(total_location = sum(location_num, na.rm = TRUE), .groups = "drop")

sv_need <- sv_need %>%
  arrange(desc(total_location))

sv_need <- sv_need %>%
  group_by(final_organism_name) %>%
  mutate(
    total_sv = sum(total_location[sv %in% c("dsv", "vsv")], na.rm = TRUE)
  ) %>%
  ungroup()

sv_need <- sv_need %>%
  arrange(desc(total_sv))

sp_sorted <- sv_need %>% filter(sv == "vsv") %>% pull(final_organism_name)

sv_need$final_organism_name <- factor(sv_need$final_organism_name,
                                      levels = c(sp_sorted))

sv_need$sv <- factor(sv_need$sv ,levels = c("vsv","dsv"))

library(ggplot2)
library(viridis)
library(hrbrthemes)
brief1 <- ggplot(sv_need, aes(fill=sv, y=total_location, x=final_organism_name)) + 
  geom_bar(position="stack", stat="identity") +
  scale_fill_viridis(discrete = T) +
  theme_classic() +
  labs(x="",y="Number of SVs")+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1))

sv_total <-  sv_need[,2:3] %>%
  group_by(sv) %>%
  summarise(final_total_sv = sum(total_location, na.rm = TRUE), .groups = "drop")

sv_total  <- sv_total %>% 
  arrange(desc(sv)) %>%
  mutate(prop = final_total_sv / sum(sv_total$final_total_sv) *100) %>%
  mutate(ypos = cumsum(prop)- 0.5*prop )

sv_total$sv <- factor(sv_total$sv ,levels = c("vsv","dsv"))

brief2 <-  ggplot(sv_total, aes(x="", y=prop, fill=sv)) +
  geom_bar(stat="identity", width=1, color="white") +
  coord_polar("y", start=0) +
  scale_fill_viridis(discrete = T) +
  theme_void() + 
  theme(legend.position="none") +
  geom_text(aes(y = ypos, label = sv), color = "white", size=10)

ggsave(plot = brief1,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/sv_brief1.pdf",
       w=10,
       h=5)
ggsave(plot = brief2,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/sv_brief2.pdf",
       w=3,
       h=3)
save.image("E:/study/fdu/project/gutmicrobiota/total_code/01difference/sv_brief.Rdata")

##--------------{general dissimilarity}--------------------------------
rm(list=ls())
library(tidyverse)
library(vegan)
load("E:/study/fdu/project/gutmicrobiota/total_code/01difference/sv_brief.Rdata")

paired_dsv_input <- dsv_input %>% 
  filter(!is.na(final_MRID)) %>% 
  filter(final_MRID %in% final_pairedid)

paired_vsv_input <- vsv_input %>%
  filter(!is.na(final_MRID)) %>% 
  filter(final_MRID %in% final_pairedid)

rownames(paired_dsv_input) <- paired_dsv_input[,1]
paired_dsv_input <- paired_dsv_input[,-c(1:3)]


rownames(paired_vsv_input) <- paired_vsv_input[,1]
paired_vsv_input <- paired_vsv_input[,-c(1:3)]


# 删除全是0的行
paired_dsv_input <- paired_dsv_input[rowSums(paired_dsv_input != 0) > 0, ]
# 删除全是0的列
paired_dsv_input <- paired_dsv_input[, colSums(paired_dsv_input != 0) > 0]

# 删除全是0的行
paired_vsv_input <- paired_vsv_input[rowSums(paired_vsv_input != 0) > 0, ]
# 删除全是0的列
paired_vsv_input <- paired_vsv_input[, colSums(paired_vsv_input != 0) > 0]

paired_dsv_canberra <- vegdist(paired_dsv_input, method = "canberra")
paired_vsv_canberra <- vegdist(paired_vsv_input, method = "canberra")

dsv_adnosis_input <- dsv_input %>% filter(final_MRID %in% final_pairedid)
remove_zero_rows_cols <- function(df) {
  # 获取数据框维度
  n_col <- ncol(df)
  n_row <- nrow(df)
  
  # 如果数据不足4列，直接返回原始数据（无需处理）
  if (n_col < 4) {
    message("数据框少于4列，未进行任何处理")
    return(df)
  }
  
  # 确定待检查列范围（第4列到最后）
  check_cols <- 4:n_col
  
  # 计算行保留条件（后续列不全为零）
  row_nonzero <- rowSums(df[, check_cols, drop = FALSE] != 0) > 0
  # 计算列保留条件（后续列不全为零）
  col_nonzero <- colSums(df[row_nonzero, check_cols, drop = FALSE] != 0) > 0
  
  # 创建最终列索引（前三列 + 保留的后续列）
  keep_cols <- c(1:3, check_cols[col_nonzero])
  
  # 返回处理后的数据框
  df[row_nonzero, keep_cols, drop = FALSE]
}

dsv_adnosis_input <- remove_zero_rows_cols(dsv_adnosis_input)

row.names(dsv_adnosis_input) <- dsv_adnosis_input[,1]
dsv_adnosis_input$timepoint <- factor(dsv_adnosis_input$timepoint,
                              levels = c("baseline","followup"))
paired_dsv_matrix <- dsv_adnosis_input[,-c(1:3)]


set.seed(123)
dsv_timepoint <- adonis2(paired_dsv_matrix ~ timepoint,  
                         data = dsv_adnosis_input, permutations = 1000, 
                         method="canberra");dsv_timepoint
dsv_adonis <- paste0("adonis2 R2: ",sprintf("%.3g", signif(dsv_timepoint$R2[1], 3)), 
                     "; P-value: <0.001")
dsv_adonis


paired_dsv_canberra  <- paired_dsv_canberra  %>% 
  cmdscale(k = 2, eig = T) #pcoa
mds_point <- data.frame(paired_dsv_canberra$points)  
eig <- paired_dsv_canberra$eig

# 箭头(可选)
#fit <- envfit(paired_bac_species_beta_diversity , paired_bac_species, permutations = 1000)   # 为节约时间，改成10次
#fit_val <- scores(fit, display = c("vectors"))
#fit_val <- fit_val*ordiArrowMul(fit_val,fill=.2)  # 缩放箭头
#fit_val <- cbind(fit_val,fit$vectors$r)
#fit_val <- fit_val[order(-fit_val[,3]),] # 对矩阵进行排序

mds_point <- mds_point %>% 
  rownames_to_column(var = "ID")

mds_point <- left_join(mds_point,total_reflection[,c(2:4)],by=c("ID"="final_MRID"))


library(ggrepel)
library(ggExtra)
dsv_paired_distance1 <- ggplot(mds_point, aes(X1, X2, color = timepoint)) +
  geom_point(size = 1.5, alpha = 1) +
  scale_color_manual(values = c("#7AC6D2","#3D90D7"))+
  geom_line(aes(group = pureID), color = "gray50", alpha = 0.1) + 
  labs(x = paste("PCoA 1 (", format(100*eig[1]/sum(eig), digits = 4), "%)",sep = ""), 
       y = paste("PCoA 2 (", format(100*eig[2]/sum(eig), digits = 4), "%)",sep = ""),
       caption = dsv_adonis) + 
  theme_bw() + 
  theme(text = element_text(size=12), aspect.ratio = 1)+
  stat_ellipse(data=mds_point,
               geom = "polygon",
               level=0.9, 
               linetype = 1, 
               linewidth=0.5, 
               aes(fill=timepoint), 
               alpha=0.3,
               show.legend = T)+
  scale_fill_manual(values=c("#7AC6D2","#3D90D7"))+
  theme(legend.position="bottom");dsv_paired_distance1

dsv_paired_distance2 <- ggMarginal(
  dsv_paired_distance1,
  type = "histogram",
  margins='both',
  size=3.5,
  groupColour=F,
  groupFill=T
);dsv_paired_distance2



vsv_adnosis_input <- vsv_input %>% filter(final_MRID %in% final_pairedid)
vsv_adnosis_input <- remove_zero_rows_cols(vsv_adnosis_input)

row.names(vsv_adnosis_input) <- vsv_adnosis_input[,1]
vsv_adnosis_input$timepoint <- factor(vsv_adnosis_input$timepoint,
                                      levels = c("baseline","followup"))
paired_vsv_matrix <- vsv_adnosis_input[,-c(1:3)]

set.seed(123)
vsv_timepoint <- adonis2(paired_vsv_matrix ~ timepoint,  
                         data = vsv_adnosis_input, permutations = 1000, 
                         method="canberra");vsv_timepoint
vsv_adonis <- paste0("adonis2 R2: ",sprintf("%.3g", signif(vsv_timepoint$R2[1], 3)), 
                     "; P-value: <0.001")
vsv_adonis


paired_vsv_canberra  <- paired_vsv_canberra  %>% 
  cmdscale(k = 2, eig = T) #pcoa
mds_point <- data.frame(paired_vsv_canberra$points)  
eig <- paired_vsv_canberra$eig

# 箭头(可选)
#fit <- envfit(paired_bac_species_beta_diversity , paired_bac_species, permutations = 1000)   # 为节约时间，改成10次
#fit_val <- scores(fit, display = c("vectors"))
#fit_val <- fit_val*ordiArrowMul(fit_val,fill=.2)  # 缩放箭头
#fit_val <- cbind(fit_val,fit$vectors$r)
#fit_val <- fit_val[order(-fit_val[,3]),] # 对矩阵进行排序

mds_point <- mds_point %>% 
  rownames_to_column(var = "ID")

mds_point <- left_join(mds_point,total_reflection[,c(2:4)],by=c("ID"="final_MRID"))


library(ggrepel)
library(ggExtra)
vsv_paired_distance1 <- ggplot(mds_point, aes(X1, X2, color = timepoint)) +
  geom_point(size = 1.5, alpha = 1) +
  scale_color_manual(values = c("#7AC6D2","#3D90D7"))+
  geom_line(aes(group = pureID), color = "gray50", alpha = 0.1) + 
  labs(x = paste("PCoA 1 (", format(100*eig[1]/sum(eig), digits = 4), "%)",sep = ""), 
       y = paste("PCoA 2 (", format(100*eig[2]/sum(eig), digits = 4), "%)",sep = ""),
       caption = vsv_adonis) + 
  theme_bw() + 
  theme(text = element_text(size=12), aspect.ratio = 1)+
  stat_ellipse(data=mds_point,
               geom = "polygon",
               level=0.9, 
               linetype = 1, 
               linewidth=0.5, 
               aes(fill=timepoint), 
               alpha=0.3,
               show.legend = T)+
  scale_fill_manual(values=c("#7AC6D2","#3D90D7"))+
  theme(legend.position="bottom");vsv_paired_distance1

vsv_paired_distance2 <- ggMarginal(
  vsv_paired_distance1,
  type = "histogram",
  margins='both',
  size=3.5,
  groupColour=F,
  groupFill=T
);vsv_paired_distance2


ggsave(plot = dsv_paired_distance2,
       filename = "E:/study/fdu/project/gutmicrobiota/data/001difference/dsv_paired_distance.pdf",
       w= 8,
       h= 10)

ggsave(plot = vsv_paired_distance2,
       filename = "E:/study/fdu/project/gutmicrobiota/data/001difference/vsv_paired_distance.pdf",
       w= 8,
       h= 10)

##--------------{individual species dissimilarity}--------------------------------
rm(list=ls())
library(tidyverse)
library(vegan)
load("E:/study/fdu/project/gutmicrobiota/total_code/01difference/sv_brief.Rdata")

dsv_input_included <- dsv_input %>% 
  filter(!is.na(final_MRID)) %>% 
  filter(final_MRID %in% c(final_baseid,final_foid))

vsv_input_included <- vsv_input %>%
  filter(!is.na(final_MRID)) %>% 
  filter(final_MRID %in% c(final_baseid,final_foid))

remove_zero_rows_cols <- function(df) {
  # 获取数据框维度
  n_col <- ncol(df)
  n_row <- nrow(df)
  
  # 如果数据不足4列，直接返回原始数据（无需处理）
  if (n_col < 4) {
    message("数据框少于4列，未进行任何处理")
    return(df)
  }
  
  # 确定待检查列范围（第4列到最后）
  check_cols <- 4:n_col
  
  # 计算行保留条件（后续列不全为零）
  row_nonzero <- rowSums(df[, check_cols, drop = FALSE] != 0) > 0
  # 计算列保留条件（后续列不全为零）
  col_nonzero <- colSums(df[row_nonzero, check_cols, drop = FALSE] != 0) > 0
  
  # 创建最终列索引（前三列 + 保留的后续列）
  keep_cols <- c(1:3, check_cols[col_nonzero])
  
  # 返回处理后的数据框
  df[row_nonzero, keep_cols, drop = FALSE]
}
####dsv
dsv_list <- list() 
dsv_canberra_allsample_list <- list()
unique(dsv_need$final_organism_name)
for( i in 1:length(unique(dsv_need$final_organism_name))){
  genomeID_list <- dsv_need %>% filter(final_organism_name == unique(dsv_need$final_organism_name)[i]) %>% 
    pull("genomeID")
  ID_need <- c("final_MRID","pureID","timepoint",genomeID_list)
  tmp_dsv_df <- dsv_input_included %>% dplyr::select(contains(ID_need))
  dsv_list[[i]] <- tmp_dsv_df
  
  tmp_dsv_df <- remove_zero_rows_cols(tmp_dsv_df)
  rownames(tmp_dsv_df) <- tmp_dsv_df[,1]
  if (i != 12){
      tmp_dsv_df <- tmp_dsv_df[,-c(1:3)]
      tmp_dsv_allsample  <- vegdist(tmp_dsv_df, method = "canberra") %>% as.matrix()
      dsv_canberra_allsample_list[[i]] <- tmp_dsv_allsample
  }else{
      tmp_dsv_matrix <- matrix(tmp_dsv_df[,4], ncol = 1)    # 单列矩阵
      rownames(tmp_dsv_matrix) <- tmp_dsv_df[,1]               # 设置行名
      tmp_dsv_allsample  <- vegdist(tmp_dsv_matrix, method = "canberra") %>% as.matrix()
      dsv_canberra_allsample_list[[i]] <- tmp_dsv_allsample
  }

}

vsv_list <- list() 
vsv_canberra_allsample_list <- list()
unique(vsv_need$final_organism_name)
for( i in 1:length(unique(vsv_need$final_organism_name))){
  genomeID_list <- vsv_need %>% filter(final_organism_name == unique(vsv_need$final_organism_name)[i]) %>% 
    pull("genomeID")
  ID_need <- c("final_MRID","pureID","timepoint",genomeID_list)
  tmp_vsv_df <- vsv_input_included %>% dplyr::select(contains(ID_need))
  vsv_list[[i]] <- tmp_vsv_df
  
  tmp_vsv_df <- remove_zero_rows_cols(tmp_vsv_df)
  rownames(tmp_vsv_df) <- tmp_vsv_df[,1]
  tmp_vsv_df <- tmp_vsv_df[,-c(1:3)]
  tmp_vsv_allsample  <- vegdist(tmp_vsv_df, method = "canberra") %>% as.matrix()
  vsv_canberra_allsample_list[[i]] <- tmp_vsv_allsample
}

###-------{01.05  difference between paired samples and unpaired samples}------------------------

get_distance_stats <- function(data, beta, total_reflection, paired_ids) {
  # 加载必要库
  require(tidyverse)
  
  # 获取距离矩阵
  dist_matrix <- as.matrix(beta)
  
  # 创建样本映射表：样本ID -> pureID
  sample_map <- data %>%
    as.data.frame() %>%
    dplyr::select(c("final_MRID","pureID","timepoint")) %>%
    dplyr::filter(!is.na(pureID)) %>% 
    dplyr::filter(final_MRID %in% colnames(beta))
  
  names(sample_map)[1] <- "sample"
  
  # 仅保留指定配对的样本
  sample_map_paired <- sample_map %>%
    dplyr::filter(sample %in% paired_ids)
  
  # === 1. 提取配对样本距离 ===
  paired_data <- sample_map_paired %>%
    dplyr::group_by(pureID) %>%
    dplyr::mutate(sample_num = paste0("sample", row_number())) %>%
    dplyr::ungroup() %>%
    tidyr::pivot_wider(
      id_cols = pureID,
      names_from = sample_num,
      values_from = sample
    ) %>%
    # 确保每行有且只有两个配对样本
    dplyr::filter(!is.na(sample1) & !is.na(sample2))
  
  # 计算配对距离
  paired_data$distance <- sapply(1:nrow(paired_data), function(i) {
    s1 <- paired_data$sample1[i]
    s2 <- paired_data$sample2[i]
    dist_matrix[s1, s2]
  })
  
  # 创建配对结果数据框
  paired_df <- paired_data %>%
    dplyr::select(sample1, sample2, distance) %>%
    dplyr::mutate(matched_or_not = "paired")
  
  # === 2. 提取非配对样本距离（所有组合） ===
  # 获取所有pureID和对应的样本列表
  pure_samples <- sample_map %>%
    split(.$pureID) %>%
    purrr::map(~ .x$sample)
  
  # 生成所有可能的pureID组合
  pure_pairs <- combn(names(pure_samples), 2, simplify = FALSE)
  
  # 计算所有不同个体间的样本距离
  unpaired_dist_list <- lapply(pure_pairs, function(pair) {
    samples1 <- pure_samples[[pair[1]]]
    samples2 <- pure_samples[[pair[2]]]
    
    expand.grid(sample1 = samples1, sample2 = samples2, stringsAsFactors = FALSE) %>%
      dplyr::mutate(distance = dist_matrix[cbind(sample1, sample2)])
  })
  
  # 创建非配对结果数据框
  unpaired_df <- dplyr::bind_rows(unpaired_dist_list) %>%
    dplyr::mutate(matched_or_not = "unpaired") %>%
    dplyr::select(sample1, sample2, distance, matched_or_not)
  
  # === 3. 合并结果 ===
  result_df <- dplyr::bind_rows(paired_df, unpaired_df) %>%
    dplyr::select(matched_or_not, sample1, sample2, distance)
  
  return(result_df)
}

total_sv_distance <- data.frame()
for(i in 1:length(vsv_list)){
  tmp_distance_matched_or_not <- get_distance_stats(data = vsv_list[[i]],
                                                beta= vsv_canberra_allsample_list[[i]],
                                                total_reflection=total_reflection,
                                                paired_ids=final_pairedid)
  tmp_distance_matched_or_not <- tmp_distance_matched_or_not %>% as.data.frame() %>% 
    dplyr::select(c("matched_or_not","distance")) %>% 
    mutate(sv_type = "vsv",
           sp = unique(vsv_need$final_organism_name)[i])
  total_sv_distance <- bind_rows(total_sv_distance,tmp_distance_matched_or_not)
}
dim(total_sv_distance)
total_vsv_distance <- total_sv_distance

for(i in 1:length(dsv_list)){
  tmp_distance_matched_or_not <- get_distance_stats(data = dsv_list[[i]],
                                                    beta= dsv_canberra_allsample_list[[i]],
                                                    total_reflection=total_reflection,
                                                    paired_ids=final_pairedid)
  tmp_distance_matched_or_not <- tmp_distance_matched_or_not %>% as.data.frame() %>% 
    dplyr::select(c("matched_or_not","distance")) %>% 
    mutate(sv_type = "dsv",
           sp = unique(dsv_need$final_organism_name)[i])
  total_sv_distance <- bind_rows(total_sv_distance,tmp_distance_matched_or_not)
}
dim(total_sv_distance)

total_sv_distance$matched_or_not <- factor(total_sv_distance$matched_or_not,
                                           levels = c("paired",
                                                      "unpaired"))
total_sv_distance$sv_type <- factor(total_sv_distance$sv_type,
                                    levels = c("vsv","dsv"))

vsv_distance_rank <- total_sv_distance %>%
  filter(sv_type == "vsv", matched_or_not == "paired") %>%
  group_by(sp) %>%
  summarise(median_distance = median(distance, na.rm = TRUE)) %>%
  arrange(median_distance)

sp_order <- vsv_distance_rank$sp
  
total_sv_distance$sp <- factor(total_sv_distance$sp,
                               levels = sp_order )

# sv distances
total_sv_distance_plt<- ggplot(total_sv_distance, aes(x=sp, y=distance, fill=matched_or_not)) + 
  geom_boxplot(outlier.shape = NA)+
  facet_wrap(~sv_type)+coord_flip()+
  scale_fill_manual(values = c("#BF3131","#134B70"))+
  theme_light()+
  theme(strip.background =element_rect(fill="white"))+
  theme(strip.text = element_text(colour = 'black'))+
  labs(x="",y="")+
  guides(fill=guide_legend(title=""));total_sv_distance_plt

ggsave(plot = total_sv_distance_plt,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/total_sv_distance_plt.pdf",
       w=6,
       h=8)

save.image("E:/study/fdu/project/gutmicrobiota/total_code/01difference/sv_paired_unpaired_distance.Rdata")

#1000x permutation wilcox.test FDR
perm_wilcox <- function(x, y, n_perm = 1000, seed = 123) {
  x <- as.numeric(x)
  y <- as.numeric(y)
  
  if (any(is.na(c(x, y)))) stop("Missing values are not allowed.")
  if (length(x) < 2 || length(y) < 2) stop("Each group must have at least 2 values.")
  
  # 原始检验
  raw_p <- wilcox.test(x, y, paired = FALSE)$p.value
  
  # 合并数据
  combined <- c(x, y)
  group_labels <- c(rep(1, length(x)), rep(2, length(y)))
  
  # 存储 permutation p 值
  perm_p_vals <- numeric(n_perm)
  
  set.seed(seed)
  for (i in 1:n_perm) {
    permuted_labels <- sample(group_labels)
    group1 <- combined[permuted_labels == 1]
    group2 <- combined[permuted_labels == 2]
    
    perm_p_vals[i] <- tryCatch(
      wilcox.test(group1, group2, paired = FALSE)$p.value,
      error = function(e) NA
    )
  }
  
  # 计算 permutation-based p 值（经验分布的右尾概率）
  perm_p <- mean(perm_p_vals <= raw_p, na.rm = TRUE)
  
  return(list(
    raw_p = raw_p,
    perm_p = perm_p,
    perm_dist = perm_p_vals,
    FDR = perm_p  # 单基因时 FDR = perm_p
  ))
}
library(dplyr)
library(purrr)
library(tidyr)

perm_wilcox_result_df <- total_sv_distance %>%
  filter(matched_or_not %in% c("paired", "unpaired")) %>%
  group_by(sv_type, sp) %>%
  summarise(
    paired_dist = list(distance[matched_or_not == "paired"]),
    unpaired_dist = list(distance[matched_or_not == "unpaired"]),
    .groups = "drop"
  ) %>%
  mutate(
    n_paired = map_int(paired_dist, length),
    n_unpaired = map_int(unpaired_dist, length),
    test_res = map2(paired_dist, unpaired_dist, possibly(~perm_wilcox(.x, .y, n_perm = 1000), otherwise = list(raw_p = NA, perm_p = NA)))
  ) %>%
  mutate(
    raw_p = map_dbl(test_res, "raw_p"),
    perm_p = map_dbl(test_res, "perm_p")
  ) %>%
  select(sv_type, sp, n_paired, n_unpaired, raw_p, perm_p) %>%
  arrange(perm_p)

perm_wilcox_result_df <- perm_wilcox_result_df %>%
  mutate(FDR = p.adjust(perm_p, method = "fdr"))


stat_df <- perm_wilcox_result_df %>%
  mutate(
    group1 = "paired",
    group2 = "unpaired",
    y.position = 1.05 * max(total_sv_distance$distance),  # 统一位置或按组设定
    label = case_when(
      FDR <0.0001 ~ "***",
      FDR<0.001 ~ "**",
      FDR < 0.05 ~ "*",
      FDR > 0.05 | FDR == 0.05 ~ "",
      is.na(FDR) ~ "")) %>%
  select(sv_type, sp, group1, group2, y.position, FDR, label) %>%
  rename(p.adj = FDR)

write.csv(stat_df,"E:/study/fdu/project/gutmicrobiota/total_code/01difference/sv_paired_unpaired_distance_wilcox_permutation1000.csv",row.names = F)

save.image("E:/study/fdu/project/gutmicrobiota/total_code/01difference/sv_paired_unpaired_distance.Rdata")

###-------{01.06 Procrustes analysis for each sv matrix}------------------------
rm(list=ls())
library(tidyverse)
library(vegan)
load("E:/study/fdu/project/gutmicrobiota/total_code/01difference/sv_brief.Rdata")

remove_zero_rows_cols <- function(df) {
  # 获取数据框维度
  n_col <- ncol(df)
  n_row <- nrow(df)
  
  # 如果数据不足4列，直接返回原始数据（无需处理）
  if (n_col < 4) {
    message("数据框少于4列，未进行任何处理")
    return(df)
  }
  
  # 确定待检查列范围（第4列到最后）
  check_cols <- 4:n_col
  
  # 计算行保留条件（后续列不全为零）
  row_nonzero <- rowSums(df[, check_cols, drop = FALSE] != 0) > 0
  # 计算列保留条件（后续列不全为零）
  col_nonzero <- colSums(df[row_nonzero, check_cols, drop = FALSE] != 0) > 0
  
  # 创建最终列索引（前三列 + 保留的后续列）
  keep_cols <- c(1:3, check_cols[col_nonzero])
  
  # 返回处理后的数据框
  df[row_nonzero, keep_cols, drop = FALSE]
}

dsv_input_included <- dsv_input %>% 
  filter(!is.na(final_MRID)) %>% 
  filter(final_MRID %in% c(final_baseid,final_foid))

vsv_input_included <- vsv_input %>%
  filter(!is.na(final_MRID)) %>% 
  filter(final_MRID %in% c(final_baseid,final_foid))

dsv_list <- list() 
unique(dsv_need$final_organism_name)
for( i in 1:length(unique(dsv_need$final_organism_name))){
  genomeID_list <- dsv_need %>% filter(final_organism_name == unique(dsv_need$final_organism_name)[i]) %>% 
    pull("genomeID")
  ID_need <- c("final_MRID","pureID","timepoint",genomeID_list)
  tmp_dsv_df <- dsv_input_included %>% dplyr::select(contains(ID_need))
  dsv_list[[i]] <- tmp_dsv_df
}

vsv_list <- list() 
unique(vsv_need$final_organism_name)
for( i in 1:length(unique(vsv_need$final_organism_name))){
  genomeID_list <- vsv_need %>% filter(final_organism_name == unique(vsv_need$final_organism_name)[i]) %>% 
    pull("genomeID")
  ID_need <- c("final_MRID","pureID","timepoint",genomeID_list)
  tmp_vsv_df <- vsv_input_included %>% dplyr::select(contains(ID_need))
  vsv_list[[i]] <- tmp_vsv_df
}

sv_total_list <- c(dsv_list,vsv_list)
feature_list <- c(paste0("dsv_",unique(dsv_need$final_organism_name)), 
                  paste0("vsv_",unique(vsv_need$final_organism_name)))
sv_Procrustes_res <- data.frame()
for(i in 1:length(feature_list)){
  for(j in 1:length(feature_list)){
    if(i != j){
      tmp1 <- sv_total_list[[i]] %>% as.data.frame()
      tmp2 <- sv_total_list[[j]] %>% as.data.frame()
      
      samples <- c(intersect(tmp1$final_MRID,tmp2$final_MRID))
      
      tmp1 <- tmp1 %>% 
        filter(final_MRID %in% samples) %>% as.data.frame()
      tmp2 <- tmp2 %>% 
        filter(final_MRID %in% samples) %>% as.data.frame()
      
      #tmp1 <- remove_zero_rows_cols(tmp1)
      #tmp2 <- remove_zero_rows_cols(tmp2)
      
      rownames(tmp1) <- tmp1[,1]
      rownames(tmp2) <- tmp2[,1]
      
      if(feature_list[i] != "dsv_Enterobacter himalayensis" & 
         feature_list[j] != "dsv_Enterobacter himalayensis"){
        tmp1 <- tmp1[,-c(1:3)]
        tmp2 <- tmp2[,-c(1:3)]
        tmp1.dist <- vegdist(tmp1, method = "canberra",na.rm = T) %>% as.matrix()
        tmp2.dist <- vegdist(tmp2, method = "canberra",na.rm = T) %>% as.matrix()
        
        tmp1.mds <- monoMDS(tmp1.dist)
        tmp2.mds <- monoMDS(tmp2.dist)
        
        set.seed(123)
        tmp_pro <- protest(tmp1.mds,tmp2.mds, permutations = 999)
        
        tmp_res <- data.frame( feature1=feature_list[i],
                               feature2=feature_list[j],
                               "M2"= tmp_pro$ss,
                               "p"= tmp_pro$signif)
        sv_Procrustes_res <- bind_rows(sv_Procrustes_res,tmp_res)
        
        
      }else if(feature_list[i] == "dsv_Enterobacter himalayensis"){
        tmp_dsv_matrix <- matrix(tmp1[,4], ncol = 1)    # 单列矩阵
        rownames(tmp_dsv_matrix) <- tmp1[,1]               # 设置行名
        tmp1.dist  <- vegdist(tmp_dsv_matrix, method = "canberra") %>% as.matrix()
        

        tmp2 <- tmp2[,-c(1:3)]
        tmp2.dist <- vegdist(tmp2, method = "canberra",na.rm = T) %>% as.matrix()
        
        tmp1.mds <- monoMDS(tmp1.dist)
        tmp2.mds <- monoMDS(tmp2.dist)
        
        set.seed(123)
        tmp_pro <- protest(tmp1.mds,tmp2.mds, permutations = 999)
        
        tmp_res <- data.frame( feature1=feature_list[i],
                               feature2=feature_list[j],
                               "M2"= tmp_pro$ss,
                               "p"= tmp_pro$signif)
        sv_Procrustes_res <- bind_rows(sv_Procrustes_res,tmp_res)
        
        
      }else if(feature_list[j] == "dsv_Enterobacter himalayensis"){
        tmp_dsv_matrix <- matrix(tmp2[,4], ncol = 1)    # 单列矩阵
        rownames(tmp_dsv_matrix) <- tmp2[,1]               # 设置行名
        tmp2.dist  <- vegdist(tmp_dsv_matrix, method = "canberra") %>% as.matrix()
        
        
        tmp1 <- tmp1[,-c(1:3)]
        tmp1.dist <- vegdist(tmp1, method = "canberra",na.rm = T) %>% as.matrix()
        
        tmp1.mds <- monoMDS(tmp1.dist)
        tmp2.mds <- monoMDS(tmp2.dist)
        
        set.seed(123)
        tmp_pro <- protest(tmp1.mds,tmp2.mds, permutations = 999)
        
        tmp_res <- data.frame( feature1=feature_list[i],
                               feature2=feature_list[j],
                               "M2"= tmp_pro$ss,
                               "p"= tmp_pro$signif)
        sv_Procrustes_res <- bind_rows(sv_Procrustes_res,tmp_res)
        
      }
    }
  }
}

sv_Procrustes_res$BH <- p.adjust(sv_Procrustes_res$p,method = "BH")
sv_Procrustes_res <- sv_Procrustes_res %>%
  mutate( sig = case_when(
    BH <0.0001 & M2 < 0.3  ~ "***",
    BH <0.001 & M2 < 0.3 ~ "**",
    BH < 0.05 & M2 < 0.3 ~ "*",
    TRUE ~ ""
  ))

write.csv(sv_Procrustes_res,
          "E:/study/fdu/project/gutmicrobiota/total_code/01difference/sv_Procrustes_res.csv",
          row.names = F)

save.image("E:/study/fdu/project/gutmicrobiota/total_code/01difference/sv_Procrustes.Rdata")



###-------{01.07  distance matrix classification}------------------------
rm(list=ls())
load("E:/study/fdu/project/gutmicrobiota/total_code/01difference/001difference_final_GM_alpha_beta_total0422.Rdata")
library(tidyverse)
library(vegan)

####-------prepare distance matrix-----------
bac_species <- bac_species %>% 
  column_to_rownames(var = "ID") %>% t() %>% as.data.frame()

Euk_species <- Euk_species %>% 
  column_to_rownames(var = "ID") %>% t() %>% as.data.frame()

virus <- virus %>% 
  column_to_rownames(var = "ID") %>% t() %>% as.data.frame()

bac_func_hmm <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/00normalized_data/bac_hmm.csv",check.names = F) %>% 
  column_to_rownames(var = "gene_function") %>% t() %>% as.data.frame()

bac_func_merops <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/00normalized_data/bac_merops.csv",check.names = F) %>% 
  column_to_rownames(var = "MEROPS_peptidase_ID") %>% t() %>% as.data.frame()

bac_func_dbcan2 <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/00normalized_data/bac_dbcan2.csv",check.names = F) %>% 
  column_to_rownames(var = "CAZyme_ID") %>% t() %>% as.data.frame()

euk_ko <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/00normalized_data/euk_ko.csv",check.names = F) %>% 
  dplyr::select(-2) %>% 
  column_to_rownames(var = "KO") %>% t() %>% as.data.frame()
virus_ko <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/00normalized_data/virus_ko.csv",check.names = F) %>% 
  column_to_rownames(var = "ID") %>% t() %>% as.data.frame()

mergares_RPKG <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/00normalized_data/mergares_RPKG.csv",check.names = F) %>% 
  dplyr::select(-c(2:5)) %>% 
  column_to_rownames(var = "MEGID") %>% t() %>% as.data.frame()

bac_beta_diversity_allsample <- vegdist(bac_species, method = "bray") %>% as.matrix()
fungi_beta_diversity_allsample <- vegdist(Euk_species, method = "bray") %>% as.matrix()
virus_beta_diversity_allsample <- vegdist(virus, method = "bray") %>% as.matrix()
bac_func_hmm_beta_diversity_allsample <- vegdist(bac_func_hmm, method = "bray") %>% as.matrix()
bac_func_merops_beta_diversity_allsample <- vegdist(bac_func_merops, method = "bray") %>% as.matrix()
bac_func_dbcan2_beta_diversity_allsample <- vegdist(bac_func_dbcan2, method = "bray") %>% as.matrix()

euk_ko_beta_diversity_allsample <- vegdist(euk_ko, method = "bray") %>% as.matrix()
virus_ko_beta_diversity_allsample <- vegdist(virus_ko, method = "bray") %>% as.matrix()

mergares_RPKG_beta_diversity_allsample <- vegdist(mergares_RPKG, method = "bray") %>% as.matrix()


library(pROC)
library(doParallel)

load("E:/study/fdu/project/gutmicrobiota/total_code/01difference/001difference_cova.Rdata")
couple <- total_cova %>% dplyr::select(c("MRID","couple")) %>% distinct()
couple_labels <- total_reflection %>% 
  dplyr::select(c("final_MRID","pureID","timepoint")) %>% 
  left_join(.,couple,by=c("pureID"="MRID"))
  
pair_labels <- total_reflection %>% 
  dplyr::select(c(2,3)) %>% 
  filter(final_MRID %in% final_pairedid) %>% 
  group_by(pureID) %>%
  mutate(sample_num = paste0("sample", row_number())) %>%
  ungroup() %>%
  pivot_wider(
    id_cols = pureID,
    names_from = sample_num,
    values_from = final_MRID
  ) %>% 
  filter(!is.na(pureID) & !is.na(sample1) & !is.na(sample2))

####----------- 核心分析模块 --------------------------------------------------------------
#' 计算分类准确率（基于单链接聚类逻辑）
#' @param dist_matrix 距离矩阵
#' @param pair_labels 预生成的配对标签数据框（包含pureID, sample1, sample2）
calculate_classification_rate <- function(dist_matrix, pair_labels) {
  # 1. 验证输入
  if (nrow(dist_matrix) != ncol(dist_matrix)) 
    stop("距离矩阵必须为方阵")
  if (!all(c("pureID", "sample1", "sample2") %in% names(pair_labels)))
    stop("pair_labels必须包含pureID, sample1, sample2列")
  
  # 2. 提取有效配对
  valid_pairs <- pair_labels %>%
    filter(sample1 %in% rownames(dist_matrix),
           sample2 %in% rownames(dist_matrix))
  
  if (nrow(valid_pairs) == 0) return(c(0, 0))
  
  # 3. 计算每个样本的最近邻
  nearest_neighbors <- apply(dist_matrix, 1, function(row) {
    # 排除自身（距离为0）
    non_zero <- row[row > 0]
    if (length(non_zero) == 0) return(NA)
    names(which.min(non_zero))
  })
  
  # 4. 统计正确分类的对数
  correct_count <- 0
  for (i in 1:nrow(valid_pairs)) {
    s1 <- valid_pairs$sample1[i]
    s2 <- valid_pairs$sample2[i]
    
    # 检查是否为相互最近邻
    if (!is.na(nearest_neighbors[s1]) && 
        !is.na(nearest_neighbors[s2]) &&
        nearest_neighbors[s1] == s2 && 
        nearest_neighbors[s2] == s1) {
      correct_count <- correct_count + 1
    }
  }
  
  # 5. 计算准确率
  accuracy <- ifelse(nrow(valid_pairs) > 0, correct_count / nrow(valid_pairs), 0)
  
  return(c(nrow(valid_pairs), accuracy))
}

####-------------- 模型优化模块 --------------------------------------------------------------
##2.2.2 multiple distance matrixes normalization
#input 'x' is a list of distance matrixes
dismat_normalization=function(x){
  for(i in 1:length(x)){
    x[[i]]=x[[i]]/max(x[[i]],na.rm = T)
  }
  return(x)
}
##2.2.3 multiple distance matrixes combination
#input 'x' and 'y' are distance matrixes that need to be combined
dismat_combin = function(x, y) {
  data_combin = c(dismat_normalization(x), dismat_normalization(y))
  tmp = as.matrix(do.call(cbind, data_combin))
  tmp = array(tmp, dim = c(dim(data_combin[[1]]), length(data_combin)))
  tmp = colMeans(aperm(tmp, c(3, 1, 2)), na.rm = TRUE)
  row.names(tmp) = row.names(data_combin[[1]])
  colnames(tmp) = colnames(data_combin[[1]])
  tmp[is.nan(as.matrix(tmp))] = NA
  
  # 修改这两行：直接返回矩阵而不是数据框的列表
  return(tmp)  # 直接返回矩阵对象
}

forward_matrix_selection <- function(matrix_list, pair_labels, feature_list,
                                     seed = 123, threshold = 0.001) {
  # 设置随机种子确保结果可复现
  set.seed(seed)
  
  # 验证输入
  if (length(matrix_list) == 0) stop("matrix_list 不能为空")
  if (length(matrix_list) != length(feature_list)) {
    stop("matrix_list 和 feature_list 必须长度相同")
  }
  
  # 获取样本ID和矩阵信息
  sample_ids <- rownames(matrix_list[[1]])
  n_samples <- length(sample_ids)
  n_matrices <- length(matrix_list)
  
  # 确保矩阵有名称
  if (is.null(names(matrix_list))) {
    names(matrix_list) <- paste0("Matrix", 1:n_matrices)
  }
  
  # 随机划分训练集和验证集 (50%/50%)
  train_ids <- sample(sample_ids, size = floor(0.5 * n_samples))
  valid_ids <- setdiff(sample_ids, train_ids)
  
  # 创建训练集子矩阵列表
  train_matrices <- lapply(matrix_list, function(mat) {
    mat[train_ids, train_ids]
  })
  
  # 初始化结果存储
  selected_indices <- integer(0)
  selected_features <- character(0)
  remaining_indices <- 1:n_matrices
  evaluation_results <- data.frame(
    step = integer(),
    added_index = integer(),
    feature_id = character(),
    matrix_name = character(),
    valid_pairs = integer(),
    classification_rate = numeric(),
    stringsAsFactors = FALSE
  )
  
  # 步骤1: 评估所有单个矩阵的性能 - 使用您提供的代码结构
  for (i in 1:n_matrices) {
    # 使用训练集子矩阵评估
    rate_result <- calculate_classification_rate(train_matrices[[i]], pair_labels)
    
    # 获取特征ID - 处理空值情况
    fid <- feature_list[[i]]
    if (length(fid) == 0) fid <- "unknown"
    
    # 获取矩阵名称 - 处理空值情况
    mname <- names(matrix_list)[i]
    if (length(mname) == 0) mname <- paste0("Matrix", i)
    
    # 创建临时数据框 - 使用您提供的结构
    tmp <- data.frame(
      step = 0,
      added_index = i,
      feature_id = fid,
      matrix_name = mname,
      valid_pairs = rate_result[1],
      classification_rate = rate_result[2]
    )
    
    # 添加到结果
    evaluation_results <- rbind(evaluation_results, tmp)
  }
  
  # 找到最佳单个矩阵
  best_idx <- which.max(evaluation_results$classification_rate)
  best_rate <- evaluation_results$classification_rate[best_idx]
  best_feature <- evaluation_results$feature_id[best_idx]
  
  cat(sprintf("Initial best matrix: %d (%s - %s), Accuracy: %.4f\n", 
              best_idx, best_feature, names(matrix_list)[best_idx], best_rate))
  
  # 更新选择状态
  selected_indices <- best_idx
  selected_features <- best_feature
  remaining_indices <- setdiff(remaining_indices, best_idx)
  current_matrix <- matrix_list[[best_idx]]
  
  # 步骤2: 前向选择过程
  step <- 1
  improvement <- TRUE
  
  while (length(remaining_indices) > 0 && improvement) {
    best_candidate <- NULL
    best_candidate_rate <- best_rate
    best_candidate_idx <- NULL
    best_candidate_feature <- NULL
    
    # 尝试与每个剩余矩阵合并
    for (idx in remaining_indices) {
      # 合并当前矩阵与候选矩阵（作为列表输入）
      combined_matrix <- tryCatch({
        dismat_combin(list(current_matrix), list(matrix_list[[idx]]))
      }, error = function(e) {
        cat(sprintf("Error combining with matrix %d: %s\n", idx, e$message))
        return(NULL)
      })
      
      # 跳过合并失败的矩阵
      if (is.null(combined_matrix)) next
      
      # 创建训练集子矩阵
      combined_train <- tryCatch({
        combined_matrix[train_ids, train_ids]
      }, error = function(e) {
        cat(sprintf("Error subsetting combined matrix %d: %s\n", idx, e$message))
        return(NULL)
      })
      
      # 跳过子集失败的矩阵
      if (is.null(combined_train)) next
      
      # 评估分类性能
      rate_result <- tryCatch({
        calculate_classification_rate(combined_train, pair_labels)
      }, error = function(e) {
        cat(sprintf("Error evaluating matrix %d: %s\n", idx, e$message))
        return(c(0, 0))
      })
      
      candidate_rate <- rate_result[2]
      
      # 更新最佳候选
      if (candidate_rate > best_candidate_rate) {
        best_candidate_rate <- candidate_rate
        best_candidate <- combined_matrix
        best_candidate_idx <- idx
        best_candidate_feature <- feature_list[[idx]]
      }
    }
    
    # 检查是否有改进
    if (is.null(best_candidate) || (best_candidate_rate - best_rate) < threshold) {
      improvement <- FALSE
      cat(sprintf("Stopping at step %d: no significant improvement\n", step))
    } else {
      # 评估合并后的矩阵（获取有效对数和准确率）
      rate_result <- calculate_classification_rate(combined_train, pair_labels)
      
      # 更新当前矩阵
      current_matrix <- best_candidate
      best_rate <- best_candidate_rate
      
      # 更新选择状态
      selected_indices <- c(selected_indices, best_candidate_idx)
      selected_features <- c(selected_features, best_candidate_feature)
      remaining_indices <- setdiff(remaining_indices, best_candidate_idx)
      
      # 获取特征ID和矩阵名称 - 处理空值情况
      fid <- if (length(best_candidate_feature) == 0) "unknown" else best_candidate_feature
      mname <- if (length(names(matrix_list)[best_candidate_idx]) == 0) {
        paste0("Matrix", best_candidate_idx)
      } else {
        names(matrix_list)[best_candidate_idx]
      }
      
      # 创建临时数据框 - 使用您提供的结构
      tmp <- data.frame(
        step = step,
        added_index = best_candidate_idx,
        feature_id = fid,
        matrix_name = mname,
        valid_pairs = rate_result[1],
        classification_rate = best_candidate_rate
      )
      
      # 添加到结果
      evaluation_results <- rbind(evaluation_results, tmp)
      
      # 打印进度
      cat(sprintf("Step %d: Added matrix %d (%s - %s), Valid pairs: %d, Accuracy: %.4f\n",
                  step, best_candidate_idx, fid, mname, 
                  rate_result[1], best_candidate_rate))
      
      step <- step + 1
    }
  }
  
  # 使用完整数据集构建最优合并矩阵
  if (length(selected_indices) == 0) {
    warning("No matrices selected - using first matrix as fallback")
    optimal_matrix <- matrix_list[[1]]
    feature_path <- feature_list[[1]]
  } else {
    optimal_matrix <- matrix_list[[selected_indices[1]]]
    feature_path <- feature_list[[selected_indices[1]]]
    
    if (length(selected_indices) > 1) {
      for (i in 2:length(selected_indices)) {
        optimal_matrix <- tryCatch({
          dismat_combin(list(optimal_matrix), list(matrix_list[[selected_indices[i]]]))
        }, error = function(e) {
          cat(sprintf("Error combining final matrix %d: %s\n", selected_indices[i], e$message))
          return(optimal_matrix) # 返回当前矩阵作为回退
        })
        
        feature_path <- paste(feature_path, feature_list[[selected_indices[i]]], sep = " + ")
      }
    }
  }
  
  # 在验证集上评估最终矩阵
  valid_accuracy <- NA
  valid_pairs <- NA
  if (!is.null(optimal_matrix) && length(valid_ids) > 0) {
    valid_submatrix <- tryCatch({
      optimal_matrix[valid_ids, valid_ids]
    }, error = function(e) {
      cat(sprintf("Error creating validation submatrix: %s\n", e$message))
      return(NULL)
    })
    
    if (!is.null(valid_submatrix)) {
      valid_result <- tryCatch({
        calculate_classification_rate(valid_submatrix, pair_labels)
      }, error = function(e) {
        cat(sprintf("Error evaluating validation set: %s\n", e$message))
        return(c(0, 0))
      })
      valid_pairs <- valid_result[1]
      valid_accuracy <- valid_result[2]
    }
  }
  
  # 返回结果
  return(list(
    optimal_matrix = optimal_matrix,
    feature_combination = selected_features,
    feature_path = feature_path,
    evaluation_results = evaluation_results,
    selected_indices = selected_indices,
    train_ids = train_ids,
    valid_ids = valid_ids,
    validation_pairs = valid_pairs,
    validation_accuracy = valid_accuracy
  ))
}


forward_matrix_selection <- function(matrix_list, pair_labels, feature_list,
                                     seed = 123) {
  # 设置随机种子确保结果可复现
  set.seed(seed)
  
  # 验证输入
  if (length(matrix_list) == 0) stop("matrix_list 不能为空")
  if (length(matrix_list) != length(feature_list)) {
    stop("matrix_list 和 feature_list 必须长度相同")
  }
  
  # 获取样本ID和矩阵信息
  sample_ids <- rownames(matrix_list[[1]])
  n_samples <- length(sample_ids)
  n_matrices <- length(matrix_list)
  
  # 确保矩阵有名称
  if (is.null(names(matrix_list))) {
    names(matrix_list) <- paste0("Matrix", 1:n_matrices)
  }
  
  # 随机划分训练集和验证集 (50%/50%)
  train_ids <- sample(sample_ids, size = floor(0.5 * n_samples))
  valid_ids <- setdiff(sample_ids, train_ids)
  
  # 初始化结果存储
  all_results <- list()  # 存储每个矩阵数量下的最佳结果
  evaluation_results <- data.frame(
    n_matrices = integer(),
    step = integer(),
    added_index = integer(),
    feature_id = character(),
    matrix_name = character(),
    valid_pairs = integer(),
    classification_rate = numeric(),
    validation_accuracy = numeric(),
    stringsAsFactors = FALSE
  )
  
  # 步骤1: 评估所有单个矩阵的性能
  single_results <- list()
  for (i in 1:n_matrices) {
    # 使用训练集子矩阵评估
    train_submatrix <- matrix_list[[i]][train_ids, train_ids]
    rate_result <- calculate_classification_rate(train_submatrix, pair_labels)
    
    # 在验证集上评估
    valid_submatrix <- matrix_list[[i]][valid_ids, valid_ids]
    valid_result <- calculate_classification_rate(valid_submatrix, pair_labels)
    
    # 获取特征ID
    fid <- feature_list[[i]]
    if (length(fid) == 0) fid <- "unknown"
    
    # 获取矩阵名称
    mname <- names(matrix_list)[i]
    if (length(mname) == 0) mname <- paste0("Matrix", i)
    
    # 创建结果记录
    res <- list(
      n_matrices = 1,
      step = 0,
      added_index = i,
      feature_id = fid,
      matrix_name = mname,
      valid_pairs = rate_result[1],
      classification_rate = rate_result[2],
      validation_accuracy = valid_result[2],
      selected_indices = i,
      selected_features = fid,
      feature_path = fid,
      matrix = matrix_list[[i]]
    )
    
    # 添加到结果
    single_results[[i]] <- res
    
    # 添加到评估结果数据框
    evaluation_results <- rbind(evaluation_results, data.frame(
      n_matrices = 1,
      step = 0,
      added_index = i,
      feature_id = fid,
      matrix_name = mname,
      valid_pairs = rate_result[1],
      classification_rate = rate_result[2],
      validation_accuracy = valid_result[2]
    ))
  }
  
  # 找到最佳单个矩阵（验证集准确率最高）
  best_single_idx <- which.max(sapply(single_results, function(x) x$validation_accuracy))
  current_best <- single_results[[best_single_idx]]
  all_results[["1"]] <- current_best
  
  cat(sprintf("\nInitial best matrix: %d (%s - %s), Validation Accuracy: %.4f\n", 
              best_single_idx, current_best$feature_id, 
              current_best$matrix_name, current_best$validation_accuracy))
  
  # 初始化选择状态
  selected_indices <- current_best$selected_indices
  selected_features <- current_best$selected_features
  current_matrix <- current_best$matrix
  remaining_indices <- setdiff(1:n_matrices, selected_indices)
  
  # 步骤2: 逐步添加矩阵
  step <- 1
  while (length(remaining_indices) > 0) {
    best_candidate <- NULL
    best_candidate_rate <- -Inf
    best_candidate_idx <- NULL
    best_candidate_feature <- NULL
    best_combined_matrix <- NULL
    
    # 尝试与每个剩余矩阵合并
    for (idx in remaining_indices) {
      # 合并当前矩阵与候选矩阵
      combined_matrix <- tryCatch({
        dismat_combin(list(current_matrix), list(matrix_list[[idx]]))
      }, error = function(e) {
        cat(sprintf("Error combining with matrix %d: %s\n", idx, e$message))
        return(NULL)
      })
      
      # 跳过合并失败的矩阵
      if (is.null(combined_matrix)) next
      
      # 创建训练集子矩阵
      combined_train <- tryCatch({
        combined_matrix[train_ids, train_ids]
      }, error = function(e) {
        cat(sprintf("Error subsetting combined matrix %d: %s\n", idx, e$message))
        return(NULL)
      })
      
      # 跳过子集失败的矩阵
      if (is.null(combined_train)) next
      
      # 评估分类性能
      rate_result <- tryCatch({
        calculate_classification_rate(combined_train, pair_labels)
      }, error = function(e) {
        cat(sprintf("Error evaluating matrix %d: %s\n", idx, e$message))
        return(c(0, 0))
      })
      
      candidate_rate <- rate_result[2]
      
      # 更新最佳候选
      if (candidate_rate > best_candidate_rate) {
        best_candidate_rate <- candidate_rate
        best_candidate <- combined_matrix
        best_candidate_idx <- idx
        best_candidate_feature <- feature_list[[idx]]
        best_combined_matrix <- combined_matrix
      }
    }
    
    # 如果没有找到候选矩阵，跳出循环
    if (is.null(best_candidate)) {
      cat("No valid candidate matrix found. Stopping.\n")
      break
    }
    
    # 更新当前矩阵
    current_matrix <- best_combined_matrix
    
    # 更新选择状态
    selected_indices <- c(selected_indices, best_candidate_idx)
    selected_features <- c(selected_features, best_candidate_feature)
    remaining_indices <- setdiff(remaining_indices, best_candidate_idx)
    
    # 获取特征ID和矩阵名称
    fid <- if (length(best_candidate_feature) == 0) "unknown" else best_candidate_feature
    mname <- if (length(names(matrix_list)[best_candidate_idx]) == 0) {
      paste0("Matrix", best_candidate_idx)
    } else {
      names(matrix_list)[best_candidate_idx]
    }
    
    # 在验证集上评估当前组合
    valid_submatrix <- current_matrix[valid_ids, valid_ids]
    valid_result <- calculate_classification_rate(valid_submatrix, pair_labels)
    
    # 创建当前组合结果
    n_current <- length(selected_indices)
    current_result <- list(
      n_matrices = n_current,
      step = step,
      added_index = best_candidate_idx,
      feature_id = fid,
      matrix_name = mname,
      valid_pairs = rate_result[1],
      classification_rate = best_candidate_rate,
      validation_accuracy = valid_result[2],
      selected_indices = selected_indices,
      selected_features = selected_features,
      feature_path = paste(selected_features, collapse = " + "),
      matrix = current_matrix
    )
    
    # 记录当前矩阵数量下的最佳结果
    all_results[[as.character(n_current)]] <- current_result
    
    # 添加到评估结果数据框
    evaluation_results <- rbind(evaluation_results, data.frame(
      n_matrices = n_current,
      step = step,
      added_index = best_candidate_idx,
      feature_id = fid,
      matrix_name = mname,
      valid_pairs = rate_result[1],
      classification_rate = best_candidate_rate,
      validation_accuracy = valid_result[2]
    ))
    
    # 打印进度
    cat(sprintf("Step %d: Added matrix %d (%s - %s), Validation Accuracy: %.4f\n",
                step, best_candidate_idx, fid, mname, valid_result[2]))
    
    step <- step + 1
  }
  
  # 找到所有矩阵数量中的最佳验证准确率
  validation_accuracies <- sapply(all_results, function(x) x$validation_accuracy)
  best_n_matrices <- names(which.max(validation_accuracies))
  best_result <- all_results[[best_n_matrices]]
  
  # 返回结果
  return(list(
    all_results = all_results,  # 所有矩阵数量下的最佳结果
    best_result = best_result,  # 验证集准确率最高的结果
    evaluation_results = evaluation_results,
    train_ids = train_ids,
    valid_ids = valid_ids
  ))
}

repeat_forward_selection <- function(matrix_list, pair_labels, feature_list,
                                     n_repeats = 100, seed_start = 123) {
  # 初始化结果存储
  all_results <- list()
  all_performance <- list()
  global_best_accuracy <- -Inf
  global_best_result <- NULL
  
  # 创建进度条
  pb <- txtProgressBar(min = 0, max = n_repeats, style = 3)
  
  # 重复运行前向选择
  for (i in 1:n_repeats) {
    setTxtProgressBar(pb, i)
    
    # 设置随机种子（每次增加1）
    current_seed <- seed_start + i - 1
    
    # 运行前向选择
    result <- forward_matrix_selection(
      matrix_list = matrix_list,
      pair_labels = pair_labels,
      feature_list = feature_list,
      seed = current_seed
    )
    
    # 存储完整结果
    all_results[[i]] <- result
    
    # 提取每个矩阵数量下的验证准确率
    n_counts <- sapply(result$all_results, function(x) x$n_matrices)
    valid_accuracies <- sapply(result$all_results, function(x) x$validation_accuracy)
    
    # 存储本次运行的性能数据
    all_performance[[i]] <- data.frame(
      repeat_id = i,
      n_matrices = n_counts,
      validation_accuracy = valid_accuracies
    )
    
    # 更新全局最佳结果
    current_best_accuracy <- max(valid_accuracies, na.rm = TRUE)
    if (current_best_accuracy > global_best_accuracy) {
      global_best_accuracy <- current_best_accuracy
      best_index <- which.max(valid_accuracies)
      global_best_result <- result$all_results[[best_index]]
      global_best_result$repeat_id <- i
      global_best_result$seed <- current_seed
    }
  }
  
  close(pb)
  
  # 合并所有性能数据
  performance_df <- do.call(rbind, all_performance)
  
  # 计算每个矩阵数量(n)的平均准确率
  n_performance <- performance_df %>%
    group_by(n_matrices) %>%
    summarize(
      mean_accuracy = mean(validation_accuracy, na.rm = TRUE),
      sd_accuracy = sd(validation_accuracy, na.rm = TRUE),
      min_accuracy = min(validation_accuracy, na.rm = TRUE),
      max_accuracy = max(validation_accuracy, na.rm = TRUE),
      n_repeats = n()
    ) %>%
    arrange(n_matrices)
  
  # 返回汇总结果
  return(list(
    n_performance = n_performance,       # 每个n的平均准确率
    global_best_result = global_best_result,  # 全局最佳组合
    all_performance = performance_df,    # 所有重复的性能数据
    all_results = all_results,           # 所有完整结果
    n_repeats = n_repeats,
    seed_start = seed_start
  ))
}


####------------------------- 主分析流程 ----------------------------------------------------------------

#single abundance matrix
calculate_classification_rate(bac_beta_diversity_allsample, pair_labels)  
calculate_classification_rate(fungi_beta_diversity_allsample, pair_labels)
calculate_classification_rate(virus_beta_diversity_allsample, pair_labels)
calculate_classification_rate(bac_func_hmm_beta_diversity_allsample, pair_labels)
calculate_classification_rate(bac_func_merops_beta_diversity_allsample, pair_labels)
calculate_classification_rate(bac_func_dbcan2_beta_diversity_allsample, pair_labels)
calculate_classification_rate(euk_ko_beta_diversity_allsample, pair_labels)
calculate_classification_rate(virus_ko_beta_diversity_allsample, pair_labels)
calculate_classification_rate(mergares_RPKG_beta_diversity_allsample, pair_labels)

abundance_diversity_list <- list(bac_beta_diversity_allsample,fungi_beta_diversity_allsample,
                              virus_beta_diversity_allsample,bac_func_hmm_beta_diversity_allsample,
                              bac_func_merops_beta_diversity_allsample,bac_func_dbcan2_beta_diversity_allsample,
                              euk_ko_beta_diversity_allsample,virus_ko_beta_diversity_allsample,
                              mergares_RPKG_beta_diversity_allsample)

## svs fingerprint
library(tidyverse)
library(vegan)
load("E:/study/fdu/project/gutmicrobiota/total_code/01difference/sv_brief.Rdata")

dsv_input_included <- dsv_input %>% 
  filter(!is.na(final_MRID)) %>% 
  filter(final_MRID %in% c(final_baseid,final_foid))

vsv_input_included <- vsv_input %>%
  filter(!is.na(final_MRID)) %>% 
  filter(final_MRID %in% c(final_baseid,final_foid))


####dsv
dsv_list <- list() 
dsv_canberra_allsample_list <- list()
unique(dsv_need$final_organism_name)
for( i in 1:length(unique(dsv_need$final_organism_name))){
  genomeID_list <- dsv_need %>% filter(final_organism_name == unique(dsv_need$final_organism_name)[i]) %>% 
    pull("genomeID")
  ID_need <- c("final_MRID","pureID","timepoint",genomeID_list)
  tmp_dsv_df <- dsv_input_included %>% dplyr::select(contains(ID_need))
  dsv_list[[i]] <- tmp_dsv_df
  
  #tmp_dsv_df <- remove_zero_rows_cols(tmp_dsv_df)
  rownames(tmp_dsv_df) <- tmp_dsv_df[,1]
  if (i != 12){
    tmp_dsv_df <- tmp_dsv_df[,-c(1:3)]
    tmp_dsv_allsample  <- vegdist(tmp_dsv_df, method = "canberra") %>% as.matrix()
    dsv_canberra_allsample_list[[i]] <- tmp_dsv_allsample
  }else{
    tmp_dsv_matrix <- matrix(tmp_dsv_df[,4], ncol = 1)    # 单列矩阵
    rownames(tmp_dsv_matrix) <- tmp_dsv_df[,1]               # 设置行名
    tmp_dsv_allsample  <- vegdist(tmp_dsv_matrix, method = "canberra") %>% as.matrix()
    dsv_canberra_allsample_list[[i]] <- tmp_dsv_allsample
  }
}

vsv_list <- list() 
vsv_canberra_allsample_list <- list()
unique(vsv_need$final_organism_name)
for( i in 1:length(unique(vsv_need$final_organism_name))){
  genomeID_list <- vsv_need %>% filter(final_organism_name == unique(vsv_need$final_organism_name)[i]) %>% 
    pull("genomeID")
  ID_need <- c("final_MRID","pureID","timepoint",genomeID_list)
  tmp_vsv_df <- vsv_input_included %>% dplyr::select(contains(ID_need))
  vsv_list[[i]] <- tmp_vsv_df
  
  #tmp_vsv_df <- remove_zero_rows_cols(tmp_vsv_df)
  rownames(tmp_vsv_df) <- tmp_vsv_df[,1]
  tmp_vsv_df <- tmp_vsv_df[,-c(1:3)]
  tmp_vsv_allsample  <- vegdist(tmp_vsv_df, method = "canberra") %>% as.matrix()
  vsv_canberra_allsample_list[[i]] <- tmp_vsv_allsample
}


total_sv_canberra_allsample_list <- c(dsv_canberra_allsample_list,vsv_canberra_allsample_list)
feature_list <- c(paste0("dsv_",unique(dsv_need$final_organism_name)), 
                  paste0("vsv_",unique(vsv_need$final_organism_name)))

single_sv_classification <- data.frame()
for(i in 1:length(total_sv_canberra_allsample_list)){
  tmp <- data.frame(
    feature = c(feature_list[i]),
    valid_pairs = c(calculate_classification_rate(total_sv_canberra_allsample_list [[i]], pair_labels)[1]),
    accu = c(calculate_classification_rate(total_sv_canberra_allsample_list [[i]], pair_labels)[2])
  )
  single_sv_classification <- bind_rows(single_sv_classification,tmp)
}
 
write.csv(single_sv_classification,"E:/study/fdu/project/gutmicrobiota/total_code/01difference/single_sv_classification.csv",row.names = F)

forward_matrix_selection(matrix_list =total_sv_canberra_allsample_list, 
                         pair_labels =pair_labels,
                         feature_list = feature_list,
                         seed = 123)

set.seed(123)  # 设置全局种子以确保可复现性
results <- repeat_forward_selection(
  matrix_list = total_sv_canberra_allsample_list,
  pair_labels = pair_labels,
  feature_list = feature_list,
  n_repeats = 100,
  seed_start = 123
)
# 查看每个n的平均准确率
print(results$n_performance)

# 查看全局最佳结果
best_result <- results$global_best_result
cat("Global best validation accuracy:", best_result$validation_accuracy, "\n")
cat("Number of matrices:", best_result$n_matrices, "\n")
cat("Feature combination:", best_result$feature_path, "\n")
cat("Found in repeat:", best_result$repeat_id, "\n")
cat("Using seed:", best_result$seed, "\n")

save.image("E:/study/fdu/project/gutmicrobiota/total_code/01difference/sv_fingerprint.Rdata")

load("E:/study/fdu/project/gutmicrobiota/total_code/01difference/sv_fingerprint.Rdata")

pair_labels

#abundance_diversity_list <- list(bac_beta_diversity_allsample,fungi_beta_diversity_allsample,
#                                 virus_beta_diversity_allsample,bac_func_hmm_beta_diversity_allsample,
#                                 bac_func_merops_beta_diversity_allsample,bac_func_dbcan2_beta_diversity_allsample,
#                                 euk_ko_beta_diversity_allsample,virus_ko_beta_diversity_allsample,
#                                 mergares_RPKG_beta_diversity_allsample)

abundance_diversity_feature <- c("bac","fungi","virus",
                                 "bac_func_hmm","bac_func_merops","bac_func_dbcan2",
                                 "euk_ko","virus_ko","mergares_RPKG")

abundance_diversity_list 
#unique(dsv_need$final_organism_name)
#unique(vsv_need$final_organism_name)
total_sv_canberra_allsample_list



library(dplyr)
library(purrr)

# 1. 确保列表是有名称的
names(abundance_diversity_list) <- abundance_diversity_feature

# 2. 调用你的标准化函数：将所有矩阵缩放到 0-1 之间
# 建议在提取之前统一处理，这样逻辑更清晰
dismat_normalization=function(x){
  for(i in 1:length(x)){
    x[[i]]=x[[i]]/max(x[[i]],na.rm = T)
  }
  return(x)
}

abundance_diversity_list <- dismat_normalization(abundance_diversity_list)

# 3. 批量处理并合并到 pair_labels
abundan_pair_labels_final <- abundance_diversity_feature %>%
  reduce(.init = pair_labels, function(df_acc, feat_name) {
    
    # 提取当前矩阵（已经是标准化后的）并转为 matrix 格式
    current_mat <- as.matrix(abundance_diversity_list[[feat_name]])
    
    # 准备坐标：提取 sample1 和 sample2
    rows <- df_acc$sample1
    cols <- df_acc$sample2
    
    # 容错处理
    valid_mask <- rows %in% rownames(current_mat) & cols %in% colnames(current_mat)
    
    # 初始化填充向量
    dist_vector <- rep(NA_real_, nrow(df_acc))
    
    # 核心步骤：极速提取距离
    if (any(valid_mask)) {
      dist_vector[valid_mask] <- current_mat[cbind(rows[valid_mask], cols[valid_mask])]
    }
    
    # 添加新列
    df_acc[[paste0("dist_", feat_name)]] <- dist_vector
    
    return(df_acc)
  })

# 检查结果：此时所有的 dist_ 列最大值都应该为 1
summary(abundan_pair_labels_final %>% select(starts_with("dist_")))
head(abundan_pair_labels_final)



#unique(dsv_need$final_organism_name)
#unique(vsv_need$final_organism_name)
total_sv_canberra_allsample_list

dsv_names<- paste0("dsv_",unique(dsv_need$final_organism_name))
vsv_names<- paste0("vsv_",unique(vsv_need$final_organism_name))

names(total_sv_canberra_allsample_list) <- c(dsv_names,
                                             vsv_names)

total_sv_canberra_allsample_list <- dismat_normalization(total_sv_canberra_allsample_list)

# 2. 批量处理并合并到 pair_labels
sv_pair_labels_final <- c(dsv_names,
                          vsv_names) %>%
  reduce(.init = pair_labels, function(df_acc, feat_name) {
    
    # 提取当前矩阵并转为 matrix 格式（如果是 dist 对象必须转为 matrix）
    current_mat <- as.matrix(total_sv_canberra_allsample_list[[feat_name]])
    
    # 准备坐标：提取 sample1 和 sample2 作为矩阵的行名和列名索引
    rows <- df_acc$sample1
    cols <- df_acc$sample2
    
    # 容错处理：检查 pair_labels 中的 ID 是否真的存在于当前矩阵中
    # 这一步非常重要，否则如果某个 ID 被剔除了，程序会直接报错
    valid_mask <- rows %in% rownames(current_mat) & cols %in% colnames(current_mat)
    
    # 初始化填充向量（默认为 NA）
    dist_vector <- rep(NA_real_, nrow(df_acc))
    
    # 核心步骤：使用矩阵索引 [cbind(行, 列)] 极速提取距离
    if (any(valid_mask)) {
      dist_vector[valid_mask] <- current_mat[cbind(rows[valid_mask], cols[valid_mask])]
    }
    
    # 将提取出的距离添加为新列，命名格式为：dist_菌群名称
    df_acc[[paste0("dist_", feat_name)]] <- dist_vector
    
    return(df_acc)
  })
head(sv_pair_labels_final)

total_pair_labels_dist_abundance_sv <- full_join(
  abundan_pair_labels_final, 
  sv_pair_labels_final, 
  by = c("pureID", "sample1", "sample2") # 指定所有共同列作为 key
)

save(total_pair_labels_dist_abundance_sv,
     file="E:/study/fdu/project/gutmicrobiota/total_code/cox_reg/paired_sample_distance_all_abundance_sv.Rdata")



###------{02.01 get demographic data}----------

#### Sociodemographics
#### Anthropometrics
#### Lifestyle
#### Biochemical measures
#### Diseases
#### cognitive phenotypes
#### baseline diet pattern 

final_baseid 
final_foid
final_pairedid

####--------{02.01.01 Sociodemographics}----------------------
#### sex age enviroment couple 
longitudinal_demographics <- openxlsx::read.xlsx("E:/study/fdu/project/gutmicrobiota/data/demongraphic/longitudinal_demographic.xlsx",sheet = 1)
enviroment <- read.xlsx("E:/study/fdu/project/gutmicrobiota/data/demongraphic/TIS904村级地址.xlsx")
names(enviroment) <- c("ID","location")
enviroment <-enviroment %>% mutate(MRID = sub("^\\d+", "", ID) )

couple <- read.xlsx("E:/study/fdu/project/gutmicrobiota/data/demongraphic/TIS_904人群公安系统户籍关联 - 李金诚.xlsx")
names(couple) <- c("ID","couple")
couple <- couple %>% mutate(MRID = sub("^\\d+", "", ID) )

total_Sociodemographics <- longitudinal_demographics[,c(1,8,2,3)] %>% 
  left_join(.,enviroment[,c(2,3)],by=c("MRID"="MRID")) %>% 
  left_join(.,couple[,c(2,3)],by=c("MRID"="MRID"))

####--------{02.01.02 Anthropometrics}----------------------
#### BMI	WH	sbp	 dbp
total_Anthropometrics <- longitudinal_demographics[,c(1,8,4:7)]

####--------{02.01.03 Lifestyle}----------------------
#### alcohol smoking tea(baseline) exercise
base_lifestyle <- read.xlsx("E:/study/fdu/project/gutmicrobiota/data/demongraphic/TIS904基线/Taizhou Imaging Study-Baseline-1230.xlsx",sheet = 2) %>% 
  dplyr::select(c("ID","smoke","drink")) %>% 
  mutate(MRID = sub("^\\d+", "", ID),
         timepoint = "baseline")

base_lifestyle <- base_lifestyle %>% 
  mutate(smoke = ifelse(is.na(smoke),0, ifelse(smoke == 1,1,0)),
         drink = ifelse(is.na(drink),0, ifelse(drink == 1,1,0))) %>% 
  dplyr::filter(!is.na(MRID))

base_lifestyle$ID <- gsub("[ \t\r\n]+$", "", base_lifestyle$ID)
base_lifestyle$MRID <- gsub("[ \t\r\n]+$", "", base_lifestyle$MRID)

tea <- read.xlsx("E:/study/fdu/project/gutmicrobiota/data/demongraphic/TIS904基线/Taizhou Imaging Study-Baseline-1230.xlsx",sheet = 2) %>% 
  dplyr::select(c("ID","tea")) %>% 
  mutate(MRID = sub("^\\d+", "", ID)) %>% 
  mutate(tea = ifelse(is.na(tea),0, ifelse(tea == 1,1,0)))

tea$ID <- gsub("[ \t\r\n]+$", "", tea$ID)
tea$MRID <- gsub("[ \t\r\n]+$", "", tea$MRID)


fo_lifestyle <- read.xlsx("E:/study/fdu/project/gutmicrobiota/data/demongraphic/18+19随访/Taizhou Imaging Study-1819 Follow up Ⅰ-220126.xlsx",sheet = 1)%>% 
  dplyr::select(c("MRID","是否抽烟","是否饮酒")) %>% 
  mutate(timepoint = "followup")
names(fo_lifestyle)[c(2,3)] <- c("smoke","drink")

fo_lifestyle <- fo_lifestyle %>% 
  mutate(smoke = ifelse(is.na(smoke),0, ifelse(smoke == 1,1,0)),
         drink = ifelse(is.na(drink),0, ifelse(drink == 1,1,0))) %>% 
  dplyr::filter(!is.na(MRID))

total_lifestyle <- bind_rows(base_lifestyle[,c(4,5,2,3)],fo_lifestyle)
total_lifestyle <- total_lifestyle %>% 
  left_join(.,tea[,c(3,2)],by=c("MRID"="MRID"))

####exercise
fo_exercise <- read.xlsx("E:/study/fdu/project/gutmicrobiota/data/demongraphic/18+19随访/Taizhou Imaging Study-1819 Follow up Ⅰ-220126.xlsx",sheet=1)
fo_exercise <- fo_exercise %>% dplyr::select(c("MRID","您每周体育锻炼的累积时长"))
names(fo_exercise)[2] <- "exercise_hours_perweek"
fo_exercise <- fo_exercise %>%
  mutate(timepoint = "followup")

base_exercise <- read.xlsx("E:/study/fdu/project/gutmicrobiota/data/demongraphic/TIS904基线/Taizhou Imaging Study-Baseline-1230.xlsx", sheet = 3) %>% 
  dplyr::select(c("ID","exercise_hours_perweek")) %>% 
  mutate(timepoint = "baseline",
         MRID =    gsub("WJ1","",gsub("[ \t\r\n]+$", "",sub("^\\d+", "", ID))))

total_exercise <- bind_rows(base_exercise[,c(4,3,2)], fo_exercise)

total_lifestyle <- left_join(total_lifestyle,total_exercise,
                             by = c("MRID" = "MRID", 
                                    "timepoint" = "timepoint"))

####--------{02.01.04 Biochemical measures}----------------------
#### ALT	DBIL	CREA	UREA	UA	GLU	CH	TG	HDL	LDL	TB	CYS_C
base_biochem <- read.xlsx("E:/study/fdu/project/gutmicrobiota/data/demongraphic/TIS904基线/Taizhou Imaging Study-Baseline-1230.xlsx",sheet = 9) %>% 
  dplyr::select(c(1,4:15)) %>% 
  mutate(timepoint= "baseline",
         MRID = sub("WJ1","",sub("^\\d+", "", ID))  )

fo_biochem <- read.xlsx("E:/study/fdu/project/gutmicrobiota/data/demongraphic/18+19随访/Taizhou Imaging Study-1819 Follow up Ⅰ-220126.xlsx",sheet = 9) %>% 
  dplyr::select(c(1,5:17)) %>% 
  dplyr::filter(is.na(X17)) %>% 
  mutate(timepoint= "followup",
         MRID = sub("RZ\\d+","",sub("^\\d+", "", `编号`)))
names(fo_biochem)[1] <- "ID"
names(fo_biochem)[13] <- "CYS_C"
base_biochem[,c(2:13)] <- apply(base_biochem[,c(2:13)],2,as.numeric)
fo_biochem[,c(2:13)] <- apply(fo_biochem[,c(2:13)],2,as.numeric)

total_biochem <- bind_rows(base_biochem[,c(15,14,2:13)],
                           fo_biochem[,c(16,15,2:13)])

####--------{02.01.05 Diseases}----------------------
#### T2D Hypertension obesity(BMI) 
base_dis1 <- read.xlsx("E:/study/fdu/project/gutmicrobiota/data/demongraphic/TIS904基线/Taizhou Imaging Study-Baseline-1230.xlsx",sheet = 3)
base_dis2 <- read.xlsx("E:/study/fdu/project/gutmicrobiota/data/demongraphic/TIS904基线/Taizhou Imaging Study-Baseline-1230.xlsx",sheet = 4)
base_dis <- bind_rows(base_dis1[,c("ID","HTD2","DM2")],base_dis2[,c("ID","HTD2","DM2")])

base_dis <- base_dis %>% 
  mutate(timepoint = "baseline",
         MRID = gsub("WJ1","",gsub("[ \t\r\n]+$", "",sub("^\\d+", "", ID))))

fo_dis <- read.xlsx("E:/study/fdu/project/gutmicrobiota/data/demongraphic/18+19随访/Taizhou Imaging Study-1819 Follow up Ⅰ-220126.xlsx",sheet= 1) %>% 
  dplyr::select(c("MRID","检测或自报高血压","检测或自报糖尿病"))
names(fo_dis)[c(2,3)] <- c("HTD2","DM2")
fo_dis <- fo_dis %>% 
  mutate(timepoint = "followup")

#Participants were classified as 
#normal weight (BMl<24kg/m?), 
#overweight (24≤BMI<28 kg/m?)
#obese (BMI> 28 kg/m?)
#according to criteria issued by the Working Group on Obesity in China
#PMID: 12015100

total_obe <- total_Anthropometrics[,c(1:3)] %>% 
  mutate(obesity = ifelse(is.na(BMI), NA, 
                          ifelse(BMI <24,"normal weight", 
                                 ifelse(BMI <28, "overweight",
                                        ifelse(BMI <28, "overweight","obese")))))

total_dis <- bind_rows(base_dis[,c(2:5)],fo_dis) %>% 
  left_join(.,total_obe,by=c("MRID"="MRID",
                             "timepoint"="timepoint")) %>% 
  dplyr::filter(!is.na(MRID)) %>% 
  dplyr::select(c("MRID","timepoint","HTD2","DM2","obesity"))

####--------{02.01.06 cognitive phenotypes}----------------------
#### MMSE MOCA edu apoe  认知诊断
apoe <- read.xlsx("E:/study/fdu/project/gutmicrobiota/data/demongraphic/ApoE_904人_20241114.xlsx")
edu_tracked <- read.xlsx("E:/study/fdu/project/gutmicrobiota/data/demongraphic/受教育年限轨迹.xlsx",sheet=1)
names(edu_tracked) <- edu_tracked[1,]
edu_tracked <- edu_tracked[-1,]
names(edu_tracked)[21] <- "edu_final" 
edu_tracked$ID <- as.numeric(edu_tracked$ID)


base_MMSE <- read.xlsx("E:/study/fdu/project/gutmicrobiota/data/demongraphic/TIS904基线/Taizhou Imaging Study-Baseline-1230.xlsx",sheet = 7) %>% 
  dplyr::select(c("ID","edu_y","MMSE_totalscore"))
base_MOCA <- read.xlsx("E:/study/fdu/project/gutmicrobiota/data/demongraphic/TIS904基线/Taizhou Imaging Study-Baseline-1230.xlsx",sheet = 8) %>% 
  dplyr::select(c("ID","MoCAtotal_score"))
base_cognition <- merge(base_MMSE,base_MOCA) %>% 
  mutate(MRID = gsub("WJ1","",gsub("[ \t\r\n]+$", "",sub("^\\d+", "", ID))),
         timepoint = "baseline")
fo_MMSE1 <- read.xlsx("E:/study/fdu/project/gutmicrobiota/data/demongraphic/18+19随访/Taizhou Imaging Study-1819 Follow up Ⅰ-220126.xlsx",sheet =2 ) %>% 
  dplyr::select(c("ID","edu_y","MMSE_totalscore"))
fo_MMSE2 <- read.xlsx("E:/study/fdu/project/gutmicrobiota/data/demongraphic/18+19随访/Taizhou Imaging Study-1819 Follow up Ⅰ-220126.xlsx",sheet =3) %>% 
  dplyr::select(c("ID","edu_y","MMSE_totalscore"))
fo_MMSE <- bind_rows(fo_MMSE1,fo_MMSE2)
fo_MOCA <- read.xlsx("E:/study/fdu/project/gutmicrobiota/data/demongraphic/18+19随访/Taizhou Imaging Study-1819 Follow up Ⅰ-220126.xlsx",sheet =4) %>% 
  dplyr::select(c("ID","MoCAtotal_score"))

fo_MMSE <- fo_MMSE[-1,] 
fo_MMSE$ID <- as.numeric(fo_MMSE$ID)
fo_MMSE <- fo_MMSE %>% 
  mutate(MRID = paste0("MR", sprintf("%05d", ID)))

fo_MOCA <- fo_MOCA[-1,] %>% 
  mutate(MRID = gsub("[ \t\r\n]+$", "",sub("^\\d+", "", ID)))

fo_cognition <- left_join(fo_MMSE[2:4],fo_MOCA,by=c("MRID"="MRID")) %>% 
  mutate(timepoint = "followup")

cognitive_track <- read.xlsx("E:/study/fdu/project/gutmicrobiota/data/demongraphic/cognition_track_check.xlsx")

base_cognition <-base_cognition %>% 
  mutate(tmpID = as.numeric(gsub("MR","",MRID)))
base_cognition <- left_join(base_cognition,cognitive_track[,c(1,2)],
                            by = c("tmpID"="ID"))
base_cognition <- base_cognition %>% 
  mutate(cognition = ifelse(is.na(cognition),cognition,
                            ifelse(cognition == 0, "N",
                                   ifelse(cognition ==1, "MCI","D"))))

fo_cognition <- fo_cognition %>% 
  mutate(tmpID = as.numeric(gsub("MR","",MRID)))
fo_cognition <- left_join(fo_cognition, cognitive_track[,c(1,3)],
                          by = c("tmpID"="ID"))

names(fo_cognition)[8] <- "cognition"

base_cognition[,c(2:4)] <- apply(base_cognition[,c(2:4)],2,as.numeric)
fo_cognition[,c(1,2,5)] <- apply(fo_cognition[,c(1,2,5)],2,as.numeric)

total_cogtion <- bind_rows(base_cognition[,c(7,5,6,2:4,8)],
                           fo_cognition[,c(7,3,6,1,2,5,8)])

total_cogtion <- left_join(total_cogtion,apoe[,c(1,5)],by=c("tmpID"="ID"))
total_cogtion <- left_join(total_cogtion, edu_tracked[,c(1,21)],
                           by=c("tmpID"="ID"))  

total_cogtion <- total_cogtion[,c(2:3,5:9)]

total_cogtion <- total_cogtion %>% 
  dplyr::filter(!is.na(edu_final) & !is.na(MMSE_totalscore) & 
                  !is.na(MoCAtotal_score) & !is.na(cognition))



####--------{02.01.07 baseline diet pattern}----------------------
#### hPDI  diet pattern
hPDI <- read.csv("E:/study/fdu/project/gutmicrobiota/data/diet/diet_baseline_hPDI.csv")
hPDI$ID <- as.numeric(hPDI$ID)

hPDI <- hPDI[,c(1,13)] %>% 
  mutate(MRID = paste0("MR", sprintf("%05d", ID)))

diet_pattern <- read.csv("E:/study/fdu/project/gutmicrobiota/data/diet/diet_pattern.csv")


total_diet <- left_join(hPDI,diet_pattern,by=c("ID"="X"))

####--------{02.01.08 medicine antibiotics}----------------------
antibiotics <- read.xlsx("E:/study/fdu/project/gutmicrobiota/data/demongraphic/18+19随访/Taizhou Imaging Study-1819 Follow up Ⅰ-220126.xlsx",sheet = 8)
antibiotics <- antibiotics[,c(1,21)]
names(antibiotics) <- c("ID","antibiotics")
antibiotics <- antibiotics %>% 
  mutate(MRID = sub("1903","",ID))
antibiotics <- antibiotics[-1,]
antibiotics <- antibiotics %>% 
  distinct()

# 检查右边表 (antibiotics) 的 MRID 重复
right_duplicates <- antibiotics %>%
  count(MRID) %>%
  filter(n > 1)

#根据年龄排除重复行
antibiotics <- antibiotics[-571,]

####--------{02.01.09 MRI_ATN biomarkers}----------------------
baseline_MRI <- openxlsx::read.xlsx("E:/study/fdu/project/gutmicrobiota/data/demongraphic/定量数据汇总.xlsx",sheet = 1) %>% 
  mutate(MRID = paste0("MR", sprintf("%05d", ID)))

baseline_ATN <- openxlsx::read.xlsx("E:/study/fdu/project/gutmicrobiota/data/demongraphic/simoa_unit_pg_ml.xlsx",sheet = 1) %>% 
  mutate(MRID = gsub("[ \t\r\n]+$", "",sub("^\\d+", "", MRI_ID))) %>% 
  mutate(Abeta42_40 = `Abeta.42` / `Abeta.40`)


###
#total_Sociodemographics
#total_Anthropometrics
#total_lifestyle
#total_dis
#total_biochem 
#total_cogtion
#hPDI

total_cova <- left_join(total_Sociodemographics,total_Anthropometrics,
                        by = c("MRID"="MRID","timepoint"="timepoint")) %>% 
  left_join(.,total_lifestyle,
            by = c("MRID"="MRID","timepoint"="timepoint") ) %>% 
  left_join(.,total_dis,
            by = c("MRID"="MRID","timepoint"="timepoint") ) %>% 
  left_join(.,total_biochem,
            by = c("MRID"="MRID","timepoint"="timepoint") ) %>% 
  left_join(.,total_cogtion,
            by = c("MRID"="MRID","timepoint"="timepoint") ) %>% 
  left_join(.,total_diet[,c(3,2,4:7)],
            by = c("MRID"="MRID") ) %>% 
  left_join(.,antibiotics[,c(2,3)],
            by = c("MRID"="MRID") ) %>% 
  left_join(.,baseline_MRI[,c(2:20)],
            by = c("MRID"="MRID") ) %>% 
  left_join(.,baseline_ATN[,c(2:8)],
            by = c("MRID"="MRID") ) %>%
  filter(!is.na(MRID))

total_cova$sex <- factor(total_cova$sex,
                         labels = c(1,2),
                         levels = c(1,2))

total_cova <- total_cova %>% 
  mutate(location = ifelse(grepl("大生镇",location),"大生镇蔡巷",
                           ifelse( grepl("根思",location),"根思",
                                   ifelse( grepl("泰兴",location),"泰兴",
                                           ifelse(grepl("姚王",location),"姚王", "others")) )))

total_cova$location <- factor(total_cova$location,
                              labels = c("大生镇蔡巷","根思","姚王","泰兴","others"),
                              levels = c("大生镇蔡巷","根思","姚王","泰兴","others"))

total_cova$couple <- factor(total_cova$couple)

total_cova$drink <- factor(total_cova$drink)
total_cova$smoke <- factor(total_cova$smoke)
total_cova$tea <- factor(total_cova$tea)
total_cova$HTD2 <- factor(total_cova$HTD2)
total_cova$DM2 <- factor(total_cova$DM2)
total_cova$obesity <- factor(total_cova$obesity,
                             labels = c("normal weight","overweight","obese"),
                             levels = c("normal weight","overweight","obese"))
total_cova$cognition <-  factor(total_cova$cognition,
                                labels = c("N","MCI","D"),
                                levels = c("N","MCI","D"))
total_cova$ApoE.e4.carrier <- factor(total_cova$ApoE.e4.carrier,
                                     labels = c(0,1),
                                     levels = c(0,1))

total_cova$antibiotics <- factor(total_cova$antibiotics,
                                     labels = c(1,2),
                                     levels = c(1,2))
total_cova$edu_final <- as.numeric(total_cova$edu_final)

save(total_cova,file = "E:/study/fdu/project/gutmicrobiota/data/001difference/001difference_cova.Rdata")
save(total_cova,file = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/001difference_cova.Rdata")

###------{02.02 calculate the explained variations}-------------
###------{02.02.01 bac taxa}-------------
library(tidyverse)

rm(list=ls())
load("E:/study/fdu/project/gutmicrobiota/total_code/01difference/001difference_final_GM_alpha_beta_total0422.Rdata")
load("E:/study/fdu/project/gutmicrobiota/total_code/01difference/sv_brief.Rdata")
load("E:/study/fdu/project/gutmicrobiota/total_code/01difference/final_total_cova.Rdata")
# 基于bray-curtis距离进行计算
rownames(bac_species) <- bac_species[,1]
bac_species <- bac_species[,-1]
bac_species <- bac_species %>% t()  
bac_species <- bac_species %>% as.data.frame() %>% rownames_to_column(var = "ID")

bac_species <- left_join(bac_species,total_reflection[,c(2:4)],
                         by=c("ID"="final_MRID"))

bac_species <- bac_species[,c(1,(ncol(bac_species) - 1),ncol(bac_species),
                              2:(ncol(bac_species) - 2))]

paired_bac_cova <- left_join(bac_species,total_cova,
                             by= c("pureID"="MRID",
                                   "timepoint"="timepoint") )

paired_bac_cova_matrix <- paired_bac_cova[,c(4:ncol(bac_species))]

library(dplyr)
library(vegan)
set.seed(123)
# 提取变量名
variables <- names(total_cova)[3:ncol(total_cova)]

# 存储结果的 data frame
results <- data.frame(variable = character(), R2 = numeric(), p_value = numeric(), stringsAsFactors = FALSE)
# 遍历变量
for (var in variables) {
  # 删除该变量有缺失值的样本
  tmp_data <- paired_bac_cova %>% filter(!is.na(!!sym(var)))
  
  # 提取微生物矩阵
  tmp_matrix <- tmp_data[,c(4:ncol(bac_species))]
  
  # 计算 Adonis2
  formula <- as.formula(paste("tmp_matrix ~", var))
  model <- adonis2(formula, data = tmp_data, 
                   permutations = 1000, method = "bray",
                   strata = tmp_data$pureID)
  
  # 存储结果
  results <- rbind(results, data.frame(
    variable = var,
    R2 = model[1, 3],
    p_value = model[1, 5]
  ))
}

bac_cova <- results %>% mutate(fdr=p.adjust(p_value,method="fdr"))


###------{05.02.02 Euk taxa}-------------
# 基于bray-curtis距离进行计算
rownames(Euk_species) <- Euk_species[,1]
Euk_species <- Euk_species[,-1]
Euk_species <- Euk_species %>% t()  
Euk_species <- Euk_species %>% as.data.frame() %>% rownames_to_column(var = "ID")

Euk_species <- left_join(Euk_species,total_reflection[,c(2:4)],
                         by=c("ID"="final_MRID"))

Euk_species <- Euk_species[,c(1,(ncol(Euk_species) - 1),ncol(Euk_species),
                              2:(ncol(Euk_species) - 2))]

paired_euk_cova <- left_join(Euk_species,total_cova,
                             by= c("pureID"="MRID",
                                   "timepoint"="timepoint") )

paired_euk_cova_matrix <- paired_euk_cova[,c(4:ncol(Euk_species))]

library(dplyr)
library(vegan)
set.seed(123)

# 存储结果的 data frame
results <- data.frame(variable = character(), R2 = numeric(), p_value = numeric(), stringsAsFactors = FALSE)
# 遍历变量
for (var in variables) {
  # 删除该变量有缺失值的样本
  tmp_data <- paired_euk_cova %>% filter(!is.na(!!sym(var)))
  
  # 提取微生物矩阵
  tmp_matrix <- tmp_data[,c(4:ncol(Euk_species))]
  
  # 计算 Adonis2
  formula <- as.formula(paste("tmp_matrix ~", var))
  model <- adonis2(formula, data = tmp_data, 
                   permutations = 1000, method = "bray",
                   strata = tmp_data$pureID)
  
  # 存储结果
  results <- rbind(results, data.frame(
    variable = var,
    R2 = model[1, 3],
    p_value = model[1, 5]
  ))
}

Euk_cova <- results %>% mutate(fdr=p.adjust(p_value,method="fdr"))

###------{05.02.03 Euk_Ko}-------------
# 基于bray-curtis距离进行计算
euk_ko <- euk_ko %>% t()  
euk_ko <- euk_ko %>% as.data.frame() %>% rownames_to_column(var = "ID")

euk_ko <- left_join(euk_ko,total_reflection[,c(2:4)],
                    by=c("ID"="final_MRID"))

euk_ko <- euk_ko[,c(1,(ncol(euk_ko) - 1),ncol(euk_ko),
                    2:(ncol(euk_ko) - 2))]

paired_euk_ko_cova <- left_join(euk_ko,total_cova,
                             by= c("pureID"="MRID",
                                   "timepoint"="timepoint") )

paired_euk_ko_cova_matrix <- paired_euk_ko_cova[,c(4:ncol(euk_ko))]


library(dplyr)
library(vegan)
set.seed(123)
variables <- names(total_cova)[3:ncol(total_cova)]
variables  <- variables [variables  != "reads" ] 

# 存储结果的 data frame
results <- data.frame(variable = character(), R2 = numeric(), p_value = numeric(), stringsAsFactors = FALSE)
# 遍历变量
for (var in variables) {
  # 删除该变量有缺失值的样本
  tmp_data <- paired_euk_ko_cova %>% filter(!is.na(!!sym(var)))
  
  # 提取微生物矩阵
  tmp_matrix <- tmp_data[,c(4:ncol(euk_ko))]
  
  # 计算 Adonis2
  formula <- as.formula(paste("tmp_matrix ~", var))
  model <- adonis2(formula, data = tmp_data, 
                   permutations = 1000, method="bray",
                   strata = tmp_data$pureID)
  
  # 存储结果
  results <- rbind(results, data.frame(
    variable = var,
    R2 = model[1, 3],
    p_value = model[1, 5]
  ))
}

Euk_KO_cova <- results %>% mutate(fdr=p.adjust(p_value,method="fdr"))
###------{05.02.04 virus taxa}-------------
# 基于bray-curtis距离进行计算
rownames(virus) <- virus[,1]
virus <- virus[,-1]
virus <- virus %>% t()  
virus <- virus %>% as.data.frame() %>% rownames_to_column(var = "ID")

virus <- left_join(virus,total_reflection[,c(2:4)],
                   by=c("ID"="final_MRID"))

virus <- virus[,c(1,(ncol(virus) - 1),ncol(virus),
                    2:(ncol(virus) - 2))]

paired_virus_cova <- left_join(virus,total_cova,
                                by= c("pureID"="MRID",
                                      "timepoint"="timepoint") )

paired_virus_cova_matrix <- paired_virus_cova[,c(4:ncol(virus))]

library(dplyr)
library(vegan)
set.seed(123)

# 存储结果的 data frame
results <- data.frame(variable = character(), R2 = numeric(), p_value = numeric(), stringsAsFactors = FALSE)
# 遍历变量
for (var in variables) {
  # 删除该变量有缺失值的样本
  tmp_data <- paired_virus_cova %>% filter(!is.na(!!sym(var)))
  
  # 提取微生物矩阵
  tmp_matrix <- tmp_data[,c(4:ncol(virus))]
  
  # 计算 Adonis2
  formula <- as.formula(paste("tmp_matrix ~", var))
  model <- adonis2(formula, data = tmp_data, 
                   permutations = 1000, method = "bray",
                   strata = tmp_data$pureID)
  
  # 存储结果
  results <- rbind(results, data.frame(
    variable = var,
    R2 = model[1, 3],
    p_value = model[1, 5]
  ))
}

virus_cova <- results %>% mutate(fdr=p.adjust(p_value,method="fdr"))

save(bac_cova,Euk_cova,Euk_KO_cova,virus_cova,file="E:/study/fdu/project/gutmicrobiota/total_code/01difference/bac_euk_eukko_virus_cova.Rdata")

###------{05.02.05 bac_func_hmm}-------------
# 基于bray-curtis距离进行计算
bac_hmm <- bac_hmm %>% t()  
bac_hmm <- bac_hmm %>% as.data.frame() %>% rownames_to_column(var = "ID")

bac_hmm <- left_join(bac_hmm,total_reflection[,c(2:4)],
                   by=c("ID"="final_MRID"))

bac_hmm <- bac_hmm[,c(1,(ncol(bac_hmm) - 1),ncol(bac_hmm),
                  2:(ncol(bac_hmm) - 2))]

paired_bac_hmm_cova <- left_join(bac_hmm,total_cova,
                               by= c("pureID"="MRID",
                                     "timepoint"="timepoint") )

paired_bac_hmm_cova_matrix <- paired_bac_hmm_cova[,c(4:ncol(bac_hmm))]


library(dplyr)
library(vegan)
set.seed(123)
# 存储结果的 data frame
results <- data.frame(variable = character(), R2 = numeric(), p_value = numeric(), stringsAsFactors = FALSE)
# 遍历变量
for (var in variables) {
  # 删除该变量有缺失值的样本
  tmp_data <- paired_bac_hmm_cova %>% filter(!is.na(!!sym(var)))
  
  # 提取微生物矩阵
  tmp_matrix <- tmp_data[,c(4:ncol(bac_hmm))]
  
  # 计算 Adonis2
  formula <- as.formula(paste("tmp_matrix ~", var))
  model <- adonis2(formula, data = tmp_data, 
                   permutations = 1000, method="bray",
                   strata = tmp_data$pureID)
  
  # 存储结果
  results <- rbind(results, data.frame(
    variable = var,
    R2 = model[1, 3],
    p_value = model[1, 5]
  ))
}

paired_bac_func_hmm_cova <- results %>% mutate(fdr=p.adjust(p_value,method="fdr"))


###------{05.02.06 bac_func_dbcan2}-------------
# 基于bray-curtis距离进行计算
bac_dbcan2 <- bac_dbcan2 %>% t()  
bac_dbcan2 <- bac_dbcan2 %>% as.data.frame() %>% rownames_to_column(var = "ID")

bac_dbcan2 <- left_join(bac_dbcan2,total_reflection[,c(2:4)],
                     by=c("ID"="final_MRID"))

bac_dbcan2 <- bac_dbcan2[,c(1,(ncol(bac_dbcan2) - 1),ncol(bac_dbcan2),
                      2:(ncol(bac_dbcan2) - 2))]

paired_bac_dbcan2_cova <- left_join(bac_dbcan2,total_cova,
                                 by= c("pureID"="MRID",
                                       "timepoint"="timepoint") )

paired_bac_dbcan2_cova_matrix <- paired_bac_dbcan2_cova[,c(4:ncol(bac_dbcan2))]

library(dplyr)
library(vegan)
set.seed(123)

# 存储结果的 data frame
results <- data.frame(variable = character(), R2 = numeric(), p_value = numeric(), stringsAsFactors = FALSE)
# 遍历变量
for (var in variables) {
  # 删除该变量有缺失值的样本
  tmp_data <- paired_bac_dbcan2_cova %>% filter(!is.na(!!sym(var)))
  
  # 提取微生物矩阵
  tmp_matrix <- tmp_data[,c(4:ncol(bac_dbcan2))]
  
  # 计算 Adonis2
  formula <- as.formula(paste("tmp_matrix ~", var))
  model <- adonis2(formula, data = tmp_data, 
                   permutations = 1000, method="bray",
                   strata = tmp_data$pureID)
  
  # 存储结果
  results <- rbind(results, data.frame(
    variable = var,
    R2 = model[1, 3],
    p_value = model[1, 5]
  ))
}

paired_bac_func_dbcan2_cova <- results %>% mutate(fdr=p.adjust(p_value,method="fdr"))

###------{05.02.07 bac_func_merops}-------------
# 基于bray-curtis距离进行计算
bac_merops <- bac_merops %>% t()  
bac_merops <- bac_merops %>% as.data.frame() %>% rownames_to_column(var = "ID")

bac_merops <- left_join(bac_merops,total_reflection[,c(2:4)],
                        by=c("ID"="final_MRID"))

bac_merops <- bac_merops[,c(1,(ncol(bac_merops) - 1),ncol(bac_merops),
                            2:(ncol(bac_merops) - 2))]

paired_bac_merops_cova <- left_join(bac_merops,total_cova,
                                    by= c("pureID"="MRID",
                                          "timepoint"="timepoint") )

paired_bac_merops_cova_matrix <- paired_bac_merops_cova[,c(4:ncol(bac_merops))]

library(dplyr)
library(vegan)
set.seed(123)
# 存储结果的 data frame
results <- data.frame(variable = character(), R2 = numeric(), p_value = numeric(), stringsAsFactors = FALSE)
# 遍历变量
for (var in variables) {
  # 删除该变量有缺失值的样本
  tmp_data <- paired_bac_merops_cova %>% filter(!is.na(!!sym(var)))
  
  # 提取微生物矩阵
  tmp_matrix <- tmp_data[,c(4:ncol(bac_merops))]
  
  # 计算 Adonis2
  formula <- as.formula(paste("tmp_matrix ~", var))
  model <- adonis2(formula, data = tmp_data, 
                   permutations = 1000, method="bray",
                   strata = tmp_data$pureID)
  
  # 存储结果
  results <- rbind(results, data.frame(
    variable = var,
    R2 = model[1, 3],
    p_value = model[1, 5]
  ))
}

paired_bac_func_merops_cova <- results %>% mutate(fdr=p.adjust(p_value,method="fdr"))

###------{05.02.08 virus_KO}-------------
# 基于bray-curtis距离进行计算
virus_ko <- virus_ko %>% t()  
virus_ko <- virus_ko %>% as.data.frame() %>% rownames_to_column(var = "ID")

virus_ko <- left_join(virus_ko,total_reflection[,c(2:4)],
                        by=c("ID"="final_MRID"))

virus_ko <- virus_ko[,c(1,(ncol(virus_ko) - 1),ncol(virus_ko),
                            2:(ncol(virus_ko) - 2))]

paired_virus_ko_cova <- left_join(virus_ko,total_cova,
                                    by= c("pureID"="MRID",
                                          "timepoint"="timepoint") )

paired_virus_ko_cova_matrix <- paired_virus_ko_cova[,c(4:ncol(virus_ko))]

library(dplyr)
library(vegan)
set.seed(123)
# 存储结果的 data frame
results <- data.frame(variable = character(), R2 = numeric(), p_value = numeric(), stringsAsFactors = FALSE)
# 遍历变量
for (var in variables) {
  # 删除该变量有缺失值的样本
  tmp_data <- paired_virus_ko_cova %>% filter(!is.na(!!sym(var)))
  
  # 提取微生物矩阵
  tmp_matrix <- tmp_data[,c(4:ncol(virus_ko))]
  
  # 计算 Adonis2
  formula <- as.formula(paste("tmp_matrix ~", var))
  model <- adonis2(formula, data = tmp_data, 
                   permutations = 1000, method="bray",
                   strata = tmp_data$pureID)
  
  # 存储结果
  results <- rbind(results, data.frame(
    variable = var,
    R2 = model[1, 3],
    p_value = model[1, 5]
  ))
}

paired_virus_KO_cova <- results %>% mutate(fdr=p.adjust(p_value,method="fdr"))

###------{05.02.09 ARGs_mergas_RPKG}-------------
# 基于bray-curtis距离进行计算
mergares_RPKG <- mergares_RPKG %>% t()  
mergares_RPKG <- mergares_RPKG %>% as.data.frame() %>% rownames_to_column(var = "ID")

mergares_RPKG <- left_join(mergares_RPKG,total_reflection[,c(2:4)],
                      by=c("ID"="final_MRID"))

mergares_RPKG <- mergares_RPKG[,c(1,(ncol(mergares_RPKG) - 1),ncol(mergares_RPKG),
                        2:(ncol(mergares_RPKG) - 2))]

paired_mergares_RPKG_cova <- left_join(mergares_RPKG,total_cova,
                                  by= c("pureID"="MRID",
                                        "timepoint"="timepoint") )

paired_mergares_RPKG_cova_matrix <- paired_mergares_RPKG_cova[,c(4:ncol(mergares_RPKG))]

library(dplyr)
library(vegan)
set.seed(123)
# 存储结果的 data frame
results <- data.frame(variable = character(), R2 = numeric(), p_value = numeric(), stringsAsFactors = FALSE)
# 遍历变量
for (var in variables) {
  # 删除该变量有缺失值的样本
  tmp_data <- paired_mergares_RPKG_cova %>% filter(!is.na(!!sym(var)))
  
  # 提取微生物矩阵
  tmp_matrix <- tmp_data[,c(4:ncol(mergares_RPKG))]
  
  # 计算 Adonis2
  formula <- as.formula(paste("tmp_matrix ~", var))
  model <- adonis2(formula, data = tmp_data, 
                   permutations = 1000, method="bray",
                   strata = tmp_data$pureID)
  
  # 存储结果
  results <- rbind(results, data.frame(
    variable = var,
    R2 = model[1, 3],
    p_value = model[1, 5]
  ))
}

paired_ARGs_mergas_RPKG_cova <- results %>% mutate(fdr=p.adjust(p_value,method="fdr"))



###------{05.03 collect results into one table}-------------
Sociodemographics <- c("age", "sex", "location", "couple")
Anthropometrics <- c("BMI", "WH", "sbp", "dbp")
Lifestyle <- c("smoke", "drink", "tea", "exercise_hours_perweek")
Biochemical_measures <- c( "ALT", "DBIL", "CREA", "UREA", "UA", "GLU", "CH", "TG",
                           "HDL", "LDL", "TB", "CYS_C")
Diseases <- c("HTD2", "DM2","obesity")
cognitive_phenotypes <- c("edu_final", "MMSE_totalscore", 
                           "MoCAtotal_score", "cognition","ApoE.e4.carrier")
diet <- c("hPDI","FC1","FC2","FC3","FC4")
medicine <- c("antibiotics")
Brain_MRI <- c("frontal", "parietal","temporal","occipital","Hippocampus", 
               "Thalamus", "Amygdala", "Accumbens", "Pallidum", "Caudate",
               "Putamen","CSF","Ventricle","Brain_Stem","SupraTentorialVol",
               "CerebralWhiteMatterVol","TotalGrayVol","eTIV")

ATN_biomarkers <- c( "NFL","Abeta.42","Abeta.40","GFAP",
                     "pTau.217","Abeta42_40")

#
bac_cova <- bac_cova %>% 
  mutate(outcometype = "bac_taxa",
         exposuretype = case_when(
           variable %in% Sociodemographics ~ "Sociodemographics",
           variable %in% Anthropometrics ~ "Anthropometrics",
           variable %in% Lifestyle ~ "Lifestyle",
           variable %in% Biochemical_measures ~ "Biochemical_measures",
           variable %in% Diseases ~ "Diseases",
           variable %in% cognitive_phenotypes ~ "cognitive_phenotypes",
           variable %in% diet ~ "Diet",
           variable %in% medicine ~ "medicine",
           variable %in% Brain_MRI ~ "Brain_MRI",
           variable %in% ATN_biomarkers ~ "ATN_biomarkers",
           TRUE ~ "Other"  # 其他未分类的变量
         ))

Euk_cova <- Euk_cova %>% 
  mutate(outcometype = "euk_taxa",
         exposuretype = case_when(
           variable %in% Sociodemographics ~ "Sociodemographics",
           variable %in% Anthropometrics ~ "Anthropometrics",
           variable %in% Lifestyle ~ "Lifestyle",
           variable %in% Biochemical_measures ~ "Biochemical_measures",
           variable %in% Diseases ~ "Diseases",
           variable %in% cognitive_phenotypes ~ "cognitive_phenotypes",
           variable %in% diet ~ "Diet",
           variable %in% medicine ~ "medicine",
           variable %in% Brain_MRI ~ "Brain_MRI",
           variable %in% ATN_biomarkers ~ "ATN_biomarkers",
           TRUE ~ "Other"  # 其他未分类的变量
         ))

Euk_KO_cova <- Euk_KO_cova %>% 
  mutate(outcometype = "Euk_KO",
         exposuretype = case_when(
           variable %in% Sociodemographics ~ "Sociodemographics",
           variable %in% Anthropometrics ~ "Anthropometrics",
           variable %in% Lifestyle ~ "Lifestyle",
           variable %in% Biochemical_measures ~ "Biochemical_measures",
           variable %in% Diseases ~ "Diseases",
           variable %in% cognitive_phenotypes ~ "cognitive_phenotypes",
           variable %in% diet ~ "Diet",
           variable %in% medicine ~ "medicine",
           variable %in% Brain_MRI ~ "Brain_MRI",
           variable %in% ATN_biomarkers ~ "ATN_biomarkers",
           TRUE ~ "Other"  # 其他未分类的变量
         ))

virus_cova <- virus_cova %>% 
  mutate(outcometype = "virus_taxa",
         exposuretype = case_when(
           variable %in% Sociodemographics ~ "Sociodemographics",
           variable %in% Anthropometrics ~ "Anthropometrics",
           variable %in% Lifestyle ~ "Lifestyle",
           variable %in% Biochemical_measures ~ "Biochemical_measures",
           variable %in% Diseases ~ "Diseases",
           variable %in% cognitive_phenotypes ~ "cognitive_phenotypes",
           variable %in% diet ~ "Diet",
           variable %in% medicine ~ "medicine",
           variable %in% Brain_MRI ~ "Brain_MRI",
           variable %in% ATN_biomarkers ~ "ATN_biomarkers",
           TRUE ~ "Other"  # 其他未分类的变量
         ))

paired_bac_func_hmm_cova <- paired_bac_func_hmm_cova  %>% 
  mutate(outcometype = "bac_func_hmm",
         exposuretype = case_when(
           variable %in% Sociodemographics ~ "Sociodemographics",
           variable %in% Anthropometrics ~ "Anthropometrics",
           variable %in% Lifestyle ~ "Lifestyle",
           variable %in% Biochemical_measures ~ "Biochemical_measures",
           variable %in% Diseases ~ "Diseases",
           variable %in% cognitive_phenotypes ~ "cognitive_phenotypes",
           variable %in% diet ~ "Diet",
           variable %in% medicine ~ "medicine",
           variable %in% Brain_MRI ~ "Brain_MRI",
           variable %in% ATN_biomarkers ~ "ATN_biomarkers",
           TRUE ~ "Other"  # 其他未分类的变量
         ))

paired_bac_func_dbcan2_cova <- paired_bac_func_dbcan2_cova %>% 
  mutate(outcometype = "bac_func_dbcan2",
         exposuretype = case_when(
           variable %in% Sociodemographics ~ "Sociodemographics",
           variable %in% Anthropometrics ~ "Anthropometrics",
           variable %in% Lifestyle ~ "Lifestyle",
           variable %in% Biochemical_measures ~ "Biochemical_measures",
           variable %in% Diseases ~ "Diseases",
           variable %in% cognitive_phenotypes ~ "cognitive_phenotypes",
           variable %in% diet ~ "Diet",
           variable %in% medicine ~ "medicine",
           variable %in% Brain_MRI ~ "Brain_MRI",
           variable %in% ATN_biomarkers ~ "ATN_biomarkers",
           TRUE ~ "Other"  # 其他未分类的变量
         ))

paired_bac_func_merops_cova <- paired_bac_func_merops_cova %>% 
  mutate(outcometype = "bac_func_merops",
         exposuretype = case_when(
           variable %in% Sociodemographics ~ "Sociodemographics",
           variable %in% Anthropometrics ~ "Anthropometrics",
           variable %in% Lifestyle ~ "Lifestyle",
           variable %in% Biochemical_measures ~ "Biochemical_measures",
           variable %in% Diseases ~ "Diseases",
           variable %in% cognitive_phenotypes ~ "cognitive_phenotypes",
           variable %in% diet ~ "Diet",
           variable %in% medicine ~ "medicine",
           variable %in% Brain_MRI ~ "Brain_MRI",
           variable %in% ATN_biomarkers ~ "ATN_biomarkers",
           TRUE ~ "Other"  # 其他未分类的变量
         ))

paired_virus_KO_cova <- paired_virus_KO_cova %>% 
  mutate(outcometype = "virus_KO",
         exposuretype = case_when(
           variable %in% Sociodemographics ~ "Sociodemographics",
           variable %in% Anthropometrics ~ "Anthropometrics",
           variable %in% Lifestyle ~ "Lifestyle",
           variable %in% Biochemical_measures ~ "Biochemical_measures",
           variable %in% Diseases ~ "Diseases",
           variable %in% cognitive_phenotypes ~ "cognitive_phenotypes",
           variable %in% diet ~ "Diet",
           variable %in% medicine ~ "medicine",
           variable %in% Brain_MRI ~ "Brain_MRI",
           variable %in% ATN_biomarkers ~ "ATN_biomarkers",
           TRUE ~ "Other"  # 其他未分类的变量
         ))

paired_ARGs_mergas_RPKG_cova <- paired_ARGs_mergas_RPKG_cova %>% 
  mutate(outcometype = "ARGs_mergas_RPKG",
         exposuretype = case_when(
           variable %in% Sociodemographics ~ "Sociodemographics",
           variable %in% Anthropometrics ~ "Anthropometrics",
           variable %in% Lifestyle ~ "Lifestyle",
           variable %in% Biochemical_measures ~ "Biochemical_measures",
           variable %in% Diseases ~ "Diseases",
           variable %in% cognitive_phenotypes ~ "cognitive_phenotypes",
           variable %in% diet ~ "Diet",
           variable %in% medicine ~ "medicine",
           variable %in% Brain_MRI ~ "Brain_MRI",
           variable %in% ATN_biomarkers ~ "ATN_biomarkers",
           TRUE ~ "Other"  # 其他未分类的变量
         ))


adnosis_cova_all <- bind_rows(bac_cova,Euk_cova,virus_cova,
                              paired_bac_func_hmm_cova,
                              paired_bac_func_dbcan2_cova,
                              paired_bac_func_merops_cova,
                              Euk_KO_cova,
                              paired_virus_KO_cova,
                              paired_ARGs_mergas_RPKG_cova)
write.csv(adnosis_cova_all,"E://study//fdu//project//gutmicrobiota//total_code//01difference//adonsis_cova_total_strata.csv",row.names = F)

###------{05.04 adnosis for each specific categories}-------------
paired_bac_cova <- left_join(bac_species,total_cova,
                             by= c("pureID"="MRID",
                                   "timepoint"="timepoint") )

paired_euk_cova <- left_join(Euk_species,total_cova,
                             by= c("pureID"="MRID",
                                   "timepoint"="timepoint") )

paired_virus_cova <- left_join(paired_virus_family[,c(97,2,4:96)],total_cova,
                               by= c("MRID"="MRID",
                                     "timepoint"="timepoint") )

#paired_virus_cova <- left_join(virus,total_cova,
#                               by= c("pureID"="MRID",
#                                     "timepoint"="timepoint") )

paired_bac_hmm_cova <- left_join(bac_hmm,total_cova,
                                 by= c("pureID"="MRID",
                                       "timepoint"="timepoint") )

paired_bac_dbcan2_cova <- left_join(bac_dbcan2,total_cova,
                                    by= c("pureID"="MRID",
                                          "timepoint"="timepoint") )

paired_bac_merops_cova <- left_join(bac_merops,total_cova,
                                    by= c("pureID"="MRID",
                                          "timepoint"="timepoint") )

paired_euk_ko_cova <- left_join(euk_ko,total_cova,
                                by= c("pureID"="MRID",
                                      "timepoint"="timepoint") )

paired_virus_ko_cova <- left_join(virus_ko,total_cova,
                                  by= c("pureID"="MRID",
                                        "timepoint"="timepoint") )

paired_mergares_RPKG_cova <- left_join(mergares_RPKG,total_cova,
                                       by= c("pureID"="MRID",
                                             "timepoint"="timepoint") )

paired_cova_list <- list(paired_bac_cova,paired_euk_cova,paired_virus_cova,
                         paired_bac_dbcan2_cova,paired_bac_hmm_cova,
                         paired_bac_merops_cova,paired_euk_ko_cova,
                         paired_virus_ko_cova,
                         paired_mergares_RPKG_cova)
microbes_list <- c("bac","Euk","virus",
                   "bac_func_dbcan2","bac_func_hmm",
                   "bac_func_merops","Euk_KO",
                   "virus_KO",
                   "ARGs_mergas_RPKG")

#sociodemographics
formula_sociodemographics <- as.formula("tmp_matrix ~ couple + location + age + sex")
#Anthropometrics
formula_Anthropometrics <- as.formula("tmp_matrix ~ sbp + WH + BMI + dbp")
#Disease
formula_Disease <- as.formula("tmp_matrix ~ HTD2 + DM2 + obesity ")
#cognitive_phenotypes
formula_cognitive_phenotypes <- as.formula("tmp_matrix ~ edu_final + MMSE_totalscore + MoCAtotal_score + cognition + ApoE.e4.carrier")
#diet 
formula_diet  <- as.formula("tmp_matrix ~ hPDI + FC1 + FC2 + FC3 + FC4 ")
#Lifestyle
formula_Lifestyle  <- as.formula("tmp_matrix ~ smoke + drink + tea + exercise_hours_perweek ")
#Brain_MRI
formula_Brain_MRI  <- as.formula("tmp_matrix ~ frontal + parietal + temporal + occipital + Hippocampus+ 
               Thalamus + Amygdala + Accumbens + Pallidum + Caudate +
               Putamen + CSF + Ventricle + Brain_Stem + SupraTentorialVol +
               CerebralWhiteMatterVol + TotalGrayVol + eTIV")
#ATN_biomarkers
formula_ATN_biomarkers  <- as.formula("tmp_matrix ~ NFL + Abeta.42 + Abeta.40 + GFAP +
                     pTau.217 + Abeta42_40")
#Biochemical_measures
formula_Biochemical_measures  <- as.formula("tmp_matrix ~ ALT + DBIL + CREA + UREA + UA + GLU + CH + TG +
                           HDL + LDL + TB + CYS_C")
#medicine <- c("antibiotics")
formula_medicine  <- as.formula("tmp_matrix ~ antibiotics")



categories <- c("sociodemographics","Anthropometrics","Disease",
                "cognitive_phenotypes",
                "diet","Lifestyle","Brain_MRI","ATN_biomarkers",
                "Biochemical_measures","medicine")
formulas <- c(formula_sociodemographics,formula_Anthropometrics,formula_Disease,
              formula_cognitive_phenotypes,formula_diet,formula_Lifestyle,
              formula_Brain_MRI,formula_ATN_biomarkers,formula_Biochemical_measures,
              formula_medicine)
categories_res <- data.frame(category  = character(), microbe = character(), R2 = numeric(), p_value = numeric(), 
                             stringsAsFactors = FALSE)


for(i in 1:length(paired_cova_list)){
  for(j in 1:length(categories)){
    category <- categories[j]
    if (category == "sociodemographics"){
      variables <- c("age", "sex", "location", "couple")
    } else if(category == "Anthropometrics"){
      variables <- c("BMI", "WH", "sbp", "dbp")
    } else if(category == "Disease"){
      variables <- c("HTD2", "DM2","obesity")
    } else if(category == "cognitive_phenotypes"){
      variables <- c("edu_final", "MMSE_totalscore", 
        "MoCAtotal_score", "cognition","ApoE.e4.carrier")
    }else if(category == "diet"){
      variables <- c("hPDI","FC1","FC2","FC3","FC4")
    }else if(category == "Lifestyle"){
      variables <- c("smoke", "drink", "tea", "exercise_hours_perweek")
    }else if(category == "Brain_MRI"){
      variables <- c("frontal", "parietal","temporal","occipital","Hippocampus", 
                     "Thalamus", "Amygdala", "Accumbens", "Pallidum", "Caudate",
                     "Putamen","CSF","Ventricle","Brain_Stem","SupraTentorialVol",
                     "CerebralWhiteMatterVol","TotalGrayVol","eTIV")
    }else if(category == "ATN_biomarkers"){
      variables <- c( "NFL","Abeta.42","Abeta.40","GFAP",
                      "pTau.217","Abeta42_40")
    }else if(category == "Biochemical_measures"){
      variables <- c( "ALT", "DBIL", "CREA", "UREA", "UA", "GLU", "CH", "TG",
                      "HDL", "LDL", "TB", "CYS_C")
    }else if(category == "medicine"){
      variables <- c("antibiotics")
    }
    
    
    tmp_data <- paired_cova_list[i] %>% as.data.frame() %>% 
      filter(across(all_of(variables), ~ !is.na(.)))
    tmp_matrix <- tmp_data[,c(4:ncol(tmp_data))]
    tmp_matrix <- apply(tmp_matrix,2,as.numeric)
    #paired_cova_list <- list(paired_bac_cova,paired_Euk_cova,paired_virus_cova,
    #                         paired_bac_func_dbcan2_cova,paired_bac_func_hmm_cova,
    #                         paired_bac_func_merops_cova,paired_Euk_KO_cova,
    #                         paired_virus_KO_cova,paired_virus_KO_meta_cova,
    #                         paired_ARGs_mergas_RPKG_cova)
    
    
    
    # 计算 Adonis2
    set.seed(123)
    formula <- formulas[[j]]
    model <- adonis2(formula, data = tmp_data, 
                     permutations = 1000, method="bray",
                     strata = tmp_data$pureID,
                     na.rm =T)

    
    # 存储结果
    categories_res <- rbind(categories_res, data.frame(
      category = category,
      microbe = microbes_list[i],
      R2 = model[1, 3],
      p_value = model[1, 5]))
  }
}

categories_res <- categories_res %>% mutate(fdr=p.adjust(p_value,method="fdr"))
write.csv(categories_res,file="E://study//fdu//project//gutmicrobiota//total_code//01difference//categories_adonsis_cova_total_strata.csv",row.names = F)

save.image("E:/study/fdu/project/gutmicrobiota/data/001difference/001difference4_plot_adnosis_cova_strata_final.Rdata")
save.image("E:/study/fdu/project/gutmicrobiota/total_code/01difference/001difference4_plot_adnosis_cova_strata_final.Rdata")

#save.image("E:/study/fdu/project/gutmicrobiota/data/001difference/001difference4_plot_adnosis_cova.Rdata")
#save.image("E:/study/fdu/project/gutmicrobiota/total_code/01difference/001difference4_plot_adnosis_cova.Rdata")



###------{05.06 SV}-------------
rm(list=ls())
load("E:/study/fdu/project/gutmicrobiota/total_code/01difference/sv_brief.Rdata")
load("E:/study/fdu/project/gutmicrobiota/total_code/01difference/final_total_cova.Rdata")
remove_zero_rows_cols <- function(df) {
  # 获取数据框维度
  n_col <- ncol(df)
  n_row <- nrow(df)
  
  # 如果数据不足4列，直接返回原始数据（无需处理）
  if (n_col < 4) {
    message("数据框少于4列，未进行任何处理")
    return(df)
  }
  
  # 确定待检查列范围（第4列到最后）
  check_cols <- 4:n_col
  
  # 计算行保留条件（后续列不全为零）
  row_nonzero <- rowSums(df[, check_cols, drop = FALSE] != 0) > 0
  # 计算列保留条件（后续列不全为零）
  col_nonzero <- colSums(df[row_nonzero, check_cols, drop = FALSE] != 0) > 0
  
  # 创建最终列索引（前三列 + 保留的后续列）
  keep_cols <- c(1:3, check_cols[col_nonzero])
  
  # 返回处理后的数据框
  df[row_nonzero, keep_cols, drop = FALSE]
}

dsv_input_included <- dsv_input %>% 
  filter(!is.na(final_MRID)) %>% 
  filter(final_MRID %in% c(final_baseid,final_foid))

vsv_input_included <- vsv_input %>%
  filter(!is.na(final_MRID)) %>% 
  filter(final_MRID %in% c(final_baseid,final_foid))

dsv_list <- list() 
unique(dsv_need$final_organism_name)
for( i in 1:length(unique(dsv_need$final_organism_name))){
  genomeID_list <- dsv_need %>% filter(final_organism_name == unique(dsv_need$final_organism_name)[i]) %>% 
    pull("genomeID")
  ID_need <- c("final_MRID","pureID","timepoint",genomeID_list)
  tmp_dsv_df <- dsv_input_included %>% dplyr::select(contains(ID_need))
  dsv_list[[i]] <- tmp_dsv_df
}

vsv_list <- list() 
unique(vsv_need$final_organism_name)
for( i in 1:length(unique(vsv_need$final_organism_name))){
  genomeID_list <- vsv_need %>% filter(final_organism_name == unique(vsv_need$final_organism_name)[i]) %>% 
    pull("genomeID")
  ID_need <- c("final_MRID","pureID","timepoint",genomeID_list)
  tmp_vsv_df <- vsv_input_included %>% dplyr::select(contains(ID_need))
  vsv_list[[i]] <- tmp_vsv_df
}

sv_total_list <- c(dsv_list,vsv_list)
feature_list <- c(paste0("dsv_",unique(dsv_need$final_organism_name)), 
                  paste0("vsv_",unique(vsv_need$final_organism_name)))

variables <- names(total_cova)[3:(ncol(total_cova)-1)]

total_result <- data.frame(variable = character(), 
                           R2 = numeric(),
                           p_value = numeric(),
                           svid = character(),
                           stringsAsFactors = FALSE)
for(i in 1:length(sv_total_list)){
  tmp_sv <- sv_total_list[[i]] %>% as.data.frame()
    
  tmp_sv_cova <- left_join(tmp_sv,total_cova,
                             by= c("pureID"="MRID",
                                   "timepoint"="timepoint") )

  library(dplyr)
  library(vegan)
  set.seed(123)
  # 存储结果的 data frame
  for (var in variables){  
    if (i != 12){
      tmp_sv_data <- tmp_sv_cova %>% filter(!is.na(!!sym(var)))
      
      tmp_sv_data <- tmp_sv_data[!apply(tmp_sv_data[,c(4:ncol(tmp_sv))], 1, 
                                        function(x) all(x == 0)), ]
      
      tmp_sv_cova_matrix <- tmp_sv_data[,c(4:ncol(tmp_sv))] %>% as.matrix()
    }else if( i == 12){
      tmp_sv_data <- tmp_sv_cova %>% filter(!is.na(!!sym(var)))
      
      tmp_sv_data <- tmp_sv_data %>% filter(`GUT_GENOME040165.2893_2894` != 0)
      
      tmp_sv_cova_matrix <- matrix( tmp_sv_data[,4], ncol = 1)
    }
    
    # 计算 Adonis2
    formula <- as.formula(paste("tmp_sv_cova_matrix ~", var))
    model <- adonis2(formula, data = tmp_sv_data, 
                     permutations = 1000, method="canberra",
                     strata = tmp_sv_data$pureID,
                     na.rm =T)
    
    # 存储结果
    total_result <- rbind(total_result, data.frame(
      variable = var,
      R2 = model[1, 3],
      p_value = model[1, 5],
      svid = feature_list[i]
    ))
  }
}

sv_total_result <- total_result %>% mutate(fdr=p.adjust(p_value,method="fdr"))
write.csv(sv_total_result ,"E://study//fdu//project//gutmicrobiota//total_code//01difference//sv_total_adonsis_cova_total_strata.csv",row.names = F)



#sociodemographics
formula_sociodemographics <- as.formula("tmp_sv_cova_matrix ~ couple + location + age + sex")
#Anthropometrics
formula_Anthropometrics <- as.formula("tmp_sv_cova_matrix ~ sbp + WH + BMI + dbp")
#Disease
formula_Disease <- as.formula("tmp_sv_cova_matrix ~ HTD2 + DM2 + obesity ")
#cognitive_phenotypes
formula_cognitive_phenotypes <- as.formula("tmp_sv_cova_matrix ~ edu_final + MMSE_totalscore + MoCAtotal_score + cognition + ApoE.e4.carrier")
#diet 
formula_diet  <- as.formula("tmp_sv_cova_matrix ~ hPDI + FC1 + FC2 + FC3 + FC4 ")
#Lifestyle
formula_Lifestyle  <- as.formula("tmp_sv_cova_matrix ~ smoke + drink + tea + exercise_hours_perweek ")
#Brain_MRI
formula_Brain_MRI  <- as.formula("tmp_sv_cova_matrix ~ frontal + parietal + temporal + occipital + Hippocampus+ 
               Thalamus + Amygdala + Accumbens + Pallidum + Caudate +
               Putamen + CSF + Ventricle + Brain_Stem + SupraTentorialVol +
               CerebralWhiteMatterVol + TotalGrayVol + eTIV")
#ATN_biomarkers
formula_ATN_biomarkers  <- as.formula("tmp_sv_cova_matrix ~ NFL + Abeta.42 + Abeta.40 + GFAP +
                     pTau.217 + Abeta42_40")
#Biochemical_measures
formula_Biochemical_measures  <- as.formula("tmp_sv_cova_matrix ~ ALT + DBIL + CREA + UREA + UA + GLU + CH + TG +
                           HDL + LDL + TB + CYS_C")
#medicine <- c("antibiotics")
formula_medicine  <- as.formula("tmp_sv_cova_matrix ~ antibiotics")



categories <- c("sociodemographics","Anthropometrics","Disease",
                "cognitive_phenotypes",
                "diet","Lifestyle","Brain_MRI","ATN_biomarkers",
                "Biochemical_measures","medicine")
formulas <- c(formula_sociodemographics,formula_Anthropometrics,formula_Disease,
              formula_cognitive_phenotypes,formula_diet,formula_Lifestyle,
              formula_Brain_MRI,formula_ATN_biomarkers,formula_Biochemical_measures,
              formula_medicine)


sv_categories_res <- data.frame(category  = character(), microbe = character(), R2 = numeric(), p_value = numeric(), 
                             stringsAsFactors = FALSE)

for(i in c(1:11,13:length(sv_total_list))){
  for(j in 1:length(categories)){
    category <- categories[j]
    if (category == "sociodemographics"){
      variables <- c("age", "sex", "location", "couple")
    } else if(category == "Anthropometrics"){
      variables <- c("BMI", "WH", "sbp", "dbp")
    } else if(category == "Disease"){
      variables <- c("HTD2", "DM2","obesity")
    } else if(category == "cognitive_phenotypes"){
      variables <- c("edu_final", "MMSE_totalscore", 
                     "MoCAtotal_score", "cognition","ApoE.e4.carrier")
    }else if(category == "diet"){
      variables <- c("hPDI","FC1","FC2","FC3","FC4")
    }else if(category == "Lifestyle"){
      variables <- c("smoke", "drink", "tea", "exercise_hours_perweek")
    }else if(category == "Brain_MRI"){
      variables <- c("frontal", "parietal","temporal","occipital","Hippocampus", 
                     "Thalamus", "Amygdala", "Accumbens", "Pallidum", "Caudate",
                     "Putamen","CSF","Ventricle","Brain_Stem","SupraTentorialVol",
                     "CerebralWhiteMatterVol","TotalGrayVol","eTIV")
    }else if(category == "ATN_biomarkers"){
      variables <- c( "NFL","Abeta.42","Abeta.40","GFAP",
                      "pTau.217","Abeta42_40")
    }else if(category == "Biochemical_measures"){
      variables <- c( "ALT", "DBIL", "CREA", "UREA", "UA", "GLU", "CH", "TG",
                      "HDL", "LDL", "TB", "CYS_C")
    }else if(category == "medicine"){
      variables <- c("antibiotics")
    }
    
    tmp_sv <- sv_total_list[[i]] %>% as.data.frame() 
    
    tmp_sv_cova <- left_join(tmp_sv,total_cova,
                             by= c("pureID"="MRID",
                                   "timepoint"="timepoint"))
    
    tmp_sv_cova <- tmp_sv_cova %>%
      filter(!if_any(all_of(variables), is.na)) 
    
      tmp_sv_data <- tmp_sv_cova
      #tmp_sv_data <- tmp_sv_cova %>% filter(!is.na(!!sym(variables)))
      
      tmp_sv_data <- tmp_sv_data[!apply(tmp_sv_data[,c(4:ncol(tmp_sv))], 1, 
                                        function(x) all(x == 0)), ]
      
      tmp_sv_cova_matrix <- tmp_sv_data[,c(4:ncol(tmp_sv))] %>% as.matrix()
      tmp_sv_cova_matrix <- apply(tmp_sv_cova_matrix,2,as.numeric)
      tmp_sv_cova_matrix <- as.matrix(tmp_sv_cova_matrix)
      
      # 计算 Adonis2: at least 2 columns
      set.seed(123)
      formula <- formulas[[j]]
      model <- adonis2(formula, data = tmp_sv_data, 
                       permutations = 1000, method="canberra",
                       strata = tmp_sv_data$pureID)
    
    #paired_cova_list <- list(paired_bac_cova,paired_Euk_cova,paired_virus_cova,
    #                         paired_bac_func_dbcan2_cova,paired_bac_func_hmm_cova,
    #                         paired_bac_func_merops_cova,paired_Euk_KO_cova,
    #                         paired_virus_KO_cova,paired_virus_KO_meta_cova,
    #                         paired_ARGs_mergas_RPKG_cova)
    
    
    # 存储结果
    sv_categories_res <- rbind(sv_categories_res, data.frame(
      category = category,
      sv = feature_list[i],
      R2 = model[1, 3],
      p_value = model[1, 5]))
  }
}


sv_categories_res <- sv_categories_res %>% mutate(fdr=p.adjust(p_value,method="fdr"))
write.csv(sv_categories_res ,"E://study//fdu//project//gutmicrobiota//total_code//01difference//sv_categories_adonsis_cova_total_strata.csv",row.names = F)


save.image("E:/study/fdu/project/gutmicrobiota/data/001difference/SV_plot_adnosis_cova_strata_final.Rdata")
save.image("E:/study/fdu/project/gutmicrobiota/total_code/01difference/SV_plot_adnosis_cova_strata_final.Rdata")


save.image("E:/study/fdu/project/gutmicrobiota/data/001difference/SV_plot_adnosis_cova.Rdata")
save.image("E:/study/fdu/project/gutmicrobiota/total_code/01difference/SV_plot_adnosis_cova.Rdata")




###------{05.05  plot gut microbiota adnosis}-------------
####------{05.05.01 plot bac_taxa result}-------------
# 对数据框按照降序排列
rm(list = ls())
library(tidyverse)
#load(("E:/study/fdu/project/gutmicrobiota/data/001difference/001difference4_plot_adnosis_cova.Rdata"))
adonsis_total <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/adonsis2_strata1104/adonsis_cova_total_strata.csv") 

vartype <- adonsis_total[,c(1,6)] %>% distinct()

adonsis_total <- adonsis_total %>% 
  filter(exposuretype %in% c("Anthropometrics","Biochemical_measures",
                             "Diet","Diseases","Lifestyle",
                 "medicine","Sociodemographics"))

category_adonsis_total <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/adonsis2_strata1104/categories_adonsis_cova_total_strata.csv") %>% 
  filter(category %in% c("Anthropometrics","Biochemical_measures","diet","Disease","Lifestyle",
                             "medicine","sociodemographics"))

sv_adonsis_total <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/adonsis2_strata1104/sv_total_adonsis_cova_total_strata.csv")
sv_adonsis_total <- left_join(sv_adonsis_total, vartype,by=c("variable"="variable"))

sv_adonsis_total <- sv_adonsis_total %>% 
  filter(exposuretype %in% c("Anthropometrics","Biochemical_measures","diet","Disease","Lifestyle",
                             "medicine","sociodemographics"))
  
sv_category_adonsis_total <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/adonsis2_strata1104/sv_categories_adonsis_cova_total_strata.csv") %>% 
  filter(category %in% c("Anthropometrics","Biochemical_measures","diet","Disease","Lifestyle",
                         "medicine","sociodemographics"))


#adonsis_total$fdr <- p.adjust(adonsis_total$p_value,method = "fdr")
#category_adonsis_total$fdr <- p.adjust(category_adonsis_total$p_value,method = "fdr")
#sv_adonsis_total$fdr <- p.adjust(sv_adonsis_total$p_value,method = "fdr")
#sv_category_adonsis_total$fdr <- p.adjust(sv_category_adonsis_total$p_value,method = "fdr")


library(dplyr)
library(tidyr)
library(fmsb)
library(scales)
library(RColorBrewer)

df <- category_adonsis_total %>% filter(category != "sociodemographics")
categories <- c("Anthropometrics" ,"Biochemical_measures","Lifestyle",
                "diet","medicine","Disease")
max_val <- max(df$R2, na.rm = TRUE)
min_val <- 0

#定义不同颜色
colors <- c("#66C2A5","#8DA0CB","#E78AC3","#A6D854","#FFD92F","#E5C494")
#colors <- RColorBrewer::brewer.pal(length(categories), "Set2")
# "#66C2A5" "#8DA0CB" "#E78AC3" "#A6D854" "#FFD92F" "#E5C494"


#设置画布布局
op <- par(mfrow = c(2, 3), mar = c(2, 2, 3, 3))

for (i in seq_along(categories)) {
  cat <- categories[i]
  this_color <- colors[i]
  
  tmp <- df %>%
    filter(category == cat) %>%
    select(microbe, R2) %>%
    pivot_wider(names_from = microbe, values_from = R2)
  
  microbes <- unique(df$microbe)
  for (m in microbes) {
    if (!m %in% colnames(tmp)) tmp[[m]] <- NA
  }
  tmp <- tmp[, microbes]
  
  radar_data <- rbind(rep(max_val, length(microbes)),
                      rep(min_val, length(microbes)),
                      tmp[1, ])
  colnames(radar_data) <- microbes
  
  # 绘制雷达图
  radarchart(radar_data,
             axistype = 1,
             pcol = this_color,
             pfcol = alpha(this_color, 0.4),
             plwd = 3,
             cglcol = "grey",
             cglty = 1,
             cglwd = 0.8,
             axislabcol = NA,      # 不显示刻度数字
             caxislabels = rep("", 5),   # 🔥 去掉刻度标签
             vlcex = 0.9
  )
  
  #添加 R² 值标注
  vals <- as.numeric(tmp[1, ])
  n <- length(vals)
  angles <- seq(0, 2 * pi, length.out = n + 1)[- (n + 1)]
  
  #极坐标转换为文本位置
  # 比例乘上 1.05 让文字稍微偏离雷达边缘
  text_x <- (vals / max_val) * sin(angles) * 1.05
  text_y <- (vals / max_val) * cos(angles) * 1.05
  
  text(text_x, text_y,
       labels = formatC(vals, format = "f", digits = 2),
       col = "black", cex = 0.8, font = 2)
  
  # 添加标题
  title(main = cat, line = 0.5, cex.main = 1.1)
}

par(op)


##sociodemographics only
df_sociodemographics <- category_adonsis_total %>% filter(category == "sociodemographics")

# 构建 radar 数据框
max_val <- max(df_sociodemographics$R2)
min_val <- 0
radar_data <- rbind(rep(max_val, nrow(df_sociodemographics)),   # 最大值行
                    rep(min_val, nrow(df_sociodemographics)),   # 最小值行
                    df_sociodemographics$R2)
colnames(radar_data) <- df_sociodemographics$microbe
radar_data <- as.data.frame(radar_data)
#设置配色
this_color <- "#FC8D62"
"#3674B5"
"#4DA8DA"

# 绘图
par(mar = c(2, 2, 2, 2))
# 绘制雷达图
radarchart(radar_data,
           axistype = 1,
           pcol = this_color,
           pfcol = alpha(this_color, 0.4),
           plwd = 3,
           cglcol = "grey",
           cglty = 1,
           cglwd = 0.8,
           axislabcol = NA,      # 不显示刻度数字
           caxislabels = rep("", 5),   # 🔥 去掉刻度标签
           vlcex = 0.9
)

# 标题
title(main = "sociodemographics", line = 1, cex.main = 1.2)

# ✅ 在每个角标注具体 R² 值（保留两位小数）
angles <- seq(0, 2*pi, length.out = nrow(df_sociodemographics) + 1)[- (nrow(df_sociodemographics) + 1)]
radii <- radar_data[3, ]
for (i in seq_along(radii)) {
  text(x = sin(angles[i]) * (radii[i] + 0.03),
       y = cos(angles[i]) * (radii[i] + 0.03),
       labels = sprintf("%.2f", radii[i]),
       cex = 0.8, col = "black")
}


# detailed  R2 explained by each phenotypes
# bac_taxa as example


adonsis_total$exposuretype <- factor(adonsis_total$exposuretype,
                                         labels = c("Sociodemographics","Anthropometrics","Biochemical_measures",
                                                    "Lifestyle","Diet","Diseases","medicine"),
                                         levels = c("Sociodemographics","Anthropometrics","Biochemical_measures",
                                                    "Lifestyle","Diet","Diseases","medicine"))
adonsis_total <- adonsis_total[order(adonsis_total$exposuretype, 
                                     adonsis_total$outcometype, 
                                     -adonsis_total$R2), ]

adonsis_total <- adonsis_total %>% 
  mutate(sig = case_when(fdr <0.001 ~ "***",
                         fdr <0.01 ~ "**",
                         fdr <0.05 ~ "*",
                         TRUE ~ ""  # 其他未分类的变量
  ))

#adonsis_total$exposuretype <- factor(adnosis_cova_all$exposuretype,
#                                        labels = c("Sociodemographics","Anthropometrics","Diseases","medicine",
#                                                   "Lifestyle","Diet","Biochemical_measures",
#                                                   "cognitive_phenotypes","ATN_biomarkers","Brain_MRI"),
#                                        levels = c("Sociodemographics","Anthropometrics","Diseases","medicine",
#                                                   "Lifestyle","Diet","Biochemical_measures",
#                                                   "cognitive_phenotypes","ATN_biomarkers","Brain_MRI"))
#adnosis_cova_all <- adnosis_cova_all[order(adnosis_cova_all$exposuretype, 
#                                           adnosis_cova_all$outcometype, 
#                                           -adnosis_cova_all$R2), ]

#adnosis_cova_all <- adnosis_cova_all %>% 
#  mutate(sig = case_when(fdr <0.001 ~ "***",
#                         fdr <0.01 ~ "**",
#                         fdr <0.05 ~ "*",
#                         TRUE ~ ""  # 其他未分类的变量
#  ))

#ARGs_mergas_RPKG 
#bac_func_dbcan2     
#bac_func_hmm  
#bac_func_merops        
#bac_taxa 
#euk_taxa         
#virus_KO    
#virus_KO_meta       
#virus_taxa 

bac_adonsis_total <- adonsis_total %>% filter(outcometype == "bac_taxa")

color <- c("#FC8D62","#66C2A5","#8DA0CB","#E78AC3","#A6D854","#FFD92F","#E5C494")

# 使用 ggplot 绘制条形图
library(ggsci)
color<-pal_futurama()(12)
scales::show_col(color)


bac_adonsis_total <- bac_adonsis_total %>% 
  filter(variable != "couple")

#color[1:10]
bac_taxa_adnosis_plot <- ggplot(bac_adonsis_total, 
                                aes(x = variable, 
                                    y = R2, 
                                    fill = exposuretype)) +
  geom_bar(stat = "identity", position = "dodge") +
  geom_text(aes(label = round(R2, 4)), 
            hjust = -0.5, colour = "black", position = position_dodge(0.9)) +
  geom_text(aes(label = sig), 
            hjust = -0.5, vjust = 0.5, colour = "black", position = position_dodge(0.9)) +
  labs(x = "", y = "R²", title = "", size = 15) +
  facet_wrap(~outcometype, scales = "free_x") +
  scale_x_discrete(limits = rev(bac_adonsis_total$variable)) +
  scale_y_continuous(limits = c(0, 0.5770)) +
  ggbreak::scale_y_break(
    breaks = c(0.015, 0.575),
    scales = c(1, 0.5),   # 上半段仅为下半段的 25%，非常紧凑
    space = 0.2,
    expand = FALSE
  )+
  coord_flip() +
  scale_fill_manual(values = c("#FC8D62","#66C2A5","#8DA0CB",
                               "#E78AC3","#A6D854","#FFD92F","#E5C494")) +
  theme_classic() +
  theme(
    title = element_text(size = 20),
    legend.position = 'bottom',
    axis.text.x = element_text(angle = 0, hjust = 1),
    axis.text.y = element_text(size = 10),
    strip.background = element_blank(),
    # 键：仅保留左侧纵坐标
    panel.spacing = unit(1, "lines"),
    axis.line.y.right = element_blank(),
    axis.text.y.right = element_blank(),
    axis.ticks.y.right = element_blank(),
    axis.text.x.top = element_blank(),
    axis.ticks.x.top = element_blank(),
    axis.line.x.top = element_blank()
  );bac_taxa_adnosis_plot 

ggsave(bac_taxa_adnosis_plot,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/adonsis2_strata1104/bac_taxa_adnosis_plot.pdf",
       h=12,
       w=6)


bac_adonsis_total <- bac_adonsis_total %>% 
  filter(variable != "couple")

# 修改后的绘图代码：取消了 y 轴截断
bac_taxa_adnosis_plot <- ggplot(bac_adonsis_total, 
                                aes(x = variable, 
                                    y = R2, 
                                    fill = exposuretype)) +
  geom_bar(stat = "identity", position = "dodge") +
  # 调整了 hjust 确保标签显示完整
  geom_text(aes(label = round(R2, 4)), 
            hjust = -0.2, colour = "black", position = position_dodge(0.9), size = 3) +
  geom_text(aes(label = sig), 
            hjust = -0.8, vjust = 0.5, colour = "black", position = position_dodge(0.9)) +
  labs(x = "", y = "R²", title = "") +
  facet_wrap(~outcometype, scales = "free_x") +
  scale_x_discrete(limits = rev(unique(bac_adonsis_total$variable))) +
  # 建议根据你的 R2 最大值动态调整 limits，或者干脆不设上限让它自动调整
  # 这里为了保险，稍微调大了一点点上限，防止文字溢出
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) + 
  coord_flip() +
  scale_fill_manual(values = c("#FC8D62","#66C2A5","#8DA0CB",
                               "#E78AC3","#A6D854","#FFD92F","#E5C494")) +
  theme_classic() +
  theme(
    title = element_text(size = 20),
    legend.position = 'bottom',
    axis.text.x = element_text(angle = 0, hjust = 0.5), # 翻转后 x 轴其实是原 y 轴数值
    axis.text.y = element_text(size = 10),
    strip.background = element_blank(),
    panel.spacing = unit(1, "lines")
  )

bac_taxa_adnosis_plot

ggsave(bac_taxa_adnosis_plot,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/adonsis2_strata1104/bac_taxa_adnosis_plot_final.pdf",
       h=12,
       w=6)




#only sig
library(dplyr)
library(forcats)

df_plot <- bac_adonsis_total %>%
  filter(fdr < 0.05) %>%
  droplevels() %>%   # 删除无用因子水平
  mutate(
    variable = fct_reorder(variable, R2),   # 按 R2 排序（更科学）
    exposuretype = fct_drop(exposuretype)   # 清理 exposuretype
  )
bac_sig_adnosis_plot <- ggplot(df_plot, 
       aes(x = variable, 
           y = R2, 
           fill = exposuretype)) +
  
  geom_bar(stat = "identity", position = "dodge") +
  
  geom_text(aes(label = round(R2, 4)), 
            hjust = -0.2,
            position = position_dodge(0.9),
            size = 3) +
  
  geom_text(aes(label = sig), 
            hjust = -0.8,
            position = position_dodge(0.9),
            size = 3) +
  
  labs(x = "", y = "R²") +
  
  facet_wrap(~outcometype, scales = "free_y") +
  
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  
  coord_flip() +
  
  scale_fill_manual(values = c("#FC8D62","#66C2A5","#8DA0CB",
                               "#E78AC3","#A6D854","#FFD92F","#E5C494")) +
  
  theme_classic() +
  theme(
    legend.position = 'bottom',
    axis.text.y = element_text(size = 10),
    strip.background = element_blank(),
    panel.spacing = unit(1, "lines")
  );bac_sig_adnosis_plot



####------{05.05.02 plot euk_taxa result}-------------

euk_adonsis_total <- adonsis_total %>% filter(outcometype == "euk_taxa")

euk_taxa_adnosis_plot <- ggplot(euk_adonsis_total, 
                                aes(x = variable, 
                                    y = R2, 
                                    fill = exposuretype)) +
  geom_bar(stat = "identity", position = "dodge") +
  geom_text(aes(label = round(R2, 4)), 
            hjust = -0.5, colour = "black", position = position_dodge(0.9)) +
  geom_text(aes(label = sig), 
            hjust = -0.5, vjust = 0.5, colour = "black", position = position_dodge(0.9)) +
  labs(x = "", y = "R²", title = "", size = 15) +
  facet_wrap(~outcometype, scales = "free_x") +
  scale_x_discrete(limits = rev(euk_adonsis_total$variable)) +
  scale_y_continuous(limits = c(0, 0.58)) +
  ggbreak::scale_y_break(
    breaks = c(0.01, 0.572),
    scales = c(1, 0.5),   # 上半段仅为下半段的 25%，非常紧凑
    space = 0.2,
    expand = FALSE
  )+
  coord_flip() +
  scale_fill_manual(values = c("#FC8D62","#66C2A5","#8DA0CB",
                               "#E78AC3","#A6D854","#FFD92F","#E5C494")) +
  theme_classic() +
  theme(
    title = element_text(size = 20),
    legend.position = 'bottom',
    axis.text.x = element_text(angle = 0, hjust = 1),
    axis.text.y = element_text(size = 10),
    strip.background = element_blank(),
    # 键：仅保留左侧纵坐标
    panel.spacing = unit(1, "lines"),
    axis.line.y.right = element_blank(),
    axis.text.y.right = element_blank(),
    axis.ticks.y.right = element_blank(),
    axis.text.x.top = element_blank(),
    axis.ticks.x.top = element_blank(),
    axis.line.x.top = element_blank()
  );euk_taxa_adnosis_plot 

ggsave(euk_taxa_adnosis_plot ,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/adonsis2_strata1104/euk_taxa_adnosis_plot .pdf",
       h=12,
       w=6)



euk_adonsis_total <- euk_adonsis_total %>% 
  filter(variable != "couple")

# 修改后的绘图代码：取消了 y 轴截断
euk_taxa_adnosis_plot <- ggplot(euk_adonsis_total, 
                                aes(x = variable, 
                                    y = R2, 
                                    fill = exposuretype)) +
  geom_bar(stat = "identity", position = "dodge") +
  # 调整了 hjust 确保标签显示完整
  geom_text(aes(label = round(R2, 4)), 
            hjust = -0.2, colour = "black", position = position_dodge(0.9), size = 3) +
  geom_text(aes(label = sig), 
            hjust = -0.8, vjust = 0.5, colour = "black", position = position_dodge(0.9)) +
  labs(x = "", y = "R²", title = "") +
  facet_wrap(~outcometype, scales = "free_x") +
  scale_x_discrete(limits = rev(unique(bac_adonsis_total$variable))) +
  # 建议根据你的 R2 最大值动态调整 limits，或者干脆不设上限让它自动调整
  # 这里为了保险，稍微调大了一点点上限，防止文字溢出
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) + 
  coord_flip() +
  scale_fill_manual(values = c("#FC8D62","#66C2A5","#8DA0CB",
                               "#E78AC3","#A6D854","#FFD92F","#E5C494")) +
  theme_classic() +
  theme(
    title = element_text(size = 20),
    legend.position = 'bottom',
    axis.text.x = element_text(angle = 0, hjust = 0.5), # 翻转后 x 轴其实是原 y 轴数值
    axis.text.y = element_text(size = 10),
    strip.background = element_blank(),
    panel.spacing = unit(1, "lines")
  )

euk_taxa_adnosis_plot

ggsave(euk_taxa_adnosis_plot,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/adonsis2_strata1104/euk_taxa_adnosis_plot_final.pdf",
       h=12,
       w=6)


####------{05.05.03 plot virus_taxa result}-------------
virus_adonsis_total <- adonsis_total %>% filter(outcometype == "virus_taxa")

virus_taxa_adnosis_plot <- ggplot(virus_adonsis_total, 
                                aes(x = variable, 
                                    y = R2, 
                                    fill = exposuretype)) +
  geom_bar(stat = "identity", position = "dodge") +
  geom_text(aes(label = round(R2, 4)), 
            hjust = -0.5, colour = "black", position = position_dodge(0.9)) +
  geom_text(aes(label = sig), 
            hjust = -0.5, vjust = 0.5, colour = "black", position = position_dodge(0.9)) +
  labs(x = "", y = "R²", title = "", size = 15) +
  facet_wrap(~outcometype, scales = "free_x") +
  scale_x_discrete(limits = rev(virus_adonsis_total$variable)) +
  scale_y_continuous(limits = c(0, 0.56)) +
  ggbreak::scale_y_break(
    breaks = c(0.015, 0.55),
    scales = c(1, 0.5),   # 上半段仅为下半段的 25%，非常紧凑
    space = 0.2,
    expand = FALSE
  )+
  coord_flip() +
  scale_fill_manual(values = c("#FC8D62","#66C2A5","#8DA0CB",
                               "#E78AC3","#A6D854","#FFD92F","#E5C494")) +
  theme_classic() +
  theme(
    title = element_text(size = 20),
    legend.position = 'bottom',
    axis.text.x = element_text(angle = 0, hjust = 1),
    axis.text.y = element_text(size = 10),
    strip.background = element_blank(),
    # 键：仅保留左侧纵坐标
    panel.spacing = unit(1, "lines"),
    axis.line.y.right = element_blank(),
    axis.text.y.right = element_blank(),
    axis.ticks.y.right = element_blank(),
    axis.text.x.top = element_blank(),
    axis.ticks.x.top = element_blank(),
    axis.line.x.top = element_blank()
  );virus_taxa_adnosis_plot 

ggsave(virus_taxa_adnosis_plot,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/adonsis2_strata1104/virus_taxa_adnosis_plot.pdf",
       h=12,
       w=6)


virus_adonsis_total <- virus_adonsis_total %>% 
  filter(variable != "couple")

# 修改后的绘图代码：取消了 y 轴截断
virus_taxa_adnosis_plot <- ggplot(virus_adonsis_total, 
                                aes(x = variable, 
                                    y = R2, 
                                    fill = exposuretype)) +
  geom_bar(stat = "identity", position = "dodge") +
  # 调整了 hjust 确保标签显示完整
  geom_text(aes(label = round(R2, 4)), 
            hjust = -0.2, colour = "black", position = position_dodge(0.9), size = 3) +
  geom_text(aes(label = sig), 
            hjust = -0.8, vjust = 0.5, colour = "black", position = position_dodge(0.9)) +
  labs(x = "", y = "R²", title = "") +
  facet_wrap(~outcometype, scales = "free_x") +
  scale_x_discrete(limits = rev(unique(bac_adonsis_total$variable))) +
  # 建议根据你的 R2 最大值动态调整 limits，或者干脆不设上限让它自动调整
  # 这里为了保险，稍微调大了一点点上限，防止文字溢出
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) + 
  coord_flip() +
  scale_fill_manual(values = c("#FC8D62","#66C2A5","#8DA0CB",
                               "#E78AC3","#A6D854","#FFD92F","#E5C494")) +
  theme_classic() +
  theme(
    title = element_text(size = 20),
    legend.position = 'bottom',
    axis.text.x = element_text(angle = 0, hjust = 0.5), # 翻转后 x 轴其实是原 y 轴数值
    axis.text.y = element_text(size = 10),
    strip.background = element_blank(),
    panel.spacing = unit(1, "lines")
  )

virus_taxa_adnosis_plot

ggsave(virus_taxa_adnosis_plot,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/adonsis2_strata1104/virus_taxa_adnosis_plot_final.pdf",
       h=12,
       w=6)



df_plot <- virus_adonsis_total %>%
  filter(fdr < 0.05) %>%
  mutate(variable = factor(variable, levels = unique(variable)))

virus_sig_adnosis_plot <- ggplot(df_plot, 
       aes(x = variable, 
           y = R2, 
           fill = exposuretype)) +
  
  geom_bar(stat = "identity", position = "dodge") +
  
  geom_text(aes(label = round(R2, 4)), 
            hjust = -0.2,
            position = position_dodge(0.9),
            size = 3) +
  
  geom_text(aes(label = sig), 
            hjust = -0.8,
            position = position_dodge(0.9),
            size = 3) +
  
  labs(x = "", y = "R²") +
  
  facet_wrap(~outcometype, scales = "free_y") +
  
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  
  coord_flip() +
  
  scale_fill_manual(values = c("#FC8D62","#66C2A5","#8DA0CB",
                               "#E78AC3","#A6D854","#FFD92F","#E5C494")) +
  
  theme_classic() +
  theme(
    legend.position = 'bottom',
    axis.text.y = element_text(size = 10),
    strip.background = element_blank(),
    panel.spacing = unit(1, "lines")
  );virus_sig_adnosis_plot


####------{05.05.04 plot bac_func_hmm result}-------------
bac_func_hmm_adonsis_total <- adonsis_total %>% filter(outcometype == "bac_func_hmm")

bac_func_hmm_adnosis_plot <- ggplot(bac_func_hmm_adonsis_total, 
                                  aes(x = variable, 
                                      y = R2, 
                                      fill = exposuretype)) +
  geom_bar(stat = "identity", position = "dodge") +
  geom_text(aes(label = round(R2, 4)), 
            hjust = -0.5, colour = "black", position = position_dodge(0.9)) +
  geom_text(aes(label = sig), 
            hjust = -0.5, vjust = 0.5, colour = "black", position = position_dodge(0.9)) +
  labs(x = "", y = "R²", title = "", size = 15) +
  facet_wrap(~outcometype, scales = "free_x") +
  scale_x_discrete(limits = rev(bac_func_hmm_adonsis_total$variable)) +
  scale_y_continuous(limits = c(0, 0.576)) +
  ggbreak::scale_y_break(
    breaks = c(0.03, 0.5755),
    scales = c(1, 0.5),   # 上半段仅为下半段的 25%，非常紧凑
    space = 0.2,
    expand = FALSE
  )+
  coord_flip() +
  scale_fill_manual(values = c("#FC8D62","#66C2A5","#8DA0CB",
                               "#E78AC3","#A6D854","#FFD92F","#E5C494")) +
  theme_classic() +
  theme(
    title = element_text(size = 20),
    legend.position = 'bottom',
    axis.text.x = element_text(angle = 0, hjust = 1),
    axis.text.y = element_text(size = 10),
    strip.background = element_blank(),
    # 键：仅保留左侧纵坐标
    panel.spacing = unit(1, "lines"),
    axis.line.y.right = element_blank(),
    axis.text.y.right = element_blank(),
    axis.ticks.y.right = element_blank(),
    axis.text.x.top = element_blank(),
    axis.ticks.x.top = element_blank(),
    axis.line.x.top = element_blank()
  );bac_func_hmm_adnosis_plot 

ggsave(bac_func_hmm_adnosis_plot,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/adonsis2_strata1104/bac_func_hmm_adnosis_plot.pdf",
       h=12,
       w=6)

bac_func_hmm_adonsis_total <- bac_func_hmm_adonsis_total %>% 
  filter(variable != "couple")

# 修改后的绘图代码：取消了 y 轴截断
bac_func_hmm_taxa_adnosis_plot <- ggplot(bac_func_hmm_adonsis_total, 
                                  aes(x = variable, 
                                      y = R2, 
                                      fill = exposuretype)) +
  geom_bar(stat = "identity", position = "dodge") +
  # 调整了 hjust 确保标签显示完整
  geom_text(aes(label = round(R2, 4)), 
            hjust = -0.2, colour = "black", position = position_dodge(0.9), size = 3) +
  geom_text(aes(label = sig), 
            hjust = -0.8, vjust = 0.5, colour = "black", position = position_dodge(0.9)) +
  labs(x = "", y = "R²", title = "") +
  facet_wrap(~outcometype, scales = "free_x") +
  scale_x_discrete(limits = rev(unique(bac_adonsis_total$variable))) +
  # 建议根据你的 R2 最大值动态调整 limits，或者干脆不设上限让它自动调整
  # 这里为了保险，稍微调大了一点点上限，防止文字溢出
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) + 
  coord_flip() +
  scale_fill_manual(values = c("#FC8D62","#66C2A5","#8DA0CB",
                               "#E78AC3","#A6D854","#FFD92F","#E5C494")) +
  theme_classic() +
  theme(
    title = element_text(size = 20),
    legend.position = 'bottom',
    axis.text.x = element_text(angle = 0, hjust = 0.5), # 翻转后 x 轴其实是原 y 轴数值
    axis.text.y = element_text(size = 10),
    strip.background = element_blank(),
    panel.spacing = unit(1, "lines")
  )

bac_func_hmm_taxa_adnosis_plot

ggsave(bac_func_hmm_taxa_adnosis_plot,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/adonsis2_strata1104/bac_func_hmm_taxa_adnosis_plot_final.pdf",
       h=12,
       w=6)



library(dplyr)
library(forcats)

df_plot <- bac_func_hmm_adonsis_total %>%
  filter(fdr < 0.05) %>%
  droplevels() %>%   # 删除无用因子水平
  mutate(
    variable = fct_reorder(variable, R2),   # 按 R2 排序（更科学）
    exposuretype = fct_drop(exposuretype)   # 清理 exposuretype
  )
bac_hmm_sig_adonsis_plot<- ggplot(df_plot, 
       aes(x = variable, 
           y = R2, 
           fill = exposuretype)) +
  
  geom_bar(stat = "identity", position = "dodge") +
  
  geom_text(aes(label = round(R2, 4)), 
            hjust = -0.2,
            position = position_dodge(0.9),
            size = 3) +
  
  geom_text(aes(label = sig), 
            hjust = -0.8,
            position = position_dodge(0.9),
            size = 3) +
  
  labs(x = "", y = "R²") +
  
  facet_wrap(~outcometype, scales = "free_y") +
  
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  
  coord_flip() +
  
  scale_fill_manual(values = c("#FC8D62","#66C2A5","#8DA0CB",
                               "#E78AC3","#A6D854","#FFD92F","#E5C494")) +
  
  theme_classic() +
  theme(
    legend.position = 'bottom',
    axis.text.y = element_text(size = 10),
    strip.background = element_blank(),
    panel.spacing = unit(1, "lines")
  );bac_hmm_sig_adonsis_plot




####------{05.05.05 plot bac_func_dbcan2 result}-------------
bac_func_dbcan2_adonsis_total <- adonsis_total %>% filter(outcometype == "bac_func_dbcan2")

bac_func_dbcan2_adnosis_plot <- ggplot(bac_func_dbcan2_adonsis_total, 
                                    aes(x = variable, 
                                        y = R2, 
                                        fill = exposuretype)) +
  geom_bar(stat = "identity", position = "dodge") +
  geom_text(aes(label = round(R2, 4)), 
            hjust = -0.5, colour = "black", position = position_dodge(0.9)) +
  geom_text(aes(label = sig), 
            hjust = -0.5, vjust = 0.5, colour = "black", position = position_dodge(0.9)) +
  labs(x = "", y = "R²", title = "", size = 15) +
  facet_wrap(~outcometype, scales = "free_x") +
  scale_x_discrete(limits = rev(bac_func_dbcan2_adonsis_total$variable)) +
  scale_y_continuous(limits = c(0, 0.556)) +
  ggbreak::scale_y_break(
    breaks = c(0.02, 0.5556),
    scales = c(1, 0.5),   # 上半段仅为下半段的 25%，非常紧凑
    space = 0.2,
    expand = FALSE
  )+
  coord_flip() +
  scale_fill_manual(values = c("#FC8D62","#66C2A5","#8DA0CB",
                               "#E78AC3","#A6D854","#FFD92F","#E5C494")) +
  theme_classic() +
  theme(
    title = element_text(size = 20),
    legend.position = 'bottom',
    axis.text.x = element_text(angle = 0, hjust = 1),
    axis.text.y = element_text(size = 10),
    strip.background = element_blank(),
    # 键：仅保留左侧纵坐标
    panel.spacing = unit(1, "lines"),
    axis.line.y.right = element_blank(),
    axis.text.y.right = element_blank(),
    axis.ticks.y.right = element_blank(),
    axis.text.x.top = element_blank(),
    axis.ticks.x.top = element_blank(),
    axis.line.x.top = element_blank()
  );bac_func_dbcan2_adnosis_plot

ggsave(bac_func_dbcan2_adnosis_plot,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/adonsis2_strata1104/bac_func_dbcan2_adnosis_plot.pdf",
       h=12,
       w=6)


bac_func_dbcan2_adonsis_total <- bac_func_dbcan2_adonsis_total %>% 
  filter(variable != "couple")

# 修改后的绘图代码：取消了 y 轴截断
bac_func_dbcan2_taxa_adnosis_plot <- ggplot(bac_func_dbcan2_adonsis_total, 
                                         aes(x = variable, 
                                             y = R2, 
                                             fill = exposuretype)) +
  geom_bar(stat = "identity", position = "dodge") +
  # 调整了 hjust 确保标签显示完整
  geom_text(aes(label = round(R2, 4)), 
            hjust = -0.2, colour = "black", position = position_dodge(0.9), size = 3) +
  geom_text(aes(label = sig), 
            hjust = -0.8, vjust = 0.5, colour = "black", position = position_dodge(0.9)) +
  labs(x = "", y = "R²", title = "") +
  facet_wrap(~outcometype, scales = "free_x") +
  scale_x_discrete(limits = rev(unique(bac_adonsis_total$variable))) +
  # 建议根据你的 R2 最大值动态调整 limits，或者干脆不设上限让它自动调整
  # 这里为了保险，稍微调大了一点点上限，防止文字溢出
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) + 
  coord_flip() +
  scale_fill_manual(values = c("#FC8D62","#66C2A5","#8DA0CB",
                               "#E78AC3","#A6D854","#FFD92F","#E5C494")) +
  theme_classic() +
  theme(
    title = element_text(size = 20),
    legend.position = 'bottom',
    axis.text.x = element_text(angle = 0, hjust = 0.5), # 翻转后 x 轴其实是原 y 轴数值
    axis.text.y = element_text(size = 10),
    strip.background = element_blank(),
    panel.spacing = unit(1, "lines")
  )

bac_func_dbcan2_taxa_adnosis_plot

ggsave(bac_func_dbcan2_taxa_adnosis_plot,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/adonsis2_strata1104/bac_func_dbcan2_taxa_adnosis_plot_final.pdf",
       h=12,
       w=6)



df_plot <- bac_func_dbcan2_adonsis_total %>%
  filter(fdr < 0.05) %>%
  droplevels() %>%   # 删除无用因子水平
  mutate(
    variable = fct_reorder(variable, R2),   # 按 R2 排序（更科学）
    exposuretype = fct_drop(exposuretype)   # 清理 exposuretype
  )
bac_dbcan2_sig_adonsis_plot<- ggplot(df_plot, 
                                  aes(x = variable, 
                                      y = R2, 
                                      fill = exposuretype)) +
  
  geom_bar(stat = "identity", position = "dodge") +
  
  geom_text(aes(label = round(R2, 4)), 
            hjust = -0.2,
            position = position_dodge(0.9),
            size = 3) +
  
  geom_text(aes(label = sig), 
            hjust = -0.8,
            position = position_dodge(0.9),
            size = 3) +
  
  labs(x = "", y = "R²") +
  
  facet_wrap(~outcometype, scales = "free_y") +
  
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  
  coord_flip() +
  
  scale_fill_manual(values = c("#FC8D62","#66C2A5","#8DA0CB",
                               "#E78AC3","#A6D854","#FFD92F","#E5C494")) +
  
  theme_classic() +
  theme(
    legend.position = 'bottom',
    axis.text.y = element_text(size = 10),
    strip.background = element_blank(),
    panel.spacing = unit(1, "lines")
  );bac_dbcan2_sig_adonsis_plot


####------{05.05.06 plot bac_func_merops result}-------------
bac_func_merops_adonsis_total <- adonsis_total %>% filter(outcometype == "bac_func_merops")

bac_func_merops_adnosis_plot <- ggplot(bac_func_merops_adonsis_total, 
                                       aes(x = variable, 
                                           y = R2, 
                                           fill = exposuretype)) +
  geom_bar(stat = "identity", position = "dodge") +
  geom_text(aes(label = round(R2, 4)), 
            hjust = -0.5, colour = "black", position = position_dodge(0.9)) +
  geom_text(aes(label = sig), 
            hjust = -0.5, vjust = 0.5, colour = "black", position = position_dodge(0.9)) +
  labs(x = "", y = "R²", title = "", size = 15) +
  facet_wrap(~outcometype, scales = "free_x") +
  scale_x_discrete(limits = rev(bac_func_merops_adonsis_total$variable)) +
  scale_y_continuous(limits = c(0, 0.58)) +
  ggbreak::scale_y_break(
    breaks = c(0.025, 0.575),
    scales = c(1, 0.5),   # 上半段仅为下半段的 25%，非常紧凑
    space = 0.2,
    expand = FALSE
  )+
  coord_flip() +
  scale_fill_manual(values = c("#FC8D62","#66C2A5","#8DA0CB",
                               "#E78AC3","#A6D854","#FFD92F","#E5C494")) +
  theme_classic() +
  theme(
    title = element_text(size = 20),
    legend.position = 'bottom',
    axis.text.x = element_text(angle = 0, hjust = 1),
    axis.text.y = element_text(size = 10),
    strip.background = element_blank(),
    # 键：仅保留左侧纵坐标
    panel.spacing = unit(1, "lines"),
    axis.line.y.right = element_blank(),
    axis.text.y.right = element_blank(),
    axis.ticks.y.right = element_blank(),
    axis.text.x.top = element_blank(),
    axis.ticks.x.top = element_blank(),
    axis.line.x.top = element_blank()
  );bac_func_merops_adnosis_plot

ggsave(bac_func_merops_adnosis_plot,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/adonsis2_strata1104/bac_func_merops_adnosis_plot.pdf",
       h=12,
       w=6)


bac_func_merops_adonsis_total <- bac_func_merops_adonsis_total %>% 
  filter(variable != "couple")

# 修改后的绘图代码：取消了 y 轴截断
bac_func_merops_taxa_adnosis_plot <- ggplot(bac_func_merops_adonsis_total, 
                                            aes(x = variable, 
                                                y = R2, 
                                                fill = exposuretype)) +
  geom_bar(stat = "identity", position = "dodge") +
  # 调整了 hjust 确保标签显示完整
  geom_text(aes(label = round(R2, 4)), 
            hjust = -0.2, colour = "black", position = position_dodge(0.9), size = 3) +
  geom_text(aes(label = sig), 
            hjust = -0.8, vjust = 0.5, colour = "black", position = position_dodge(0.9)) +
  labs(x = "", y = "R²", title = "") +
  facet_wrap(~outcometype, scales = "free_x") +
  scale_x_discrete(limits = rev(unique(bac_adonsis_total$variable))) +
  # 建议根据你的 R2 最大值动态调整 limits，或者干脆不设上限让它自动调整
  # 这里为了保险，稍微调大了一点点上限，防止文字溢出
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) + 
  coord_flip() +
  scale_fill_manual(values = c("#FC8D62","#66C2A5","#8DA0CB",
                               "#E78AC3","#A6D854","#FFD92F","#E5C494")) +
  theme_classic() +
  theme(
    title = element_text(size = 20),
    legend.position = 'bottom',
    axis.text.x = element_text(angle = 0, hjust = 0.5), # 翻转后 x 轴其实是原 y 轴数值
    axis.text.y = element_text(size = 10),
    strip.background = element_blank(),
    panel.spacing = unit(1, "lines")
  )

bac_func_merops_taxa_adnosis_plot

ggsave(bac_func_merops_taxa_adnosis_plot,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/adonsis2_strata1104/bac_func_merops_taxa_adnosis_plot_final.pdf",
       h=12,
       w=6)



df_plot <- bac_func_merops_adonsis_total %>%
  filter(fdr < 0.05) %>%
  droplevels() %>%   # 删除无用因子水平
  mutate(
    variable = fct_reorder(variable, R2),   # 按 R2 排序（更科学）
    exposuretype = fct_drop(exposuretype)   # 清理 exposuretype
  )
bac_merops_sig_adonsis_plot<- ggplot(df_plot, 
                                     aes(x = variable, 
                                         y = R2, 
                                         fill = exposuretype)) +
  
  geom_bar(stat = "identity", position = "dodge") +
  
  geom_text(aes(label = round(R2, 4)), 
            hjust = -0.2,
            position = position_dodge(0.9),
            size = 3) +
  
  geom_text(aes(label = sig), 
            hjust = -0.8,
            position = position_dodge(0.9),
            size = 3) +
  
  labs(x = "", y = "R²") +
  
  facet_wrap(~outcometype, scales = "free_y") +
  
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  
  coord_flip() +
  
  scale_fill_manual(values = c("#FC8D62","#66C2A5","#8DA0CB",
                               "#E78AC3","#A6D854","#FFD92F","#E5C494")) +
  
  theme_classic() +
  theme(
    legend.position = 'bottom',
    axis.text.y = element_text(size = 10),
    strip.background = element_blank(),
    panel.spacing = unit(1, "lines")
  );bac_merops_sig_adonsis_plot


####------{05.05.07 plot Euk_KO result}-------------
Euk_KO_adonsis_total <- adonsis_total %>% filter(outcometype == "Euk_KO")

Euk_KO_adnosis_plot <- ggplot(Euk_KO_adonsis_total, 
                                       aes(x = variable, 
                                           y = R2, 
                                           fill = exposuretype)) +
  geom_bar(stat = "identity", position = "dodge") +
  geom_text(aes(label = round(R2, 4)), 
            hjust = -0.5, colour = "black", position = position_dodge(0.9)) +
  geom_text(aes(label = sig), 
            hjust = -0.5, vjust = 0.5, colour = "black", position = position_dodge(0.9)) +
  labs(x = "", y = "R²", title = "", size = 15) +
  facet_wrap(~outcometype, scales = "free_x") +
  scale_x_discrete(limits = rev(Euk_KO_adonsis_total$variable)) +
  scale_y_continuous(limits = c(0, 0.543)) +
  ggbreak::scale_y_break(
    breaks = c(0.01, 0.54),
    scales = c(1, 0.5),   # 上半段仅为下半段的 25%，非常紧凑
    space = 0.2,
    expand = FALSE
  )+
  coord_flip() +
  scale_fill_manual(values = c("#FC8D62","#66C2A5","#8DA0CB",
                               "#E78AC3","#A6D854","#FFD92F","#E5C494")) +
  theme_classic() +
  theme(
    title = element_text(size = 20),
    legend.position = 'bottom',
    axis.text.x = element_text(angle = 0, hjust = 1),
    axis.text.y = element_text(size = 10),
    strip.background = element_blank(),
    # 键：仅保留左侧纵坐标
    panel.spacing = unit(1, "lines"),
    axis.line.y.right = element_blank(),
    axis.text.y.right = element_blank(),
    axis.ticks.y.right = element_blank(),
    axis.text.x.top = element_blank(),
    axis.ticks.x.top = element_blank(),
    axis.line.x.top = element_blank()
  );Euk_KO_adnosis_plot

ggsave(Euk_KO_adnosis_plot,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/adonsis2_strata1104/Euk_KO_adnosis_plot.pdf",
       h=12,
       w=6)


Euk_KO_adonsis_total <- Euk_KO_adonsis_total %>% 
  filter(variable != "couple")

# 修改后的绘图代码：取消了 y 轴截断
Euk_KO_taxa_adnosis_plot <- ggplot(Euk_KO_adonsis_total, 
                                            aes(x = variable, 
                                                y = R2, 
                                                fill = exposuretype)) +
  geom_bar(stat = "identity", position = "dodge") +
  # 调整了 hjust 确保标签显示完整
  geom_text(aes(label = round(R2, 4)), 
            hjust = -0.2, colour = "black", position = position_dodge(0.9), size = 3) +
  geom_text(aes(label = sig), 
            hjust = -0.8, vjust = 0.5, colour = "black", position = position_dodge(0.9)) +
  labs(x = "", y = "R²", title = "") +
  facet_wrap(~outcometype, scales = "free_x") +
  scale_x_discrete(limits = rev(unique(bac_adonsis_total$variable))) +
  # 建议根据你的 R2 最大值动态调整 limits，或者干脆不设上限让它自动调整
  # 这里为了保险，稍微调大了一点点上限，防止文字溢出
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) + 
  coord_flip() +
  scale_fill_manual(values = c("#FC8D62","#66C2A5","#8DA0CB",
                               "#E78AC3","#A6D854","#FFD92F","#E5C494")) +
  theme_classic() +
  theme(
    title = element_text(size = 20),
    legend.position = 'bottom',
    axis.text.x = element_text(angle = 0, hjust = 0.5), # 翻转后 x 轴其实是原 y 轴数值
    axis.text.y = element_text(size = 10),
    strip.background = element_blank(),
    panel.spacing = unit(1, "lines")
  )

Euk_KO_taxa_adnosis_plot

ggsave(Euk_KO_taxa_adnosis_plot,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/adonsis2_strata1104/Euk_KO_taxa_adnosis_plot_final.pdf",
       h=12,
       w=6)



Euk_KO_adonsis_total <- Euk_KO_adonsis_total %>% 
  filter(variable != "couple")

# 修改后的绘图代码：取消了 y 轴截断
Euk_KO_taxa_adnosis_plot <- ggplot(Euk_KO_adonsis_total, 
                                   aes(x = variable, 
                                       y = R2, 
                                       fill = exposuretype)) +
  geom_bar(stat = "identity", position = "dodge") +
  # 调整了 hjust 确保标签显示完整
  geom_text(aes(label = round(R2, 4)), 
            hjust = -0.2, colour = "black", position = position_dodge(0.9), size = 3) +
  geom_text(aes(label = sig), 
            hjust = -0.8, vjust = 0.5, colour = "black", position = position_dodge(0.9)) +
  labs(x = "", y = "R²", title = "") +
  facet_wrap(~outcometype, scales = "free_x") +
  scale_x_discrete(limits = rev(unique(bac_adonsis_total$variable))) +
  # 建议根据你的 R2 最大值动态调整 limits，或者干脆不设上限让它自动调整
  # 这里为了保险，稍微调大了一点点上限，防止文字溢出
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) + 
  coord_flip() +
  scale_fill_manual(values = c("#FC8D62","#66C2A5","#8DA0CB",
                               "#E78AC3","#A6D854","#FFD92F","#E5C494")) +
  theme_classic() +
  theme(
    title = element_text(size = 20),
    legend.position = 'bottom',
    axis.text.x = element_text(angle = 0, hjust = 0.5), # 翻转后 x 轴其实是原 y 轴数值
    axis.text.y = element_text(size = 10),
    strip.background = element_blank(),
    panel.spacing = unit(1, "lines")
  )

Euk_KO_taxa_adnosis_plot

ggsave(Euk_KO_taxa_adnosis_plot,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/adonsis2_strata1104/Euk_KO_taxa_adnosis_plot_final.pdf",
       h=12,
       w=6)



df_plot <- Euk_KO_adonsis_total %>%
  filter(fdr < 0.05) %>%
  droplevels() %>%   # 删除无用因子水平
  mutate(
    variable = fct_reorder(variable, R2),   # 按 R2 排序（更科学）
    exposuretype = fct_drop(exposuretype)   # 清理 exposuretype
  )
Euk_KO_sig_adonsis_plot<- ggplot(df_plot, 
                                     aes(x = variable, 
                                         y = R2, 
                                         fill = exposuretype)) +
  
  geom_bar(stat = "identity", position = "dodge") +
  
  geom_text(aes(label = round(R2, 4)), 
            hjust = -0.2,
            position = position_dodge(0.9),
            size = 3) +
  
  geom_text(aes(label = sig), 
            hjust = -0.8,
            position = position_dodge(0.9),
            size = 3) +
  
  labs(x = "", y = "R²") +
  
  facet_wrap(~outcometype, scales = "free_y") +
  
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  
  coord_flip() +
  
  scale_fill_manual(values = c("#FC8D62","#66C2A5","#8DA0CB",
                               "#E78AC3","#A6D854","#FFD92F","#E5C494")) +
  
  theme_classic() +
  theme(
    legend.position = 'bottom',
    axis.text.y = element_text(size = 10),
    strip.background = element_blank(),
    panel.spacing = unit(1, "lines")
  );Euk_KO_sig_adonsis_plot

####------{05.05.08 plot virus_KO result}-------------
virus_KO_adonsis_total <- adonsis_total %>% filter(outcometype == "virus_KO")

virus_KO_adnosis_plot <- ggplot(virus_KO_adonsis_total, 
                              aes(x = variable, 
                                  y = R2, 
                                  fill = exposuretype)) +
  geom_bar(stat = "identity", position = "dodge") +
  geom_text(aes(label = round(R2, 4)), 
            hjust = -0.5, colour = "black", position = position_dodge(0.9)) +
  geom_text(aes(label = sig), 
            hjust = -0.5, vjust = 0.5, colour = "black", position = position_dodge(0.9)) +
  labs(x = "", y = "R²", title = "", size = 15) +
  facet_wrap(~outcometype, scales = "free_x") +
  scale_x_discrete(limits = rev(virus_KO_adonsis_total$variable)) +
  scale_y_continuous(limits = c(0, 0.555)) +
  ggbreak::scale_y_break(
    breaks = c(0.01, 0.55),
    scales = c(1, 0.5),   # 上半段仅为下半段的 25%，非常紧凑
    space = 0.2,
    expand = FALSE
  )+
  coord_flip() +
  scale_fill_manual(values = c("#FC8D62","#66C2A5","#8DA0CB",
                               "#E78AC3","#A6D854","#FFD92F","#E5C494")) +
  theme_classic() +
  theme(
    title = element_text(size = 20),
    legend.position = 'bottom',
    axis.text.x = element_text(angle = 0, hjust = 1),
    axis.text.y = element_text(size = 10),
    strip.background = element_blank(),
    # 键：仅保留左侧纵坐标
    panel.spacing = unit(1, "lines"),
    axis.line.y.right = element_blank(),
    axis.text.y.right = element_blank(),
    axis.ticks.y.right = element_blank(),
    axis.text.x.top = element_blank(),
    axis.ticks.x.top = element_blank(),
    axis.line.x.top = element_blank()
  );virus_KO_adnosis_plot

ggsave(virus_KO_adnosis_plot,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/adonsis2_strata1104/virus_KO_adnosis_plot.pdf",
       h=12,
       w=6)


virus_KO_adonsis_total <- virus_KO_adonsis_total %>% 
  filter(variable != "couple")

# 修改后的绘图代码：取消了 y 轴截断
virus_KO_taxa_adnosis_plot <- ggplot(virus_KO_adonsis_total, 
                                   aes(x = variable, 
                                       y = R2, 
                                       fill = exposuretype)) +
  geom_bar(stat = "identity", position = "dodge") +
  # 调整了 hjust 确保标签显示完整
  geom_text(aes(label = round(R2, 4)), 
            hjust = -0.2, colour = "black", position = position_dodge(0.9), size = 3) +
  geom_text(aes(label = sig), 
            hjust = -0.8, vjust = 0.5, colour = "black", position = position_dodge(0.9)) +
  labs(x = "", y = "R²", title = "") +
  facet_wrap(~outcometype, scales = "free_x") +
  scale_x_discrete(limits = rev(unique(bac_adonsis_total$variable))) +
  # 建议根据你的 R2 最大值动态调整 limits，或者干脆不设上限让它自动调整
  # 这里为了保险，稍微调大了一点点上限，防止文字溢出
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) + 
  coord_flip() +
  scale_fill_manual(values = c("#FC8D62","#66C2A5","#8DA0CB",
                               "#E78AC3","#A6D854","#FFD92F","#E5C494")) +
  theme_classic() +
  theme(
    title = element_text(size = 20),
    legend.position = 'bottom',
    axis.text.x = element_text(angle = 0, hjust = 0.5), # 翻转后 x 轴其实是原 y 轴数值
    axis.text.y = element_text(size = 10),
    strip.background = element_blank(),
    panel.spacing = unit(1, "lines")
  )

virus_KO_taxa_adnosis_plot

ggsave(virus_KO_taxa_adnosis_plot,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/adonsis2_strata1104/virus_KO_taxa_adnosis_plot_final.pdf",
       h=12,
       w=6)




df_plot <- virus_KO_adonsis_total %>%
  filter(fdr < 0.05) %>%
  droplevels() %>%   # 删除无用因子水平
  mutate(
    variable = fct_reorder(variable, R2),   # 按 R2 排序（更科学）
    exposuretype = fct_drop(exposuretype)   # 清理 exposuretype
  )
virus_KO_sig_adonsis_plot<- ggplot(df_plot, 
                                 aes(x = variable, 
                                     y = R2, 
                                     fill = exposuretype)) +
  
  geom_bar(stat = "identity", position = "dodge") +
  
  geom_text(aes(label = round(R2, 4)), 
            hjust = -0.2,
            position = position_dodge(0.9),
            size = 3) +
  
  geom_text(aes(label = sig), 
            hjust = -0.8,
            position = position_dodge(0.9),
            size = 3) +
  
  labs(x = "", y = "R²") +
  
  facet_wrap(~outcometype, scales = "free_y") +
  
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  
  coord_flip() +
  
  scale_fill_manual(values = c("#FC8D62","#66C2A5","#8DA0CB",
                               "#E78AC3","#A6D854","#FFD92F","#E5C494")) +
  
  theme_classic() +
  theme(
    legend.position = 'bottom',
    axis.text.y = element_text(size = 10),
    strip.background = element_blank(),
    panel.spacing = unit(1, "lines")
  );virus_KO_sig_adonsis_plot




####------{05.05.9 plot ARGs_mergas_RPKG result}-------------
ARGs_mergas_RPKG_adonsis_total <- adonsis_total %>% filter(outcometype == "ARGs_mergas_RPKG")

ARGs_mergas_RPKG_adnosis_plot <- ggplot(ARGs_mergas_RPKG_adonsis_total, 
                                aes(x = variable, 
                                    y = R2, 
                                    fill = exposuretype)) +
  geom_bar(stat = "identity", position = "dodge") +
  geom_text(aes(label = round(R2, 4)), 
            hjust = -0.5, colour = "black", position = position_dodge(0.9)) +
  geom_text(aes(label = sig), 
            hjust = -0.5, vjust = 0.5, colour = "black", position = position_dodge(0.9)) +
  labs(x = "", y = "R²", title = "", size = 15) +
  facet_wrap(~outcometype, scales = "free_x") +
  scale_x_discrete(limits = rev(ARGs_mergas_RPKG_adonsis_total$variable)) +
  scale_y_continuous(limits = c(0, 0.6)) +
  ggbreak::scale_y_break(
    breaks = c(0.02, 0.575),
    scales = c(1, 0.5),   # 上半段仅为下半段的 25%，非常紧凑
    space = 0.2,
    expand = FALSE
  )+
  coord_flip() +
  scale_fill_manual(values = c("#FC8D62","#66C2A5","#8DA0CB",
                               "#E78AC3","#A6D854","#FFD92F","#E5C494")) +
  theme_classic() +
  theme(
    title = element_text(size = 20),
    legend.position = 'bottom',
    axis.text.x = element_text(angle = 0, hjust = 1),
    axis.text.y = element_text(size = 10),
    strip.background = element_blank(),
    # 键：仅保留左侧纵坐标
    panel.spacing = unit(1, "lines"),
    axis.line.y.right = element_blank(),
    axis.text.y.right = element_blank(),
    axis.ticks.y.right = element_blank(),
    axis.text.x.top = element_blank(),
    axis.ticks.x.top = element_blank(),
    axis.line.x.top = element_blank()
  );ARGs_mergas_RPKG_adnosis_plot 

ggsave(ARGs_mergas_RPKG_adnosis_plot ,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/adonsis2_strata1104/ARGs_mergas_RPKG_adnosis_plot.pdf",
       h=12,
       w=6)


ARGs_mergas_RPKG_adonsis_total <- ARGs_mergas_RPKG_adonsis_total %>% 
  filter(variable != "couple")

# 修改后的绘图代码：取消了 y 轴截断
ARGs_mergas_RPKG_taxa_adnosis_plot <- ggplot(ARGs_mergas_RPKG_adonsis_total, 
                                     aes(x = variable, 
                                         y = R2, 
                                         fill = exposuretype)) +
  geom_bar(stat = "identity", position = "dodge") +
  # 调整了 hjust 确保标签显示完整
  geom_text(aes(label = round(R2, 4)), 
            hjust = -0.2, colour = "black", position = position_dodge(0.9), size = 3) +
  geom_text(aes(label = sig), 
            hjust = -0.8, vjust = 0.5, colour = "black", position = position_dodge(0.9)) +
  labs(x = "", y = "R²", title = "") +
  facet_wrap(~outcometype, scales = "free_x") +
  scale_x_discrete(limits = rev(unique(bac_adonsis_total$variable))) +
  # 建议根据你的 R2 最大值动态调整 limits，或者干脆不设上限让它自动调整
  # 这里为了保险，稍微调大了一点点上限，防止文字溢出
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) + 
  coord_flip() +
  scale_fill_manual(values = c("#FC8D62","#66C2A5","#8DA0CB",
                               "#E78AC3","#A6D854","#FFD92F","#E5C494")) +
  theme_classic() +
  theme(
    title = element_text(size = 20),
    legend.position = 'bottom',
    axis.text.x = element_text(angle = 0, hjust = 0.5), # 翻转后 x 轴其实是原 y 轴数值
    axis.text.y = element_text(size = 10),
    strip.background = element_blank(),
    panel.spacing = unit(1, "lines")
  )

ARGs_mergas_RPKG_taxa_adnosis_plot

ggsave(ARGs_mergas_RPKG_taxa_adnosis_plot,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/adonsis2_strata1104/ARGs_mergas_RPKG_taxa_adnosis_plot_final.pdf",
       h=12,
       w=6)


df_plot <- ARGs_mergas_RPKG_adonsis_total %>%
  filter(fdr < 0.05) %>%
  droplevels() %>%   # 删除无用因子水平
  mutate(
    variable = fct_reorder(variable, R2),   # 按 R2 排序（更科学）
    exposuretype = fct_drop(exposuretype)   # 清理 exposuretype
  )
ARGs_mergas_RPKG_sig_adonsis_plot<- ggplot(df_plot, 
                                   aes(x = variable, 
                                       y = R2, 
                                       fill = exposuretype)) +
  
  geom_bar(stat = "identity", position = "dodge") +
  
  geom_text(aes(label = round(R2, 4)), 
            hjust = -0.2,
            position = position_dodge(0.9),
            size = 3) +
  
  geom_text(aes(label = sig), 
            hjust = -0.8,
            position = position_dodge(0.9),
            size = 3) +
  
  labs(x = "", y = "R²") +
  
  facet_wrap(~outcometype, scales = "free_y") +
  
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  
  coord_flip() +
  
  scale_fill_manual(values = c("#FC8D62","#66C2A5","#8DA0CB",
                               "#E78AC3","#A6D854","#FFD92F","#E5C494")) +
  
  theme_classic() +
  theme(
    legend.position = 'bottom',
    axis.text.y = element_text(size = 10),
    strip.background = element_blank(),
    panel.spacing = unit(1, "lines")
  );ARGs_mergas_RPKG_sig_adonsis_plot





library(ggpubr)
#ggarrange(bac_taxa_adnosis_plot,euk_taxa_adnosis_plot,virus_taxa_adnosis_plot,
#          bac_func_hmm_adnosis_plot,bac_func_dbcan2_adnosis_plot,bac_func_merops_adnosis_plot,
#          Euk_KO_adnosis_plot ,virus_KO_adnosis_plot,ARGs_mergas_RPKG_adnosis_plot,
#          ncol = 9,nrow = 1,common.legend = T)


sig_adnosis <- ggarrange(bac_sig_adnosis_plot,
                          #Euk 不显著,
                         virus_sig_adnosis_plot,
                         bac_hmm_sig_adonsis_plot,
                         bac_dbcan2_sig_adonsis_plot,
                         bac_merops_sig_adonsis_plot,
                         Euk_KO_sig_adonsis_plot,
                         virus_KO_sig_adonsis_plot,
                         ARGs_mergas_RPKG_sig_adonsis_plot,
                          ncol = 2,nrow = 4,
                          widths=c(1,1,1.05),
                          common.legend = T,legend="bottom");sig_adnosis

ggsave(plot = sig_adnosis,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/adonsis2_strata1104/all_sig_adnosis_plot0409.pdf",
       w=6,
       h=6)


taxa_adnosis <- ggarrange(bac_taxa_adnosis_plot,
                          euk_taxa_adnosis_plot,
                          virus_taxa_adnosis_plot,
                          ncol = 3,nrow = 1,
                          widths=c(1,1,1.05),
                          common.legend = T,legend="bottom");taxa_adnosis

ggsave(taxa_adnosis,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/adonsis2_strata1104/taxa_adnosis_plot_final.pdf",
       h=12,
       w=20)

bac_func_adnosis <- ggarrange(bac_func_hmm_adnosis_plot,
                              bac_func_dbcan2_adnosis_plot,
                              bac_func_merops_adnosis_plot,
                              ncol = 3,nrow = 1,
                              widths=c(1,1,1),
                              common.legend = T,legend="bottom");bac_func_adnosis


save.image("E:/study/fdu/project/gutmicrobiota/total_code/adonsis2_strata1104/plot_adnosis1105.Rdata")
#save.image("E:/study/fdu/project/gutmicrobiota/total_code/01difference/001difference5_all_adnosis_plots.Rdata")

###------{05.06  plot sv adnosis}-------------
#rm(list=ls())
#library(tidyverse)
#load("E:/study/fdu/project/gutmicrobiota/total_code/01difference/SV_plot_adnosis_cova.Rdata")

#sv_categories_res <- sv_categories_res %>% filter(!is.na(R2))

#total_result <- total_result %>% filter(!is.na(R2))


#sv_categories_res <- sv_categories_res %>% 
#  mutate(significance = ifelse(fdr < 0.05, "*",""))

#p_sv_category <- ggplot(sv_categories_res, aes(x = sv, y = R2, fill = category)) +
#  geom_col() +
#  geom_text(
#    aes(label = significance, group = category),
#    position = position_stack(vjust = 0.5),
#    color = "black",
#    size = 6
#  ) +
#  scale_fill_manual(
#    values = c("#C71000FF","#3D3B25FF","#84D7E1FF","#ADE2D0FF","#FF95A8FF",
#               "#FF6348FF","#008EA0FF","#5A9599FF","#8A4198FF","#FF6F00FF")
#  ) +
#  theme_bw() +
#  theme(
#    axis.text.x = element_text(angle = 30, hjust = 1,size =10),  # 修正 x 轴标签旋转
#    legend.position = "right"                          # 调整图例位置
#  );p_sv_category
#
#ggsave(plot = p_sv_category,
#       filename = "E:/study/fdu/project/gutmicrobiota/total_code/01difference/001total_sv_category_adnossis.pdf",
#       w= 8,
#       h= 8)

#-------{06 maaslin3.R}-----------
rm(list=ls())
library(tidyverse)
library(data.table)
adonsis_total <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/adonsis2_strata1104/adonsis_cova_total_strata.csv") 

vartype <- adonsis_total[,c(1,6)] %>% distinct()

total_maaslin3 <- fread("E:/study/fdu/project/gutmicrobiota/total_code/maaslin3_output/total_associations.csv") %>% as.data.frame() %>% 
  filter(metadata != "reads") %>% 
  filter(is.na(error)) %>% 
  left_join(.,vartype,by=c("metadata"="variable")) %>% 
  filter(exposuretype %in% c("Sociodemographics","Anthropometrics","Biochemical_measures",
                             "Lifestyle","Diet","Diseases","medicine")) %>% 
  #filter(qval_joint < 0.05) %>% 
  filter(qval_individual<0.05) %>% 
  filter(coef > 0.5 | coef < -0.5) %>% 
  separate(check_round, into = c("micro_type", "phenotype"), sep = "-")

total_maaslin3_no_enviro_sp <- total_maaslin3 %>% 
  filter(metadata!="location") %>% 
  filter(micro_type == "bac_species")

total_maaslin3_no_enviro_sp <- total_maaslin3_no_enviro_sp %>% 
  mutate(sig = case_when(qval_individual <0.001 ~ "***",
                         qval_individual <0.01 ~ "**",
                         qval_individual <0.05 ~ "*",
                         TRUE ~ ""  # 其他未分类的变量
  ))

#total_maaslin3_no_enviro_sp_plot_input <- total_maaslin3 <- fread("E:/study/fdu/project/gutmicrobiota/total_code/maaslin3_output/total_associations.csv") %>% as.data.frame() %>% 
#  filter(metadata != "reads") %>% 
#  filter(is.na(error)) %>% 
#  left_join(.,vartype,by=c("metadata"="variable")) %>% 
#  filter(exposuretype %in% c("Sociodemographics","Anthropometrics","Biochemical_measures",
#                             "Lifestyle","Diet","Diseases","medicine")) %>% 
#  filter(feature %in% unique(total_maaslin3_no_enviro_sp$feature) ) %>%
#  filter(name %in% unique(total_maaslin3_no_enviro_sp$name) )
  


sv_total_maaslin3 <- fread("E:/study/fdu/project/gutmicrobiota/total_code/maaslin3_output/total_sv_associations.csv") %>% as.data.frame() %>% 
  filter(metadata != "reads") %>% 
  filter(is.na(error)) %>% 
  left_join(.,vartype,by=c("metadata"="variable")) %>% 
  filter(exposuretype %in% c("Sociodemographics","Anthropometrics","Biochemical_measures",
                             "Lifestyle","Diet","Diseases","medicine")) %>% 
  #filter(qval_joint < 0.05) %>% 
  filter(qval_individual<0.05) %>% 
  filter(coef > 0.5 | coef < -0.5) %>% 
  separate(check_round, into = c("micro_type", "phenotype"), sep = "-")

sv_total_maaslin3 <- sv_total_maaslin3 %>% 
  mutate(sig = case_when(qval_individual <0.001 ~ "***",
                         qval_individual <0.01 ~ "**",
                         qval_individual <0.05 ~ "*",
                         TRUE ~ ""  # 其他未分类的变量
  ))

#plot heatmap
library(tidyverse)
library(reshape)
library(psych)
library(RColorBrewer)
library(magrittr)
library(corrplot)
library(vegan)
library(ggtext)


plot_total_maaslin3_no_enviro_sp <- total_maaslin3_no_enviro_sp %>%
  complete(name, feature, fill = list(coef = NA, sig = ""))

maaslin3_no_enviro_sp_plot <- plot_total_maaslin3_no_enviro_sp %>% ggplot(.,aes(x = name, y = feature, fill = coef))+
  geom_tile(color="grey",size=0.3) +
  #geom_point(aes(size =abs(coef),color=coef),shape=15,stroke = 0) +
  geom_text(aes(label=sig),size=4,color="black",
            hjust=0.5,vjust=0.7) +
  labs(x = NULL,y = NULL)+
  scale_fill_gradientn(
    colours = c("#8DA0CB","white","#FC8D62"),      # 你的自定义渐变色，如 c("#2166AC", "white", "#B2182B")
    name = "coef",
    limits = c(-2, 2),  # 固定颜色映射范围
    breaks = c(-2,-1,-0.5, 0, 0.5,1,2), # 在图例上显示的刻度
    oob = scales::squish,    # 超出范围的值压缩到边界
    na.value = "white"       # 没结果的格子为白色
  )  +
  guides(
    fill = guide_colorbar(
      title = "coef",
      title.position = "top",
      title.hjust = 0.5,
      barwidth = unit(0.3, "cm"),   # 图例条宽度
      barheight = unit(3, "cm"),    # 图例条高度
      ticks = TRUE
    )
  )+
  scale_x_discrete(expand=c(0,0)) +
  scale_y_discrete(expand=c(0,0),position = 'left') +
  scale_size(range=c(1,8),guide=NULL) +
  # 修改图例属性
  guides(color=guide_colorbar(title = "coef",
                              position = "right")) +
  theme_bw() +
  theme(axis.text.x=element_markdown(angle =90,
                                     hjust =1,vjust =0.5,color="black"),
        axis.text.y=element_text(color="black"),
        axis.ticks= element_blank(),
        plot.margin = margin(0.3,0.3,0.3,1,unit = "cm"),
        panel.background = element_blank(),
        legend.background = element_blank(),
        legend.key.height = unit(1,"null"));maaslin3_no_enviro_sp_plot 


ggsave(maaslin3_no_enviro_sp_plot,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/maaslin3_output/maaslin3_no_enviro_sp_plot.pdf",
       h=8,
       w=6)


sv_total_maaslin3
sv_total_maaslin3 <- sv_total_maaslin3 %>%
  mutate(
    sv = paste0(
      micro_type, ".", 
      sub("^[^.]+\\.", "", feature)
    ),
    sv = gsub("\\.", ":", sv)  # 将所有"."替换为":"
  )


plot_sv_total_maaslin3 <- sv_total_maaslin3 %>%
  complete(name, sv, fill = list(coef = NA, sig = ""))

plot_sv_total_maaslin3$name[plot_sv_total_maaslin3$name == "location根思"] <- "location_gensi"
plot_sv_total_maaslin3$name[plot_sv_total_maaslin3$name == "location泰兴"] <- "location_taixing"
plot_sv_total_maaslin3$name[plot_sv_total_maaslin3$name == "location姚王"] <- "location_yaowang"





sv_total_maaslin3_plot <-  plot_sv_total_maaslin3 %>% 
  ggplot(.,aes(x = name, y = sv, fill = coef))+
  geom_tile(color="grey",size=0.3) +
  #geom_point(aes(size =abs(coef),color=coef),shape=15,stroke = 0) +
  geom_text(aes(label=sig),size=4,color="black",
            hjust=0.5,vjust=0.7) +
  labs(x = NULL,y = NULL)+
  scale_fill_gradientn(
    colours = c("#8DA0CB","white","#FC8D62"),      # 你的自定义渐变色，如 c("#2166AC", "white", "#B2182B")
    name = "coef",
    limits = c(-2, 2),  # 固定颜色映射范围
    breaks = c(-2,-1,-0.5, 0, 0.5,1,2), # 在图例上显示的刻度
    oob = scales::squish,    # 超出范围的值压缩到边界
    na.value = "white"       # 没结果的格子为白色
  )  +
  guides(
    fill = guide_colorbar(
      title = "coef",
      title.position = "top",
      title.hjust = 0.5,
      barwidth = unit(0.3, "cm"),   # 图例条宽度
      barheight = unit(3, "cm"),    # 图例条高度
      ticks = TRUE
    )
  )+
  scale_x_discrete(expand=c(0,0)) +
  scale_y_discrete(expand=c(0,0),position = 'left') +
  scale_size(range=c(1,8),guide=NULL) +
  # 修改图例属性
  guides(color=guide_colorbar(title = "coef",
                              position = "right")) +
  theme_bw() +
  theme(axis.text.x=element_markdown(angle =90,
                                     hjust =1,vjust =0.5,color="black"),
        axis.text.y=element_text(color="black"),
        axis.ticks= element_blank(),
        plot.margin = margin(0.3,0.3,0.3,1,unit = "cm"),
        panel.background = element_blank(),
        legend.background = element_blank(),
        legend.key.height = unit(1,"null"));sv_total_maaslin3_plot 


ggsave(sv_total_maaslin3_plot ,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/maaslin3_output/sv_total_maaslin3_plot.pdf",
       h=8,
       w=6)




###  sex subgroup
rm(list=ls())
library(tidyverse)
library(data.table)
adonsis_total <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/adonsis2_strata1104/adonsis_cova_total_strata.csv") 

vartype <- adonsis_total[,c(1,6)] %>% distinct()

sexsub_main_maaslin3 <- fread("E:/study/fdu/project/gutmicrobiota/total_code/subgroup_analysis/main_sexsub_BHsig.csv") %>% as.data.frame() %>% 
  filter(metadata != "reads") %>% 
  filter(is.na(error)) %>% 
  left_join(.,vartype,by=c("metadata"="variable")) %>% 
  filter(exposuretype %in% c("Sociodemographics","Anthropometrics","Biochemical_measures",
                             "Lifestyle","Diet","Diseases","medicine")) %>% 
  #filter(qval_joint < 0.05) %>% 
  filter(qval_individual<0.05) %>% 
  filter(coef > 0.5 | coef < -0.5) %>% 
  separate(check_round, into = c("micro_type", "phenotype"), sep = "-")%>% 
  mutate(sig = case_when(qval_individual <0.001 ~ "***",
                         qval_individual <0.01 ~ "**",
                         qval_individual <0.05 ~ "*",
                         TRUE ~ ""  # 其他未分类的变量
  ))


sexsub_main_maaslin3_noenv <-sexsub_main_maaslin3 %>% 
  filter(metadata!="location")

# 建议先确保 sex 是分类变量，并设置好标签
sexsub_main_maaslin3_noenv$sex <- factor(sexsub_main_maaslin3_noenv$sex, 
                                       levels = c(1, 2), 
                                       labels = c("Female","Male"))

sexsub_main_maaslin3_noenv_male <- sexsub_main_maaslin3_noenv %>% filter(sex == "Male")
sexsub_main_maaslin3_noenv_female <- sexsub_main_maaslin3_noenv %>% filter(sex == "Female")

library(ggtext)

sexsub_main_maaslin3_noenv_male_plot <- sexsub_main_maaslin3_noenv_male %>% ggplot(.,aes(x = name, y = feature, fill = coef))+
  geom_tile(color="grey",size=0.3) +
  #geom_point(aes(size =abs(coef),color=coef),shape=15,stroke = 0) +
  geom_text(aes(label=sig),size=4,color="black",
            hjust=0.5,vjust=0.7) +
  labs(x = NULL,y = NULL)+
  scale_fill_gradientn(
    colours = c("#8DA0CB","white","#FC8D62"),      # 你的自定义渐变色，如 c("#2166AC", "white", "#B2182B")
    name = "coef",
    limits = c(-2, 2),  # 固定颜色映射范围
    breaks = c(-2,-1,-0.5, 0, 0.5,1,2), # 在图例上显示的刻度
    oob = scales::squish,    # 超出范围的值压缩到边界
    na.value = "white"       # 没结果的格子为白色
  )  +
  guides(
    fill = guide_colorbar(
      title = "coef",
      title.position = "top",
      title.hjust = 0.5,
      barwidth = unit(0.3, "cm"),   # 图例条宽度
      barheight = unit(3, "cm"),    # 图例条高度
      ticks = TRUE
    )
  )+
  scale_x_discrete(expand=c(0,0)) +
  scale_y_discrete(expand=c(0,0),position = 'left') +
  scale_size(range=c(1,8),guide=NULL) +
  # 修改图例属性
  guides(color=guide_colorbar(title = "coef",
                              position = "right")) +
  theme_bw() +
  theme(axis.text.x=element_markdown(angle =90,
                                     hjust =1,vjust =0.5,color="black"),
        axis.text.y=element_text(color="black"),
        axis.ticks= element_blank(),
        plot.margin = margin(0.3,0.3,0.3,1,unit = "cm"),
        panel.background = element_blank(),
        legend.background = element_blank(),
        legend.key.height = unit(1,"null"));sexsub_main_maaslin3_noenv_male_plot

ggsave(plot = sexsub_main_maaslin3_noenv_male_plot,
       h=15,
       w=8,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/subgroup_analysis/sexsub_main_maaslin3_noenv_male_plot.pdf")




sexsub_main_maaslin3_noenv_female_plot <- sexsub_main_maaslin3_noenv_female %>% ggplot(.,aes(x = name, y = feature, fill = coef))+
  geom_tile(color="grey",size=0.3) +
  #geom_point(aes(size =abs(coef),color=coef),shape=15,stroke = 0) +
  geom_text(aes(label=sig),size=4,color="black",
            hjust=0.5,vjust=0.7) +
  labs(x = NULL,y = NULL)+
  scale_fill_gradientn(
    colours = c("#8DA0CB","white","#FC8D62"),      # 你的自定义渐变色，如 c("#2166AC", "white", "#B2182B")
    name = "coef",
    limits = c(-2, 2),  # 固定颜色映射范围
    breaks = c(-2,-1,-0.5, 0, 0.5,1,2), # 在图例上显示的刻度
    oob = scales::squish,    # 超出范围的值压缩到边界
    na.value = "white"       # 没结果的格子为白色
  )  +
  guides(
    fill = guide_colorbar(
      title = "coef",
      title.position = "top",
      title.hjust = 0.5,
      barwidth = unit(0.3, "cm"),   # 图例条宽度
      barheight = unit(3, "cm"),    # 图例条高度
      ticks = TRUE
    )
  )+
  scale_x_discrete(expand=c(0,0)) +
  scale_y_discrete(expand=c(0,0),position = 'left') +
  scale_size(range=c(1,8),guide=NULL) +
  # 修改图例属性
  guides(color=guide_colorbar(title = "coef",
                              position = "right")) +
  theme_bw() +
  theme(axis.text.x=element_markdown(angle =90,
                                     hjust =1,vjust =0.5,color="black"),
        axis.text.y=element_text(color="black"),
        axis.ticks= element_blank(),
        plot.margin = margin(0.3,0.3,0.3,1,unit = "cm"),
        panel.background = element_blank(),
        legend.background = element_blank(),
        legend.key.height = unit(1,"null"));sexsub_main_maaslin3_noenv_female_plot


ggsave(plot = sexsub_main_maaslin3_noenv_female_plot,
       h=8,
       w=7,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/subgroup_analysis/sexsub_main_maaslin3_noenv_female_plot.pdf")






sexsub_sv_maaslin3 <- fread("E:/study/fdu/project/gutmicrobiota/total_code/subgroup_analysis/sv_sexsub_BHsig.csv") %>% as.data.frame() %>% 
  filter(metadata != "reads") %>% 
  filter(is.na(error)) %>% 
  left_join(.,vartype,by=c("metadata"="variable")) %>% 
  filter(exposuretype %in% c("Sociodemographics","Anthropometrics","Biochemical_measures",
                             "Lifestyle","Diet","Diseases","medicine")) %>% 
  #filter(qval_joint < 0.05) %>% 
  filter(qval_individual<0.05) %>% 
  filter(coef > 0.5 | coef < -0.5) %>% 
  separate(check_round, into = c("micro_type", "phenotype"), sep = "-")%>% 
  mutate(sig = case_when(qval_individual <0.001 ~ "***",
                         qval_individual <0.01 ~ "**",
                         qval_individual <0.05 ~ "*",
                         TRUE ~ ""  # 其他未分类的变量
  ))


sexsub_sv_maaslin3_noenv <- sexsub_sv_maaslin3 %>% 
  filter(metadata!="location")

sexsub_sv_maaslin3_noenv$sex[is.na(sexsub_sv_maaslin3_noenv$sex)] <- "2"


sexsub_sv_maaslin3_noenv <-  sexsub_sv_maaslin3_noenv %>%
  mutate(
    sv = paste0(
      micro_type, ".", 
      sub("^[^.]+\\.", "", feature)
    ),
    sv = gsub("\\.", ":", sv)  # 将所有"."替换为":"
  )

# 建议先确保 sex 是分类变量，并设置好标签
sexsub_sv_maaslin3_noenv$sex <- factor(sexsub_sv_maaslin3_noenv$sex, 
                                       levels = c(1, 2), 
                                       labels = c("Female","Male"))

sexsub_sv_maaslin3_noenv_plot <- sexsub_sv_maaslin3_noenv %>%  
  ggplot(., aes(x = name, y = sv, fill = coef)) +
  # 绘制热图底色
  geom_tile(color = "grey", size = 0.3) +
  # 修改点：将 color 映射到 sex 列，label 映射到 sig
  geom_text(aes(label = sig, color = sex), 
            size = 6,          # 稍微调大 * 的尺寸
            fontface = "bold", # 加粗让颜色更明显
            hjust = 0.5, 
            vjust = 0.7) +
  labs(x = NULL, y = NULL) +
  # 设置填充色的渐变（coef）
  scale_fill_gradientn(
    colours = c("#8DA0CB", "white", "#FC8D62"),
    name = "Coefficient",
    limits = c(-2, 2),
    breaks = c(-2, -1, -0.5, 0, 0.5, 1, 2),
    oob = scales::squish,
    na.value = "white"
  ) +
  # 修改点：手动设置性别对应的颜色
  scale_color_manual(
    name = "Sex (Significance)",
    values = c("Male" = "blue", "Female" = "pink"), # 1为蓝，2为红
    guide = guide_legend(override.aes = list(size = 5)) # 让图例里的星号大一点
  ) +
  # 统一管理图例布局
  guides(
    fill = guide_colorbar(
      title = "coef",
      title.position = "top",
      title.hjust = 0.5,
      barwidth = unit(0.3, "cm"),
      barheight = unit(3, "cm"),
      ticks = TRUE,
      order = 1  # 确保填充色图例排在前面
    ),
    color = guide_legend(
      title = "Sex",
      order = 2  # 确保性别图例排在后面
    )
  ) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0), position = 'left') +
  theme_bw() +
  theme(
    axis.text.x = element_markdown(angle = 90, hjust = 1, vjust = 0.5, color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks = element_blank(),
    plot.margin = margin(0.3, 0.3, 0.3, 1, unit = "cm"),
    panel.background = element_blank(),
    legend.background = element_blank(),
    # 调整图例间距
    legend.spacing.y = unit(0.2, "cm")
  );sexsub_sv_maaslin3_noenv_plot

ggsave(plot = sexsub_sv_maaslin3_noenv_plot,
       h=8,
       w=12,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/subgroup_analysis/sv_sexsub_sig_noenv.pdf")

#-------{07 delta association.R}-----------
rm(list=ls())
library(tidyverse)

delta_meta_to_phenotypes <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/delta_association_output/meta_to_phenotypes_delta_association_res.csv") %>% 
  filter(`p.adj` < 0.05)
delta_micro_to_meta <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/delta_association_output/microbiota_to_metabolites_delta_association_res.csv") %>% 
  filter(`p.adj` < 0.05)
delta_micro_to_phenotypes  <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/delta_association_output/microbiota_to_phenotypes_delta_association_res.csv") %>% 
  filter(`p.adj` < 0.05)

delta_micro_to_meta_need <- delta_micro_to_meta[,c(1,2,4,6,7)]
delta_micro_to_phenotypes_need <- delta_micro_to_phenotypes[,c(1,2,4,6)]
delta_meta_to_phenotypes_need <- delta_meta_to_phenotypes[,c(1,2,4,6)]

names(delta_micro_to_meta_need)[3] <- "estimate_micro_meta"
names(delta_micro_to_meta_need)[5] <- "p.adj_micro_meta"

names(delta_micro_to_phenotypes_need)[3] <- "estimate_micro_pheno"
names(delta_micro_to_phenotypes_need)[4] <- "p.adj_micro_pheno"

names(delta_meta_to_phenotypes_need)[1] <- "metabolites"
names(delta_meta_to_phenotypes_need)[3] <- "estimate_meta_pheno"
names(delta_meta_to_phenotypes_need)[4] <- "p.adj_meta_pheno"

delta_micro_meta_pheno <- left_join(delta_micro_to_meta_need,
                                    delta_micro_to_phenotypes_need,
                                    by=c("microbes"="microbes")) %>% 
  left_join(.,delta_meta_to_phenotypes_need,by=c("metabolites"="metabolites",
                                                  "phenotype"="phenotype")) %>% 
  filter(!is.na(phenotype))


delta_micro_meta_pheno <- delta_micro_meta_pheno %>% 
  mutate(direction = ifelse(  (estimate_micro_meta * estimate_meta_pheno)/estimate_micro_pheno > 0, 1,0))

delta_micro_meta_pheno <- delta_micro_meta_pheno %>%
  filter(direction == 1)


delta_modifiable_to_micro  <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/delta_association_output/modifiable_to_microbiota_delta_association_res.csv") %>% 
  filter(`p.adj` < 0.05)
delta_modifiable_to_pheno_need <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/delta_association_output/modifiable_to_pheno_delta_association_res.csv") %>% 
  filter(!is.na(`p.value`)) %>% 
  mutate(`p.adj` = p.adjust(`p.value`,method = "fdr")) %>% 
  filter(`p.value` < 0.05)

delta_modifiable_to_pheno_need <- delta_modifiable_to_pheno_need[,c(7,6,2,8)]

delta_modifiable_to_micro_need <- delta_modifiable_to_micro[,c(1,2,4,6)]


names(delta_modifiable_to_micro_need)[2] <- "modifiable"
names(delta_modifiable_to_micro_need)[3] <- "estimate_mod_micro"
names(delta_modifiable_to_micro_need)[4] <- "p.adj_mod_micro"


names(delta_modifiable_to_pheno_need)[3] <- "estimate_mod_pheno"
names(delta_modifiable_to_pheno_need)[4] <- "p.adj_mod_pheno"


delta_mod_micro_pheno <- left_join(delta_modifiable_to_micro_need,
                                    delta_modifiable_to_pheno_need,
                                    by=c("modifiable"="modifiable")) %>% 
  left_join(.,delta_micro_to_phenotypes_need,by=c("microbes"="microbes",
                                                 "phenotype"="phenotype")) %>% 
  filter(!is.na(modifiable))##NA


write.csv(delta_micro_meta_pheno,
          file = "E:/study/fdu/project/gutmicrobiota/total_code/delta_association_output/delta_micro_meta_pheno_sig.csv",
          row.names = F)


#-------{08 mediation.R}-----------

#-------{09 CLPM.R}-----------
#-------{10 time*baseline feature.R}-----------
base_sleep <- openxlsx::read.xlsx("E:/study/fdu/project/gutmicrobiota/data/demongraphic/TIS904基线/Taizhou Imaging Study-Baseline-1230.xlsx",sheet=6)
base_sleep$pureID <- stringr::str_extract(base_sleep$ID, "MR\\d{5}")

base_sleep <- base_sleep[,c("pureID","sleep_time_hrs")]
write.csv(base_sleep,"E:/study/fdu/project/gutmicrobiota/data/demongraphic/TIS904基线/base_sleep.csv",row.names = F)

#-------{11 plots.R}-----------
rm(list=ls())
library(tidyverse)

Sociodemographics <- c("age", "sex", "location", "couple")
Anthropometrics <- c("BMI", "WH", "sbp", "dbp")
Lifestyle <- c("smoke", "drink", "tea", "exercise_hours_perweek")
Biochemical_measures <- c( "ALT", "DBIL", "CREA", "UREA", "UA", "GLU", "CH", "TG",
                           "HDL", "LDL", "TB", "CYS_C")
Diseases <- c("HTD2", "DM2","obesity")
cognitive_phenotypes <- c("edu_final", "MMSE_totalscore", 
                          "MoCAtotal_score", "cognition","ApoE.e4.carrier")
diet <- c("hPDI","FC1","FC2","FC3","FC4")
medicine <- c("antibiotics")
Brain_MRI <- c("frontal", "parietal","temporal","occipital","Hippocampus", 
               "Thalamus", "Amygdala", "Accumbens", "Pallidum", "Caudate",
               "Putamen","CSF","Ventricle","Brain_Stem","SupraTentorialVol",
               "CerebralWhiteMatterVol","TotalGrayVol","eTIV")

ATN_biomarkers <- c( "NFL","Abeta.42","Abeta.40","GFAP",
                     "pTau.217","Abeta42_40")


index_module_maasline3 <-read.csv("E:/study/fdu/project/gutmicrobiota/total_code/maaslin3_output/index_module_BHsig.csv") %>% 
  filter(qval_joint < 0.05) %>% 
  mutate(category = case_when(
    metadata %in% Sociodemographics  ~ "Sociodemographics",
    metadata %in% Anthropometrics  ~ "Anthropometrics",
    metadata %in% Lifestyle  ~ "Lifestyle",
    metadata %in% Biochemical_measures  ~ "Biochemical_measures",
    metadata %in% Diseases  ~ "Diseases",
    metadata %in% cognitive_phenotypes  ~ "cognitive_phenotypes",
    metadata %in% diet  ~ "diet",
    metadata %in% medicine  ~ "medicine",
    metadata %in% Brain_MRI  ~ "Brain_MRI",
    metadata %in% ATN_biomarkers  ~ "ATN_biomarkers",
  ))%>%filter(!is.na(coef)) %>% 
  mutate(full_feature = ifelse(feature == "species_richness" & grepl("bac", check_round), 
                               "bac_species_richness",
                               ifelse(feature == "species_richness" & grepl("virus", check_round), 
                                      "virus_species_richness", 
                                      feature))) %>% 
  filter(is.na(error))

index_module_maasline3$full_feature <- factor(index_module_maasline3$full_feature,
                                              levels = c("bac_species_richness","virus_species_richness",
                                                         "ME1","ME11","ME16","ME20"))

ggplot(index_module_maasline3,aes(full_feature,metadata,fill = coef, color=sig))+
  geom_tile(height=1,width=1,size=0.5,colour="white")+
  theme_bw()+
  scale_shape_manual(values = c(22,21)) +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1,size =10),  # 修正 x 轴标签旋转
    legend.position = "right"                          # 调整图例位置
  )
  




microbes_maasline3 <-read.csv("E:/study/fdu/project/gutmicrobiota/total_code/maaslin3_output/maaslin3_BH_sig.csv") %>% 
  filter(qval_joint < 0.05) %>% 
  mutate(category = case_when(
    metadata %in% Sociodemographics  ~ "Sociodemographics",
    metadata %in% Anthropometrics  ~ "Anthropometrics",
    metadata %in% Lifestyle  ~ "Lifestyle",
    metadata %in% Biochemical_measures  ~ "Biochemical_measures",
    metadata %in% Diseases  ~ "Diseases",
    metadata %in% cognitive_phenotypes  ~ "cognitive_phenotypes",
    metadata %in% diet  ~ "diet",
    metadata %in% medicine  ~ "medicine",
    metadata %in% Brain_MRI  ~ "Brain_MRI",
    metadata %in% ATN_biomarkers  ~ "ATN_biomarkers",
  ))%>%filter(!is.na(coef)) %>% 
  mutate(microbes = sub("-.*", "", check_round)) %>% 
  filter(is.na(error))

table(microbes_maasline3$microbes)
table(microbes_maasline3$category)

table(microbes_maasline3$microbes,microbes_maasline3$category)

#main_maasline_freq<- table(microbes_maasline3$microbes,microbes_maasline3$category) %>% as.data.frame()
table(microbes_maasline3$microbes)

main_maasline_freq<- table(microbes_maasline3$microbes,microbes_maasline3$category) %>% as.data.frame()

main_maasline_freq_plot <- ggplot(main_maasline_freq, aes(x = Var1, y = Freq, fill = Var2)) +
  geom_col() +
  #geom_text(
  #  aes(label = Freq, group = Var2),
  #  position = position_stack(vjust = 0.5),
  #  color = "black",
  #  size = 2
  #) +
  scale_fill_manual(
    values = c("#C71000FF","#3D3B25FF","#84D7E1FF","#ADE2D0FF","#FF95A8FF",
               "#FF6348FF","#008EA0FF","#5A9599FF","#8A4198FF","#FF6F00FF")
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1,size =10),  # 修正 x 轴标签旋转
    legend.position = "right"                          # 调整图例位置
  )
Caudoviricetes <- microbes_maasline3 %>% filter(feature == "Caudoviricetes.NA.NA")

ggplot(Caudoviricetes,aes(feature,metadata,fill = coef))+
  geom_tile(height=1,width=1,size=0.5,colour="white")+
  theme_bw()+
  scale_shape_manual(values = c(22,21)) +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1,size =10),  # 修正 x 轴标签旋转
    legend.position = "right"                          # 调整图例位置
  )


library(tidyverse)
delta_association_BHsig <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/delta_association_output/delta_association_res_sig.csv")

delta_association_BHsig <- delta_association_BHsig %>% 
  mutate(name = sub("delta_","",microbes))

delta_association_BHsig <- delta_association_BHsig %>% 
  mutate(name = ifelse(check_round == "Euk_KO", paste0(name,"(Euk)"),
                       paste0(name,"(virus)") ) )

ggplot(delta_association_BHsig,aes(name,pheno,fill = estimate))+
  geom_tile(height=1,width=1,size=0.5,colour="white")+
  theme_bw()+
  scale_shape_manual(values = c(22,21)) +
  #geom_text(aes(label=sig),color="black",size=4)+
  #labs(title = outcome) +
  scale_fill_gradient2(
    name = "beta",
    low = "#113946",
    mid = "white",
    high = "#a50026",
    midpoint = 0,
    space = "Lab",
    na.value = "grey50",
    transform = "identity",
    guide = "colourbar",
    aesthetics = "fill"
  )
 



























#-----------{12.1 CLPM plots}----------
rm(list=ls())
library(tidyverse)
load("E:/study/fdu/project/gutmicrobiota/total_code/CLPM/feature_list.Rdata")

total_micro_pheno_CLPM_df <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/CLPM/total_micro_pheno_CLPM_resid_based.csv")

total_micro_pheno_CLPM_df_sig <- total_micro_pheno_CLPM_df %>% 
  filter(!is.na(est)) %>% 
  mutate(fdr = p.adjust(pvalue,method = "fdr")) %>% 
  group_by(lhs, microbe, phenotype) %>%
  slice_min(fdr, n = 1, with_ties = FALSE) %>%
  ungroup()

total_micro_pheno_CLPM_df_sig <- total_micro_pheno_CLPM_df_sig %>% 
  filter(fdr < 0.05)

total_micro_pheno_CLPM_df_sig <- total_micro_pheno_CLPM_df_sig %>% 
  mutate(micro_type = feature_list[micro_list_index])

write.csv(total_micro_pheno_CLPM_df_sig,
          "E:/study/fdu/project/gutmicrobiota/total_code/CLPM/total_micro_pheno_CLPM_resid_based_sig.csv",row.names = F)


bi_micro_pheno_CLPM_sig <- total_micro_pheno_CLPM_df_sig %>% 
  group_by(microbe, phenotype) %>%
  filter(n_distinct(lhs) > 1) %>%  # 筛选出组内lhs不止一种取值的行
  arrange(microbe, phenotype, lhs) # 按微生物、表型和方向排序，方便查看

micro_to_pheno_CLPM_df_sig <- total_micro_pheno_CLPM_df_sig %>% 
  filter(lhs == "pheno_f ~ micro_b") %>% 
  filter(!grepl("^dsv_", micro_type)) %>% 
  filter(!grepl("^vsv_", micro_type)) %>% 
  filter(!grepl("modules", micro_type)) %>% 
  filter(!grepl("_diversity", micro_type)) 

pheno_to_micro_CLPM_df_sig <- total_micro_pheno_CLPM_df_sig %>% 
  filter(lhs == "micro_f ~ pheno_b") %>% 
  filter(!grepl("^dsv_", micro_type)) %>% 
  filter(!grepl("^vsv_", micro_type)) %>% 
  filter(!grepl("modules", micro_type)) %>% 
  filter(!grepl("_diversity", micro_type)) 

micro_to_pheno_CLPM_df_sig <- micro_to_pheno_CLPM_df_sig %>% 
  filter(! phenotype %in% c("age","exercise_hours_perweek") )
unique(micro_to_pheno_CLPM_df_sig$phenotype)


library(dplyr)
library(ggplot2)
library(stringr)

micro_to_pheno_CLPM_df_sig <- micro_to_pheno_CLPM_df_sig %>% 
  mutate(final_micro_type = ifelse( grepl("vsv_",micro_type),"vSV",
                                    ifelse(grepl("dsv_",micro_type),"dSV", 
                                           ifelse(grepl("bac_",micro_type),"bacteria",
                                                  ifelse(grepl("Euk_",micro_type),"fungi",
                                                         ifelse(grepl("virus",micro_type),"virus",
                                                                ifelse(grepl("ARGs_mergas_RPKG",micro_type),"ARGs",
                                                                       ifelse( grepl("euk_",micro_type),"fungi", micro_type))) )))))



micro_to_pheno_CLPM_df_sig$phenotype[which(micro_to_pheno_CLPM_df_sig$phenotype == "MMSE_totalscore")] <- "MMSE"
micro_to_pheno_CLPM_df_sig$phenotype[which(micro_to_pheno_CLPM_df_sig$phenotype == "MoCAtotal_score")] <- "MoCA"
micro_to_pheno_CLPM_df_sig$phenotype[which(micro_to_pheno_CLPM_df_sig$phenotype == "sbp")] <- "SBP"
micro_to_pheno_CLPM_df_sig$phenotype[which(micro_to_pheno_CLPM_df_sig$phenotype == "dbp")] <- "DBP"


# 1. 数据整理：按表型和微生物类型分组
micro_to_pheno_CLPM_plot_df <- micro_to_pheno_CLPM_df_sig %>%
  group_by(phenotype, final_micro_type) %>%
  summarise(
    sum_length = n(),                     # 该组合下的显著路径数量
    mean_gain_raw = mean(std.all, na.rm = TRUE) # 该组合下的平均效应量（原始）
  ) %>%
  # 计算每个表型的总路径数（用于排序）
  group_by(phenotype) %>%
  mutate(
    total_paths = sum(sum_length),  # 每个表型的总路径数
    # 计算堆叠条形中的累计高度（用于定位每个类别的中心点）
    cum_height = cumsum(sum_length) - 0.5 * sum_length
  ) %>%
  ungroup() %>%
  # 对平均效应量进行适当缩放
  mutate(
    scale_factor = max(total_paths) * 0.6 / max(abs(mean_gain_raw), na.rm = TRUE),
    mean_gain = mean_gain_raw * scale_factor,  # 缩放后的值用于绘图定位
    mean_gain_label = round(mean_gain_raw, 3)  # 原始值用于标签显示
  )

# 2. 创建环形条形图
# 计算最大y值用于动态设置
max_y_value <- max(micro_to_pheno_CLPM_plot_df$total_paths, na.rm = TRUE)




micro_to_pheno_CLPM_plot_df <- micro_to_pheno_CLPM_plot_df %>%
  mutate(
    # 创建一个新的、整理好的因子变量，用于x轴
    phenotype_ordered = factor(
      str_wrap(phenotype, 10),
      levels = str_wrap(unique(phenotype[order(total_paths)]), 10)
    )
  )

label_positions <- micro_to_pheno_CLPM_plot_df %>%
  group_by(phenotype) %>% # 按原始表型分组
  summarise(
    total_paths = first(total_paths), # 获取每个表型的总路径数 (用于排序依据)
    total_height = sum(sum_length) # 计算堆叠条形的总高度 (标签的Y坐标)
  ) %>%
  ungroup() %>%
  # 关键：创建与主数据框完全一致的排序因子
  mutate(
    # 1. 应用相同的文本换行处理
    phenotype_wrapped = str_wrap(phenotype, 10),
    # 2. 创建因子，并指定水平与主数据框的'phenotype_ordered'因子水平一致
    #    这确保了绘图时顺序和位置的精确匹配
    phenotype_ordered = factor(phenotype_wrapped, 
                               levels = levels(micro_to_pheno_CLPM_plot_df$phenotype_ordered))
  ) %>%
  # 按与绘图条形相同的顺序排列数据，避免意外
  arrange(phenotype_ordered)

micro_to_pheno_CLPM_plot_df$final_micro_type <- factor(micro_to_pheno_CLPM_plot_df$final_micro_type,
                                                       levels = c("bacteria","fungi","virus",
                                                                  "modules","ARGs","dSV","vSV"))

plt <- ggplot(micro_to_pheno_CLPM_plot_df) +
  geom_col(
    aes(
      x = phenotype_ordered,  # 直接使用预先处理好的变量
      y = sum_length,
      fill = final_micro_type
    ),
    position = "stack",
    width = 0.7,
    alpha = 0.85
  ) +
  ggsci::scale_fill_npg(name = "") +
  geom_text(
    data = label_positions,
    aes(
      x = phenotype_ordered,  # 这里也使用相同的变量，确保位置对齐
      y = total_height,
      label = str_wrap(phenotype, 10)
    ),
    hjust = 0,
    nudge_y = max(label_positions$total_height) * 0.05,
    size = 3.5,
    #fontface = "bold",
    color = "black",
    angle = 0
  ) +
  geom_text(
    data = data.frame(
      radius = c(500, 1000, 1500,4000),          # 你想要标注的径向距离（刻度值）
      label = c("500", "1000", "1500","4000")      # 对应的标签文本
    ),
    aes(x = 0, y = radius, label = label),  # x固定为0，代表12点钟方向
    color = "gray40",                       # 标签颜色，建议用灰色以免喧宾夺主
    size = 3.5,                             # 标签大小
    hjust = 0.5,                            # 水平居中
    vjust = 0.5#,                            # 垂直居中
    #fontface = "bold"                       # 可选：加粗字体
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.y = element_blank(),
    axis.title.y = element_blank(),
    axis.text.x = element_blank(),  # 隐藏x轴文本
    axis.ticks.x = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(hjust = 0.5, size = 14),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box.margin = margin(l = 10)
  ) +
  labs(x = NULL)+
  coord_polar();plt


###pheno-micro
pheno_to_micro_CLPM_df_sig <- total_micro_pheno_CLPM_df_sig %>% 
  filter(lhs == "micro_f ~ pheno_b") %>% 
  filter(!grepl("^dsv_", micro_type)) %>% 
  filter(!grepl("^vsv_", micro_type)) %>% 
  filter(!grepl("modules", micro_type)) %>% 
  filter(!grepl("_diversity", micro_type)) 


pheno_to_micro_CLPM_df_sig <- pheno_to_micro_CLPM_df_sig %>% 
  mutate(final_micro_type = ifelse( grepl("vsv_",micro_type),"vSV",
                                    ifelse(grepl("dsv_",micro_type),"dSV", 
                                           ifelse(grepl("bac_",micro_type),"bacteria",
                                                  ifelse(grepl("Euk_",micro_type),"fungi",
                                                         ifelse(grepl("virus",micro_type),"virus",
                                                                ifelse(grepl("ARGs_mergas_RPKG",micro_type),"ARGs",
                                                                       ifelse( grepl("euk_",micro_type),"fungi", micro_type))) )))))



pheno_to_micro_CLPM_df_sig$phenotype[which(pheno_to_micro_CLPM_df_sig$phenotype == "MMSE_totalscore")] <- "MMSE"
pheno_to_micro_CLPM_df_sig$phenotype[which(pheno_to_micro_CLPM_df_sig$phenotype == "MoCAtotal_score")] <- "MoCA"
pheno_to_micro_CLPM_df_sig$phenotype[which(pheno_to_micro_CLPM_df_sig$phenotype == "sbp")] <- "SBP"
pheno_to_micro_CLPM_df_sig$phenotype[which(pheno_to_micro_CLPM_df_sig$phenotype == "dbp")] <- "DBP"
pheno_to_micro_CLPM_df_sig$phenotype[which(pheno_to_micro_CLPM_df_sig$phenotype == "exercise_hours_perweek")] <- "Exercise"


# 1. 数据整理：按表型和微生物类型分组
pheno_to_micro_CLPM_plot_df <- pheno_to_micro_CLPM_df_sig %>%
  group_by(phenotype, final_micro_type) %>%
  summarise(
    sum_length = n(),                     # 该组合下的显著路径数量
    mean_gain_raw = mean(std.all, na.rm = TRUE) # 该组合下的平均效应量（原始）
  ) %>%
  # 计算每个表型的总路径数（用于排序）
  group_by(phenotype) %>%
  mutate(
    total_paths = sum(sum_length),  # 每个表型的总路径数
    # 计算堆叠条形中的累计高度（用于定位每个类别的中心点）
    cum_height = cumsum(sum_length) - 0.5 * sum_length
  ) %>%
  ungroup() %>%
  # 对平均效应量进行适当缩放
  mutate(
    scale_factor = max(total_paths) * 0.6 / max(abs(mean_gain_raw), na.rm = TRUE),
    mean_gain = mean_gain_raw * scale_factor,  # 缩放后的值用于绘图定位
    mean_gain_label = round(mean_gain_raw, 3)  # 原始值用于标签显示
  )

# 2. 创建环形条形图
# 计算最大y值用于动态设置
max_y_value <- max(pheno_to_micro_CLPM_plot_df$total_paths, na.rm = TRUE)




pheno_to_micro_CLPM_plot_df <- pheno_to_micro_CLPM_plot_df %>%
  mutate(
    # 创建一个新的、整理好的因子变量，用于x轴
    phenotype_ordered = factor(
      str_wrap(phenotype, 10),
      levels = str_wrap(unique(phenotype[order(total_paths)]), 10)
    )
  )

label_positions <-  pheno_to_micro_CLPM_plot_df %>%
  group_by(phenotype) %>% # 按原始表型分组
  summarise(
    total_paths = first(total_paths), # 获取每个表型的总路径数 (用于排序依据)
    total_height = sum(sum_length) # 计算堆叠条形的总高度 (标签的Y坐标)
  ) %>%
  ungroup() %>%
  # 关键：创建与主数据框完全一致的排序因子
  mutate(
    # 1. 应用相同的文本换行处理
    phenotype_wrapped = str_wrap(phenotype, 10),
    # 2. 创建因子，并指定水平与主数据框的'phenotype_ordered'因子水平一致
    #    这确保了绘图时顺序和位置的精确匹配
    phenotype_ordered = factor(phenotype_wrapped, 
                               levels = levels( pheno_to_micro_CLPM_plot_df$phenotype_ordered))
  ) %>%
  # 按与绘图条形相同的顺序排列数据，避免意外
  arrange(phenotype_ordered)

pheno_to_micro_CLPM_plot_df$final_micro_type <- factor( pheno_to_micro_CLPM_plot_df$final_micro_type,
                                                       levels = c("bacteria","fungi","virus",
                                                                  "modules","ARGs","dSV","vSV"))

pheno_to_micro_plt <- ggplot(pheno_to_micro_CLPM_plot_df) +
  geom_col(
    aes(
      x = phenotype_ordered,  # 直接使用预先处理好的变量
      y = sum_length,
      fill = final_micro_type
    ),
    position = "stack",
    width = 0.7,
    alpha = 0.85
  ) +
  ggsci::scale_fill_npg(name = "") +
  geom_text(
    data = label_positions,
    aes(
      x = phenotype_ordered,  # 这里也使用相同的变量，确保位置对齐
      y = total_height,
      label = str_wrap(phenotype, 10)
    ),
    hjust = 0,
    nudge_y = max(label_positions$total_height) * 0.05,
    size = 3.5,
    #fontface = "bold",
    color = "black",
    angle = 0
  ) +
  geom_text(
    data = data.frame(
      radius = c(50, 100, 200,900),          # 你想要标注的径向距离（刻度值）
      label = c("50", "100", "200","900")      # 对应的标签文本
    ),
    aes(x = 0, y = radius, label = label),  # x固定为0，代表12点钟方向
    color = "gray40",                       # 标签颜色，建议用灰色以免喧宾夺主
    size = 3.5,                             # 标签大小
    hjust = 0.5,                            # 水平居中
    vjust = 0.5#,                            # 垂直居中
    #fontface = "bold"                       # 可选：加粗字体
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.y = element_blank(),
    axis.title.y = element_blank(),
    axis.text.x = element_blank(),  # 隐藏x轴文本
    axis.ticks.x = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(hjust = 0.5, size = 14),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box.margin = margin(l = 10)
  ) +
  labs(x = NULL)+
  coord_polar();pheno_to_micro_plt 

save.image(file = "E:/study/fdu/project/gutmicrobiota/total_code/CLPM/CLPM_plot_total.Rdata")

#-----------{12.2 micro ~ time*baseline  plots}----------
rm(list=ls())
library(tidyverse)
time_baseline_to_micro <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/time_interval_baseline_phenotype/time_baselinepheno_results.csv")
time_baseline_to_micro_sig <- time_baseline_to_micro %>% 
  mutate(fdr = p.adjust(`p.value`,method = "fdr")) %>% 
  filter(fdr < 0.05)

phenotypes <- c("hPDI","FC1","FC2","FC3","FC4","sleep_time_hrs", #modifiable
  "Abeta.40","Abeta.42","Abeta42_40","pTau.217","GFAP","NFL",#ATN
  "Accumbens","Amygdala","Caudate","Putamen","Pallidum","Thalamus",
  "Hippocampus","Ventricle","frontal","temporal","parietal","occipital",  #brain1
  "Brain_Stem","CSF","CerebralWhiteMatterVol","TotalGrayVol","SupraTentorialVol","eTIV"
  #brain2
  )

time_baseline_to_micro_sig$base_pheno <- factor(time_baseline_to_micro_sig$base_pheno,
                                                levels = c("hPDI","FC1","FC2","FC3","FC4","sleep_time_hrs", #modifiable
                                                           "Abeta.40","Abeta.42","Abeta42_40","pTau.217","GFAP","NFL",#ATN
                                                           "Accumbens","Amygdala","Caudate","Putamen","Pallidum","Thalamus",
                                                           "Hippocampus","Ventricle","frontal","temporal","parietal","occipital",  #brain1
                                                           "Brain_Stem","CSF","CerebralWhiteMatterVol","TotalGrayVol","SupraTentorialVol","eTIV"
                                                           #brain2
                                                ))



library(dplyr)
library(ggplot2)
library(ggrepel)

df <- time_baseline_to_micro_sig

# 1️⃣ 处理 fdr=0（避免 Inf）
df <- df %>%
  mutate(fdr_use = ifelse(fdr == 0, 1e-300, fdr))

# 2️⃣ 分组筛选（正负各一个最显著）
df_label <- df %>%
  group_by(base_pheno) %>%
  group_modify(~{
    
    df_sub <- .x
    
    pos <- df_sub %>%
      filter(estimate > 0) %>%
      slice_min(order_by = fdr_use, n = 1, with_ties = FALSE)
    
    neg <- df_sub %>%
      filter(estimate < 0) %>%
      slice_min(order_by = fdr_use, n = 1, with_ties = FALSE)
    
    bind_rows(pos, neg)
  }) %>%
  ungroup() %>%
  mutate(label = TRUE)

# 3️⃣ 合并 label
df <- df %>%
  left_join(
    df_label %>% dplyr::select(microbiota, base_pheno, label),
    by = c("microbiota", "base_pheno")
  ) %>%
  mutate(label = ifelse(is.na(label), FALSE, TRUE))

# 4️⃣ 构造带方向的 -log10(FDR)
df <- df %>%
  mutate(
    logFDR = -log10(fdr_use),
    sign_est = ifelse(estimate >= 0, 1, -1),
    logFDR_signed = logFDR * sign_est
  )

# 5️⃣ 找最大有限值（用于截断 Inf）
max_finite <- max(df$logFDR[is.finite(df$logFDR)])

# 6️⃣ 处理 Inf（带方向）
df <- df %>%
  mutate(
    logFDR_plot = ifelse(
      is.infinite(logFDR_signed),
      sign(logFDR_signed) * (max_finite + 2),
      logFDR_signed
    ),
    is_inf = is.infinite(logFDR_signed)
  )

# 7️⃣ 作图
p <- ggplot(df, aes(x = base_pheno, y = logFDR_plot)) +
  geom_point(aes(color = base_pheno), size = 2, alpha = 0.8) +
  
  # 显著性阈值线
  geom_hline(yintercept = c(-1.3, 1.3),
             linetype = "dashed", color = "red") +
  
  # Inf点标记
  geom_point(
    data = df %>% filter(is_inf),
    shape = 17, size = 3, color = "black"
  ) +
  
  # label标注
  geom_text_repel(
    data = df %>% filter(label),
    aes(label = microbiota),
    size = 3,
    max.overlaps = 50
  ) +
  
  theme_classic(base_size = 14) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1)
  ) +
  
  labs(y = expression(-log[10](FDR)), x = NULL) +
  
  # ⭐关键：Y轴上下对称
  ylim(-(max_finite + 3), max_finite + 3)

print(p)

library(ggbreak)
library(ggplot2)
library(ggrepel)
library(dplyr)

label_df <- df %>%
  group_by(base_pheno) %>%
  slice_max(order_by = abs(logFDR_plot), n = 3, with_ties = FALSE) %>%
  ungroup()

p <- ggplot(df, aes(x = base_pheno, y = logFDR_plot)) +
  geom_point(aes(color = base_pheno), size = 2, alpha = 0.8) +
  geom_hline(yintercept = c(-1.3, 1.3),
             linetype = "dashed", color = "red") +
  geom_point(
    data = df %>% filter(is_inf),
    shape = 17, size = 3, color = "black"
  ) +
  geom_text_repel(
    data = label_df,
    aes(label = microbiota),
    size = 3,
    max.overlaps = Inf,
    force = 2,
    box.padding = 0.5,
    point.padding = 0.3,
    segment.color = "grey50",
    segment.size = 0.3,
    direction = "y"
  ) +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1)
  ) +
  labs(y = expression(-log[10](FDR)), x = NULL) 

print(p)


ggsave(p,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/time_interval_baseline_phenotype/time_baselinepheno_0510.pdf",
       w=15,
       h=5)


write.csv(df,
          "E:/study/fdu/project/gutmicrobiota/total_code/time_interval_baseline_phenotype/time_baselinepheno_sig.csv",row.names = F)







###用于存图的 list 
volcano_plots <- vector("list", length(phenotypes))
names(volcano_plots) <- phenotypes

for(i in 1:length(phenotypes)){
  tmp_input <- time_baseline_to_micro_sig %>% filter(base_pheno == phenotypes[i]) %>% 
    mutate(log10_negativefdr =-log10(pmax(`p.value`, 1e-300)))
  
  tmp_input <- tmp_input %>% mutate(group = factor(ifelse(estimate <0, "negative",
                                                               "postive"),
                                                 levels = c("negative","postive"),
                                                 labels = c("negative","postive")))
  
  top_tmp_input <- tmp_input %>%
    group_by(group) %>%
    top_n(5, log10_negativefdr) 
  
  
  tmp_plot <- ggplot(data = tmp_input,
                     aes(x = estimate,
                         y = log10_negativefdr )) + 
    geom_point(aes(colour = group), 
               alpha = 0.2, 
               shape = 16,
               size = 1) + 
    geom_point(data = tmp_input[which(tmp_input$group=="postive"),],
               shape = 21,
               size = 1, 
               fill = "firebrick", 
               colour = "firebrick") + 
    geom_point(data = tmp_input[which(tmp_input$group=="negative"),],
               shape = 21,
               size = 1, 
               fill = "steelblue", 
               colour = "steelblue") + 
    geom_hline(yintercept = -log10(0.05),
               linetype = "dashed") + 
    geom_vline(xintercept = c(0),
               linetype = "dashed") +
    ggrepel::geom_text_repel(data = top_tmp_input,
                    aes(label = microbiota),
                    force = 2,max.overlaps =1000,
                    nudge_y = 0.5,
                    size =2
                    #nudge_x = 0.0001
    ) +
    #geom_label_repel(data = top_allcause,   
    #                 aes(label = protein),
    #                 force = 2,max.overlaps =10,
    #                 nudge_y = 3,
    #                 nudge_x = 0.0001) +
    scale_colour_manual(breaks = c("negative","postive"),
                        values = c("skyblue","red"),
                        guide = guide_legend(override.aes = list(size = 3))) + 
    #scale_fill_manual(c("firebrick","black","steelblue"))+
    scale_x_continuous(breaks = c(-0.5,0,0.5),     
                       limits = c(-0.55 ,0.55)) +
    labs(title = phenotypes[i],
         x = "estimate",
         y = "-log10(adjusted P-value)",
         colour = "") +
    theme_classic() + # Select theme with a white background  
    theme(plot.title = element_text(color = 'black',size = 8,  face = 'plain',hjust = 0.5),
          axis.title.x = element_text(color = 'black',size = 5,  face = 'plain',hjust = 0.5),
          axis.title.y = element_text(color = 'black',size = 5,  face = 'plain',hjust = 0.5),
          axis.text.x = element_text(color = 'black',size = 5,  face = 'plain',hjust = 0.5),
          axis.text.y = element_text(color = 'black',size = 5,  face = 'plain',hjust = 0.5),
          #panel.border = element_rect(colour = "black", fill = NA, size= 0.5),    
          panel.grid.minor = element_blank(),
          panel.grid.major = element_blank())+ guides(colour="none")
 
  
  volcano_plots[[i]] <- tmp_plot
}

final_plot <- patchwork::wrap_plots(volcano_plots, ncol = 6, nrow = 5)


time_baseline_to_micro_sig %>% filter(base_pheno %in% c("hPDI","FC1","FC2","FC3","FC4"))
time_baseline_to_micro_sig %>% filter(base_pheno %in% c("sleep_time_hrs"))

time_baseline_to_micro_sig %>% filter(base_pheno %in% c("Abeta.40","Abeta.42","Abeta42_40","pTau.217","GFAP","NFL"))

time_baseline_to_micro_sig %>% filter(base_pheno %in% c("Accumbens","Amygdala","Caudate","Putamen","Pallidum","Thalamus",
                                                        "Hippocampus","Ventricle","frontal","temporal","parietal","occipital",  #brain1
                                                        "Brain_Stem","CSF","CerebralWhiteMatterVol","TotalGrayVol","SupraTentorialVol","eTIV"))

write.csv(time_baseline_to_micro_sig,
          "E:/study/fdu/project/gutmicrobiota/total_code/time_interval_baseline_phenotype/time_baseline_to_micro_sig.csv",row.names = F)


ggsave(
  filename = "E:/study/fdu/project/gutmicrobiota/total_code/time_interval_baseline_phenotype/time_baselinepheno_results.pdf",
  plot = final_plot,
  width = 10,
  height = 10,
  dpi = 1000
)
save.image(file = "E:/study/fdu/project/gutmicrobiota/total_code/time_interval_baseline_phenotype/time_baselinepheno_plots.Rdata")


#-----------{12.3 delta and mediation plots}----------
rm(list=ls())
library(tidyverse)

delta_meta_to_phenotypes <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/delta_association_output/meta_to_phenotypes_delta_association_res.csv") %>% 
  filter(`p.adj` < 0.05)
delta_micro_to_meta <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/delta_association_output/microbiota_to_metabolites_delta_association_res.csv") %>% 
  filter(`p.adj` < 0.05)
delta_micro_to_phenotypes  <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/delta_association_output/microbiota_to_phenotypes_delta_association_res.csv") %>% 
  filter(`p.adj` < 0.05)

delta_micro_to_meta_need <- delta_micro_to_meta[,c(1,2,4,6,7)]
delta_micro_to_phenotypes_need <- delta_micro_to_phenotypes[,c(1,2,4,6)]
delta_meta_to_phenotypes_need <- delta_meta_to_phenotypes[,c(1,2,4,6)]

names(delta_micro_to_meta_need)[3] <- "estimate_micro_meta"
names(delta_micro_to_meta_need)[5] <- "p.adj_micro_meta"

names(delta_micro_to_phenotypes_need)[3] <- "estimate_micro_pheno"
names(delta_micro_to_phenotypes_need)[4] <- "p.adj_micro_pheno"

names(delta_meta_to_phenotypes_need)[1] <- "metabolites"
names(delta_meta_to_phenotypes_need)[3] <- "estimate_meta_pheno"
names(delta_meta_to_phenotypes_need)[4] <- "p.adj_meta_pheno"

delta_micro_meta_pheno <- left_join(delta_micro_to_meta_need,
                                    delta_micro_to_phenotypes_need,
                                    by=c("microbes"="microbes")) %>% 
  left_join(.,delta_meta_to_phenotypes_need,by=c("metabolites"="metabolites",
                                                 "phenotype"="phenotype")) %>% 
  filter(!is.na(phenotype))


delta_micro_meta_pheno <- delta_micro_meta_pheno %>% 
  mutate(direction = ifelse(  (estimate_micro_meta * estimate_meta_pheno)/estimate_micro_pheno > 0, 1,0))

delta_micro_meta_pheno <- delta_micro_meta_pheno %>%
  filter(direction == 1)


delta_modifiable_to_micro  <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/delta_association_output/modifiable_to_microbiota_delta_association_res.csv") %>% 
  filter(`p.adj` < 0.05)
delta_modifiable_to_pheno_need <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/delta_association_output/modifiable_to_pheno_delta_association_res.csv") %>% 
  filter(!is.na(`p.value`)) %>% 
  mutate(`p.adj` = p.adjust(`p.value`,method = "fdr")) %>% 
  filter(`p.adj` < 0.05)

delta_modifiable_to_pheno_need <- delta_modifiable_to_pheno_need[,c(7,6,2,8)]

delta_modifiable_to_micro_need <- delta_modifiable_to_micro[,c(1,2,4,6)]


names(delta_modifiable_to_micro_need)[2] <- "modifiable"
names(delta_modifiable_to_micro_need)[3] <- "estimate_mod_micro"
names(delta_modifiable_to_micro_need)[4] <- "p.adj_mod_micro"


names(delta_modifiable_to_pheno_need)[3] <- "estimate_mod_pheno"
names(delta_modifiable_to_pheno_need)[4] <- "p.adj_mod_pheno"


delta_mod_micro_pheno <- left_join(delta_modifiable_to_micro_need,
                                   delta_micro_to_phenotypes_need,
                                   by=c("microbes"="microbes")) %>% 
  filter(phenotype != modifiable)

unique(delta_mod_micro_pheno$modifiable)


micro_meta_mediation <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/delta_association_output/all_microbe_mediation_results.csv") %>% 
  filter(prop_mediated_p < 0.05)


write.csv(delta_micro_meta_pheno,
          file = "E:/study/fdu/project/gutmicrobiota/total_code/delta_association_output/delta_micro_meta_pheno_sig.csv",
          row.names = F)



##circular 
metabolites_meaning <- openxlsx::read.xlsx("E:/study/fdu/project/gutmicrobiota/data/metabolites_meaning.xlsx",sheet = 2)
names(metabolites_meaning) <- metabolites_meaning[1,]
metabolites_meaning <- metabolites_meaning[-1,]

delta_micro_to_meta_plot_input <- delta_micro_to_meta_need %>% 
  mutate(meta = gsub("delta_","",metabolites)) %>% 
  left_join(.,metabolites_meaning[,c(1,4)],by=c("meta"="Metabolic phenotypes")) %>% 
  filter(!is.na(component))


circular_micro_to_meta_plot_input <- delta_micro_to_meta_plot_input %>%
  select(microbiota, component) %>%
  group_by(microbiota, component) %>%
  summarise(value = n(), .groups = "drop")

circular_micro_to_meta_plot_input$microbiota[which(circular_micro_to_meta_plot_input$microbiota == "ARGs_mergas_RPKG")] <- "ARGs"
circular_micro_to_meta_plot_input$microbiota[which(circular_micro_to_meta_plot_input$microbiota == "bac_species")] <- "bacteria(taxon)"
circular_micro_to_meta_plot_input$microbiota[which(circular_micro_to_meta_plot_input$microbiota == "Euk_KO")] <- "fungi(pathways)"
circular_micro_to_meta_plot_input$microbiota[which(circular_micro_to_meta_plot_input$microbiota == "virus_KO")] <- "virus(pathways)"
circular_micro_to_meta_plot_input$microbiota[which(circular_micro_to_meta_plot_input$microbiota == "Euk_species")] <- "fungi(taxon)"  



library(tidyverse)
library(viridis)
library(patchwork)
library(hrbrthemes)
library(circlize)
library(chorddiag)
# parameters
circos.clear()
circos.par(start.degree = 90, gap.degree = 4, track.margin = c(-0.1, 0.1), points.overflow.warning = FALSE)
par(mar = rep(0, 4))

# color palette
#set.seed(11111)
#mycolor <- viridis(30, alpha = 1, begin = 0, end = 1, option = "C")
#mycolor <- mycolor[sample(1:30)]
mycolor <- colorRampPalette(RColorBrewer::brewer.pal(12, "Paired"))(30)

# Base plot
# 绘制弦图，直接设置annotationTrack参数使标签朝向圆心
# 基本弦图，只画网格，不画名称
chordDiagram(
  x = circular_micro_to_meta_plot_input, 
  grid.col = mycolor,
  transparency = 0.25,
  directional = 1,
  direction.type = c("arrows", "diffHeight"), 
  diffHeight  = -0.04,
  annotationTrack = "grid",  # 只显示网格，不显示名称
  annotationTrackHeight = c(0.05, 0.1),
  link.arr.type = "big.arrow", 
  link.sort = TRUE, 
  link.largest.ontop = TRUE,
  preAllocateTracks = list(list(track.height = 0.1))  # 为后面的文本轨道预留空间
)

# 添加标签，根据扇区位置选择方向
circos.trackPlotRegion(
  track.index = 1, 
  bg.border = NA, 
  panel.fun = function(x, y) {
    
    xlim = get.cell.meta.data("xlim")
    sector.index = get.cell.meta.data("sector.index")
    sector_center = (xlim[1] + xlim[2]) / 2
    
    # 根据扇区位置决定文本方向
    if(sector_center > 180) {
      # 右侧扇区，使用reverse.clockwise使文本向左
      facing_dir = "reverse.clockwise"
      adj_vals = c(1, 0.5)  # 右对齐
    } else {
      # 左侧扇区，使用clockwise使文本向右
      facing_dir = "clockwise"
      adj_vals = c(0, 0.5)  # 左对齐
    }
    
    circos.text(
      x = sector_center,
      y = 0.05,  # 靠近圆心
      labels = sector.index,
      facing = facing_dir,
      niceFacing = TRUE,
      adj = adj_vals,
      cex = 0.6
    )
  }
)

##sankey plot

delta_micro_meta_pheno_plot_input <- delta_micro_meta_pheno %>% 
  mutate(microbes = ifelse(grepl("GUT_", microbes),
                           paste0(microbiota, ":", sub("^[^.]*\\.", "", microbes)),
                           microbes))


delta_micro_meta_pheno_plot_input <- delta_micro_meta_pheno_plot_input %>% 
  mutate(microbes = gsub("delta_","",microbes),
         metabolites = gsub("delta_","",metabolites),
         phenotype = gsub("delta_","",phenotype),)

delta_micro_meta_pheno_plot_input$phenotype[which(delta_micro_meta_pheno_plot_input$phenotype =="MMSE_totalscore")] <- "MMSE"
delta_micro_meta_pheno_plot_input$phenotype[which(delta_micro_meta_pheno_plot_input$phenotype =="MoCAtotal_score")] <- "MoCA"

delta_micro_meta_pheno_plot_input$phenotype[which(delta_micro_meta_pheno_plot_input$phenotype =="sbp")] <- "SBP"
delta_micro_meta_pheno_plot_input$phenotype[which(delta_micro_meta_pheno_plot_input$phenotype =="dbp")] <- "DBP"


library(ggsankey)
sankey_data <- delta_micro_meta_pheno_plot_input %>% 
  mutate(med_prop = (estimate_micro_meta * estimate_meta_pheno)/ estimate_micro_pheno) %>% 
  dplyr::select(c(microbes,metabolites,phenotype,med_prop))%>%
  make_long(microbes,metabolites,phenotype)%>%
  mutate(node=factor(node,
                     levels = c(unique(delta_micro_meta_pheno_plot_input$microbes),
                                unique(delta_micro_meta_pheno_plot_input$metabolites),
                                c("MMSE","MoCA","WH","BMI","DBP","SBP")) ))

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
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/delta_association_output/sankey_delta_micro_meta_pheno.pdf",
       w=5,
       h=5)

##mediation 
micro_meta_mediation


delta_micro_meta_pheno_plot_input %>% filter(microbes == "MEG_3595")


#-----------{12.4 GM network}----------






#-----------{13 GM - cognition}----------
##-----------{13.1 GM - incident cognitive impairment}----------
rm(list=ls())

#比较 CN - MCI; CN- D 以及 MCI-D三组人前后的菌群差异
library(tidyverse)

cognitive_track <- openxlsx::read.xlsx("E:/study/fdu/project/gutmicrobiota/data/demongraphic/cognition_track_check.xlsx",sheet = 1)
CN_MCI <- cognitive_track %>% filter(cognition == "0",cognition_1819 == "MCI")

CN_D <- cognitive_track %>% filter(cognition == "0",cognition_1819 == "D")

MCI_D <- cognitive_track %>% filter(cognition == "1",cognition_1819 == "D")

CN_MCI_newid <- sprintf("MR%05d", CN_MCI$ID )
CN_D_newid <- sprintf("MR%05d", CN_D$ID )
MCI_D_newid <- sprintf("MR%05d", MCI_D$ID )

###-------{13.1.1 single fearures difference_paired wilcox test}-------
library(tidyverse)
load("E:/study/fdu/project/gutmicrobiota/total_code/01difference/001difference_final_GM_alpha_beta_total0422.Rdata")

####----------{13.1.2 bac_species}-------------

perform_group_analysis <- function(group_name, group_ids, output_suffix = NULL) {
  ##group_name
  ##group_ids

  bac_species <- bac_species %>% column_to_rownames(var="ID") %>% t() %>% 
    as.data.frame() %>% rownames_to_column(var = "samples") %>% 
    left_join(.,total_reflection[,c(2,3,4)],by=c("samples"="final_MRID")) %>% 
    dplyr::select(c(1,691,692,2:690)) %>% 
    filter(samples %in% final_pairedid)
  
  bac_species <- bac_species %>% dplyr::filter(pureID %in% group_ids )

removeColsAllNa  <- function(x){x[, apply(x, 2, function(y) any(!is.na(y)))]}
#removeColsFewNonZero <- function(x) {x[, apply(x, 2, function(y) sum(y > 0.000001) >= 3)]}

bac_species[,c(4:ncol(bac_species))] <- removeColsAllNa(bac_species[,c(4:ncol(bac_species))])

# 检查每个样本 ID 对应的时间点数量
missing_timepoints <- bac_species%>%
  group_by(pureID) %>%
  summarise(timepoint_count = n_distinct(timepoint)) %>%
  filter(timepoint_count != 2)  # 筛选时间点数不为 2 的样本

print(missing_timepoints) # 0

# 定义函数进行 Paired Wilcoxon Test
perform_paired_wilcox <- function(data, id_col, group_col, pair_col, vars_to_test) {
  results <- data.frame(Variable = character(), P_Value = numeric())  # 初始化空数据框
  
  for (var in vars_to_test) {
    # 提取对应变量的数据并重整
    test_data <- data %>%
      dplyr::select(c(id_col, group_col, pair_col, all_of(var)))
    
    
    # 进行 Wilcoxon 检验
    wilcox_res <- wilcox.test(
      test_data[which(test_data$"timepoint" == "baseline"),var],
      test_data[which(test_data$"timepoint" == "followup"),var],
      paired = TRUE)
    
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
      # 添加 na.rm = TRUE 处理 NA 值
      cutoff <- median(c(paired_data[[baseline_var]], paired_data[[followup_var]]), 
                       na.rm = TRUE)
      paired_data <- paired_data %>%
        mutate(
          !!baseline_var := ifelse(.data[[baseline_var]] > cutoff, 1, 0),
          !!followup_var := ifelse(.data[[followup_var]] > cutoff, 1, 0)
        )
    }
    
    # 生成配对列联表
    # 添加安全检查：确保 baseline_vec 和 followup_vec 是向量
    baseline_vec <- paired_data[[baseline_var]]
    followup_vec <- paired_data[[followup_var]]
    
    # 移除 NA 值（如果有）
    non_na_idx <- !is.na(baseline_vec) & !is.na(followup_vec)
    baseline_vec <- baseline_vec[non_na_idx]
    followup_vec <- followup_vec[non_na_idx]
    
    # 如果数据为空，跳过这个变量
    if (length(baseline_vec) == 0) {
      warning(paste("变量", var, "在移除NA后没有数据，跳过"))
      next
    }
    
    # 使用 factor 强制 0 和 1 两个水平，确保 table() 返回 2x2 矩阵
    baseline_vec <- factor(baseline_vec, levels = c(0, 1))
    followup_vec <- factor(followup_vec, levels = c(0, 1))
    
    # 生成表格
    tbl <- table(baseline_vec, followup_vec)
    
    # 确保表格是 2x2 矩阵
    if (!all(dim(tbl) == c(2, 2))) {
      warning(paste("变量", var, "的列联表不是2x2矩阵，跳过"))
      next
    }
    
    rownames(tbl) <- c("baseline_negative", "baseline_positive")
    colnames(tbl) <- c("followup_negative", "followup_positive")
    
    # 计算 b_and_C
    b_and_C <- tbl[1, 2] + tbl[2, 1]
    
    # 检查 b_and_C 是否为 NA
    if (is.na(b_and_C)) {
      warning(paste("变量", var, "的b_and_C为NA，设置为0"))
      b_and_C <- 0
    }
    
    # 自动选择检验方法
    # 添加对 b_and_C 是否为 NA 的检查
    if (is.na(b_and_C)) {
      p_value <- NA
      method <- "无法计算(b_and_C为NA)"
    } else if (b_and_C >= 40) {
      test_res <- mcnemar.test(x = tbl, correct = FALSE)
      p_value <- test_res$p.value
      method <- "mcnemar.test"
    } else if (b_and_C >= 20) {
      test_res <- mcnemar.test(x = tbl, correct = TRUE)
      p_value <- test_res$p.value
      method <- "mcnemar.test(correct)"
    } else if (b_and_C < 20) {
      test_res <- mcnemar.exact(x = tbl, conf.level = .95)
      p_value <- test_res$p.value
      method <- "mcnemar.exact"
    } else {
      # 理论上不会到达这里，但为了安全
      p_value <- NA
      method <- "无法计算"
    }
    
    # 存储结果
    results <- rbind(results, data.frame(
      Variable = var,
      Method = method,
      P_Value = p_value,
      stringsAsFactors = FALSE
    ))
  }
  
  return(results)
}

bac_taxa_categorical_diff <- perform_paired_categorical_test(bac_species, id_col = "pureID", 
                                                             group_col = "timepoint", 
                                                             vars_to_test = colnames(bac_species)[4:ncol(bac_species)],
                                                             binarize_method = "presence")

bac_taxa_categorical_diff$fdr <- p.adjust(bac_taxa_categorical_diff$P_Value ,method = "fdr")
bac_taxa_categorical_diff <- bac_taxa_categorical_diff %>% 
  mutate(sig = ifelse(fdr < 0.05,1,0))
table(bac_taxa_categorical_diff$sig)

bac_taxa_diff <- perform_paired_wilcox(bac_species, id_col = "pureID", 
                                       group_col = "timepoint", 
                                       pair_col = "samples", 
                                       vars_to_test = colnames(bac_species)[4:ncol(bac_species)])

bac_taxa_diff$fdr <- p.adjust(bac_taxa_diff$P_Value ,method = "fdr")
bac_taxa_diff <- bac_taxa_diff %>% 
  mutate(sig = ifelse(fdr < 0.05,1,0))
table(bac_taxa_diff$sig)
#  0   1 
#498 163 

####----------{01.02.02 Euk_species}-------------
Euk_species <- Euk_species %>% 
  column_to_rownames(var="ID") %>% t() %>% 
  as.data.frame() %>% rownames_to_column(var = "samples") %>% 
  left_join(.,total_reflection[,c(2,3,4)],by=c("samples"="final_MRID")) %>% 
  dplyr::select(c(1,401,400,2:399)) %>% 
  filter(samples %in% final_pairedid)

Euk_species <- Euk_species %>% dplyr::filter(pureID %in% group_ids)

Euk_species [,c(4:ncol(Euk_species))] <- removeColsAllNa(Euk_species[,c(4:ncol(Euk_species))])

missing_timepoints <- Euk_species %>%
  group_by(pureID) %>%
  summarise(timepoint_count = n_distinct(timepoint)) %>%
  filter(timepoint_count != 2)  # 筛选时间点数不为 2 的样本

print(missing_timepoints) # 0

Euk_species <- Euk_species %>% 
  filter(!pureID  %in% missing_timepoints$pureID)


Euk_taxa_categorical_diff <- perform_paired_categorical_test(Euk_species, id_col = "pureID", 
                                                             group_col = "timepoint", 
                                                             vars_to_test = colnames(Euk_species)[4:ncol(Euk_species)],
                                                             binarize_method = "presence")

Euk_taxa_categorical_diff$fdr <- p.adjust(Euk_taxa_categorical_diff$P_Value ,method = "fdr")
Euk_taxa_categorical_diff <- Euk_taxa_categorical_diff %>% 
  mutate(sig = ifelse(fdr < 0.05,1,0))
table(Euk_taxa_categorical_diff$sig)


Euk_taxa_diff <- perform_paired_wilcox(Euk_species, id_col = "pureID", 
                                       group_col = "timepoint", 
                                       pair_col = "samples", 
                                       vars_to_test = colnames(Euk_species)[4:ncol(Euk_species)])

Euk_taxa_diff$fdr <- p.adjust(Euk_taxa_diff$P_Value ,method = "fdr")
Euk_taxa_diff <- Euk_taxa_diff %>% 
  mutate(sig = ifelse(fdr < 0.05,1,0))
table(Euk_taxa_diff$sig)


####----------{01.02.03 virus_species}-------------
virus <- virus %>% 
  column_to_rownames(var="ID") %>% t() %>% 
  as.data.frame() %>% rownames_to_column(var = "samples") %>%
  left_join(.,total_reflection[,c(2,3,4)],by=c("samples"="final_MRID"))
virus <- virus[,c(1,ncol(virus),ncol(virus)-1,2:(ncol(virus)-2))] %>% 
  filter(samples %in% final_pairedid)

virus <- virus %>% dplyr::filter(pureID %in% group_ids)

virus[,c(4:ncol(virus))] <- removeColsAllNa(virus[,c(4:ncol(virus))])

missing_timepoints <- virus %>%
  group_by(pureID) %>%
  summarise(timepoint_count = n_distinct(timepoint)) %>%
  filter(timepoint_count != 2)  # 筛选时间点数不为 2 的样本

print(missing_timepoints) # 0

virus <- virus %>% 
  filter(!pureID  %in% missing_timepoints$pureID)


virus_taxa_categorical_diff <- perform_paired_categorical_test(virus, id_col = "pureID", 
                                                               group_col = "timepoint", 
                                                               vars_to_test = colnames(virus)[4:ncol(virus)],
                                                               binarize_method = "presence")

virus_taxa_categorical_diff$fdr <- p.adjust(virus_taxa_categorical_diff$P_Value ,method = "fdr")
virus_taxa_categorical_diff <- virus_taxa_categorical_diff %>% 
  mutate(sig = ifelse(fdr < 0.05,1,0))
table(virus_taxa_categorical_diff$sig)



virus_taxa_diff <- perform_paired_wilcox(virus, id_col = "pureID", 
                                         group_col = "timepoint", 
                                         pair_col = "samples", 
                                         vars_to_test = colnames(virus)[4:ncol(virus)])

virus_taxa_diff$fdr <- p.adjust(virus_taxa_diff$P_Value ,method = "fdr")
virus_taxa_diff <- virus_taxa_diff %>% 
  mutate(sig = ifelse(fdr < 0.05,1,0))
table(virus_taxa_diff$sig)


####----------{01.02.04 bac_function}-------------
bac_func_hmm <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/00normalized_data/bac_hmm.csv",check.names = F)

row.names(bac_func_hmm) <- bac_func_hmm[,1] 
bac_func_hmm <- bac_func_hmm[,-1] 
bac_func_hmm <- t(bac_func_hmm)
bac_func_hmm <- bac_func_hmm %>% 
  as.data.frame() %>% 
  rownames_to_column(var="final_MRID")

bac_func_hmm <- left_join(bac_func_hmm,total_reflection[,c(2,3,4)],by=c("final_MRID"="final_MRID"))
bac_func_hmm <- bac_func_hmm[,c(1,318,317,2:316)] %>% 
  filter(final_MRID %in% final_pairedid)

bac_func_hmm <- bac_func_hmm %>% dplyr::filter(pureID %in% group_ids)

bac_func_hmm[,c(4:ncol(bac_func_hmm))] <- removeColsAllNa(bac_func_hmm[,c(4:ncol(bac_func_hmm))])
#bac_func_hmm[,c(4:ncol(bac_func_hmm))] <- removeColsFewNonZero(bac_func_hmm[,c(4:ncol(bac_func_hmm))])

removeZeroColumns <- function(data) {
  # 检查输入是否为数据框
  if (!is.data.frame(data)) {
    stop("Input must be a data frame.")
  }
  
  # 计算每列是否全为0
  non_zero_cols <- colSums(data != 0, na.rm = TRUE) > 0
  
  # 过滤掉全为0的列
  filtered_data <- data[, non_zero_cols, drop = FALSE]
  
  return(filtered_data)
}
bac_func_hmm[,c(4:ncol(bac_func_hmm))] <- removeZeroColumns(bac_func_hmm[,c(4:ncol(bac_func_hmm))])


missing_timepoints <- bac_func_hmm %>%
  group_by(pureID) %>%
  summarise(timepoint_count = n_distinct(timepoint)) %>%
  filter(timepoint_count != 2)  # 筛选时间点数不为 2 的样本

print(missing_timepoints) # 0

#bac_func_hmm <- bac_func_hmm %>% 
#  filter(!pureID  %in% missing_timepoints$pureID)

bac_func_hmm_categorical_diff <- perform_paired_categorical_test(bac_func_hmm, id_col = "pureID", 
                                                                 group_col = "timepoint", 
                                                                 vars_to_test = colnames(bac_func_hmm)[4:ncol(bac_func_hmm)],
                                                                 binarize_method = "presence")

bac_func_hmm_categorical_diff$fdr <- p.adjust(bac_func_hmm_categorical_diff$P_Value ,method = "fdr")
bac_func_hmm_categorical_diff <- bac_func_hmm_categorical_diff %>% 
  mutate(sig = ifelse(fdr < 0.05,1,0))
table(bac_func_hmm_categorical_diff$sig)



bac_func_hmm_diff <- perform_paired_wilcox(bac_func_hmm, id_col = "pureID", 
                                           group_col = "timepoint", 
                                           pair_col = "final_MRID", 
                                           vars_to_test = colnames(bac_func_hmm)[4:ncol(bac_func_hmm)])

bac_func_hmm_diff $fdr <- p.adjust(bac_func_hmm_diff $P_Value ,method = "fdr")

bac_func_hmm_diff<- bac_func_hmm_diff %>% 
  mutate(sig = ifelse(fdr < 0.05,1,0))
table(bac_func_hmm_diff$sig)


#dbcan2
bac_func_dbcan2 <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/00normalized_data/bac_dbcan2.csv",check.names = F)
row.names(bac_func_dbcan2) <- bac_func_dbcan2[,1] 
bac_func_dbcan2<- bac_func_dbcan2[,-1] 
bac_func_dbcan2 <- t(bac_func_dbcan2)
bac_func_dbcan2 <- bac_func_dbcan2 %>% 
  as.data.frame() %>% 
  rownames_to_column(var="final_MRID")

bac_func_dbcan2 <- left_join(bac_func_dbcan2,total_reflection[,c(2,3,4)],by=c("final_MRID"="final_MRID"))
bac_func_dbcan2 <- bac_func_dbcan2[,c(1,172,171,2:170)]
bac_func_dbcan2 <- bac_func_dbcan2 %>% filter(final_MRID %in% final_pairedid)


bac_func_dbcan2 <- bac_func_dbcan2 %>% dplyr::filter(pureID %in% group_ids)

bac_func_dbcan2[,c(4:ncol(bac_func_dbcan2))] <- removeColsAllNa(bac_func_dbcan2[,c(4:ncol(bac_func_dbcan2))])
bac_func_dbcan2[,c(4:ncol(bac_func_dbcan2))] <- removeZeroColumns(bac_func_dbcan2[,c(4:ncol(bac_func_dbcan2))])


missing_timepoints <- bac_func_dbcan2 %>%
  group_by(pureID) %>%
  summarise(timepoint_count = n_distinct(timepoint)) %>%
  filter(timepoint_count != 2)  # 筛选时间点数不为 2 的样本

print(missing_timepoints) # 0

#bac_func_hmm <- bac_func_hmm %>% 
#  filter(!pureID  %in% missing_timepoints$pureID)

bac_func_dbcan2_categorical_diff <- perform_paired_categorical_test(bac_func_dbcan2, id_col = "pureID", 
                                                                    group_col = "timepoint", 
                                                                    vars_to_test = colnames(bac_func_dbcan2)[4:ncol(bac_func_dbcan2)],
                                                                    binarize_method = "presence")

bac_func_dbcan2_categorical_diff$fdr <- p.adjust(bac_func_dbcan2_categorical_diff$P_Value ,method = "fdr")
bac_func_dbcan2_categorical_diff <- bac_func_dbcan2_categorical_diff %>% 
  mutate(sig = ifelse(fdr < 0.05,1,0))
table(bac_func_dbcan2_categorical_diff$sig)


bac_func_dbcan2_diff <- perform_paired_wilcox(bac_func_dbcan2, id_col = "pureID", 
                                              group_col = "timepoint", 
                                              pair_col = "final_MRID", 
                                              vars_to_test = colnames(bac_func_dbcan2)[4:ncol(bac_func_dbcan2)])

bac_func_dbcan2_diff $fdr <- p.adjust(bac_func_dbcan2_diff $P_Value ,method = "fdr")

bac_func_dbcan2_diff<- bac_func_dbcan2_diff %>% 
  mutate(sig = ifelse(fdr < 0.05,1,0))
table(bac_func_dbcan2_diff$sig) 



#merops
bac_func_merops <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/00normalized_data/bac_merops.csv",check.names = F)
row.names(bac_func_merops) <- bac_func_merops[,1] 
bac_func_merops <- bac_func_merops[,-1] 
bac_func_merops <- t(bac_func_merops)
bac_func_merops <- bac_func_merops %>% 
  as.data.frame() %>% 
  rownames_to_column(var="final_MRID")


bac_func_merops <- left_join(bac_func_merops,total_reflection[,c(2,3,4)],by=c("final_MRID"="final_MRID"))
bac_func_merops <- bac_func_merops[,c(1,193,192,2:191)]
bac_func_merops <- bac_func_merops %>% filter(final_MRID %in% final_pairedid)

bac_func_merops <- bac_func_merops %>% dplyr::filter(pureID %in% group_ids)

bac_func_merops[,c(4:ncol(bac_func_merops))] <- removeColsAllNa(bac_func_merops[,c(4:ncol(bac_func_merops))])
bac_func_merops[,c(4:ncol(bac_func_merops))] <- removeZeroColumns(bac_func_merops[,c(4:ncol(bac_func_merops))])


missing_timepoints <- bac_func_merops %>%
  group_by(pureID) %>%
  summarise(timepoint_count = n_distinct(timepoint)) %>%
  filter(timepoint_count != 2)  # 筛选时间点数不为 2 的样本

print(missing_timepoints) # 0

#bac_func_hmm <- bac_func_hmm %>% 
#  filter(!pureID  %in% missing_timepoints$pureID)

bac_func_merops_categorical_diff <- perform_paired_categorical_test(bac_func_merops, id_col = "pureID", 
                                                                    group_col = "timepoint", 
                                                                    vars_to_test = colnames(bac_func_merops)[4:ncol(bac_func_merops)],
                                                                    binarize_method = "presence")

bac_func_merops_categorical_diff$fdr <- p.adjust(bac_func_merops_categorical_diff$P_Value ,method = "fdr")
bac_func_merops_categorical_diff <- bac_func_merops_categorical_diff %>% 
  mutate(sig = ifelse(fdr < 0.05,1,0))
table(bac_func_merops_categorical_diff$sig)


bac_func_merops_diff <- perform_paired_wilcox(bac_func_merops, id_col = "pureID", 
                                              group_col = "timepoint", 
                                              pair_col = "final_MRID", 
                                              vars_to_test = colnames(bac_func_merops)[4:ncol(bac_func_merops)])

bac_func_merops_diff $fdr <- p.adjust(bac_func_merops_diff $P_Value ,method = "fdr")

bac_func_merops_diff<- bac_func_merops_diff %>% 
  mutate(sig = ifelse(fdr < 0.05,1,0))
table(bac_func_merops_diff$sig)


####----------{01.02.05 Euk_function}-------------
Euk_KEGG <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/00normalized_data/euk_ko.csv",check.names = F)
KEGG_defination <- Euk_KEGG[,c(1,2)] %>% 
  distinct()

Euk_KEGG <- Euk_KEGG[,c(1,3:ncol(Euk_KEGG))]
Euk_KEGG <- Euk_KEGG %>% t() %>% as.data.frame()
Euk_KEGG <- Euk_KEGG %>% rownames_to_column(var="ID")
names(Euk_KEGG) <- Euk_KEGG[1,]
Euk_KEGG <- Euk_KEGG[-1,]
Euk_KO <- left_join(Euk_KEGG,total_reflection[,c(2,3,4)],
                    by=c("KO"="final_MRID"))
Euk_KO <- Euk_KO[,c(1,3712:3713,2:3711)]

names(Euk_KO)[1] <- "final_MRID"
Euk_KO <- Euk_KO %>% filter(final_MRID %in% final_pairedid)

Euk_KO <- Euk_KO %>% dplyr::filter(pureID %in% group_ids)

Euk_KO[,c(4:ncol(Euk_KO))] <- removeColsAllNa(Euk_KO[,c(4:ncol(Euk_KO))])
Euk_KO[,c(4:ncol(Euk_KO))] <- removeZeroColumns(Euk_KO[,c(4:ncol(Euk_KO))])


missing_timepoints <- Euk_KO %>%
  group_by(pureID) %>%
  summarise(timepoint_count = n_distinct(timepoint)) %>%
  filter(timepoint_count != 2)  # 筛选时间点数不为 2 的样本

print(missing_timepoints) # 0

Euk_KO <- Euk_KO %>% 
  filter(!pureID  %in% missing_timepoints$pureID)
Euk_KO[,c(4:ncol(Euk_KO))] <- apply(Euk_KO[,c(4:ncol(Euk_KO))],2,as.numeric)

Euk_KO_categorical_diff <- perform_paired_categorical_test(Euk_KO, id_col = "pureID", 
                                                           group_col = "timepoint", 
                                                           vars_to_test = colnames(Euk_KO)[4:ncol(Euk_KO)],
                                                           binarize_method = "presence")

Euk_KO_categorical_diff$fdr <- p.adjust(Euk_KO_categorical_diff$P_Value ,method = "fdr")
Euk_KO_categorical_diff <- Euk_KO_categorical_diff %>% 
  mutate(sig = ifelse(fdr < 0.05,1,0))
table(Euk_KO_categorical_diff$sig)


Euk_KO_diff <- perform_paired_wilcox(Euk_KO, id_col = "pureID", 
                                     group_col = "timepoint", 
                                     pair_col = "final_MRID", 
                                     vars_to_test = colnames(Euk_KO)[4:ncol(Euk_KO)])

Euk_KO_diff$fdr <- p.adjust(Euk_KO_diff$P_Value ,method = "fdr")

Euk_KO_diff <- Euk_KO_diff %>% 
  mutate(sig = ifelse(fdr < 0.05,1,0))
table(Euk_KO_diff$sig)


####----------{01.02.06 virus_KO}-------------
virus_KO <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/00normalized_data/virus_ko.csv",check.names = F)
virus_KO[is.na(virus_KO)] <- 0

virus_KO <- virus_KO %>% column_to_rownames(var="ID") %>% 
  t() %>% as.data.frame() %>% 
  rownames_to_column(var="ID") %>% as.data.frame()

virus_KO <- left_join(virus_KO,total_reflection[,c(2,3,4)],by=c("ID"="final_MRID"))
virus_KO <- virus_KO[,c(1,441,442,2:440)]
names(virus_KO)[1] <- "final_MRID"
virus_KO <- virus_KO %>% filter(final_MRID %in% final_pairedid)

virus_KO <- virus_KO %>% dplyr::filter(pureID %in% group_ids)

virus_KO[,c(4:ncol(virus_KO))] <- removeColsAllNa(virus_KO[,c(4:ncol(virus_KO))])
virus_KO[,c(4:ncol(virus_KO))] <- removeZeroColumns(virus_KO[,c(4:ncol(virus_KO))])


missing_timepoints <- virus_KO %>%
  group_by(pureID) %>%
  summarise(timepoint_count = n_distinct(timepoint)) %>%
  filter(timepoint_count != 2)  # 筛选时间点数不为 2 的样本

print(missing_timepoints) # 0

virus_KO <- virus_KO %>% 
  filter(!pureID  %in% missing_timepoints$pureID)


virus_KO_categorical_diff <- perform_paired_categorical_test(virus_KO, id_col = "pureID", 
                                                             group_col = "timepoint", 
                                                             vars_to_test = colnames(virus_KO)[4:ncol(virus_KO)],
                                                             binarize_method = "presence")

virus_KO_categorical_diff$fdr <- p.adjust(virus_KO_categorical_diff$P_Value ,method = "fdr")
virus_KO_categorical_diff <- virus_KO_categorical_diff %>% 
  mutate(sig = ifelse(fdr < 0.05,1,0))
table(virus_KO_categorical_diff$sig)


virus_KO_diff <- perform_paired_wilcox(virus_KO, id_col = "pureID", 
                                       group_col = "timepoint", 
                                       pair_col = "final_MRID", 
                                       vars_to_test = colnames(virus_KO)[4:ncol(virus_KO)])

virus_KO_diff $fdr <- p.adjust(virus_KO_diff $P_Value ,method = "fdr")

virus_KO_diff <- virus_KO_diff  %>% 
  mutate(sig = ifelse(fdr < 0.05,1,0))
table(virus_KO_diff$sig)


####----------{01.02.07 ARGs paired samples}-------------
ARGs_mergas_RPKG <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/00normalized_data/mergares_RPKG.csv",check.names = F)
ARGs_mergas_RPKG[is.na(ARGs_mergas_RPKG)] <- 0
ARGs_mergas_RPKG <- ARGs_mergas_RPKG[,-c(2:5)]
row.names(ARGs_mergas_RPKG) <- ARGs_mergas_RPKG[,1]
ARGs_mergas_RPKG <- ARGs_mergas_RPKG[,-1]
ARGs_mergas_RPKG <- t(ARGs_mergas_RPKG)
ARGs_mergas_RPKG <- ARGs_mergas_RPKG %>% 
  as.data.frame() %>% 
  rownames_to_column(var="ID")


ARGs_mergas_RPKG <- left_join(ARGs_mergas_RPKG,total_reflection[,c(2,3,4)],by=c("ID"="final_MRID"))
ARGs_mergas_RPKG <- ARGs_mergas_RPKG[,c(1,3670,3671,2:3669)]

ARGs_mergas_RPKG <- ARGs_mergas_RPKG %>% 
  filter(!is.na(pureID) )
names(ARGs_mergas_RPKG)[1] <- "final_MRID"
row.names(ARGs_mergas_RPKG) <- ARGs_mergas_RPKG$final_MRID
ARGs_mergas_RPKG <- ARGs_mergas_RPKG %>% filter(final_MRID %in% final_pairedid)

ARGs_mergas_RPKG <- ARGs_mergas_RPKG  %>% dplyr::filter(pureID %in% group_ids)

ARGs_mergas_RPKG[,c(4:ncol(ARGs_mergas_RPKG))] <- removeColsAllNa(ARGs_mergas_RPKG[,c(4:ncol(ARGs_mergas_RPKG))])
ARGs_mergas_RPKG[,c(4:ncol(ARGs_mergas_RPKG))] <- removeZeroColumns(ARGs_mergas_RPKG[,c(4:ncol(ARGs_mergas_RPKG))])


missing_timepoints <- ARGs_mergas_RPKG %>%
  group_by(pureID) %>%
  summarise(timepoint_count = n_distinct(timepoint)) %>%
  filter(timepoint_count != 2)  # 筛选时间点数不为 2 的样本

print(missing_timepoints) # 0

ARGs_mergas_RPKG<- ARGs_mergas_RPKG %>% 
  filter(!pureID  %in% missing_timepoints$pureID)


ARGs_mergas_RPKG_categorical_diff <- perform_paired_categorical_test(ARGs_mergas_RPKG, id_col = "pureID", 
                                                                     group_col = "timepoint", 
                                                                     vars_to_test = colnames(ARGs_mergas_RPKG)[4:ncol(ARGs_mergas_RPKG)],
                                                                     binarize_method = "presence")

ARGs_mergas_RPKG_categorical_diff$fdr <- p.adjust(ARGs_mergas_RPKG_categorical_diff$P_Value ,method = "fdr")
ARGs_mergas_RPKG_categorical_diff <- ARGs_mergas_RPKG_categorical_diff %>% 
  mutate(sig = ifelse(fdr < 0.05,1,0))
table(ARGs_mergas_RPKG_categorical_diff$sig)


ARGs_mergas_RPKG_diff <- perform_paired_wilcox(ARGs_mergas_RPKG, id_col = "pureID", 
                                               group_col = "timepoint", 
                                               pair_col = "final_MRID", 
                                               vars_to_test = colnames(ARGs_mergas_RPKG)[4:ncol(ARGs_mergas_RPKG)])

ARGs_mergas_RPKG_diff$fdr <- p.adjust(ARGs_mergas_RPKG_diff$P_Value ,method = "fdr")

ARGs_mergas_RPKG_diff <- ARGs_mergas_RPKG_diff  %>% 
  mutate(sig = ifelse(fdr < 0.05,1,0))
table(ARGs_mergas_RPKG_diff$sig)



openxlsx::write.xlsx(x=list("bac_taxa_diff"=bac_taxa_diff,
                            "Euk_taxa_diff"=Euk_taxa_diff,
                            "virus_taxa_diff"=virus_taxa_diff,
                            "bac_func_hmm_diff"=bac_func_hmm_diff,
                            "bac_func_dbcan2_diff"=bac_func_dbcan2_diff,
                            "bac_func_merops_diff"=bac_func_merops_diff,
                            "Euk_KO_diff"=Euk_KO_diff,
                            "virus_KO_diff"=virus_KO_diff,
                            "ARGs_mergas_RPKG_diff"=ARGs_mergas_RPKG_diff),
                     file = paste0("E:/study/fdu/project/gutmicrobiota/total_code/new_incidence/",group_name,"_single_feature_diff.xlsx") )

}


perform_group_analysis(group_name = "CN_MCI", group_ids = CN_MCI_newid) 
perform_group_analysis(group_name = "CN_D", group_ids = CN_D_newid) 
perform_group_analysis(group_name = "MCI_D", group_ids = MCI_D_newid) 

save.image(file="E:/study/fdu/project/gutmicrobiota/total_code/new_incidence/CN_MCI_D_single_feature_diff.Rdata")








# 查看结果













##-----------{13.2 cox regression}----------
rm(list=ls())
library(tidyverse)

cognitive_track <- openxlsx::read.xlsx("E:/study/fdu/project/gutmicrobiota/data/demongraphic/cognition_track_check.xlsx",sheet = 1)
#outcome_for_cox <-  cognitive_track %>% filter( (cognition == "0" | is.na(cognition) ) &
#                                                (cognition == "0" | cognition_1819 == "N") &
#                                                  ( cognition_2020 == "MCI" | cognition_2020 == "D" | 
#                                                   cognition_2022 == "MCI" | cognition_2022 == "D" ) |
#                                                ( cognition != "1" & cognition != "2" &
#                                                  cognition_1819 != "MCI" & cognition_1819 != "D" & 
#                                                  cognition_2020 != "MCI" & cognition_2020 != "D" & 
#                                                  cognition_2022 != "MCI" & cognition_2022 != "D"  ))

outcome_for_cox <-  cognitive_track %>% filter( (cognition == "0" | 
                                                   is.na(cognition) ) &
                                                  ( !is.na(cog22) )) %>% 
  dplyr::select(c("ID","cognition","cog22"))
                                                 


time_interval_for_cox <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/cox_reg/time_interval_for_cox.csv")


outcome_for_cox$MRID <- sprintf("MR%05d", outcome_for_cox$ID )


outcome_time_for_cox <- left_join(time_interval_for_cox[,c(1,6:10)],
                                  outcome_for_cox)

outcome_time_for_cox <- outcome_time_for_cox %>% 
  filter( cognition == "0" |  cognition_1819 == "N" )


outcome_time_for_cox <- outcome_time_for_cox %>% 
  mutate(cognition = ifelse( is.na(cognition) & cognition_1819 == "N" ,"0" ,cognition),
         cognition_1819 = ifelse( is.na(cognition_1819) & cognition =="0" , "N", cognition_1819),
         cognition_2020 = ifelse( is.na(cognition_2020) & cognition_1819 == "N","N",cognition_2020  ) )

outcome_time_for_cox <- outcome_time_for_cox %>% 
  mutate(time = ifelse( cognition_1819 == "MCI" | cognition_1819 == "D",base_fo_diff,
                        ifelse( cognition_2020 == "MCI" | cognition_2020 == "D", base_20_diff,
                                ifelse( cognition_2022 == "MCI" | cognition_2022 == "D", base_22_diff, 
                                        base_22_diff) )),
         status = ifelse( cognition_1819 != "MCI" & cognition_1819 != "D" & 
                            cognition_2020 != "MCI" & cognition_2020 != "D" &
                              cognition_2022 != "MCI" & cognition_2022 != "D","0","1"))

landmark_outcome <- outcome_time_for_cox %>% 
  filter(cognition == "0" & cognition_1819 == "N")

table(landmark_outcome$status)

outcome_time_for_cox <- outcome_time_for_cox[,c(1,11,12)]
table(outcome_time_for_cox$status)




openxlsx::write.xlsx(x=list("outcome_time_for_cox"=outcome_time_for_cox,
                            "outcome_time_for_cox_time"=outcome_time_for_cox[,c(1,11,12)]),
                     file = "E:/study/fdu/project/gutmicrobiota/total_code/cox_reg/outcome_time_for_cox.xlsx")



##plot cox
rm(list=ls())
library(tidyverse)

baseline_cox <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/cox_reg/results/base_coxreg.csv") %>% 
  #filter(`p.adj` < 0.05) %>% 
  filter(input_source != "modules") %>% 
  mutate(
    HR = exp(estimate),
    HR.conf.low = exp(conf.low),
    HR.conf.high = exp(conf.high),
    neg_logfdr = -log10(p.adj)
  )

baseline_cox_sig <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/cox_reg/results/base_coxreg.csv") %>% 
  filter(`p.adj` < 0.05)
  
baseline_cox[,c("microbes","HR","neg_logfdr")]


library(ggplot2)
library(ggrepel)
library(dplyr)

# 1. 准备数据并筛选显著性前10的微生物
df_volcano <- baseline_cox %>%
  # 标记分类
  mutate(
    group = case_when(
      HR > 1 & neg_logfdr > 1.301 ~ "Significant Risk",
      HR < 1 & neg_logfdr > 1.301 ~ "Significant Protective",
      TRUE ~ "Not Significant"
    )
  ) %>%
  # 按 neg_logfdr 从大到小排序
  arrange(desc(neg_logfdr)) %>%
  # 创建标注列：只保留前 10 个的名字，其余为空字符串
  mutate(label = ifelse(row_number() <= 10, microbes, ""))




# 2. 绘制火山图
baseline_cox_plot <- ggplot(df_volcano, aes(x = HR, y = neg_logfdr)) +
  # 辅助线
  geom_hline(yintercept = 1.301, linetype = "dashed", color = "grey70") +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey70") +
  # 画点
  geom_point(aes(color = group), size = 3, alpha = 0.7) +
  # 标注前 10 个微生物
  geom_text_repel(
    aes(label = label),
    size = 3.5,
    box.padding = 0.5,
    point.padding = 0.3,
    segment.color = "grey50",
    force = 12, # 增加排斥力，防止标签重叠
    max.overlaps = Inf
  ) +
  # 颜色主题
  scale_color_manual(values = c(
    "Significant Risk" = "#d73027",      # 红色
    "Significant Protective" = "#4575b4", # 蓝色
    "Not Significant" = "#bdbdbd"         # 灰色
  )) +
  # 标签与主题
  labs(
    title = "",
    subtitle = "",
    x = "HR",
    y = "-log10(FDR)",
    color = "Significance"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "top",
    panel.grid.minor = element_blank()
  )

ggsave(plot = baseline_cox_plot,
       h=7,
       w=5,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/cox_reg/results/base_coxreg.pdf")



landmark_input <- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/cox_reg/results/landmark_coxreg.csv") %>% 
  mutate(
    HR = exp(estimate),
    HR.conf.low = exp(conf.low),
    HR.conf.high = exp(conf.high),
    neg_logfdr = -log10(p.adj)
  ) %>% 
  filter(`p.adj` < 0.05) %>% 
  filter(input_source!="modules")


library(ggplot2)
library(dplyr)
library(scales)

# 1. 数据预处理
plot_data <- landmark_input %>%
  mutate(microbes = reorder(microbes, HR)) %>%
  mutate(input_source = factor(input_source))

# 2. 绘图
# 1. 绘图逻辑
landmark_plot<- ggplot(plot_data, aes(x = HR, y = microbes, color = input_source)) +
  # 背景交替填充色
  geom_rect(aes(ymin = as.numeric(microbes) - 0.5, ymax = as.numeric(microbes) + 0.5, 
                xmin = -Inf, xmax = Inf, fill = as.numeric(microbes) %% 2 == 0), 
            alpha = 0.05, color = NA, show.legend = FALSE) +
  scale_fill_manual(values = c("TRUE" = "grey80", "FALSE" = "white")) +
  
  # 绘制置信区间横线
  geom_errorbarh(aes(xmin = HR.conf.low, xmax = HR.conf.high), height = 0.3, size = 0.8) +
  
  # --- 核心修改：设置固定大小的圆点，不再映射 p.value ---
  geom_point(size = 3) + 
  
  # 垂直参考线（HR = 1）
  geom_vline(xintercept = 1, linetype = "dashed", color = "black", size = 0.6) +
  
  # 横轴设置：Log10 尺度，正常数字显示
  scale_x_log10(
    limits = c(0.75, 1.3), 
    breaks = c(0.8, 0.9, 1.0, 1.1, 1.2, 1.3),
    labels = label_number(accuracy = 0.1) 
  ) +
  
  # 颜色方案
  scale_color_brewer(palette = "Set2") +
  
  # --- 核心修改：图例设置 ---
  # 因为移除了 size 映射，这里只需要设置 color 的图例
  guides(
    color = guide_legend(direction = "horizontal", title.position = "top", nrow = 1)
  ) +
  
  labs(
    title = "",
    subtitle = "",
    x = "HR",
    y = "",
    color = ""
  ) +
  
  theme_minimal() +
  theme(
    axis.text.y = element_text(size = 9, face = "bold"),
    axis.text.x = element_text(size = 10),
    panel.grid.minor = element_blank(),
    
    # 图例布局：保持在底部，单行显示（因为现在只有一个图例了）
    legend.position = "bottom",
    legend.box = "horizontal", 
    legend.title = element_text(face = "bold"),
    plot.title = element_text(size = 14, face = "bold")
  );landmark_plot

ggsave(plot = landmark_plot,
       h=6,
       w=8,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/cox_reg/results/landmark_plot.pdf")


beta_dist_cox_results<- read.csv("E:/study/fdu/project/gutmicrobiota/total_code/cox_reg/results/beta_dist_firth_cox_results_final.csv")

library(ggplot2)
library(dplyr)

plot_data <- beta_dist_cox_results %>%
  # 1. 计算 HR 及其置信区间
  mutate(
    HR = exp(estimate),
    HR.conf.low = exp(conf.low),
    HR.conf.high = exp(conf.high)
  ) %>%
  # 2. 过滤：排除掉那些 Std.Error 异常大或结果不显著的（为了绘图美观）
  # 你可以根据需要调整过滤条件，比如只画 p.value < 0.05 的
  filter(std.error < 10) %>% 
  # 3. 排序：按 HR 大小排序，方便观察
  mutate(microbes = reorder(microbes, HR)) %>% 
  filter(!is.na( p.adj))

# 4. 绘制森林图
total_dist_plot <- ggplot(plot_data, aes(x = HR, y = microbes)) +
  # 画出 HR 点
  geom_point(aes(color = p.adj < 0.05), size = 3) +
  # 画出置信区间横线
  geom_errorbarh(aes(xmin = HR.conf.low, xmax = HR.conf.high), height = 0.2) +
  # 画出参考线 HR = 1（无风险差异线）
  geom_vline(xintercept = 1, linetype = "dashed", color = "red") +
  # 使用对数坐标轴（HR 的标准展示方式）
  scale_x_log10() +
  # 颜色设置
  scale_color_manual(values = c("black", "darkorange")) +
  # 标签和主题
  labs(
    title = "Forest Plot of Microbial Delta-Distance on Cognitive Impairment",
    x = "HR",
    y = "Microbial Features",
    color = "FDR < 0.05"
  ) +
  theme_minimal() +
  theme(axis.text.y = element_text(size = 9))

ggsave(plot = total_dist_plot ,
       h=6,
       w=8,
       filename = "E:/study/fdu/project/gutmicrobiota/total_code/cox_reg/results/total_dist_plot.pdf")

### KM  for  Faecalibacterium prausnitzii_E
load("E:/study/fdu/project/gutmicrobiota/total_code/cox_reg/paired_sample_distance_all_abundance_sv.Rdata")
outcome_time_for_cox <- openxlsx::read.xlsx("E:/study/fdu/project/gutmicrobiota/total_code/cox_reg/outcome_time_for_cox.xlsx",sheet=1)

outcome_time_for_cox_need <- outcome_time_for_cox %>% 
  filter(cognition == "0" & cognition_1819 == "N") %>% 
  dplyr::select(c("MRID","time", "status"))

fpd_KM_input <- left_join(outcome_time_for_cox_need,
                 total_pair_labels_dist_abundance_sv[,c("pureID","dist_vsv_Faecalibacterium prausnitzii_E")],
                 by=c("MRID"="pureID"))


# 加载库
library(survival)
library(survminer)
library(dplyr)

# 1. 准备数据：重命名长列名并剔除 NA
df_plot <- fpd_KM_input %>%
  rename(target_dist = `dist_vsv_Faecalibacterium prausnitzii_E`) %>%
  filter(!is.na(target_dist))

df_plot$status <- as.numeric(df_plot$status)
df_plot$time <- as.numeric(df_plot$time)

# 2. 创建分组 (这里以中位数为准，你也可以根据生物学意义调整)
# 注意：如果 target_dist 大部分是 1，中位数分组可能会失效，
# 这种情况下建议使用 surv_cutpoint 寻找最佳截断值。
res.cut <- surv_cutpoint(df_plot, time = "time", event = "status",
                         variables = "target_dist")
df_plot$group <- surv_categorize(res.cut)$target_dist

# 3. 拟合生存曲线
fit <- survfit(Surv(time, status) ~ group, data = df_plot)

# 4. 绘制 Fancy KM 曲线
FPE_KM_plot <- ggsurvplot(
  fit,
  data = df_plot,
  conf.int = TRUE,          # 显示置信区间
  pval = TRUE,              # 显示 Log-rank 检验 P 值
  risk.table = TRUE,        # 显示风险表
  palette = c("#E41A1C", "#377EB8"), # 颜色设置
  title = "KM Curve for F. prausnitzii_E Stability",
  xlab = "Time (Months)",
  ylab = "Cognitive Impairment-Free Probability",
  legend.labs = c("High Instability", "Low Instability"), # 根据截断方向调整名称
  ggtheme = theme_minimal()
)

save.image(file="E:/study/fdu/project/gutmicrobiota/total_code/cox_reg/results/total_coxreg_part4.Rdata")













#-----------{14 prediction model}-------------
rm(list=ls())
library(tidyverse)

load("E:/study/fdu/project/gutmicrobiota/total_code/01difference/001difference_final_GM_alpha_beta_total0422.Rdata")
load("E:/study/fdu/project/gutmicrobiota/total_code/01difference/sv_brief.Rdata")
load("E:/study/fdu/project/gutmicrobiota/total_code/01difference/final_total_cova.Rdata")

modules <- openxlsx::read.xlsx("E:/study/fdu/project/gutmicrobiota/data/02network/bac_euk_net.xlsx",sheet = 1)
modules <- left_join(modules,total_reflection[,c(2:4)],by=c("ID"="final_MRID"))
modules <- modules[,c(1,25,26,2:24)]


bac_species <- bac_species %>% column_to_rownames(var = "ID") %>% t() %>% as.data.frame() %>% 
  rownames_to_column(var="ID")
Euk_species <- Euk_species %>% column_to_rownames(var = "ID") %>% t() %>% as.data.frame() %>% 
  rownames_to_column(var="ID")
virus <- virus %>% column_to_rownames(var = "ID") %>% t() %>% as.data.frame() %>% 
  rownames_to_column(var="ID")


final_cova <- left_join(total_cova,total_reflection[,c(2:4)],by=c("MRID"="pureID",
                                                                  "timepoint"="timepoint"))

final_cova <- final_cova [,c(66,1:65)]

taxa_cova <- left_join(bac_species,Euk_species,by=c("ID"="ID")) %>% 
  left_join(.,virus,by=c("ID"="ID"))

final_cova <- final_cova %>% filter(final_MRID %in% final_pairedid)  
  

MRID_need <- final_cova  %>%
  # 1. 筛选出具有两个时间点的个体
  group_by(MRID) %>%
  filter(n_distinct(timepoint) == 2) %>%
  
  # 2. 找出那些在baseline时间点cognition为"N"的个体
  group_by(MRID) %>%
  filter(any(timepoint == "baseline" & cognition == "N")) %>%
  
  # 3. 提取唯一ID
  distinct(MRID) %>%
  ungroup()

final_cova_input <- final_cova %>% 
  filter(MRID %in% MRID_need$MRID)

table(final_cova_input[which(final_cova_input$timepoint=="baseline"),"cognition"])

base_cova_prediction_input <- final_cova_input %>% filter(timepoint=="baseline") %>% 
  dplyr::select(c(names(final_cova_input)[1:3]))
fo_cova_prediction_input <- final_cova_input %>% filter(timepoint=="followup") %>% 
  dplyr::select(c(names(final_cova_input)[2],"cognition"))

base_cova_prediction_input <- left_join(base_cova_prediction_input,fo_cova_prediction_input,
                                        by=c("MRID"="MRID"))

base_cova_prediction_input <- base_cova_prediction_input %>%
  mutate(final_cognition = ifelse(cognition == "N","N","CI"))

base_cova_prediction_input <- base_cova_prediction_input[,c(1:3,5)]


taxa_prediction_input <- left_join(base_cova_prediction_input,bac_species,
                                   by=c("final_MRID"="ID")) %>% 
  left_join(.,Euk_species,by=c("final_MRID"="ID")) %>% 
  left_join(.,virus,by=c("final_MRID"="ID"))

bac_hmm_input <- t(bac_hmm) %>% as.data.frame() %>% rownames_to_column(var = "ID")
bac_merops_input <- t(bac_merops) %>% as.data.frame() %>% rownames_to_column(var = "ID")
bac_dbcan2_input <- t(bac_dbcan2) %>% as.data.frame() %>% rownames_to_column(var = "ID")

euk_ko_input <- t(euk_ko) %>% as.data.frame() %>% rownames_to_column(var="ID")
virus_ko_input <- t(virus_ko) %>% as.data.frame() %>% rownames_to_column(var="ID")
mergares_RPKG_input <- t(mergares_RPKG) %>% as.data.frame() %>% rownames_to_column(var = "ID")

colnames(euk_ko_input)[-1] <- paste0("fungi_", colnames(euk_ko_input)[-1])
colnames(virus_ko_input)[-1] <- paste0("virus_", colnames(virus_ko_input)[-1])


pathway_prediction_input <- left_join(base_cova_prediction_input,bac_hmm_input,
                                   by=c("final_MRID"="ID")) %>% 
  left_join(.,bac_merops_input,by=c("final_MRID"="ID")) %>% 
  left_join(.,bac_dbcan2_input,by=c("final_MRID"="ID")) %>% 
  left_join(.,euk_ko_input,by=c("final_MRID"="ID")) %>% 
  left_join(.,virus_ko_input,by=c("final_MRID"="ID")) %>% 
  left_join(.,mergares_RPKG_input,by=c("final_MRID"="ID")) 
  
module_prediction_input <- left_join(base_cova_prediction_input,modules[,c(1,4:26)],
                                     by=c("final_MRID"="ID"))

prediction_total_input <- left_join(taxa_prediction_input,pathway_prediction_input,
                                    by=c("final_MRID"="final_MRID",
                                         "MRID"="MRID",
                                         "timepoint"="timepoint",
                                         "final_cognition"="final_cognition")) %>% 
  left_join(.,module_prediction_input,
            by=c("final_MRID"="final_MRID",
                 "MRID"="MRID",
                 "timepoint"="timepoint",
                 "final_cognition"="final_cognition"))




taxa_prediction_input <-  na.omit(taxa_prediction_input) 
pathway_prediction_input <-  na.omit(pathway_prediction_input) 
module_prediction_input <-  na.omit(module_prediction_input) 
prediction_total_input <-  na.omit(prediction_total_input) 



base_time <- openxlsx::read.xlsx("E:/study/fdu/project/上海自然胆汁酸增加部分/Taizhou Imaging Study-Baseline-1230.xlsx",sheet = 1,detectDates = TRUE) %>% 
  dplyr::select(c(1,2)) %>% 
  mutate(timpoint="baseline") %>% 
  mutate(ID = gsub("WJ1","",ID)) %>% 
  mutate(pureID = gsub("\\d(?=.*MR)","",ID,perl = TRUE ))

names(base_time)[1] <- "base_time" 

fo_time <- openxlsx::read.xlsx("E:/study/fdu/project/上海自然胆汁酸增加部分/Taizhou Imaging Study-1819 Follow up Ⅰ-220126.xlsx",sheet = 1,detectDates = TRUE) %>% 
  dplyr::select(c(2,5)) %>% 
  mutate(timpoint="followup")

names(fo_time)[2] <- "fo_time"


data <- left_join(base_time[,c("pureID","base_time")],fo_time[,c("MRID","fo_time")],
                  by=c("pureID"="MRID")) %>% 
  mutate(time = interval(base_time, fo_time) / years(1))


prediction_total_input <- left_join(prediction_total_input,data[,c(1,4)],
                                    by=c("MRID"="pureID"))

write.csv(taxa_prediction_input,"E:/study/fdu/project/gutmicrobiota/total_code/prediction/taxa_prediction_input.csv",row.names = F)
write.csv(pathway_prediction_input,"E:/study/fdu/project/gutmicrobiota/total_code/prediction/pathway_prediction_input.csv",row.names = F)
write.csv(module_prediction_input,"E:/study/fdu/project/gutmicrobiota/total_code/prediction/module_prediction_input.csv",row.names = F)
write.csv(prediction_total_input,"E:/study/fdu/project/gutmicrobiota/total_code/prediction/prediction_total_input.csv",row.names = F)

save.image("E:/study/fdu/project/gutmicrobiota/total_code/prediction/prediction_dfinput.Rdata")






















































#------------table1------------
setwd("E:/study/fdu/project/gutmicrobiota/total_code/table1/")
rm(list=ls())
library(tidyverse)
library(gtsummary)

load("E:/study/fdu/project/gutmicrobiota/total_code/table1/final_total_cova.Rdata")
load("E:/study/fdu/project/gutmicrobiota/data/001difference/00sampleinfo.Rdata")

names(total_cova)


# 建议先筛选出你要展示的列，避免表格过长
table1_data <- total_cova %>%
  select(timepoint, age, sex, BMI, 
         smoke, drink,tea, 
         exercise_hours_perweek, 
         
         hPDI,FC1,FC2,FC3,FC4,
         
         HTD2, DM2, obesity,
         
         antibiotics,
         
         MMSE_totalscore, MoCAtotal_score, cognition, 
         ApoE.e4.carrier,
         
         NFL,GFAP,pTau.217,Abeta42_40,
         reads
         )

# 生成表格
theme_gtsummary_compact() # 使用紧凑主题，更像论文格式

final_table <-  table1_data %>%
  tbl_summary(
    by = timepoint, # 按照 timepoint 分组 (如 baseline, follow-up等)
    statistic = list(
      all_continuous() ~ "{mean} ({sd})",      # 连续变量显示 均值 (标准差)
      all_categorical() ~ "{n} ({p}%)"         # 分类变量显示 频数 (百分比)
    ),
    digits = all_continuous() ~ 2,             # 设置小数点位数
    label = list(                              # 可选：修改变量在表格中的显示名称
      age ~ "Age, years",
      sex ~ "Male, n (%)",
      BMI ~ "BMI, kg/m²",
      exercise_hours_perweek ~ "Exercise, hours"
    ),
    missing = "no"                             # 不显示缺失值统计
  ) %>%
  add_p() %>%                                  # 自动根据数据类型计算 P 值
  add_overall() %>%                            # 添加 Total 列
  bold_labels() %>%                            # 变量名加粗
  modify_header(label = "**Characteristics**") # 修改表头

# 查看结果
final_table


# 导出到 Word
final_table %>%
  as_gt() %>%
  gt::gtsave("Table1.docx")

# 或者直接转为 flex_table 导出
library(flextable)
final_table %>%
  as_flex_table() %>%
  save_as_docx(path = "Table1_final.docx")


load("E:/study/fdu/project/gutmicrobiota/data/001difference/00sampleinfo.Rdata")
pure_final_pairedid <- substr(final_pairedid, 5, nchar(final_pairedid))

total_cova_matched <- total_cova %>% filter(MRID %in% pure_final_pairedid)
  


table1_total_cova_matched <- total_cova_matched %>%
  select(timepoint, age, sex, BMI, 
         smoke, drink,tea, 
         exercise_hours_perweek, 
         
         hPDI,FC1,FC2,FC3,FC4,
         
         HTD2, DM2, obesity,
         
         antibiotics,
         
         MMSE_totalscore, MoCAtotal_score, cognition, 
         ApoE.e4.carrier,
         
         NFL,GFAP,pTau.217,Abeta42_40,
         reads
  )

# 生成表格
theme_gtsummary_compact() # 使用紧凑主题，更像论文格式

final_table1_total_cova_matched <-  table1_total_cova_matched %>%
  tbl_summary(
    by = timepoint, # 按照 timepoint 分组 (如 baseline, follow-up等)
    statistic = list(
      all_continuous() ~ "{mean} ({sd})",      # 连续变量显示 均值 (标准差)
      all_categorical() ~ "{n} ({p}%)"         # 分类变量显示 频数 (百分比)
    ),
    digits = all_continuous() ~ 2,             # 设置小数点位数
    label = list(                              # 可选：修改变量在表格中的显示名称
      age ~ "Age, years",
      sex ~ "Male, n (%)",
      BMI ~ "BMI, kg/m²",
      exercise_hours_perweek ~ "Exercise, hours"
    ),
    missing = "no"                             # 不显示缺失值统计
  ) %>%
  add_p() %>%                                  # 自动根据数据类型计算 P 值
  add_overall() %>%                            # 添加 Total 列
  bold_labels() %>%                            # 变量名加粗
  modify_header(label = "**Characteristics**") # 修改表头



final_table1_total_cova_matched 




library(flextable)
final_table1_total_cova_matched  %>%
  as_flex_table() %>%
  save_as_docx(path = "Table1_matched.docx")



# 保留 MRID（关键！！！）
table1_total_cova_matched <- total_cova_matched %>%
  select(MRID,   # ⚠️ 一定要保留
         timepoint, age, sex, BMI, 
         smoke, drink, tea, 
         exercise_hours_perweek, 
         hPDI, FC1, FC2, FC3, FC4,
         HTD2, DM2, obesity,
         antibiotics,
         MMSE_totalscore, MoCAtotal_score, cognition, 
         ApoE.e4.carrier,
         NFL, GFAP, pTau.217, Abeta42_40,
         reads
  )

# 生成 Table 1（配对检验版本）
theme_gtsummary_compact()

final_table1_total_cova_matched <- table1_total_cova_matched %>%
  tbl_summary(
    by = timepoint,
    include = -MRID,
    statistic = list(
      all_continuous() ~ "{mean} ({sd})",
      all_categorical() ~ "{n} ({p}%)"
    ),
    digits = all_continuous() ~ 2,
    label = list(
      age ~ "Age, years",
      sex ~ "Male, n (%)",
      BMI ~ "BMI, kg/m²",
      exercise_hours_perweek ~ "Exercise, hours"
    ),
    missing = "no"
  ) %>%
  add_p(
    group = MRID,
    test = list(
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
  save_as_docx(path = "Table1_matched.docx")


save.image("table1.Rdata")











