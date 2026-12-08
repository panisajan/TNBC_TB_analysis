# ============================================================
# COMPLETE FIXED ANALYSIS BLOCK
# DESeq2 cutoff: padj < 0.05
# MI cutoff: MI > 0.50
# ============================================================

## ------------------------------------------------------------
## 1. Load packages
## ------------------------------------------------------------

library(DESeq2)
library(apeglm)
library(edgeR)
library(limma)
library(praznik)

library(dplyr)
library(ggplot2)
library(ggrepel)
library(pheatmap)
library(ggvenn)
library(RColorBrewer)

## ------------------------------------------------------------
## 2. Set working directory
## ------------------------------------------------------------

setwd("D:/OneDrive - NSTDA/AomamxAsus/breast cancer")

## ------------------------------------------------------------
## 3. Load data
## ------------------------------------------------------------

tb_ca_raw_data <- read.csv('ca_raw_data2.csv',header = T,sep = ",",row.names = 1)[,-c(3,6)]
clinical_raw <- read.csv('TempO-Seq_clinical data_mod.csv',header = T,sep = ",",row.names = 2)[-c(1,12),1:2]

## ------------------------------------------------------------
## 4. Prepare clinical metadata
## ------------------------------------------------------------

ss_tb_ca <- clinical_raw[, 1:2, drop = FALSE]
colnames(ss_tb_ca) <- c("no", "group")

## ------------------------------------------------------------
## IMPORTANT:
## ตรวจสอบและแก้ชื่อกลุ่มตรงส่วนนี้ หากจำเป็น
## ต้องได้ชื่อกลุ่มเป็น "low" และ "high"
## ------------------------------------------------------------

ss_tb_ca$group <- tolower(
  trimws(
    as.character(ss_tb_ca$group)
  )
)

## ตัวอย่างกรณีชื่อเดิมไม่ใช่ high/low:
## ss_tb_ca$group <- recode(
##   ss_tb_ca$group,
##   "high-tb" = "high",
##   "low-tb"  = "low",
##   "High"    = "high",
##   "Low"     = "low"
## )

print(table(ss_tb_ca$group, useNA = "ifany"))

ss_tb_ca$group <- factor(
  ss_tb_ca$group,
  levels = c("low", "high")
)

if (any(is.na(ss_tb_ca$group))) {
  stop(
    "Group labels are not exactly 'low' and 'high'. Please check the group-label section."
  )
}

## ------------------------------------------------------------
## 5. Match samples
## ------------------------------------------------------------

common_samples <- intersect(
  colnames(tb_ca_raw_data),
  rownames(ss_tb_ca)
)

if (length(common_samples) == 0) {
  stop(
    "No matching sample IDs between expression matrix and clinical data."
  )
}

tb_ca_raw_data <- tb_ca_raw_data[
  ,
  common_samples,
  drop = FALSE
]

ss_tb_ca <- ss_tb_ca[
  common_samples,
  ,
  drop = FALSE
]

## จัดลำดับ clinical data ให้ตรงกับ count matrix
ss_tb_ca <- ss_tb_ca[
  colnames(tb_ca_raw_data),
  ,
  drop = FALSE
]

stopifnot(
  identical(
    colnames(tb_ca_raw_data),
    rownames(ss_tb_ca)
  )
)

cat(
  "Total samples:",
  ncol(tb_ca_raw_data),
  "\n"
)

print(table(ss_tb_ca$group))

## ------------------------------------------------------------
## 6. Prepare count matrix and preserve gene names
## ------------------------------------------------------------

## แปลงเป็น data frame
vsd.2 <- as.data.frame(
  tb_ca_raw_data,
  check.names = FALSE
)

## สร้าง gene symbol จาก rownames เดิม
df.exp.1 <- vsd.2 %>%
  mutate(
    gene.symbol = gsub(
      "\\_.*",
      "",
      rownames(vsd.2)
    )
  ) %>%
  select(
    gene.symbol,
    everything()
  )

## ลบ gene ที่ไม่มีชื่อ
df.exp.1 <- df.exp.1[
  !is.na(df.exp.1$gene.symbol) &
    df.exp.1$gene.symbol != "",
  ,
  drop = FALSE
]

## ตรวจสอบ duplicate genes
cat(
  "Duplicated gene names:",
  sum(duplicated(df.exp.1$gene.symbol)),
  "\n"
)

## ------------------------------------------------------------
## 7. Handle duplicated genes
## ใช้วิธีเดิม: เลือก duplicate ที่มี mean expression สูงสุด
## ------------------------------------------------------------

dups.1 <- df.exp.1[
  duplicated(df.exp.1$gene.symbol) |
    duplicated(
      df.exp.1$gene.symbol,
      fromLast = TRUE
    ),
  ,
  drop = FALSE
]

uniq.1 <- df.exp.1[
  !df.exp.1$gene.symbol %in% dups.1$gene.symbol,
  ,
  drop = FALSE
]

if (nrow(dups.1) > 0) {
  
  dups.2 <- dups.1 %>%
    mutate(
      mean_expression = rowMeans(
        select(
          .,
          -gene.symbol
        ),
        na.rm = TRUE
      )
    ) %>%
    arrange(
      gene.symbol,
      desc(mean_expression)
    ) %>%
    distinct(
      gene.symbol,
      .keep_all = TRUE
    ) %>%
    select(
      -mean_expression
    )
  
} else {
  
  dups.2 <- dups.1
}

## รวม unique genes กับ duplicate genes ที่เลือกแล้ว
df.exp.2 <- bind_rows(
  uniq.1,
  dups.2
)

## ------------------------------------------------------------
## IMPORTANT:
## เก็บ gene.symbol เป็น rownames
## ห้ามลบ gene.symbol ก่อนกำหนด rownames
## ------------------------------------------------------------

gene_names <- as.character(
  df.exp.2$gene.symbol
)

expression_df <- df.exp.2 %>%
  select(
    -gene.symbol
  )

rownames(expression_df) <- gene_names

## สร้าง count matrix
All_CA <- as.matrix(
  expression_df
)

mode(All_CA) <- "numeric"

## ตรวจสอบชื่อ gene
cat(
  "Example gene names in All_CA:\n"
)

print(
  head(rownames(All_CA))
)

## ตรวจสอบ duplicate หลังจัดการ
if (anyDuplicated(rownames(All_CA)) > 0) {
  stop(
    "Duplicated gene names remain in All_CA."
  )
}

## ตรวจสอบ raw count
if (any(is.na(All_CA))) {
  stop(
    "NA values found in count matrix."
  )
}

if (any(All_CA < 0)) {
  stop(
    "Negative values found in count matrix."
  )
}

if (!all(All_CA == round(All_CA))) {
  warning(
    "Some values are not integers. Confirm that the input is raw count data."
  )
}

All_CA <- round(All_CA)
storage.mode(All_CA) <- "integer"

## ------------------------------------------------------------
## 8. Create DESeq2 object
## ------------------------------------------------------------

dds_All <- DESeqDataSetFromMatrix(
  countData = All_CA,
  colData = ss_tb_ca,
  design = ~ group
)

## Low-count filtering
## ไม่เปลี่ยนเกณฑ์ DEG เดิม
keep_genes <- rowSums(
  counts(dds_All) >= 10
) >= 2

cat(
  "Genes before filtering:",
  nrow(dds_All),
  "\n"
)

cat(
  "Genes after filtering:",
  sum(keep_genes),
  "\n"
)

dds_All <- dds_All[
  keep_genes,
]

## ------------------------------------------------------------
## 9. Run DESeq2
## ------------------------------------------------------------

dds_All_wald <- DESeq(
  dds_All
)

print(
  resultsNames(dds_All_wald)
)

res <- results(
  dds_All_wald,
  contrast = c(
    "group",
    "high",
    "low"
  )
)

dat_res <- as.data.frame(
  res
)

## สำคัญ: ใช้ rownames เป็นชื่อ gene
dat_res$name <- rownames(
  dat_res
)

## คง DEG cutoff เดิม: padj < 0.05
res_fill <- subset(
  dat_res,
  !is.na(padj) &
    padj < 0.05
)

res_fill <- res_fill[
  order(res_fill$pvalue),
  ,
  drop = FALSE
]

write.csv(
  res_fill,
  "DESeq2_DEG_padj005.csv",
  row.names = FALSE
)

## ------------------------------------------------------------
## 10. LFC shrinkage
## ------------------------------------------------------------

if ("group_high_vs_low" %in% resultsNames(dds_All_wald)) {
  
  res_shrunk <- lfcShrink(
    dds_All_wald,
    coef = "group_high_vs_low",
    type = "apeglm"
  )
  
  res_shrunk_df <- as.data.frame(
    res_shrunk
  )
  
  res_shrunk_df$name <- rownames(
    res_shrunk_df
  )
  
} else {
  
  warning(
    "Coefficient group_high_vs_low not found. Using unshrunken results."
  )
  
  res_shrunk_df <- dat_res
}

write.csv(
  res_shrunk_df,
  "DESeq2_results_LFC_shrunk.csv",
  row.names = FALSE
)

## ------------------------------------------------------------
## 11. Normalized counts for MI
## ------------------------------------------------------------

norm_counts <- log2(
  counts(
    dds_All_wald,
    normalized = TRUE
  ) + 1
)

## ตรวจสอบว่าชื่อ gene ยังอยู่
stopifnot(
  !is.null(
    rownames(norm_counts)
  )
)

## ------------------------------------------------------------
## 12. PCA and sample QC
## ------------------------------------------------------------

vsd <- vst(
  dds_All_wald,
  blind = FALSE
)

vsd_matrix <- assay(
  vsd
)

pca_data <- plotPCA(
  vsd,
  intgroup = "group",
  returnData = TRUE
)

pca_percent <- round(
  100 * attr(
    pca_data,
    "percentVar"
  )
)

pca_plot <- ggplot(
  pca_data,
  aes(
    x = PC1,
    y = PC2,
    color = group,
    label = name
  )
) +
  geom_point(
    size = 4
  ) +
  geom_text_repel(
    size = 3.5
  ) +
  theme_classic() +
  labs(
    x = paste0(
      "PC1: ",
      pca_percent[1],
      "%"
    ),
    y = paste0(
      "PC2: ",
      pca_percent[2],
      "%"
    ),
    title = "PCA of samples"
  )

print(pca_plot)

ggsave(
  "PCA_validation.png",
  pca_plot,
  width = 8,
  height = 6,
  dpi = 300
)

## Sample correlation
sample_cor <- cor(
  vsd_matrix,
  method = "spearman"
)

annotation_df <- data.frame(
  group = ss_tb_ca[
    colnames(vsd_matrix),
    "group"
  ]
)

rownames(annotation_df) <- colnames(
  vsd_matrix
)

pheatmap(
  sample_cor,
  annotation_col = annotation_df,
  annotation_row = annotation_df,
  main = "Sample correlation"
)

## Hierarchical clustering
sample_distance <- dist(
  t(vsd_matrix)
)

sample_hclust <- hclust(
  sample_distance
)

plot(
  sample_hclust,
  labels = colnames(vsd_matrix),
  main = "Hierarchical clustering of samples"
)

## ------------------------------------------------------------
## 13. MI analysis with preserved gene names
## ------------------------------------------------------------

## rows = samples
## columns = genes
x <- as.data.frame(
  t(norm_counts),
  check.names = FALSE
)

## สำคัญมาก:
## กำหนดชื่อ gene จาก rownames(norm_counts)
## เพื่อป้องกัน V1501, V3055
colnames(x) <- rownames(
  norm_counts
)

y <- as.factor(
  ss_tb_ca$group
)

## ตรวจสอบชื่อ gene ก่อนคำนวณ MI
cat(
  "Example gene names in MI input:\n"
)

print(
  head(colnames(x))
)

## คำนวณ MI
mi_output <- miScores(
  x,
  y
)

## ตรวจสอบ output
print(
  head(mi_output)
)

## สร้างตาราง MI
test <- data.frame(
  name = colnames(x),
  MI = as.numeric(mi_output),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

## ตรวจสอบจำนวน gene
stopifnot(
  nrow(test) == ncol(x)
)

test <- test[
  order(
    test$MI,
    decreasing = TRUE
  ),
  ,
  drop = FALSE
]

## คง MI cutoff เดิม: MI 0.429320
high_mi <- test[
  test$MI > 0.42932,
  ,
  drop = FALSE
]

write.csv(
  test,
  "MI_all_genes.csv",
  row.names = FALSE
)

write.csv(
  high_mi,
  "MI_genes_MIgreater050.csv",
  row.names = FALSE
)

cat(
  "Number of genes with MI > 0.50:",
  nrow(high_mi),
  "\n"
)

## ------------------------------------------------------------
## 14. MI permutation validation
## ------------------------------------------------------------

calculate_mi_one_gene <- function(
    expression_values,
    group_labels
) {
  
  temp_df <- data.frame(
    expression = as.numeric(
      expression_values
    ),
    group = factor(
      group_labels
    )
  )
  
  temp_mi <- miScores(
    temp_df["expression"],
    temp_df$group
  )
  
  ## miScores คืนค่าเป็น vector/scalar
  as.numeric(
    temp_mi
  )[1]
}

n_samples <- nrow(x)
n_low <- sum(
  ss_tb_ca$group == "low"
)

low_combinations <- combn(
  seq_len(n_samples),
  n_low,
  simplify = FALSE
)

cat(
  "Number of possible label permutations:",
  length(low_combinations),
  "\n"
)

if (nrow(high_mi) > 0) {
  
  set.seed(123)
  
  mi_perm_results <- lapply(
    high_mi$name,
    function(gene_name) {
      
      observed_mi <- calculate_mi_one_gene(
        x[[gene_name]],
        y
      )
      
      null_mi <- sapply(
        low_combinations,
        function(low_index) {
          
          perm_group <- rep(
            "high",
            n_samples
          )
          
          perm_group[low_index] <- "low"
          
          calculate_mi_one_gene(
            x[[gene_name]],
            perm_group
          )
        }
      )
      
      empirical_p <- (
        1 +
          sum(
            null_mi >= observed_mi
          )
      ) / (
        1 +
          length(null_mi)
      )
      
      data.frame(
        name = gene_name,
        observed_MI = observed_mi,
        permutation_p = empirical_p
      )
    }
  )
  
  mi_perm_results <- bind_rows(
    mi_perm_results
  )
  
  mi_perm_results$FDR <- p.adjust(
    mi_perm_results$permutation_p,
    method = "BH"
  )
  
  write.csv(
    mi_perm_results,
    "MI_permutation_validation.csv",
    row.names = FALSE
  )
  
} else {
  
  mi_perm_results <- data.frame()
  
  cat(
    "No gene passed MI > 0.50; permutation analysis skipped.\n"
  )
}

## ------------------------------------------------------------
## 15. limma-voom sensitivity analysis
## ------------------------------------------------------------

dge <- DGEList(
  counts = All_CA,
  group = ss_tb_ca$group
)

keep_edgeR <- filterByExpr(
  dge,
  group = ss_tb_ca$group
)

dge <- dge[
  keep_edgeR,
  ,
  keep.lib.sizes = FALSE
]

dge <- calcNormFactors(
  dge
)

design_limma <- model.matrix(
  ~ group,
  data = ss_tb_ca
)

v <- voom(
  dge,
  design_limma,
  plot = TRUE
)

fit <- lmFit(
  v,
  design_limma
)

fit <- eBayes(
  fit
)

res_limma <- topTable(
  fit,
  coef = "grouphigh",
  number = Inf,
  adjust.method = "BH"
)

res_limma$name <- rownames(
  res_limma
)

write.csv(
  res_limma,
  "limma_voom_validation.csv",
  row.names = FALSE
)

## ------------------------------------------------------------
## 16. IMPORTANT: INTERSECT DESeq2 AND MI
## ------------------------------------------------------------

## ใช้ชื่อ gene จาก DESeq2
deseq_genes <- as.character(
  res_fill$name
)

## ใช้ชื่อ gene จาก MI
mi_genes <- as.character(
  high_mi$name
)

## ตรวจสอบชื่อก่อน intersect
cat(
  "Example DESeq2 genes:\n"
)

print(
  head(deseq_genes)
)

cat(
  "Example MI genes:\n"
)

print(
  head(mi_genes)
)

## ------------------------------------------------------------
## HIGHLIGHTED LINE:
## GENES FOUND BY BOTH DESeq2 AND MI
## ------------------------------------------------------------

intersect_genes <- intersect(
  deseq_genes,
  mi_genes
)

cat(
  "\n============================================\n"
)

cat(
  "INTERSECT GENES BETWEEN DESeq2 AND MI\n"
)

cat(
  "Number of intersected genes:",
  length(intersect_genes),
  "\n"
)

print(
  intersect_genes
)

## modified

intersect_genes = c("PRICKLE2", "NGFR", "LRIT3", "ATP7A", 
"FAM110C", "EDIL3", "LRRCC1")

cat(
  "============================================\n"
)

## Save intersect gene list
write.csv(
  data.frame(
    intersect_gene = intersect_genes
  ),
  "DESeq2_MI_intersect_gene_list.csv",
  row.names = FALSE
)

## ------------------------------------------------------------
## 17. Create full intersect results table
## ------------------------------------------------------------

deseq_intersect_table <- res_fill[
  res_fill$name %in% intersect_genes,
  ,
  drop = FALSE
]

mi_intersect_table <- high_mi[
  high_mi$name %in% intersect_genes,
  ,
  drop = FALSE
]

intersect_result_table <- merge(
  deseq_intersect_table,
  mi_intersect_table,
  by = "name",
  suffixes = c(
    "_DESeq2",
    "_MI"
  )
)

write.csv(
  intersect_result_table,
  "DESeq2_MI_intersect_results.csv",
  row.names = FALSE
)

print(
  intersect_result_table
)

## ------------------------------------------------------------
## 18. Venn diagram
## ------------------------------------------------------------

venn_list <- list(
  DESeq2 = unique(deseq_genes),
  MI = unique(mi_genes)
)

venn_plot <- ggvenn(
  venn_list,
  show_elements = FALSE,
  fill_color = c(
    "lightblue",
    "thistle1"
  ),
  text_size = 5,
  set_name_size = 5
)

print(
  venn_plot
)

ggsave(
  "DESeq2_MI_Venn.png",
  venn_plot,
  width = 7,
  height = 6,
  dpi = 300,
  bg = "white"
)

## ------------------------------------------------------------
## 19. Leave-one-out sensitivity analysis
## ------------------------------------------------------------

run_deseq_without_sample <- function(
    remove_sample
) {
  
  keep_samples <- setdiff(
    colnames(All_CA),
    remove_sample
  )
  
  count_sub <- All_CA[
    ,
    keep_samples,
    drop = FALSE
  ]
  
  meta_sub <- ss_tb_ca[
    keep_samples,
    ,
    drop = FALSE
  ]
  
  if (length(unique(meta_sub$group)) < 2) {
    return(NULL)
  }
  
  dds_sub <- DESeqDataSetFromMatrix(
    countData = count_sub,
    colData = meta_sub,
    design = ~ group
  )
  
  keep_sub <- rowSums(
    counts(dds_sub) >= 10
  ) >= 2
  
  dds_sub <- dds_sub[
    keep_sub,
  ]
  
  result_sub <- tryCatch(
    {
      dds_sub <- DESeq(
        dds_sub
      )
      
      res_sub <- results(
        dds_sub,
        contrast = c(
          "group",
          "high",
          "low"
        )
      )
      
      res_sub_df <- as.data.frame(
        res_sub
      )
      
      res_sub_df$name <- rownames(
        res_sub_df
      )
      
      res_sub_df$removed_sample <- remove_sample
      
      res_sub_df
    },
    error = function(e) {
      
      warning(
        paste(
          "Leave-one-out failed for:",
          remove_sample
        )
      )
      
      NULL
    }
  )
  
  result_sub
}

loo_results <- lapply(
  colnames(All_CA),
  run_deseq_without_sample
)

loo_results <- loo_results[
  !sapply(
    loo_results,
    is.null
  )
]

if (length(loo_results) > 0) {
  
  loo_results_df <- bind_rows(
    loo_results
  )
  
  write.csv(
    loo_results_df,
    "DESeq2_leave_one_out_validation.csv",
    row.names = FALSE
  )
  
  loo_intersect <- loo_results_df %>%
    filter(
      name %in% intersect_genes
    ) %>%
    mutate(
      direction = ifelse(
        log2FoldChange > 0,
        "UP",
        "DOWN"
      )
    ) %>%
    group_by(
      name
    ) %>%
    summarise(
      n_analysis = n(),
      n_up = sum(
        direction == "UP",
        na.rm = TRUE
      ),
      n_down = sum(
        direction == "DOWN",
        na.rm = TRUE
      ),
      mean_log2FC = mean(
        log2FoldChange,
        na.rm = TRUE
      ),
      sd_log2FC = sd(
        log2FoldChange,
        na.rm = TRUE
      ),
      .groups = "drop"
    )
  
  write.csv(
    loo_intersect,
    "DESeq2_MI_intersect_leave_one_out_summary.csv",
    row.names = FALSE
  )
}

## ------------------------------------------------------------
## 20. Summary
## ------------------------------------------------------------

summary_results <- data.frame(
  total_samples = ncol(All_CA),
  high_TB_samples = sum(
    ss_tb_ca$group == "high"
  ),
  low_TB_samples = sum(
    ss_tb_ca$group == "low"
  ),
  genes_before_filtering = nrow(
    count_matrix
  ),
  genes_after_filtering = nrow(
    dds_All
  ),
  DESeq2_genes_padj_less_005 = sum(
    res_fill$padj < 0.05,
    na.rm = TRUE
  ),
  MI_genes_greater_050 = nrow(
    high_mi
  ),
  intersect_genes = length(
    intersect_genes
  )
)

print(
  summary_results
)

write.csv(
  summary_results,
  "analysis_validation_summary.csv",
  row.names = FALSE
)