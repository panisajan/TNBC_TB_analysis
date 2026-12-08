## ============================================================
## Leave-one-out sensitivity analysis
## IMPORTANT:
## Remove only one high-TB sample at a time
## Keep both low-TB samples in every analysis
## ============================================================

## ตรวจสอบจำนวนกลุ่มก่อนเริ่ม
print(table(ss_tb_ca$group))

high_samples <- rownames(ss_tb_ca)[
  ss_tb_ca$group == "high"
]

low_samples <- rownames(ss_tb_ca)[
  ss_tb_ca$group == "low"
]

cat(
  "Number of high-TB samples:",
  length(high_samples),
  "\n"
)

cat(
  "Number of low-TB samples:",
  length(low_samples),
  "\n"
)

if (length(low_samples) < 2) {
  stop(
    "There are fewer than 2 low-TB samples."
  )
}

if (length(high_samples) < 2) {
  stop(
    "There are fewer than 2 high-TB samples."
  )
}

## Function:
## remove only one high-TB sample
## retain all low-TB samples
run_deseq_remove_high_sample <- function(
    remove_sample
) {
  
  ## คงทุก sample ไว้ ยกเว้น high-TB sample ที่กำหนด
  keep_samples <- setdiff(
    colnames(All_CA),
    remove_sample
  )
  
  ## ตรวจสอบว่า low-TB ทุกตัวอย่างยังอยู่
  if (!all(low_samples %in% keep_samples)) {
    stop(
      "A low-TB sample was accidentally removed."
    )
  }
  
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
  
  ## ตรวจสอบจำนวน group หลังตัด sample
  group_table_sub <- table(meta_sub$group)
  
  print(group_table_sub)
  
  ## ต้องมีทั้ง high และ low
  if (any(
    c("low", "high") %in%
    names(group_table_sub) == FALSE
  )) {
    return(NULL)
  }
  
  ## สร้าง DESeq2 object
  dds_sub <- DESeqDataSetFromMatrix(
    countData = count_sub,
    colData = meta_sub,
    design = ~ group
  )
  
  ## ใช้ filtering แบบเดียวกับ main analysis
  keep_sub <- rowSums(
    counts(dds_sub) >= 10
  ) >= 2
  
  dds_sub <- dds_sub[
    keep_sub,
  ]
  
  ## รัน DESeq2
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
      
      ## ใช้ rownames เป็น gene name
      res_sub_df$name <- rownames(
        res_sub_df
      )
      
      ## เก็บข้อมูลว่าเอา sample ใดออก
      res_sub_df$removed_sample <- remove_sample
      
      ## เก็บจำนวน samples ของแต่ละกลุ่ม
      res_sub_df$n_high <- sum(
        meta_sub$group == "high"
      )
      
      res_sub_df$n_low <- sum(
        meta_sub$group == "low"
      )
      
      res_sub_df
    },
    error = function(e) {
      
      warning(
        paste(
          "Analysis failed after removing:",
          remove_sample,
          "\n",
          e$message
        )
      )
      
      NULL
    }
  )
  
  result_sub
}

## ------------------------------------------------------------
## Run analysis only for high-TB samples
## ------------------------------------------------------------

loo_high_results <- lapply(
  high_samples,
  run_deseq_remove_high_sample
)

loo_high_results <- loo_high_results[
  !sapply(
    loo_high_results,
    is.null
  )
]

if (length(loo_high_results) == 0) {
  stop(
    "No leave-one-high-sample-out analysis was completed."
  )
}

loo_high_results_df <- bind_rows(
  loo_high_results
)

write.csv(
  loo_high_results_df,
  "DESeq2_leave_one_high_sample_out.csv",
  row.names = FALSE
)

## ------------------------------------------------------------
## Summarize intersect genes
## ------------------------------------------------------------

## intersect_genes ต้องมาจาก main analysis
## โดยใช้:
## res_fill: DESeq2 genes with padj < 0.05
## high_mi: MI genes with MI > 0.50

loo_intersect <- loo_high_results_df %>%
  filter(
    name %in% intersect_genes
  ) %>%
  mutate(
    direction = case_when(
      log2FoldChange > 0 ~ "UP",
      log2FoldChange < 0 ~ "DOWN",
      TRUE ~ "ZERO"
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
    min_log2FC = min(
      log2FoldChange,
      na.rm = TRUE
    ),
    max_log2FC = max(
      log2FoldChange,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

write.csv(
  loo_intersect,
  "DESeq2_MI_intersect_leave_one_high_sample_out_summary.csv",
  row.names = FALSE
)

print(
  loo_intersect
)

## ============================================================
## DESeq2 robustness summary including statistical significance
## ============================================================

loo_de_summary <- loo_high_results_df %>%
  filter(
    name %in% intersect_genes
  ) %>%
  mutate(
    direction = case_when(
      log2FoldChange > 0 ~ "UP",
      log2FoldChange < 0 ~ "DOWN",
      TRUE ~ "ZERO"
    ),
    padj_sig = !is.na(padj) & padj < 0.05,
    padj_lfc_sig = !is.na(padj) &
      padj < 0.05 &
      abs(log2FoldChange) >= 1
  ) %>%
  group_by(name) %>%
  summarise(
    n_analysis = n(),
    n_up = sum(direction == "UP", na.rm = TRUE),
    n_down = sum(direction == "DOWN", na.rm = TRUE),
    n_padj_sig = sum(padj_sig, na.rm = TRUE),
    n_padj_lfc_sig = sum(padj_lfc_sig, na.rm = TRUE),
    prop_padj_sig = mean(padj_sig, na.rm = TRUE),
    prop_padj_lfc_sig = mean(padj_lfc_sig, na.rm = TRUE),
    mean_log2FC = mean(log2FoldChange, na.rm = TRUE),
    sd_log2FC = sd(log2FoldChange, na.rm = TRUE),
    min_log2FC = min(log2FoldChange, na.rm = TRUE),
    max_log2FC = max(log2FoldChange, na.rm = TRUE),
    min_padj = min(padj, na.rm = TRUE),
    max_padj = max(padj, na.rm = TRUE),
    mean_padj = mean(padj, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(
  loo_de_summary,
  "DESeq2_robustness_summary_with_padj.csv",
  row.names = FALSE
)

print(loo_de_summary)
