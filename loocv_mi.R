## ============================================================
## MI leave-one-high-TB-sample-out sensitivity analysis
## ============================================================

calculate_mi_for_all_genes <- function(
    expression_matrix,
    group_labels
) {
  
  ## expression_matrix:
  ## rows = samples
  ## columns = genes
  
  mi_values <- sapply(
    colnames(expression_matrix),
    function(gene_name) {
      
      temp_df <- data.frame(
        expression = as.numeric(
          expression_matrix[[gene_name]]
        ),
        group = factor(
          group_labels
        )
      )
      
      temp_mi <- miScores(
        temp_df["expression"],
        temp_df$group
      )
      
      as.numeric(
        temp_mi
      )[1]
    }
  )
  
  data.frame(
    name = colnames(expression_matrix),
    MI = as.numeric(mi_values),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

## เก็บผล MI จากแต่ละ leave-one-high-sample-out
mi_loo_list <- lapply(
  high_samples,
  function(remove_sample) {
    
    keep_samples <- setdiff(
      rownames(x),
      remove_sample
    )
    
    x_sub <- x[
      keep_samples,
      ,
      drop = FALSE
    ]
    
    y_sub <- ss_tb_ca[
      keep_samples,
      "group"
    ]
    
    mi_sub <- calculate_mi_for_all_genes(
      x_sub,
      y_sub
    )
    
    mi_sub$removed_sample <- remove_sample
    
    mi_sub
  }
)

mi_loo_results <- bind_rows(
  mi_loo_list
)

write.csv(
  mi_loo_results,
  "MI_leave_one_high_sample_out.csv",
  row.names = FALSE
)

## ============================================================
## MI robustness summary for intersect genes
## ============================================================

mi_robustness_summary <- mi_loo_results %>%
  filter(
    name %in% intersect_genes
  ) %>%
  mutate(
    mi_above_cutoff = MI > 0.50
  ) %>%
  group_by(name) %>%
  summarise(
    n_analysis = n(),
    n_MI_greater_050 = sum(
      mi_above_cutoff,
      na.rm = TRUE
    ),
    prop_MI_greater_050 = mean(
      mi_above_cutoff,
      na.rm = TRUE
    ),
    mean_MI = mean(
      MI,
      na.rm = TRUE
    ),
    sd_MI = sd(
      MI,
      na.rm = TRUE
    ),
    min_MI = min(
      MI,
      na.rm = TRUE
    ),
    max_MI = max(
      MI,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

write.csv(
  mi_robustness_summary,
  "MI_robustness_summary.csv",
  row.names = FALSE
)

print(mi_robustness_summary)

## ============================================================
## Combined DESeq2 and MI robustness table
## ============================================================

combined_robustness_table <- loo_de_summary %>%
  left_join(
    mi_robustness_summary,
    by = "name",
    suffix = c("_DESeq2", "_MI")
  )

write.csv(
  combined_robustness_table,
  "Combined_DESeq2_MI_robustness.csv",
  row.names = FALSE
)

print(combined_robustness_table)

MI_cutoff <- 0.4293

final_summary_table <- mi_loo_results %>%
  filter(
    name %in% intersect_genes
  ) %>%
  mutate(
    DE_direction = case_when(
      log2FoldChange > 0 ~ "UP",
      log2FoldChange < 0 ~ "DOWN",
      TRUE ~ "ZERO"
    ),
    DE_significant = !is.na(padj) & padj < 0.05,
    MI_above_cutoff = MI > MI_cutoff
  ) %>%
  group_by(name) %>%
  summarise(
    n_analysis = n(),
    
    n_up = sum(DE_direction == "UP"),
    n_down = sum(DE_direction == "DOWN"),
    direction_consistency = max(n_up, n_down) / n(),
    
    n_DE_significant = sum(DE_significant),
    DE_significant_percent = 100 * mean(DE_significant),
    
    mean_log2FC = mean(log2FoldChange, na.rm = TRUE),
    sd_log2FC = sd(log2FoldChange, na.rm = TRUE),
    min_log2FC = min(log2FoldChange, na.rm = TRUE),
    max_log2FC = max(log2FoldChange, na.rm = TRUE),
    
    mean_padj = mean(padj, na.rm = TRUE),
    min_padj = min(padj, na.rm = TRUE),
    max_padj = max(padj, na.rm = TRUE),
    
    n_MI_above_04293 = sum(MI_above_cutoff, na.rm = TRUE),
    MI_above_04293_percent = 100 * mean(MI_above_cutoff, na.rm = TRUE),
    mean_MI = mean(MI, na.rm = TRUE),
    sd_MI = sd(MI, na.rm = TRUE),
    min_MI = min(MI, na.rm = TRUE),
    max_MI = max(MI, na.rm = TRUE),
    
    .groups = "drop"
  )

write.csv(
  final_summary_table,
  "DESeq2_MI_robustness_summary_selected_values.csv",
  row.names = FALSE
)

print(final_summary_table)