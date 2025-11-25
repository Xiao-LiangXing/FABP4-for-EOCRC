rm(list = ls())

library(pROC)
library(ggplot2)

data_matrix <- read.csv("TCGA_EOCRC.csv", header = TRUE)

true_label_col <- "Group"

numeric_cols <- sapply(data_matrix, is.numeric)
gene_columns <- setdiff(names(data_matrix)[numeric_cols], true_label_col)

if(length(gene_columns) == 0) stop("数据中没有预测变量")
if(!true_label_col %in% colnames(data_matrix)) stop("目标变量列不存在")
data_matrix[[true_label_col]] <- as.numeric(data_matrix[[true_label_col]])

roc_obj <- roc(
  response = data_matrix[[true_label_col]],
  predictor = data_matrix[[gene_columns[1]]],
  direction = "auto"
)

roc_data <- data.frame(
  FPR = 1 - roc_obj$specificities,
  TPR = roc_obj$sensitivities
)

auc_value <- auc(roc_obj)

auc_df <- data.frame(
  Gene = gene_columns[1],
  AUC = as.numeric(auc_value)
)
write.csv(auc_df, "TCGA_EOCRC_AUC_results.csv", row.names = FALSE)

write.csv(roc_data, "TCGA_EOCRC_ROC_curves_data.csv", row.names = FALSE)

roc_plot <- ggplot(roc_data, aes(x = FPR, y = TPR)) +
  geom_abline(intercept = 0, slope = 1, 
              linetype = "dashed", color = "grey60") +
  geom_line(color = "#0072B2", linewidth = 0.8) + 
  coord_equal(ratio = 1) +
  labs(x = "False Positive Rate (1 - Specificity)", 
       y = "True Positive Rate (Sensitivity)",
       title = paste("ROC Curve for", gene_columns[1])) +
  theme_bw() +
  theme(
    axis.title = element_text(size = 13, color = "black"),
    axis.text = element_text(size = 13, color = "black"),
    axis.line = element_line(size = 0.5, color = "black"),
    panel.grid.major = element_line(color = "grey90"),
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),
    plot.background = element_rect(fill = "transparent"),
    plot.title = element_text(size = 14, hjust = 0.5)
  ) +
  annotate("text",
           x = 0.6,
           y = 0.2,
           label = sprintf("AUC = %.3f", auc_value),
           color = "#0072B2",
           hjust = 0,
           size = 5)

ggsave("TCGA_EOCRC.pdf", 
       plot = roc_plot,
       width = 6,
       height = 5,
       device = cairo_pdf,
       bg = "transparent")