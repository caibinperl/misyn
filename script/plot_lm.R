suppressMessages(library(tidyverse))

syn_gene_file <- snakemake@input[[1]]
syn_homo_file <- snakemake@input[[2]]
syn_matrix_file <- snakemake@input[[3]]

output_dir <- snakemake@output[[1]]

syn_df <- read_tsv(syn_gene_file, show_col_types = FALSE)
homo_df <- read_tsv(syn_homo_file, show_col_types = FALSE)
mx_df <- read_tsv(syn_matrix_file, show_col_types = FALSE)

unlink(output_dir, recursive = TRUE, force = TRUE)
suppressWarnings(dir.create(output_dir))

for (i in seq(nrow(syn_df))) {
    syn_i <- syn_df[i,]
    fam_x <- syn_i$gene_x_id
    fam_y <- syn_i$gene_y_id
    homo <- filter(homo_df, syn_id == syn_i$syn_id) 
    homo_fam <- filter(homo, homo_x_id == fam_x, homo_y_id == fam_y)
    mx <- filter(mx_df, syn_id == syn_i$syn_id)

    lm_model <- lm(homo_y_index ~ homo_x_index, homo)
    lm_plot <- ggplot() +
      geom_point(data = mx, mapping = aes(x, y)) +
      geom_point(data = homo, mapping = aes(homo_x_index, homo_y_index), color="blue") +
      geom_point(data = homo_fam, mapping = aes(homo_x_index, homo_y_index), color="red") +
      geom_abline(intercept = coef(lm_model)[[1]], slope = coef(lm_model)[[2]], color = "red")
    
    ggsave(lm_plot, file=file.path(output_dir, paste0(syn_i$syn_id, "_lm.pdf")), 
      width=12, height=10)
}
