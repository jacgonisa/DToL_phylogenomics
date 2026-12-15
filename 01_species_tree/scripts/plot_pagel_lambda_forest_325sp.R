#!/usr/bin/env Rscript
# Forest plot of Pagel's lambda per trait (ML estimate and 95% CI), drawn from the table
# written by pagels_lambda_per_trait.R.
suppressPackageStartupMessages(library(ggplot2))
TSV <- "/home/jg2070/Desktop/dtol_review_August/nature_revision_deliverables/Phylogeny/trait_phylogenetic_signal/pagels_lambda_per_trait.tsv"
FIG <- "/home/jg2070/Desktop/dtol_review_August/DToL_phylogenomics_publication_325genomes/01_species_tree/figures"
d <- read.delim(TSV, stringsAsFactors = FALSE)
lab <- c(regi="HOR regimentation", hor="HOR score", sat_totbp="Satellite amount (bp)",
         mono_len_bp="Satellite monomer length", sat_gc="Satellite GC %", genome_gc="Genome GC %",
         chr_n="Chromosome number", genome_mb="Genome size (Mb)")
df <- data.frame(trait = lab[d$trait], lambda = d$lambda, lo = d$lambda_lo95, hi = d$lambda_hi95)
df <- df[!is.na(df$trait), ]
df$trait <- factor(df$trait, levels = df$trait[order(df$lambda)])
gp <- ggplot(df, aes(lambda, trait)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey80") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.18, linewidth = 0.75, color = "#2166ac") +
  geom_point(size = 3.6, color = "#2166ac") +
  geom_text(aes(label = sprintf("λ = %.2f", lambda)), vjust = -1.1, size = 3.3, color = "grey25") +
  scale_x_continuous(limits = c(-0.03, 1.12), breaks = seq(0, 1, .25)) +
  labs(x = "Pagel's λ  (phylogenetic signal:  0 = none,  1 = Brownian)", y = NULL,
       title = "Phylogenetic signal of centromere & genome traits",
       subtitle = "325-species tree · point = ML estimate, bars = 95% CI") +
  theme_bw(base_size = 12) + theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
    plot.title = element_text(size = 12, face = "bold"), plot.subtitle = element_text(size = 9.5, color = "grey40"))
ggsave(file.path(FIG,"pagel_lambda_forest_325sp.pdf"), gp, width = 8, height = 4.2, device = cairo_pdf)
ggsave(file.path(FIG,"pagel_lambda_forest_325sp.png"), gp, width = 8, height = 4.2, dpi = 300, bg = "white", type = "cairo")
cat("saved forest plot\n")
