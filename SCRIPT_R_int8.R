############################################################
# R SCRIPT – SOIL & LITTER FUNGAL COMMUNITIES (ITS2)
# Pinus cembroides mycobiome across forest management gradient and substrates
#
# Hypotheses:
#   H1 – Substrate effect (Soil vs Litter)
#   H2 – Forest condition effect (Mature vs Disturbed vs Plantation)
#   H3 – Environmental drivers of beta diversity (db-RDA / CAP)
#
# Workflow:
#   0. Load packages, create output folder, import data
#   1. Build phyloseq object from 3 input files
#   2. Sampling coverage (species accumulation) +
#        sequencing depth, rarefaction, alpha diversity
#   3. H1 & H2 – Substrate and forest condition effects:
#        3.1 Alpha diversity (H1: Substrate; H2: Condition)
#        3.2 Taxonomic & trophic composition (H1+H2 combined)
#        3.3 Beta diversity (PERMANOVA, NMDS, clustering, Baselga)
#        3.4 Indicator species (indicspecies)
#   4. H3 – Environmental drivers (db-RDA / CAP, correlations, radar)
#
# Inputs (folder "input/"):
#   - abundance_table.txt : OTU read counts (rows = OTUs, cols = samples)
#   - taxonomy.txt        : taxonomy of OTUs/SPPNs (rows = OTUs)
#                           columns:
#                               kingdom, phylum, class, order,
#                               family, genus, species, primary_lifestyle
#   - metadata.txt        : sample metadata (rows = samples)
#                           headers:
#                             Sample_ID, Site, Condition, Substrate,
#                             Condition_Substrate, State, Municipality,
#                             Location, Altitude, Tree_count, Cover_area,
#                             Temperature, Precipitation, Humidity, pH,
#                             CO2, Enz_b_glucosid, Enz_polif_oxid,
#                             Enz_leuc_aminop, Enz_fosfomon
#
# All graphical outputs are saved as PDF in folder "output/".
############################################################

############################################################
# 0. LOAD PACKAGES AND CREATE OUTPUT FOLDER
############################################################

library(phyloseq)     # OTU table, taxonomy, metadata
library(vegan)        # diversity, distances, NMDS, PERMANOVA, db-RDA
library(ggplot2)      # plotting
library(dplyr)        # data manipulation
library(FSA)          # Dunn’s test
library(ampvis2)      # heatmaps and other plots
library(indicspecies) # indicator species (IndVal)
library(grid)         # arrow(), unit()
library(betapart)     # Baselga beta diversity partitioning
library(dendextend)   # colored dendrograms
library(ape)          # as.phylo and Newick export
library(tidyr)        # pivot_longer, separate
library(openxlsx)     # write multiple tables to one XLSX
library(corrplot)     # correlation plots
library(fmsb)         # radar (spider) charts

# Set working directory (adjust to your local path)
setwd("C:/Users/ST/Desktop/Alumnos Ber/Fredy/PAPER FREDY/0 desde cero analysis/intento8")

# Ensure output directory exists
output_dir <- "output"
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# Consistent colors and shapes for plotting
condition_colors <- c(
  "Mature"     = "blue",
  "Disturbed"  = "red",
  "Plantation" = "yellow"
)

substrate_shapes <- c(
  "Soil"   = 15,  # filled square
  "Litter" = 17   # filled triangle
)

############################################################
# 1. IMPORT DATA AND BUILD PHYLOSEQ OBJECT
############################################################

# 1.1 Abundance table (OTU counts)
abund <- read.table(
  file = "input/abundance_table.txt",
  header = TRUE,
  row.names = 1,
  sep = "\t",
  check.names = FALSE
)

# 1.2 Taxonomy table
tax <- read.table(
  file = "input/taxonomy.txt",
  header = TRUE,
  row.names = 1,
  sep = "\t",
  check.names = FALSE
)

# 1.3 Metadata table
meta <- read.table(
  file = "input/metadata.txt",
  header = TRUE,
  row.names = 1,    # Sample_ID as rownames
  sep = "\t",
  check.names = FALSE
)

# 1.4 Consistency checks: match samples and OTUs
common_samples <- intersect(colnames(abund), rownames(meta))
if (length(common_samples) == 0) {
  stop("No matching sample names between abundance_table and metadata. Check IDs.")
}
abund <- abund[, common_samples, drop = FALSE]
meta  <- meta[common_samples, , drop = FALSE]

common_otus <- intersect(rownames(abund), rownames(tax))
if (length(common_otus) == 0) {
  stop("No matching OTU IDs between abundance_table and taxonomy. Check IDs.")
}
abund <- abund[common_otus, , drop = FALSE]
tax   <- tax[common_otus, , drop = FALSE]

# 1.5 Build phyloseq object
OTU <- otu_table(as.matrix(abund), taxa_are_rows = TRUE)
TAX <- tax_table(as.matrix(tax))
SAM <- sample_data(meta)

ps <- phyloseq(OTU, TAX, SAM)
ps


# Asegurarse de que las OTUs estén como filas
otu <- as(otu_table(ps), "matrix")
if (!taxa_are_rows(ps)) {
  otu <- t(otu)
}

# Contar OTUs presentes (>0) por muestra
otus_por_muestra <- colSums(otu > 0)

# Convertir a data.frame
otus_por_muestra <- data.frame(
  SampleID = names(otus_por_muestra),
  OTU_count = as.numeric(otus_por_muestra)
)

# Ver resultado
print(otus_por_muestra)

############################################################
# 2. SAMPLING COVERAGE – SPECIES ACCUMULATION & RAREFACTION
############################################################

# 2.1 Species accumulation curves by forest condition

otu_mat_raw <- as(otu_table(ps), "matrix")
if (taxa_are_rows(ps)) {
  # Convert to samples x OTUs for vegan functions
  otu_mat_raw <- t(otu_mat_raw)
}

# Presence/absence matrix
otu_pa_raw <- (otu_mat_raw > 0) * 1

# Metadata aligned to the OTU matrix
meta_full <- as(sample_data(ps), "data.frame")
meta_full <- meta_full[rownames(otu_pa_raw), , drop = FALSE]

conditions_order <- c("Mature", "Disturbed", "Plantation")
specacc_list <- list()

set.seed(123)  # reproducible permutations

for (cond in conditions_order) {
  idx_cond <- meta_full$Condition == cond
  
  if (sum(idx_cond) < 2) {
    warning(paste(
      "Condition", cond, "has fewer than 2 samples; skipping accumulation curve."
    ))
    next
  }
  
  comm_cond <- otu_pa_raw[idx_cond, , drop = FALSE]
  
  specacc_cond <- specaccum(
    comm_cond,
    method       = "random",
    permutations = 100
  )
  
  specacc_list[[cond]] <- specacc_cond
}

specacc_list <- specacc_list[!sapply(specacc_list, is.null)]
if (length(specacc_list) == 0) {
  stop("No valid conditions for species accumulation curves. Check metadata$Condition.")
}

first_cond    <- names(specacc_list)[1]
specacc_first <- specacc_list[[first_cond]]

# On-screen plot (RStudio)
plot(
  specacc_first,
  xlab    = "Number of samples",
  ylab    = "Accumulated OTU richness",
  main    = "Species accumulation by forest condition",
  col     = condition_colors[first_cond],
  lwd     = 2,
  ci.type = "poly",
  ci.lty  = 0,
  ci.col  = adjustcolor(condition_colors[first_cond], alpha.f = 0.25)
)

if (length(specacc_list) > 1) {
  for (cond in names(specacc_list)[-1]) {
    specacc_cond <- specacc_list[[cond]]
    plot(
      specacc_cond,
      add     = TRUE,
      col     = condition_colors[cond],
      lwd     = 2,
      ci.type = "poly",
      ci.lty  = 0,
      ci.col  = adjustcolor(condition_colors[cond], alpha.f = 0.25)
    )
  }
}

legend(
  "bottomright",
  legend = names(specacc_list),
  col    = condition_colors[names(specacc_list)],
  lwd    = 2,
  bty    = "n",
  title  = "Forest condition"
)

# Save accumulation figure as PDF
pdf(file.path(output_dir, "sampling_species_accumulation_by_condition.pdf"),
    width = 9, height = 7)
plot(
  specacc_first,
  xlab    = "Number of samples",
  ylab    = "Accumulated OTU richness",
  main    = "Species accumulation by forest condition",
  col     = condition_colors[first_cond],
  lwd     = 2,
  ci.type = "poly",
  ci.lty  = 0,
  ci.col  = adjustcolor(condition_colors[first_cond], alpha.f = 0.25)
)
if (length(specacc_list) > 1) {
  for (cond in names(specacc_list)[-1]) {
    specacc_cond <- specacc_list[[cond]]
    plot(
      specacc_cond,
      add     = TRUE,
      col     = condition_colors[cond],
      lwd     = 2,
      ci.type = "poly",
      ci.lty  = 0,
      ci.col  = adjustcolor(condition_colors[cond], alpha.f = 0.25)
    )
  }
}
legend(
  "bottomright",
  legend = names(specacc_list),
  col    = condition_colors[names(specacc_list)],
  lwd    = 2,
  bty    = "n",
  title  = "Forest condition"
)
dev.off()

# Single accumulation table (Condition, Sites, Richness_mean, Richness_SD)
accum_rows <- list()
for (cond in names(specacc_list)) {
  specacc_cond <- specacc_list[[cond]]
  df_cond <- data.frame(
    Condition     = cond,
    Sites         = specacc_cond$sites,    # number of samples
    Richness_mean = specacc_cond$richness,
    Richness_SD   = specacc_cond$sd
  )
  accum_rows[[cond]] <- df_cond
}
accum_table <- do.call(rbind, accum_rows)

write.table(
  accum_table,
  file = file.path(output_dir, "sampling_species_accumulation_by_condition.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# 2.2 Reads per sample (library size)
ps_sums <- sample_sums(ps)

reads_per_sample <- data.frame(
  Sample = names(ps_sums),
  Reads  = as.numeric(ps_sums)
)
write.table(
  reads_per_sample,
  file = file.path(output_dir, "reads_per_sample.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# Histogram of reads per sample
hist(
  ps_sums,
  main = "Distribution of reads per sample (original)",
  xlab = "Number of reads per sample",
  ylab = "Frequency"
)

pdf(file.path(output_dir, "hist_reads_per_sample.pdf"),
    width = 8, height = 6)
hist(
  ps_sums,
  main = "Distribution of reads per sample (original)",
  xlab = "Number of reads per sample",
  ylab = "Frequency"
)
dev.off()

# 2.3 Rarefaction depth
min_depth <- min(ps_sums)
cat("Minimum library size across samples:", min_depth, "reads\n")

# You can overwrite this if needed, e.g. target_depth <- 30000
target_depth <- min_depth

# 2.4 Rarefaction without replacement
set.seed(123)
ps_rarefied <- rarefy_even_depth(
  ps,
  sample.size = target_depth,
  rngseed     = 123,
  replace     = FALSE,
  verbose     = FALSE
)

ps_sums_rare <- sample_sums(ps_rarefied)
reads_per_sample_rare <- data.frame(
  Sample = names(ps_sums_rare),
  Reads  = as.numeric(ps_sums_rare)
)
write.table(
  reads_per_sample_rare,
  file = file.path(output_dir, "reads_per_sample_rarefied.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# 2.5 OTUs lost after rarefaction
cat("Original OTUs:", ntaxa(ps),
    "\nAfter rarefaction:", ntaxa(ps_rarefied),
    "\nLost OTUs:", length(setdiff(taxa_names(ps), taxa_names(ps_rarefied))),
    "\nPercentage lost:",
    round(100 * (1 - ntaxa(ps_rarefied) / ntaxa(ps)), 2), "%\n")

loss_summary <- data.frame(
  Original_OTUs       = ntaxa(ps),
  After_rarefaction   = ntaxa(ps_rarefied),
  Lost_OTUs           = length(setdiff(taxa_names(ps), taxa_names(ps_rarefied))),
  Percent_lost        = round(100 * (1 - ntaxa(ps_rarefied) / ntaxa(ps)), 2)
)
write.table(
  loss_summary,
  file = file.path(output_dir, "rarefaction_OTU_loss_summary.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# 2.6 Alpha diversity table (rarefied)
alpha_table_rar <- estimate_richness(
  ps_rarefied,
  measures = c("Observed", "Shannon", "Simpson", "Fisher")
)
write.table(
  alpha_table_rar,
  file = file.path(output_dir, "alpha_diversity_table_rarefied.tsv"),
  sep = "\t",
  quote = FALSE,
  col.names = NA
)

alpha_df <- alpha_table_rar
alpha_df <- cbind(alpha_df, as(sample_data(ps_rarefied), "data.frame"))
alpha_df <- alpha_df |>
  dplyr::rename(
    Richness = Observed,
    Shannon  = Shannon,
    Simpson  = Simpson,
    Fisher   = Fisher
  )

############################################################
# 3. H1 & H2 – FOREST CONDITION AND SUBSTRATE EFFECTS
############################################################

##############################
# 3.1 Alpha diversity (H1 & H2)
##############################
# This section evaluates how alpha diversity (Richness, Shannon, Simpson,
# Fisher’s alpha) responds to:
#
#   H1: Substrate effect (Soil vs. Litter)
#   H2: Forest condition effect (Mature, Disturbed, Plantation)
#
# IMPORTANT DESIGN NOTE:
# ----------------------
# Soil and litter represent distinct microhabitats with different
# resource availability, microclimate, and community structure.
#
# If Forest Condition affects Soil and Litter differently (i.e., there is
# a Condition × Substrate interaction), then pooling both substrates
# can mask real ecological patterns.
#
# Therefore:
#   (1) We first test Substrate and Condition globally (for completeness),
#   (2) We then test Condition WITHIN EACH SUBSTRATE (Soil-only, Litter-only),
#       which is the ecologically most meaningful and statistically more
#       powerful approach.
#
# Non-parametric framework:
#   - Kruskal–Wallis for overall group differences.
#   - Dunn’s post-hoc tests (with method = "bh" for FDR control) ONLY when
#     there are > 2 groups (i.e., for Condition, not Substrate).
##############################

# Ensure factors (safety check)
alpha_df$Substrate <- factor(alpha_df$Substrate)
alpha_df$Condition <- factor(alpha_df$Condition)

########################################
# 3.1.1 H1 – Substrate effect (global)
########################################
# Question:
#   Do Soil and Litter differ in alpha diversity, regardless of Condition?
#
# NOTE:
#   Substrate has only two levels (Soil, Litter). For two groups:
#   - Kruskal–Wallis is equivalent to a rank-based two-sample test
#     (similar to Wilcoxon–Mann–Whitney).
#   - Multiple-comparison post-hoc tests (like Dunn) are not needed and
#     can cause errors in some implementations (including FSA::dunnTest).

# Kruskal–Wallis tests (Soil vs. Litter)
kruskal_sub_rich <- kruskal.test(Richness ~ Substrate, data = alpha_df)
kruskal_sub_shan <- kruskal.test(Shannon  ~ Substrate, data = alpha_df)
kruskal_sub_simp <- kruskal.test(Simpson  ~ Substrate, data = alpha_df)
kruskal_sub_fish <- kruskal.test(Fisher   ~ Substrate, data = alpha_df)

# Save H1 stats (no Dunn test here, only KW)
sink(file.path(output_dir, "H1_alpha_substrate_stats.txt"))
cat("### H1 – Substrate effect (Soil vs. Litter)\n\n")
cat("Kruskal–Wallis tests (no post-hoc needed since only two groups):\n\n")
print(kruskal_sub_rich)
print(kruskal_sub_shan)
print(kruskal_sub_simp)
print(kruskal_sub_fish)
sink()

# ---------- Boxplots for Substrate ----------

# Richness
p_H1_alpha_rich <- ggplot(alpha_df,
                          aes(x = Substrate, y = Richness, fill = Substrate)) +
  geom_boxplot() +
  theme_bw() +
  xlab("Substrate") +
  ylab("Richness")
print(p_H1_alpha_rich)
ggsave(file.path(output_dir, "H1_alpha_richness_by_substrate.pdf"),
       p_H1_alpha_rich, width = 6, height = 4)

# Shannon
p_H1_alpha_shan <- ggplot(alpha_df,
                          aes(x = Substrate, y = Shannon, fill = Substrate)) +
  geom_boxplot() +
  theme_bw() +
  xlab("Substrate") +
  ylab("Shannon index")
print(p_H1_alpha_shan)
ggsave(file.path(output_dir, "H1_alpha_shannon_by_substrate.pdf"),
       p_H1_alpha_shan, width = 6, height = 4)

# Simpson
p_H1_alpha_simp <- ggplot(alpha_df,
                          aes(x = Substrate, y = Simpson, fill = Substrate)) +
  geom_boxplot() +
  theme_bw() +
  xlab("Substrate") +
  ylab("Simpson index")
print(p_H1_alpha_simp)
ggsave(file.path(output_dir, "H1_alpha_simpson_by_substrate.pdf"),
       p_H1_alpha_simp, width = 6, height = 4)

# Fisher
p_H1_alpha_fish <- ggplot(alpha_df,
                          aes(x = Substrate, y = Fisher, fill = Substrate)) +
  geom_boxplot() +
  theme_bw() +
  xlab("Substrate") +
  ylab("Fisher’s alpha")
print(p_H1_alpha_fish)
ggsave(file.path(output_dir, "H1_alpha_fisher_by_substrate.pdf"),
       p_H1_alpha_fish, width = 6, height = 4)


#############################################
# 3.1.2 H2 – Condition effect (global)
#############################################
# Question:
#   Do Mature, Disturbed, and Plantation forests differ in alpha diversity
#   when both substrates (Soil and Litter) are pooled together?
#
# NOTE:
#   Because Condition has three levels, post-hoc multiple comparisons
#   (Dunn’s test) are appropriate and informative.

# Global Kruskal–Wallis by Condition (all substrates pooled)
kruskal_cond_rich <- kruskal.test(Richness ~ Condition, data = alpha_df)
kruskal_cond_shan <- kruskal.test(Shannon  ~ Condition, data = alpha_df)
kruskal_cond_simp <- kruskal.test(Simpson  ~ Condition, data = alpha_df)
kruskal_cond_fish <- kruskal.test(Fisher   ~ Condition, data = alpha_df)

# Dunn post-hoc with BH correction (FDR)
dunn_cond_rich <- dunnTest(Richness ~ Condition, data = alpha_df, method = "bh")
dunn_cond_shan <- dunnTest(Shannon  ~ Condition, data = alpha_df, method = "bh")
dunn_cond_simp <- dunnTest(Simpson  ~ Condition, data = alpha_df, method = "bh")
dunn_cond_fish <- dunnTest(Fisher   ~ Condition, data = alpha_df, method = "bh")

# Save global Condition stats
sink(file.path(output_dir, "H2_alpha_condition_stats_global.txt"))
cat("### H2 – Condition effect (global, pooled Substrate)\n\n")
cat("Kruskal–Wallis tests:\n\n")
print(kruskal_cond_rich)
print(kruskal_cond_shan)
print(kruskal_cond_simp)
print(kruskal_cond_fish)

cat("\nDunn post hoc tests (BH corrected):\n\n")
print(dunn_cond_rich)
print(dunn_cond_shan)
print(dunn_cond_simp)
print(dunn_cond_fish)
sink()

# ---------- Boxplots for Condition (global) ----------

# Richness
p_H2_alpha_rich <- ggplot(alpha_df,
                          aes(x = Condition, y = Richness, fill = Condition)) +
  geom_boxplot() +
  scale_fill_manual(values = condition_colors) +
  theme_bw() +
  xlab("Forest condition") +
  ylab("Richness")
print(p_H2_alpha_rich)
ggsave(file.path(output_dir, "H2_alpha_richness_by_condition.pdf"),
       p_H2_alpha_rich, width = 6, height = 4)

# Shannon
p_H2_alpha_shan <- ggplot(alpha_df,
                          aes(x = Condition, y = Shannon, fill = Condition)) +
  geom_boxplot() +
  scale_fill_manual(values = condition_colors) +
  theme_bw() +
  xlab("Forest condition") +
  ylab("Shannon index")
print(p_H2_alpha_shan)
ggsave(file.path(output_dir, "H2_alpha_shannon_by_condition.pdf"),
       p_H2_alpha_shan, width = 6, height = 4)

# Simpson
p_H2_alpha_simp <- ggplot(alpha_df,
                          aes(x = Condition, y = Simpson, fill = Condition)) +
  geom_boxplot() +
  scale_fill_manual(values = condition_colors) +
  theme_bw() +
  xlab("Forest condition") +
  ylab("Simpson index")
print(p_H2_alpha_simp)
ggsave(file.path(output_dir, "H2_alpha_simpson_by_condition.pdf"),
       p_H2_alpha_simp, width = 6, height = 4)

# Fisher
p_H2_alpha_fish <- ggplot(alpha_df,
                          aes(x = Condition, y = Fisher, fill = Condition)) +
  geom_boxplot() +
  scale_fill_manual(values = condition_colors) +
  theme_bw() +
  xlab("Forest condition") +
  ylab("Fisher’s alpha")
print(p_H2_alpha_fish)
ggsave(file.path(output_dir, "H2_alpha_fisher_by_condition.pdf"),
       p_H2_alpha_fish, width = 6, height = 4)


############################################################
# 3.1.3 H2 – Condition effect within each Substrate
############################################################
# This is the key analysis:
#
#   - Here we test Condition separately in Soil and in Litter.
#   - This allows us to detect Condition × Substrate interactions and
#     avoids averaging ecologically distinct microhabitats.

# Subset per substrate
soil_df   <- subset(alpha_df, Substrate == "Soil")
litter_df <- subset(alpha_df, Substrate == "Litter")

# --- SOIL ONLY ---
kw_soil_rich <- kruskal.test(Richness ~ Condition, data = soil_df)
kw_soil_shan <- kruskal.test(Shannon  ~ Condition, data = soil_df)
kw_soil_simp <- kruskal.test(Simpson  ~ Condition, data = soil_df)
kw_soil_fish <- kruskal.test(Fisher   ~ Condition, data = soil_df)

dunn_soil_rich <- dunnTest(Richness ~ Condition, data = soil_df, method = "bh")
dunn_soil_shan <- dunnTest(Shannon  ~ Condition, data = soil_df, method = "bh")
dunn_soil_simp <- dunnTest(Simpson  ~ Condition, data = soil_df, method = "bh")
dunn_soil_fish <- dunnTest(Fisher   ~ Condition, data = soil_df, method = "bh")

# --- LITTER ONLY ---
kw_litter_rich <- kruskal.test(Richness ~ Condition, data = litter_df)
kw_litter_shan <- kruskal.test(Shannon  ~ Condition, data = litter_df)
kw_litter_simp <- kruskal.test(Simpson  ~ Condition, data = litter_df)
kw_litter_fish <- kruskal.test(Fisher   ~ Condition, data = litter_df)

dunn_litter_rich <- dunnTest(Richness ~ Condition, data = litter_df, method = "bh")
dunn_litter_shan <- dunnTest(Shannon  ~ Condition, data = litter_df, method = "bh")
dunn_litter_simp <- dunnTest(Simpson  ~ Condition, data = litter_df, method = "bh")
dunn_litter_fish <- dunnTest(Fisher   ~ Condition, data = litter_df, method = "bh")

# Save Condition-within-Substrate stats
sink(file.path(output_dir, "H2_alpha_condition_by_substrate_stats.txt"))
cat("### H2 – Condition effect within each Substrate\n\n")

cat("SOIL – Kruskal–Wallis:\n\n")
print(kw_soil_rich)
print(kw_soil_shan)
print(kw_soil_simp)
print(kw_soil_fish)

cat("\nSOIL – Dunn tests (BH corrected):\n\n")
print(dunn_soil_rich)
print(dunn_soil_shan)
print(dunn_soil_simp)
print(dunn_soil_fish)

cat("\n\nLITTER – Kruskal–Wallis:\n\n")
print(kw_litter_rich)
print(kw_litter_shan)
print(kw_litter_simp)
print(kw_litter_fish)

cat("\nLITTER – Dunn tests (BH corrected):\n\n")
print(dunn_litter_rich)
print(dunn_litter_shan)
print(dunn_litter_simp)
print(dunn_litter_fish)
sink()

# ---------- Faceted boxplots: Condition × Substrate ----------

# Richness
p_H2_alpha_rich_facet <- ggplot(alpha_df,
                                aes(x = Condition, y = Richness, fill = Condition)) +
  geom_boxplot() +
  facet_wrap(~ Substrate) +
  scale_fill_manual(values = condition_colors) +
  theme_bw() +
  xlab("Forest condition") +
  ylab("Richness")
print(p_H2_alpha_rich_facet)
ggsave(file.path(output_dir,
                 "H2_alpha_richness_by_condition_and_substrate.pdf"),
       p_H2_alpha_rich_facet, width = 8, height = 4)

# Shannon
p_H2_alpha_shan_facet <- ggplot(alpha_df,
                                aes(x = Condition, y = Shannon, fill = Condition)) +
  geom_boxplot() +
  facet_wrap(~ Substrate) +
  scale_fill_manual(values = condition_colors) +
  theme_bw() +
  xlab("Forest condition") +
  ylab("Shannon index")
print(p_H2_alpha_shan_facet)
ggsave(file.path(output_dir,
                 "H2_alpha_shannon_by_condition_and_substrate.pdf"),
       p_H2_alpha_shan_facet, width = 8, height = 4)

# Simpson
p_H2_alpha_simp_facet <- ggplot(alpha_df,
                                aes(x = Condition, y = Simpson, fill = Condition)) +
  geom_boxplot() +
  facet_wrap(~ Substrate) +
  scale_fill_manual(values = condition_colors) +
  theme_bw() +
  xlab("Forest condition") +
  ylab("Simpson index")
print(p_H2_alpha_simp_facet)
ggsave(file.path(output_dir,
                 "H2_alpha_simpson_by_condition_and_substrate.pdf"),
       p_H2_alpha_simp_facet, width = 8, height = 4)

# Fisher
p_H2_alpha_fish_facet <- ggplot(alpha_df,
                                aes(x = Condition, y = Fisher, fill = Condition)) +
  geom_boxplot() +
  facet_wrap(~ Substrate) +
  scale_fill_manual(values = condition_colors) +
  theme_bw() +
  xlab("Forest condition") +
  ylab("Fisher’s alpha")
print(p_H2_alpha_fish_facet)
ggsave(file.path(output_dir,
                 "H2_alpha_fisher_by_condition_and_substrate.pdf"),
       p_H2_alpha_fish_facet, width = 8, height = 4)


########################################################
# 3.1.4 (OPTIONAL) ART-ANOVA for interaction
########################################################
# If you want to formally test the Condition × Substrate interaction:
#
#   library(ARTool)
#   art_rich <- art(Richness ~ Condition * Substrate, data = alpha_df)
#   anova(art_rich)
#
# Repeat for Shannon, Simpson, and Fisher if desired.




############################################################
# 3.2 TAXONOMIC AND TROPHIC COMPOSITION (RELATIVE ABUNDANCE)
#      – COMBINED EFFECTS OF H1 (SUBSTRATE) AND H2 (CONDITION)
############################################################

# Transform counts to relative abundances per sample
ps_relabund <- transform_sample_counts(
  ps,
  function(x) x / sum(x)
)

############################################################
# 3.2.1 Order-level composition
############################################################

ps_order <- tax_glom(ps_relabund, taxrank = "order")
order_df <- psmelt(ps_order)

# Mean relative abundance per order × condition × substrate
order_mean_by_group <- order_df |>
  dplyr::group_by(order, Condition, Substrate) |>
  dplyr::summarise(
    mean_relative_abundance = mean(Abundance, na.rm = TRUE),
    .groups = "drop"
  )

write.table(
  order_mean_by_group,
  file = file.path(output_dir, "H1H2_order_mean_relative_abundance.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# Barplot of order composition (filtering rare orders)
order_df_filt <- order_df |>
  dplyr::group_by(order) |>
  dplyr::mutate(mean_abund = mean(Abundance, na.rm = TRUE)) |>
  dplyr::ungroup() |>
  dplyr::filter(mean_abund > 0.01)  # >1 % average relative abundance

p_H1H2_order_bar <- ggplot(order_df_filt,
                           aes(x = Condition, y = Abundance, fill = order)) +
  geom_bar(stat = "summary", fun = "mean", position = "fill") +
  facet_wrap(~ Substrate) +
  ylab("Relative abundance") +
  xlab("Forest condition") +
  theme_bw()

ggsave(
  filename = file.path(output_dir, "H1H2_order_composition_by_condition_and_substrate.pdf"),
  plot = p_H1H2_order_bar,
  width = 8, height = 5
)

############################################################
# 3.2.2 Genus-level composition
############################################################

ps_genus <- tax_glom(ps_relabund, taxrank = "genus")
genus_df <- psmelt(ps_genus)

# Mean relative abundance per genus × condition × substrate
genus_mean_by_group <- genus_df |>
  dplyr::group_by(genus, Condition, Substrate) |>
  dplyr::summarise(
    mean_relative_abundance = mean(Abundance, na.rm = TRUE),
    .groups = "drop"
  )

write.table(
  genus_mean_by_group,
  file = file.path(output_dir, "H1H2_genus_mean_relative_abundance.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# Barplot of genus composition (filtering rare genera)
genus_df_filt <- genus_df |>
  dplyr::group_by(genus) |>
  dplyr::mutate(mean_abund = mean(Abundance, na.rm = TRUE)) |>
  dplyr::ungroup() |>
  dplyr::filter(mean_abund > 0.01)  # >1 % average relative abundance

p_H1H2_genus_bar <- ggplot(genus_df_filt,
                           aes(x = Condition, y = Abundance, fill = genus)) +
  geom_bar(stat = "summary", fun = "mean", position = "fill") +
  facet_wrap(~ Substrate) +
  ylab("Relative abundance") +
  xlab("Forest condition") +
  theme_bw()

ggsave(
  filename = file.path(output_dir, "H1H2_genus_composition_by_condition_and_substrate.pdf"),
  plot = p_H1H2_genus_bar,
  width = 8, height = 5
)

############################################################
# 3.2.3 Trophic guild composition (primary_lifestyle)
############################################################

# Collapse by primary_lifestyle using relative abundances
ps_lifestyle <- tax_glom(ps_relabund, taxrank = "primary_lifestyle")
lifestyle_df <- psmelt(ps_lifestyle)

# Mean abundance per guild across the whole dataset
lifestyle_mean <- lifestyle_df |>
  dplyr::group_by(primary_lifestyle) |>
  dplyr::summarise(
    mean_relative_abundance = mean(Abundance, na.rm = TRUE),
    n_samples               = dplyr::n()
  ) |>
  dplyr::arrange(dplyr::desc(mean_relative_abundance))

write.table(
  lifestyle_mean,
  file = file.path(output_dir, "H1H2_primary_lifestyle_mean_relative_abundance.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# Mean relative abundance per guild × condition × substrate
lifestyle_mean_by_group <- lifestyle_df |>
  dplyr::group_by(primary_lifestyle, Condition, Substrate) |>
  dplyr::summarise(
    mean_relative_abundance = mean(Abundance, na.rm = TRUE),
    .groups = "drop"
  )

write.table(
  lifestyle_mean_by_group,
  file = file.path(output_dir, "H1H2_lifestyle_composition_long.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# Barplot of guild composition (filtering very rare guilds)
lifestyle_df_filt <- lifestyle_df |>
  dplyr::group_by(primary_lifestyle) |>
  dplyr::mutate(mean_abund = mean(Abundance, na.rm = TRUE)) |>
  dplyr::ungroup() |>
  dplyr::filter(mean_abund > 0.0001)  # >0.01 % average relative abundance

p_H1H2_lifestyle_bar <- ggplot(lifestyle_df_filt,
                               aes(x = Condition, y = Abundance, fill = primary_lifestyle)) +
  geom_bar(stat = "summary", fun = "mean", position = "fill") +
  facet_wrap(~ Substrate) +
  ylab("Relative abundance") +
  xlab("Forest condition") +
  theme_bw()

ggsave(
  filename = file.path(output_dir, "H1H2_primary_lifestyle_composition_by_condition_and_substrate.pdf"),
  plot = p_H1H2_lifestyle_bar,
  width = 8, height = 5
)

############################################################
# 3.2.4 Heatmaps (Species and Order) with ampvis2 – H1+H2
############################################################

# Convert phyloseq object (ps_relabund) to ampvis2-compatible object

# 1) Abundance table (OTU x samples)
otu_amp <- as(otu_table(ps_relabund), "matrix")
if (!taxa_are_rows(ps_relabund)) {
  otu_amp <- t(otu_amp)  # rows = OTUs
}
otu_amp <- as.data.frame(otu_amp)
otu_amp$OTU <- rownames(otu_amp)
otu_amp <- otu_amp[, c("OTU", setdiff(colnames(otu_amp), "OTU"))]

# 2) Taxonomy table (OTU x taxonomic ranks)
tax_amp <- as(tax_table(ps_relabund), "matrix")
tax_amp <- as.data.frame(tax_amp)
tax_amp$OTU <- rownames(tax_amp)

# Rename taxonomy columns to ampvis2 convention
tax_amp <- dplyr::rename(
  tax_amp,
  Kingdom = kingdom,
  Phylum  = phylum,
  Class   = class,
  Order   = order,
  Family  = family,
  Genus   = genus,
  Species = species
  # primary_lifestyle stays as is
)

tax_amp <- tax_amp[, c("OTU",
                       "Kingdom", "Phylum", "Class", "Order",
                       "Family", "Genus", "Species", "primary_lifestyle")]

# 3) Metadata table (samples x variables)
meta_amp <- as(sample_data(ps_relabund), "data.frame")
meta_amp$SampleID <- rownames(meta_amp)
meta_amp <- meta_amp[, c("SampleID", setdiff(colnames(meta_amp), "SampleID"))]

# 4) Build ampvis2 object
av2_obj <- list(
  abund    = otu_amp,
  tax      = tax_amp,
  metadata = meta_amp
)
class(av2_obj) <- c("ampvis2", class(av2_obj))

# Heatmap of the most abundant species
p_heat_species <- amp_heatmap(
  data            = av2_obj,
  group_by        = "Condition",
  facet_by        = "Substrate",
  tax_aggregate   = "Species",
  tax_add         = "Family",
  tax_show        = 30,
  normalise       = FALSE,          # already relative abundances in ps_relabund
  color_vector    = c("white", "blue"),
  plot_colorscale = "sqrt",
  plot_values     = FALSE
) +
  theme(
    axis.text.x     = element_text(angle = 45, size = 12, vjust = 1),
    axis.text.y     = element_text(size = 12),
    legend.position = "left"
  )

ggsave(
  filename = file.path(output_dir, "H1H2_heatmap_Species_by_Condition_Substrate.pdf"),
  plot     = p_heat_species,
  width    = 10,
  height   = 6
)

# Heatmap of the most abundant orders
p_heat_order <- amp_heatmap(
  data            = av2_obj,
  group_by        = "Condition",
  facet_by        = "Substrate",
  tax_aggregate   = "Order",
  tax_add         = "Class",
  tax_show        = 30,
  normalise       = FALSE,
  color_vector    = c("white", "blue"),
  plot_colorscale = "sqrt",
  plot_values     = FALSE
) +
  theme(
    axis.text.x     = element_text(angle = 45, size = 12, vjust = 1),
    axis.text.y     = element_text(size = 12),
    legend.position = "left"
  )

ggsave(
  filename = file.path(output_dir, "H1H2_heatmap_Order_by_Condition_Substrate.pdf"),
  plot     = p_heat_order,
  width    = 10,
  height   = 6
)


############################################################
# 3.2.5 Dominance metrics – prevalence & relative abundance
#       by Condition_Substrate (and by Condition / Substrate)

############################################################
# Objetivo:
#   - Calcular, para cada OTU, en cada grupo Condition_Substrate:
#       * n_samples: número de muestras en el grupo
#       * prevalence_count: en cuántas muestras aparece (abundancia > 0)
#       * prevalence_prop: proporción de muestras del grupo donde aparece
#       * mean_relative_abundance: abundancia relativa media en el grupo
#   - Añadir la taxonomía y exportar la tabla como TSV.
#
# Requiere:
#   - ps_relabund  (phyloseq con abundancias relativas por muestra)
#   - metadata con columna Condition_Substrate

# Extraer matriz de abundancias relativas (filas = muestras, columnas = OTUs)
otu_rel <- as(otu_table(ps_relabund), "matrix")
if (taxa_are_rows(ps_relabund)) {
  # Convertimos a samples x OTUs para que las columnas sean OTUs
  otu_rel <- t(otu_rel)
}
otu_rel <- as.data.frame(otu_rel)

# Metadata alineada
meta_rel <- as(sample_data(ps_relabund), "data.frame")
meta_rel <- meta_rel[rownames(otu_rel), , drop = FALSE]

if (!"Condition_Substrate" %in% colnames(meta_rel)) {
  stop("Column 'Condition_Substrate' is missing in metadata for prevalence calculation.")
}

# ---------- Función para calcular prevalencia por grupo ----------

calc_prev_abund_by_group <- function(otu_mat, groups, group_name = "Group") {
  groups <- factor(groups)
  
  out_list <- lapply(levels(groups), function(g) {
    idx  <- groups == g
    subm <- otu_mat[idx, , drop = FALSE]   # filas = muestras del grupo
    n_samp <- nrow(subm)
    
    # conteo de presencia en el grupo
    prev_count <- colSums(subm > 0, na.rm = TRUE)
    prev_prop  <- ifelse(n_samp > 0, prev_count / n_samp, NA_real_)
    
    # abundancia relativa media (ya estamos en escala relativa)
    mean_rel   <- colMeans(subm, na.rm = TRUE)
    
    # Tabla base
    df <- data.frame(
      OTU                     = colnames(subm),
      n_samples               = n_samp,
      prevalence_count        = as.numeric(prev_count),
      prevalence_prop         = as.numeric(prev_prop),
      mean_relative_abundance = as.numeric(mean_rel),
      stringsAsFactors        = FALSE
    )
    
    # Añadimos la columna del grupo con el nombre deseado
    df[[group_name]] <- g
    
    # Reordenamos para que el grupo quede primero
    df <- df[, c(group_name, setdiff(names(df), group_name))]
    df
  })
  
  do.call(rbind, out_list)
}

# ---------- Cálculo por Condition_Substrate ----------

prev_cond_sub <- calc_prev_abund_by_group(
  otu_mat    = otu_rel,
  groups     = meta_rel$Condition_Substrate,
  group_name = "Condition_Substrate"
)

# Añadimos taxonomía
tax_df_prev <- as.data.frame(tax_table(ps_relabund))
tax_df_prev$OTU <- rownames(tax_df_prev)

prev_cond_sub_tax <- merge(
  prev_cond_sub,
  tax_df_prev,
  by   = "OTU",
  all.x = TRUE,
  sort  = FALSE
)

# ---------- Exportar tabla ----------

write.table(
  prev_cond_sub_tax,
  file = file.path(output_dir,
                   "H1H2_prevalence_meanRelAbund_by_Condition_Substrate.tsv"),
  sep       = "\t",
  quote     = FALSE,
  row.names = FALSE
)


############################################################
# 3.2.6 PREVALENCE & MEAN RELATIVE ABUNDANCE
#       BY Site (todos los sitios por separado)
############################################################
# Objetivo:
#   - Para cada OTU, en cada Site:
#       * n_samples: número de muestras en ese sitio
#       * prevalence_count: en cuántas muestras del sitio aparece (abundancia > 0)
#       * prevalence_prop: proporción de muestras del sitio donde aparece
#       * mean_relative_abundance: abundancia relativa media en el sitio
#   - Añadir taxonomía
#   - Exportar:
#       (1) tabla completa
#       (2) top N OTUs por sitio (por prevalencia, desempate por abundancia)

# ---------- 1. Extraer abundancias relativas y metadata alineada ----------

otu_rel_site <- as(otu_table(ps_relabund), "matrix")
if (taxa_are_rows(ps_relabund)) {
  otu_rel_site <- t(otu_rel_site)  # filas = muestras, columnas = OTUs
}
otu_rel_site <- as.data.frame(otu_rel_site)

meta_rel_site <- as(sample_data(ps_relabund), "data.frame")
meta_rel_site <- meta_rel_site[rownames(otu_rel_site), , drop = FALSE]

if (!"Site" %in% colnames(meta_rel_site)) {
  stop("Column 'Site' is missing in metadata for site-level prevalence calculation.")
}

# ---------- 2. Función genérica para prevalencia por grupo (redefinible sin problema) ----------

calc_prev_abund_by_group <- function(otu_mat, groups, group_name = "Group") {
  groups <- factor(groups)
  
  out_list <- lapply(levels(groups), function(g) {
    idx  <- groups == g
    subm <- otu_mat[idx, , drop = FALSE]   # filas = muestras del grupo
    n_samp <- nrow(subm)
    
    # Conteo de presencia en el grupo
    prev_count <- colSums(subm > 0, na.rm = TRUE)
    prev_prop  <- ifelse(n_samp > 0, prev_count / n_samp, NA_real_)
    
    # Abundancia relativa media (ya estamos en escala relativa)
    mean_rel   <- colMeans(subm, na.rm = TRUE)
    
    df <- data.frame(
      OTU                     = colnames(subm),
      n_samples               = n_samp,
      prevalence_count        = as.numeric(prev_count),
      prevalence_prop         = as.numeric(prev_prop),
      mean_relative_abundance = as.numeric(mean_rel),
      stringsAsFactors        = FALSE
    )
    
    df[[group_name]] <- g
    df <- df[, c(group_name, setdiff(names(df), group_name))]
    df
  })
  
  do.call(rbind, out_list)
}

# ---------- 3. Calcular prevalencia y abundancia relativa media por Site ----------

prev_site <- calc_prev_abund_by_group(
  otu_mat    = otu_rel_site,
  groups     = meta_rel_site$Site,
  group_name = "Site"
)

# ---------- 4. Añadir taxonomía ----------

tax_df_site <- as.data.frame(tax_table(ps_relabund))
tax_df_site$OTU <- rownames(tax_df_site)

prev_site_tax <- merge(
  prev_site,
  tax_df_site,
  by   = "OTU",
  all.x = TRUE,
  sort  = FALSE
)

# ---------- 5. Exportar tabla completa (todos los OTUs, todos los sitios) ----------

write.table(
  prev_site_tax,
  file = file.path(output_dir,
                   "H1H2_prevalence_meanRelAbund_by_Site_FULL.tsv"),
  sep       = "\t",
  quote     = FALSE,
  row.names = FALSE
)

# ---------- 6. TOP N OTUs por sitio (por prevalencia, luego abundancia relativa) ----------

library(dplyr)

topN <- 30   # puedes cambiar este valor si quieres top 20, top 50, etc.

prev_site_tax_top <- prev_site_tax %>%
  dplyr::group_by(Site) %>%
  dplyr::arrange(
    dplyr::desc(prevalence_prop),
    dplyr::desc(mean_relative_abundance),
    .by_group = TRUE
  ) %>%
  dplyr::slice_head(n = topN) %>%
  dplyr::ungroup()

write.table(
  prev_site_tax_top,
  file = file.path(output_dir,
                   "H1H2_prevalence_meanRelAbund_by_Site_TOP30.tsv"),
  sep       = "\t",
  quote     = FALSE,
  row.names = FALSE
)



############################################################
# PREVALENCE & MEAN RELATIVE ABUNDANCE – GLOBAL (TODAS LAS MUESTRAS)
############################################################
# Objetivo:
#   - Calcular, para cada OTU en TODO el dataset:
#       * n_samples_total        = número total de muestras
#       * prevalence_count       = en cuántas muestras aparece (abundancia > 0)
#       * prevalence_prop        = proporción de muestras donde aparece
#       * mean_relative_abundance = abundancia relativa media global
#   - Ordenar primero por prevalencia (mayor a menor) y luego por abundancia.
#   - Extraer, por ejemplo, los OTUs presentes en las 12 muestras (core total).

# 1) Matriz de abundancias relativas (samples x OTUs)
otu_rel_all <- as(otu_table(ps_relabund), "matrix")
if (taxa_are_rows(ps_relabund)) {
  otu_rel_all <- t(otu_rel_all)  # filas = muestras, columnas = OTUs
}
otu_rel_all <- as.data.frame(otu_rel_all)

# Número total de muestras
n_samples_total <- nrow(otu_rel_all)

# 2) Cálculo de prevalencia y abundancia relativa media global
prev_count_all <- colSums(otu_rel_all > 0, na.rm = TRUE)
prev_prop_all  <- prev_count_all / n_samples_total
mean_rel_all   <- colMeans(otu_rel_all, na.rm = TRUE)

prev_global <- data.frame(
  OTU                     = colnames(otu_rel_all),
  n_samples_total         = n_samples_total,
  prevalence_count        = as.numeric(prev_count_all),
  prevalence_prop         = as.numeric(prev_prop_all),
  mean_relative_abundance = as.numeric(mean_rel_all),
  stringsAsFactors        = FALSE
)

# 3) Añadir taxonomía
tax_df_global <- as.data.frame(tax_table(ps_relabund))
tax_df_global$OTU <- rownames(tax_df_global)

prev_global_tax <- merge(
  prev_global,
  tax_df_global,
  by   = "OTU",
  all.x = TRUE,
  sort  = FALSE
)

# 4) Ordenar por prevalencia (primero) y por abundancia (segundo)
library(dplyr)

prev_global_sorted <- prev_global_tax %>%
  arrange(
    dplyr::desc(prevalence_count),
    dplyr::desc(mean_relative_abundance)
  )

# Exportar tabla completa ordenada por prevalencia
write.table(
  prev_global_sorted,
  file = file.path(output_dir, "GLOBAL_prevalence_meanRelAbund_sorted.tsv"),
  sep       = "\t",
  quote     = FALSE,
  row.names = FALSE
)

# 5) OTUs presentes en TODAS las muestras (core total: prevalencia = n_samples_total)
core_global <- prev_global_sorted %>%
  filter(prevalence_count == n_samples_total)

write.table(
  core_global,
  file = file.path(output_dir, "GLOBAL_core_OTUs_prevalence_eq_allSamples.tsv"),
  sep       = "\t",
  quote     = FALSE,
  row.names = FALSE
)

# 6) (Opcional) Top N por prevalencia (aunque no estén en las 12 muestras)
topN_global <- 30  # cámbialo a 30, 100, etc. si quieres
prev_global_topN <- prev_global_sorted %>%
  slice_head(n = topN_global)

write.table(
  prev_global_topN,
  file = file.path(output_dir, "GLOBAL_prevalence_topN_OTUs.tsv"),
  sep       = "\t",
  quote     = FALSE,
  row.names = FALSE
)


############################################################
# 3.3 BETA DIVERSITY & COMMUNITY STRUCTURE (H1+H2)
############################################################

# 3.3.1 Hellinger transform & Bray–Curtis

otu_mat <- as(otu_table(ps), "matrix")
if (taxa_are_rows(ps)) {
  otu_mat <- t(otu_mat)  # rows = samples, cols = OTUs
}

# Hellinger transformation
otu_hell <- decostand(otu_mat, method = "hellinger")

# Metadata aligned with otu_hell
meta_df <- as(sample_data(ps), "data.frame")
meta_df <- meta_df[rownames(otu_hell), , drop = FALSE]

# Bray–Curtis dissimilarity
dist_bray <- vegdist(otu_hell, method = "bray")

bray_mat <- as.matrix(dist_bray)
write.table(
  bray_mat,
  file = file.path(output_dir, "H1H2_Distances_Bray_Curtis.tsv"),
  sep = "\t",
  quote = FALSE,
  col.names = NA
)

# 3.3.2 PERMANOVA & dispersion (Substrate * Condition)

adonis_res <- adonis2(
  dist_bray ~ Substrate * Condition,
  data = meta_df,
  permutations = 999
)

disp_substrate <- betadisper(dist_bray, meta_df$Substrate)
disp_condition <- betadisper(dist_bray, meta_df$Condition)

permute_disp_substrate <- anova(disp_substrate)
permute_disp_condition <- anova(disp_condition)

sink(file.path(output_dir, "H1H2_beta_PERMANOVA_and_dispersion.txt"))
cat("PERMANOVA (Substrate * Condition) – combined test of H1 and H2:\n\n")
print(adonis_res)

cat("\nMultivariate dispersion by Substrate:\n\n")
print(permute_disp_substrate)

cat("\nMultivariate dispersion by Condition:\n\n")
print(permute_disp_condition)
sink()


############################################################
# 3.3.2 PERMANOVA & dispersion (Substrate * Condition)
# + Build Table 3 for manuscript
############################################################

# PERMANOVA
adonis_res <- adonis2(
  dist_bray ~ Substrate * Condition,
  data = meta_df,
  permutations = 999
)

# Multivariate dispersion (betadisper)
disp_substrate <- betadisper(dist_bray, meta_df$Substrate)
disp_condition <- betadisper(dist_bray, meta_df$Condition)

anova_disp_substrate <- anova(disp_substrate)
anova_disp_condition <- anova(disp_condition)

# Save textual outputs (as you already do)
sink(file.path(output_dir, "H1H2_beta_PERMANOVA_and_dispersion.txt"))
cat("PERMANOVA (Substrate * Condition) – combined test of H1 and H2:\n\n")
print(adonis_res)

cat("\nMultivariate dispersion by Substrate:\n\n")
print(anova_disp_substrate)

cat("\nMultivariate dispersion by Condition:\n\n")
print(anova_disp_condition)
sink()

############################################################
# Build Table 3 (PERMANOVA + betadisper) and export
############################################################

# --- PERMANOVA table clean ---
perm_tab <- as.data.frame(adonis_res)
perm_tab$Term <- rownames(perm_tab)

perm_clean <- perm_tab[, c("Term", "Df", "R2", "F", "Pr(>F)")]
colnames(perm_clean) <- c("Term", "Df", "R2", "F", "p.value")
perm_clean$Test <- "PERMANOVA"

# Keep rows you want in the paper table
perm_clean <- perm_clean[perm_clean$Term %in% c(
  "Substrate",
  "Condition",
  "Substrate:Condition",
  "Residual"
), ]

# --- Betadisper tables clean ---
bd_sub_tab <- as.data.frame(anova_disp_substrate)
bd_cond_tab <- as.data.frame(anova_disp_condition)

# In betadisper anova tables, the first row is "Groups"
bd_sub_row <- data.frame(
  Test    = "Betadisper",
  Term    = "Substrate",
  Df      = bd_sub_tab$Df[1],
  R2      = NA,
  F       = bd_sub_tab$`F value`[1],
  p.value = bd_sub_tab$`Pr(>F)`[1]
)

bd_cond_row <- data.frame(
  Test    = "Betadisper",
  Term    = "Condition",
  Df      = bd_cond_tab$Df[1],
  R2      = NA,
  F       = bd_cond_tab$`F value`[1],
  p.value = bd_cond_tab$`Pr(>F)`[1]
)

# Combine all into Table 3
table3 <- rbind(
  perm_clean[, c("Test","Term","Df","R2","F","p.value")],
  bd_sub_row,
  bd_cond_row
)

# Nice rounding for manuscript
table3$R2 <- ifelse(is.na(table3$R2), NA, round(table3$R2, 3))
table3$F  <- ifelse(is.na(table3$F),  NA, round(table3$F, 3))

# Keep p-values readable (3 decimals) but preserve very small values as "<0.001"
table3$p.value <- ifelse(
  is.na(table3$p.value),
  NA,
  ifelse(table3$p.value < 0.001, "<0.001", sprintf("%.3f", table3$p.value))
)

# Export
write.table(
  table3,
  file = file.path(output_dir, "Table3_PERMANOVA_Betadisper.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.csv(
  table3,
  file = file.path(output_dir, "Table3_PERMANOVA_Betadisper.csv"),
  row.names = FALSE
)

cat("Table 3 exported to output_dir as TSV and CSV.\n")




# # 3.3.3 NMDS (Bray–Curtis)
# 
# set.seed(123)
# nmds <- metaMDS(dist_bray, k = 2, trymax = 100)
# nmds_stress <- nmds$stress
# 
# nmds_scores <- as.data.frame(scores(nmds))
# nmds_scores$Sample_ID <- rownames(nmds_scores)
# nmds_scores <- cbind(nmds_scores, meta_df)
# 
# p_H1H2_nmds <- ggplot(nmds_scores,
#                       aes(x = NMDS1, y = NMDS2,
#                           color = Condition, shape = Substrate)) +
#   geom_point(size = 3) +
#   scale_color_manual(values = condition_colors) +
#   scale_shape_manual(values = substrate_shapes) +
#   theme_bw() +
#   coord_equal() +
#   ggtitle(paste0("NMDS (Bray–Curtis) – Stress = ",
#                  round(nmds_stress, 3)))
# 
# ggsave(
#   filename = file.path(output_dir, "H1H2_NMDS_condition_substrate_with_SampleID.pdf"),
#   plot = p_H1H2_nmds,
#   width = 7, height = 6
# )

# 3.3.4 Hierarchical clustering (Bray–Curtis & Jaccard)

# Presence/absence matrix for Jaccard
comm_pa <- (otu_mat > 0) * 1
comm_pa <- as.matrix(comm_pa)

dist_jacc <- vegdist(comm_pa, method = "jaccard", binary = TRUE)

jacc_mat <- as.matrix(dist_jacc)
write.table(
  jacc_mat,
  file = file.path(output_dir, "H1H2_Distances_Jaccard.tsv"),
  sep = "\t",
  quote = FALSE,
  col.names = NA
)

hc_bray <- hclust(dist_bray, method = "ward.D2")
hc_jacc <- hclust(dist_jacc, method = "ward.D2")

dend_bray <- as.dendrogram(hc_bray)
dend_jacc <- as.dendrogram(hc_jacc)

substrate_branch_colors <- c(
  "Soil"   = "sienna4",
  "Litter" = "darkolivegreen4"
)

substrate_vec <- meta_df$Substrate
names(substrate_vec) <- rownames(meta_df)

dend_bray_col <- color_branches(
  dend_bray,
  clusters = substrate_vec,
  col      = substrate_branch_colors
)
dend_jacc_col <- color_branches(
  dend_jacc,
  clusters = substrate_vec,
  col      = substrate_branch_colors
)

condition_vec <- meta_df$Condition
names(condition_vec) <- rownames(meta_df)

labels_colors(dend_bray_col) <- condition_colors[
  condition_vec[order.dendrogram(dend_bray_col)]
]
labels_colors(dend_jacc_col) <- condition_colors[
  condition_vec[order.dendrogram(dend_jacc_col)]
]

# Bray–Curtis dendrogram
pdf(file.path(output_dir, "H1H2_Clustering_BrayCurtis_dendrogram.pdf"),
    width = 10, height = 8)
plot(dend_bray_col,
     main = "Bray–Curtis clustering\nBranches = Substrate, labels = Condition",
     ylab = "Bray–Curtis distance")
legend("topright",
       legend = c("Mature", "Disturbed", "Plantation",
                  "Soil branches", "Litter branches"),
       col = c(condition_colors["Mature"],
               condition_colors["Disturbed"],
               condition_colors["Plantation"],
               substrate_branch_colors["Soil"],
               substrate_branch_colors["Litter"]),
       pch = c(15, 15, 15, NA, NA),
       lty = c(NA, NA, NA, 1, 1),
       bty = "n")
dev.off()

# Jaccard dendrogram
pdf(file.path(output_dir, "H1H2_Clustering_Jaccard_dendrogram.pdf"),
    width = 10, height = 8)
plot(dend_jacc_col,
     main = "Jaccard clustering\nBranches = Substrate, labels = Condition",
     ylab = "Jaccard distance")
legend("topright",
       legend = c("Mature", "Disturbed", "Plantation",
                  "Soil branches", "Litter branches"),
       col = c(condition_colors["Mature"],
               condition_colors["Disturbed"],
               condition_colors["Plantation"],
               substrate_branch_colors["Soil"],
               substrate_branch_colors["Litter"]),
       pch = c(15, 15, 15, NA, NA),
       lty = c(NA, NA, NA, 1, 1),
       bty = "n")
dev.off()

tree_bray <- as.phylo(hc_bray)
tree_jacc <- as.phylo(hc_jacc)

write.tree(
  phy  = tree_bray,
  file = file.path(output_dir, "H1H2_tree_BrayCurtis.newick")
)
write.tree(
  phy  = tree_jacc,
  file = file.path(output_dir, "H1H2_tree_Jaccard.newick")
)

# 3.3.5 Baselga partition (Condition_Substrate)

ps_to_pa <- function(ps_sub) {
  comm <- as(otu_table(ps_sub), "matrix")
  if (taxa_are_rows(ps_sub)) {
    comm <- t(comm)
  }
  comm <- as.data.frame(comm)
  comm[] <- lapply(comm, as.numeric)
  # Remove OTUs with zero total abundance
  comm <- comm[, colSums(comm) > 0, drop = FALSE]
  # Presence/absence
  comm_pa_sub <- (comm > 0) * 1
  return(as.data.frame(comm_pa_sub))
}

calc_baselga <- function(ps_sub) {
  if (nsamples(ps_sub) < 2) {
    return(c(beta.SOR = NA, beta.SIM = NA, beta.SNE = NA))
  }
  comm_pa_sub <- ps_to_pa(ps_sub)
  bmulti <- beta.multi(comm_pa_sub)
  return(c(
    beta.SOR = bmulti$beta.SOR,
    beta.SIM = bmulti$beta.SIM,
    beta.SNE = bmulti$beta.SNE
  ))
}

ps_nonempty <- ps
ps_nonempty <- prune_samples(sample_sums(ps_nonempty) > 0, ps_nonempty)
ps_nonempty <- prune_taxa(taxa_sums(ps_nonempty) > 0, ps_nonempty)

# Overall Baselga metrics (all samples together)
baselga_overall_vals <- calc_baselga(ps_nonempty)
baselga_overall <- data.frame(
  Group    = "All_samples",
  beta.SOR = baselga_overall_vals["beta.SOR"],
  beta.SIM = baselga_overall_vals["beta.SIM"],
  beta.SNE = baselga_overall_vals["beta.SNE"]
)
write.table(
  baselga_overall,
  file = file.path(output_dir, "H1H2_Baselga_overall.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# Baselga by Condition_Substrate (combined structure H1+H2)
cond_sub_levels <- sort(unique(sample_data(ps_nonempty)$Condition_Substrate))

res_cond_sub <- lapply(cond_sub_levels, function(cs) {
  idx   <- sample_data(ps_nonempty)$Condition_Substrate == cs
  ps_cs <- prune_samples(idx, ps_nonempty)
  vals  <- calc_baselga(ps_cs)
  data.frame(
    Condition_Substrate = cs,
    beta.SOR            = vals["beta.SOR"],
    beta.SIM            = vals["beta.SIM"],
    beta.SNE            = vals["beta.SNE"]
  )
})

baselga_by_cond_sub <- do.call(rbind, res_cond_sub)
write.table(
  baselga_by_cond_sub,
  file = file.path(output_dir, "H1H2_Baselga_by_Condition_Substrate.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# 3.3.6 Visualisation of Baselga components – 2D scatter (turnover vs nestedness)

df_2d <- baselga_by_cond_sub |>
  tidyr::separate(
    col   = Condition_Substrate,
    into  = c("Condition", "Substrate"),
    sep   = "_",
    remove = FALSE
  )
df_2d$Shared <- 1 - df_2d$beta.SOR

p_baselga_2d <- ggplot(df_2d,
                       aes(x = beta.SIM, y = beta.SNE,
                           color = Condition, shape = Substrate,
                           size = Shared)) +
  geom_point() +
  scale_color_manual(values = condition_colors) +
  theme_bw() +
  xlab("Turnover (βSIM)") +
  ylab("Nestedness (βSNE)") +
  labs(size = "Shared similarity\n(1 - βSOR)") +
  ggtitle("Baselga components – turnover vs nestedness")

ggsave(
  filename = file.path(output_dir, "H1H2_Baselga_components_2D_scatter.pdf"),
  plot = p_baselga_2d,
  width = 7, height = 6
)











############################################################
# 3.4 INDICATOR SPECIES (indicspecies) – H1+H2 combined
# FIXED VERSION:
#   - Prevent indicators for combinations of groups (max.order = 1)
#   - Prevent repeated "species" within each group Top5 (deduplicate by species)
# Exports:
#   1) Text summary
#   2) All significant indicators (p <= 0.05) + taxonomy
#   3) Indicators by group (Excel: one sheet per group)
#   4) TOP 5 global
#   5) TOP 5 per group (Table 2)
############################################################

# Required packages
library(indicspecies)
library(permute)
library(openxlsx)

# -----------------------------
# EXPECTED OBJECTS IN MEMORY
# -----------------------------
# otu_mat   : community matrix (samples x OTUs), numeric
# meta_df   : metadata data.frame with rownames = sample IDs
# tax       : taxonomy data.frame/matrix with rownames = OTU IDs
# output_dir: folder path where outputs are written (character)

# -----------------------------
# 0) BASIC CHECKS
# -----------------------------
if (!exists("otu_mat")) stop("Object 'otu_mat' not found.")
if (!exists("meta_df")) stop("Object 'meta_df' not found.")
if (!exists("tax")) stop("Object 'tax' not found.")
if (!exists("output_dir")) stop("Object 'output_dir' not found.")

if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Ensure samples align between OTU matrix and metadata
stopifnot(all(rownames(otu_mat) == rownames(meta_df)))

# -----------------------------
# 1) GROUPING FACTOR
# -----------------------------
if (!"Condition_Substrate" %in% colnames(meta_df)) {
  stop("Column 'Condition_Substrate' is not present in metadata (meta_df).")
}

group_factor <- meta_df$Condition_Substrate
if (any(is.na(group_factor))) stop("Missing values in Condition_Substrate.")
group_factor <- factor(group_factor)
group_levels <- levels(group_factor)

# -----------------------------
# 2) COMMUNITY MATRIX FOR multipatt()
# -----------------------------
otu_mat_ind <- as.data.frame(otu_mat)
otu_mat_ind[] <- lapply(otu_mat_ind, as.numeric)

# -----------------------------
# 3) RUN INDVAL (IndVal.g)
# IMPORTANT: max.order = 1 => indicators ONLY for single groups (no combinations)
# -----------------------------
set.seed(123)
indval_res <- multipatt(
  otu_mat_ind,
  cluster   = group_factor,
  func      = "IndVal.g",
  control   = how(nperm = 999),
  max.order = 1
)

# -----------------------------
# 4) SAVE TEXT SUMMARY
# -----------------------------
sink(file.path(output_dir, "H1H2_indicator_species_summary.txt"))
print(summary(indval_res, indvalcomp = TRUE))
sink()

# -----------------------------
# 5) BUILD RESULTS TABLE
# -----------------------------
ind_table <- as.data.frame(indval_res$sign)
ind_table$OTU <- rownames(ind_table)
ind_table <- ind_table[, c("OTU", setdiff(colnames(ind_table), "OTU"))]

if (!"p.value" %in% colnames(ind_table)) stop("Missing 'p.value' in ind_table.")
if (!"stat" %in% colnames(ind_table)) stop("Missing 'stat' in ind_table.")

# Significant indicators (p <= 0.05)
ind_sig <- ind_table[ind_table$p.value <= 0.05, , drop = FALSE]

# Export empty and stop if none
if (nrow(ind_sig) == 0) {
  write.table(
    ind_sig,
    file = file.path(output_dir, "H1H2_indicator_species_significant.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
  cat("No significant indicator species at p <= 0.05.\n")
} else {
  
  # -----------------------------
  # 6) ADD TAXONOMY (left join by OTU)
  # -----------------------------
  tax_df <- as.data.frame(tax)
  tax_df$OTU <- rownames(tax_df)
  
  # Keep order stable: match() instead of merge() (merge can reorder)
  ind_sig_tax <- ind_sig
  idx <- match(ind_sig_tax$OTU, tax_df$OTU)
  tax_matched <- tax_df[idx, , drop = FALSE]
  tax_matched$OTU <- NULL
  ind_sig_tax <- cbind(ind_sig_tax, tax_matched)
  
  # Export all significant indicators (with taxonomy)
  write.table(
    ind_sig_tax,
    file = file.path(output_dir, "H1H2_indicator_species_significant.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
  
  # -----------------------------
  # 7) GROUP MEMBERSHIP COLUMNS
  # multipatt uses "s.<level>" columns
  # -----------------------------
  group_cols_expected <- paste0("s.", group_levels)
  group_cols <- intersect(group_cols_expected, colnames(ind_sig_tax))
  
  if (length(group_cols) == 0) {
    stop(
      "No group membership columns found.\n",
      "Expected something like: ", paste(group_cols_expected, collapse = ", "), "\n",
      "But ind_sig_tax has: ", paste(colnames(ind_sig_tax), collapse = ", ")
    )
  }
  
  # -----------------------------
  # 8) Helper: deduplicate by species (or OTU if species missing)
  # -----------------------------
  pick_unique_by_species <- function(df) {
    # Prefer species column if present and not all NA
    if ("species" %in% colnames(df)) {
      key <- df$species
      key[is.na(key) | key == ""] <- df$OTU[is.na(key) | key == ""]
      df$SpeciesKey <- key
    } else {
      df$SpeciesKey <- df$OTU
    }
    
    # Rank by stat desc, p.value asc
    df <- df[order(-df$stat, df$p.value), , drop = FALSE]
    
    # Keep best row per SpeciesKey
    df <- df[!duplicated(df$SpeciesKey), , drop = FALSE]
    
    df$SpeciesKey <- NULL
    df
  }
  
  # -----------------------------
  # 9) INDICATORS BY GROUP (FULL LIST, sorted)
  # -----------------------------
  indicator_list <- list()
  for (grp in group_cols) {
    sub_grp <- ind_sig_tax[ind_sig_tax[[grp]] == 1, , drop = FALSE]
    if (nrow(sub_grp) == 0) next
    sub_grp <- sub_grp[order(-sub_grp$stat, sub_grp$p.value), , drop = FALSE]
    indicator_list[[sub("^s\\.", "", grp)]] <- sub_grp
  }
  
  # -----------------------------
  # 10) EXPORT EXCEL (ALL + BY GROUP)
  # -----------------------------
  wb <- createWorkbook()
  addWorksheet(wb, "All_Significant")
  writeData(wb, "All_Significant", ind_sig_tax)
  
  if (length(indicator_list) > 0) {
    for (grp_name in names(indicator_list)) {
      sheet_name <- gsub("[^A-Za-z0-9_]", "_", grp_name)
      addWorksheet(wb, sheet_name)
      writeData(wb, sheet_name, indicator_list[[grp_name]])
    }
  }
  saveWorkbook(
    wb,
    file = file.path(output_dir, "H1H2_indicator_species_by_group.xlsx"),
    overwrite = TRUE
  )
  
  # -----------------------------
  # 11) TOP 5 GLOBAL (deduplicated by species)
  # -----------------------------
  top_global <- pick_unique_by_species(ind_sig_tax)
  top5_global <- head(top_global, 5)
  
  write.table(
    top5_global,
    file = file.path(output_dir, "H1H2_indicator_species_TOP5_global.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
  
  # -----------------------------
  # 12) TOP 5 PER GROUP (deduplicated by species)
  # -----------------------------
  top5_by_group <- do.call(rbind, lapply(names(indicator_list), function(grp_name) {
    sub_grp <- indicator_list[[grp_name]]
    if (nrow(sub_grp) == 0) return(NULL)
    
    sub_grp <- pick_unique_by_species(sub_grp)
    sub_grp <- head(sub_grp, 5)
    sub_grp$Group <- grp_name
    sub_grp
  }))
  
  if (!is.null(top5_by_group) && nrow(top5_by_group) > 0) {
    top5_by_group <- top5_by_group[, c("Group", setdiff(colnames(top5_by_group), "Group"))]
    
    write.table(
      top5_by_group,
      file = file.path(output_dir, "H1H2_indicator_species_TOP5_by_group.tsv"),
      sep = "\t", quote = FALSE, row.names = FALSE
    )
    
    # Optional: this can be your Table 2
    write.table(
      top5_by_group,
      file = file.path(output_dir, "Table2_Indicator_species_TOP5_by_group.tsv"),
      sep = "\t", quote = FALSE, row.names = FALSE
    )
  }
  
  # -----------------------------
  # 13) Summary counts per group
  # -----------------------------
  summary_df <- data.frame(
    Group        = names(indicator_list),
    N_indicators = sapply(indicator_list, nrow),
    stringsAsFactors = FALSE
  )
  write.table(
    summary_df,
    file = file.path(output_dir, "H1H2_indicator_species_group_summary.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
  
  cat("Indicator species analysis complete.\n")
  cat("Outputs written to: ", output_dir, "\n")
}







############################################################
# 4. H3 – ENVIRONMENTAL DRIVERS (db-RDA / CAP, CORRELATIONS, RADAR)
############################################################

# Select environmental variables
env_vars <- meta_df |>
  dplyr::select(
    Tree_count       = Tree_count,
    Cover_area       = Cover_area,
    Temperature      = Temperature,
    Precipitation    = Precipitation,
    Humidity         = Humidity,
    pH               = pH,
    CO2              = CO2,
    Enz_b_glucosid   = Enz_b_glucosid,
    Enz_polif_oxid   = Enz_polif_oxid,
    Enz_leuc_aminop  = Enz_leuc_aminop,
    Enz_fosfomon     = Enz_fosfomon
  )
env_vars <- as.data.frame(env_vars)
rownames(env_vars) <- rownames(meta_df)

# 4.1 Correlations including alpha diversity (Richness)

# Match Richness (alpha diversity) to the same samples as env_vars
rich_vector <- alpha_df$Richness[match(rownames(env_vars), rownames(alpha_df))]

# 4.1.1 Correlation matrix including Richness as additional variable

env_plus <- cbind(env_vars, Richness = rich_vector)

env_corr_plus <- cor(env_plus, method = "spearman", use = "pairwise.complete.obs")

pdf(file.path(output_dir, "H3_env_correlation_matrix_with_Richness.pdf"),
    width = 9, height = 9)
corrplot::corrplot(
  env_corr_plus,
  method = "color",
  type = "upper",
  tl.col = "black",
  addCoef.col = "black",
  number.cex = 0.6
)
dev.off()

# 4.1.2 Spearman correlations between each environmental variable and Richness (overall)

env_rich_cor <- sapply(env_vars, function(x)
  cor(x, rich_vector, method = "spearman", use = "pairwise.complete.obs")
)

env_rich_p <- sapply(env_vars, function(x) {
  tmp <- try(cor.test(x, rich_vector, method = "spearman"), silent = TRUE)
  if (inherits(tmp, "try-error")) return(NA_real_)
  tmp$p.value
})

env_rich_table <- data.frame(
  Variable   = names(env_rich_cor),
  rho        = as.numeric(env_rich_cor),
  p_value    = as.numeric(env_rich_p),
  stringsAsFactors = FALSE
)

write.table(
  env_rich_table,
  file = file.path(output_dir, "H3_env_vs_Richness_correlations_overall.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# 4.1.3 Spearman correlations between environmental variables and Richness, by Condition

corr_list_by_cond <- list()

for (cond in unique(meta_df$Condition)) {
  idx <- meta_df$Condition == cond
  
  # Need at least 3 samples per condition for meaningful correlations
  if (sum(idx) >= 3) {
    env_sub   <- env_vars[idx, , drop = FALSE]
    rich_sub  <- rich_vector[idx]
    
    cor_vec <- sapply(env_sub, function(x)
      cor(x, rich_sub, method = "spearman", use = "pairwise.complete.obs")
    )
    
    p_vec <- sapply(env_sub, function(x) {
      tmp <- try(cor.test(x, rich_sub, method = "spearman"), silent = TRUE)
      if (inherits(tmp, "try-error")) return(NA_real_)
      tmp$p.value
    })
    
    df_cond <- data.frame(
      Condition = cond,
      Variable  = names(cor_vec),
      rho       = as.numeric(cor_vec),
      p_value   = as.numeric(p_vec),
      stringsAsFactors = FALSE
    )
    
    corr_list_by_cond[[cond]] <- df_cond
  }
}

if (length(corr_list_by_cond) > 0) {
  env_rich_by_cond <- do.call(rbind, corr_list_by_cond)
  write.table(
    env_rich_by_cond,
    file = file.path(output_dir, "H3_env_vs_Richness_correlations_by_Condition.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
}

############################################################
# 4.X – db-RDA (CAP) with ABIOTIC/STRUCTURAL predictors only
#       (exclude enzymes from the constrained model)
############################################################

# --- 4.X.1 Define abiotic/structural predictors (NO enzymes) ---
env_abiotic <- meta_df |>
  dplyr::select(
    Tree_count    = Tree_count,
    Cover_area    = Cover_area,
    Temperature   = Temperature,
    Precipitation = Precipitation,
    Humidity      = Humidity,
    pH            = pH,
    CO2           = CO2
  )

env_abiotic <- as.data.frame(env_abiotic)
rownames(env_abiotic) <- rownames(meta_df)

# Optional: remove rows with NA in predictors (recommended for capscale)
keep <- complete.cases(env_abiotic)
if (sum(!keep) > 0) {
  message("Removing ", sum(!keep), " samples with NA in abiotic predictors for db-RDA.")
}
dist_bray_abio <- as.dist(as.matrix(dist_bray)[keep, keep])
env_abiotic2   <- env_abiotic[keep, , drop = FALSE]
meta_df2       <- meta_df[keep, , drop = FALSE]

# --- 4.X.2 Scale predictors (z-score) ---
env_abio_scaled <- scale(env_abiotic2)
env_abio_scaled_df <- as.data.frame(env_abio_scaled)

# --- 4.X.3 VIF-based filtering (optional but recommended) ---
all_vars_abio <- colnames(env_abio_scaled_df)
vif_threshold <- 10
removed_abio  <- c()

repeat {
  cap_tmp_abio <- capscale(dist_bray_abio ~ .,
                           data = env_abio_scaled_df[, all_vars_abio, drop = FALSE])
  vif_vals_abio <- vif.cca(cap_tmp_abio)
  
  max_vif <- max(vif_vals_abio)
  if (max_vif < vif_threshold) {
    break
  }
  var_drop <- names(vif_vals_abio)[which.max(vif_vals_abio)]
  removed_abio <- c(removed_abio, var_drop)
  all_vars_abio <- setdiff(all_vars_abio, var_drop)
  
  if (length(all_vars_abio) <= 1) break
}

write.table(
  data.frame(Selected_variable = all_vars_abio),
  file = file.path(output_dir, "H3_dbRDA_ABIOTIC_selected_variables.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

if (length(removed_abio) > 0) {
  write.table(
    data.frame(Removed_variable = removed_abio),
    file = file.path(output_dir, "H3_dbRDA_ABIOTIC_removed_by_VIF.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
}

# --- 4.X.4 Final abiotic db-RDA model ---
cap_abio <- capscale(
  dist_bray_abio ~ .,
  data = env_abio_scaled_df[, all_vars_abio, drop = FALSE]
)

# Global and term-wise tests
anova_abio_global <- anova(cap_abio, permutations = 999)
anova_abio_terms  <- anova(cap_abio, by = "terms", permutations = 999)

sink(file.path(output_dir, "H3_dbRDA_ABIOTIC_anova_results.txt"))
cat("Global db-RDA (abiotic/structural predictors only):\n\n")
print(anova_abio_global)
cat("\nTerms (abiotic predictors):\n\n")
print(anova_abio_terms)
sink()

# --- 4.X.5 Extract scores for plotting (sites + biplot arrows) ---
cap_abio_scores <- scores(cap_abio, display = c("sites", "bp"), choices = c(1, 2))

site_scores_abio <- as.data.frame(cap_abio_scores$sites)
site_scores_abio$Sample_ID <- rownames(site_scores_abio)

# Add metadata for aesthetics
site_scores_abio <- cbind(site_scores_abio, meta_df2[site_scores_abio$Sample_ID, , drop = FALSE])

env_arrows_abio <- as.data.frame(cap_abio_scores$biplot)
env_arrows_abio$Variable <- rownames(env_arrows_abio)

write.table(
  env_arrows_abio,
  file = file.path(output_dir, "H3_dbRDA_ABIOTIC_environmental_arrows.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

# --- 4.X.6 Plot abiotic db-RDA ---
arrow_mult <- 1.0  # adjust if arrows are too short/long

p_cap_abio <- ggplot(site_scores_abio,
                     aes(x = CAP1, y = CAP2,
                         color = Condition, shape = Substrate)) +
  geom_point(size = 3) +
  scale_color_manual(values = condition_colors) +
  scale_shape_manual(values = substrate_shapes) +
  theme_bw() +
  coord_equal() +
  xlab("db-RDA1") +
  ylab("db-RDA2")

p_cap_abio_arrows <- p_cap_abio +
  geom_segment(
    data = env_arrows_abio,
    aes(x = 0, y = 0,
        xend = CAP1 * arrow_mult,
        yend = CAP2 * arrow_mult),
    arrow = grid::arrow(length = unit(0.2, "cm")),
    inherit.aes = FALSE
  ) +
  geom_text(
    data = env_arrows_abio,
    aes(x = CAP1 * arrow_mult * 1.08,
        y = CAP2 * arrow_mult * 1.08,
        label = Variable),
    size = 3,
    inherit.aes = FALSE
  ) +
  ggtitle("db-RDA (Bray–Curtis) constrained by abiotic predictors")

ggsave(
  filename = file.path(output_dir, "H3_dbRDA_ABIOTIC_sites_with_env_arrows.pdf"),
  plot = p_cap_abio_arrows,
  width = 7, height = 6
)



# --- Optional: fit enzyme vectors passively (do NOT constrain the ordination) ---
enz_vars <- meta_df2 |>
  dplyr::select(
    Enz_b_glucosid  = Enz_b_glucosid,
    Enz_polif_oxid  = Enz_polif_oxid,
    Enz_leuc_aminop = Enz_leuc_aminop,
    Enz_fosfomon    = Enz_fosfomon
  )

enz_vars <- as.data.frame(enz_vars)
rownames(enz_vars) <- rownames(meta_df2)

# envfit onto cap_abio ordination
set.seed(123)
fit_enz <- envfit(cap_abio, enz_vars, permutations = 999)

# Extract significant vectors (optional)
fit_df <- as.data.frame(scores(fit_enz, display = "vectors"))
fit_df$Variable <- rownames(fit_df)
fit_df$p_value  <- fit_enz$vectors$pvals

write.table(
  fit_df,
  file = file.path(output_dir, "H3_dbRDA_ABIOTIC_envfit_enzymes.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

# Add enzyme arrows to the same plot (e.g., only p <= 0.05)
fit_sig <- subset(fit_df, p_value <= 0.05)

if (nrow(fit_sig) > 0) {
  p_cap_abio_arrows_enz <- p_cap_abio_arrows +
    geom_segment(
      data = fit_sig,
      aes(x = 0, y = 0,
          xend = CAP1 * arrow_mult,
          yend = CAP2 * arrow_mult),
      arrow = grid::arrow(length = unit(0.2, "cm")),
      linetype = 2,
      inherit.aes = FALSE
    ) +
    geom_text(
      data = fit_sig,
      aes(x = CAP1 * arrow_mult * 1.08,
          y = CAP2 * arrow_mult * 1.08,
          label = paste0(Variable, " (p=", signif(p_value, 2), ")")),
      size = 3,
      inherit.aes = FALSE
    ) +
    ggtitle("db-RDA abiotic + enzyme vectors (passive envfit)")
  
  ggsave(
    filename = file.path(output_dir, "H3_dbRDA_ABIOTIC_plus_envfit_ENZ.pdf"),
    plot = p_cap_abio_arrows_enz,
    width = 7, height = 6
  )
}




############################################################
# 4.X – Variation partitioning (Abiotic vs Enzymatic)
############################################################

############################################################
# H3 – VARIATION PARTITIONING (vegan::varpart)
# Goal:
#   Quantify how much of the fungal community variation is explained by:
#     (A) Abiotic + stand-structure predictors
#     (B) Enzymatic activity predictors
#   including:
#     [a] Unique fraction explained by A
#     [b] Shared fraction explained by A and B
#     [c] Unique fraction explained by B
#     [d] Unexplained (residual) fraction
#
# Requirements:
#   - You already created:
#       otu_hell  : Hellinger-transformed community matrix (samples x OTUs)
#       meta_df   : metadata data.frame aligned to otu_hell rownames
#       output_dir: output folder path (string)
#
# Notes:
#   - varpart() expects a community matrix suitable for linear methods.
#     Hellinger transform is recommended for community composition.
#   - We scale predictors (z-score) so variables are comparable.
#   - We remove samples with missing values in ANY predictor.
#   - We export: (1) txt summary, (2) fractions table, (3) Venn-style PDF plot,
#     and (4) permutation tests for each block and unique fractions.
############################################################

# Packages
library(vegan)
library(dplyr)

############################################################
# 1) DEFINE PREDICTOR SETS (BLOCKS)
############################################################

# --- Block A: abiotic + stand structure (edit names if needed) ---
env_abiotic <- meta_df %>%
  dplyr::select(
    Tree_count,
    Cover_area,
    Temperature,
    Precipitation,
    Humidity,
    pH,
    CO2
  )

# --- Block B: enzymatic activities ---
env_enzymes <- meta_df %>%
  dplyr::select(
    Enz_b_glucosid,
    Enz_polif_oxid,
    Enz_leuc_aminop,
    Enz_fosfomon
  )

############################################################
# 2) ALIGN SAMPLES + REMOVE MISSING VALUES
############################################################

# Ensure rownames match between community and metadata
stopifnot(all(rownames(otu_hell) == rownames(meta_df)))

# Keep only complete cases across BOTH blocks
keep <- complete.cases(env_abiotic, env_enzymes)

if (sum(!keep) > 0) {
  message("Variation partitioning: removing ", sum(!keep),
          " samples due to NA values in predictors.")
}

comm_hell <- otu_hell[keep, , drop = FALSE]
envA      <- env_abiotic[keep, , drop = FALSE]
envB      <- env_enzymes[keep, , drop = FALSE]

############################################################
# 3) SCALE PREDICTORS (Z-SCORE)
############################################################

envA_sc <- as.data.frame(scale(envA))
envB_sc <- as.data.frame(scale(envB))

############################################################
# 4) VARIATION PARTITIONING
############################################################

vp <- varpart(comm_hell, envA_sc, envB_sc)

# Save the full printed object
sink(file.path(output_dir, "H3_variation_partitioning_varpart_full.txt"))
cat("### Variation partitioning (varpart)\n")
cat("Response: Hellinger-transformed OTU table (samples x OTUs)\n")
cat("Block A: Abiotic + stand structure\n")
cat("Block B: Enzymatic activities\n\n")
print(vp)
sink()

############################################################
# 5) EXPORT FRACTIONS TABLE (Adjusted R2 fractions)
############################################################
# vegan stores the fractions in vp$part$indfract (individual fractions)
# Rows correspond to fractions [a], [b], [c], [d] as described by plot(vp)

fractions_df <- as.data.frame(vp$part$indfract)
fractions_df$Fraction <- rownames(fractions_df)

# Make it tidy and explicit
fractions_df <- fractions_df %>%
  dplyr::select(Fraction, everything())

write.table(
  fractions_df,
  file = file.path(output_dir, "H3_variation_partitioning_fractions.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

############################################################
# 6) SAVE VENN-STYLE PLOT
############################################################

pdf(file.path(output_dir, "H3_variation_partitioning_plot.pdf"),
    width = 6.5, height = 6.5)

plot(
  vp,
  bg = c("skyblue", "orange"),
  Xnames = c("Abiotic", "Enzymatic")
)

dev.off()

############################################################
# 7) PERMUTATION TESTS (Significance of blocks and unique fractions)
############################################################
# We test:
#   - Full effect of A (ignoring B)
#   - Full effect of B (ignoring A)
#   - Unique effect of A given B (partial RDA)
#   - Unique effect of B given A (partial RDA)
#
# IMPORTANT:
# - These are permutation tests of constrained ordination models.
# - Use the same comm_hell used in varpart.
############################################################

############################################################
# 7) PERMUTATION TESTS (Correct partial RDA with Condition())
# Fix:
#   Use Condition() inside the formula to ensure proper partialling-out.
#   This avoids the issue where A|B == A full (and B|A == B full).
############################################################


# Safety: ensure these exist from your varpart workflow
stopifnot(exists("comm_hell"), exists("envA_sc"), exists("envB_sc"))

# Make sure predictors are data.frames (recommended for vegan formulas)
envA_df <- as.data.frame(envA_sc)
envB_df <- as.data.frame(envB_sc)

# Convert conditioning sets to matrices for Condition()
condA_mat <- as.matrix(envA_df)
condB_mat <- as.matrix(envB_df)

set.seed(123)

# --- Full models ---
rda_A_full <- rda(comm_hell ~ ., data = envA_df)
rda_B_full <- rda(comm_hell ~ ., data = envB_df)

anova_A_full <- anova.cca(rda_A_full, permutations = 999)
anova_B_full <- anova.cca(rda_B_full, permutations = 999)

R2adj_A_full <- RsquareAdj(rda_A_full)$adj.r.squared
R2adj_B_full <- RsquareAdj(rda_B_full)$adj.r.squared

# --- Unique fractions via partial RDA (IMPORTANT: Condition() in formula) ---
# Unique A | B
rda_A_unique <- rda(comm_hell ~ . + Condition(condB_mat), data = envA_df)
anova_A_unique <- anova.cca(rda_A_unique, permutations = 999)
R2adj_A_unique <- RsquareAdj(rda_A_unique)$adj.r.squared

# Unique B | A
rda_B_unique <- rda(comm_hell ~ . + Condition(condA_mat), data = envB_df)
anova_B_unique <- anova.cca(rda_B_unique, permutations = 999)
R2adj_B_unique <- RsquareAdj(rda_B_unique)$adj.r.squared

# --- Export results ---
sink(file.path(output_dir, "H3_variation_partitioning_permutation_tests_FIXED.txt"))
cat("### Permutation tests (999 permutations) – FIXED partial RDA using Condition()\n\n")

cat("Block A (Abiotic) – full model:\n")
print(anova_A_full)
cat("\nAdjusted R2 (A full): ", R2adj_A_full, "\n\n", sep = "")

cat("Block B (Enzymatic) – full model:\n")
print(anova_B_full)
cat("\nAdjusted R2 (B full): ", R2adj_B_full, "\n\n", sep = "")

cat("Unique effect of A | B (partial RDA):\n")
print(anova_A_unique)
cat("\nAdjusted R2 (A unique): ", R2adj_A_unique, "\n\n", sep = "")

cat("Unique effect of B | A (partial RDA):\n")
print(anova_B_unique)
cat("\nAdjusted R2 (B unique): ", R2adj_B_unique, "\n\n", sep = "")

cat("Sanity check (these should usually be TRUE if there is shared variance):\n")
cat(" - A_unique < A_full ? ", R2adj_A_unique < R2adj_A_full, "\n", sep = "")
cat(" - B_unique < B_full ? ", R2adj_B_unique < R2adj_B_full, "\n", sep = "")

sink()

message("✅ Fixed partial RDAs completed. See: H3_variation_partitioning_permutation_tests_FIXED.txt")



############################################################
# 8) OPTIONAL: QUICK SANITY CHECK OUTPUT TO CONSOLE
############################################################

message("✅ Variation partitioning completed.")
message("Outputs written to: ", normalizePath(output_dir))
message(" - H3_variation_partitioning_varpart_full.txt")
message(" - H3_variation_partitioning_fractions.tsv")
message(" - H3_variation_partitioning_plot.pdf")
message(" - H3_variation_partitioning_permutation_tests.txt")






############################################################
# 4.X – VARIABLE-SPECIFIC EFFECTS (ANOVA BY TERMS)
# Evaluates which specific variables within each block
# significantly explain community composition.
############################################################

# ----------------------------------------------------------
# 1) FULL ABIOTIC MODEL (A full)
# ----------------------------------------------------------

rda_A_full <- rda(
  comm_hell ~ Tree_count + Cover_area + Temperature +
    Precipitation + Humidity + pH + CO2,
  data = envA_df
)

anova_A_full_terms <- anova(
  rda_A_full,
  by = "terms",
  permutations = 999
)


# ----------------------------------------------------------
# 2) FULL ENZYMATIC MODEL (B full)
# ----------------------------------------------------------

rda_B_full <- rda(
  comm_hell ~ Enz_b_glucosid + Enz_polif_oxid +
    Enz_leuc_aminop + Enz_fosfomon,
  data = envB_df
)

anova_B_full_terms <- anova(
  rda_B_full,
  by = "terms",
  permutations = 999
)


# ----------------------------------------------------------
# 3) PARTIAL MODEL A | B
# Abiotic effects controlling for enzymatic block
# ----------------------------------------------------------

rda_A_partial <- rda(
  comm_hell ~ Tree_count + Cover_area + Temperature +
    Precipitation + Humidity + pH + CO2 +
    Condition(condB_mat),
  data = envA_df
)

anova_A_partial_terms <- anova(
  rda_A_partial,
  by = "terms",
  permutations = 999
)


# ----------------------------------------------------------
# 4) PARTIAL MODEL B | A
# Enzymatic effects controlling for abiotic block
# ----------------------------------------------------------

rda_B_partial <- rda(
  comm_hell ~ Enz_b_glucosid + Enz_polif_oxid +
    Enz_leuc_aminop + Enz_fosfomon +
    Condition(condA_mat),
  data = envB_df
)

anova_B_partial_terms <- anova(
  rda_B_partial,
  by = "terms",
  permutations = 999
)


# ----------------------------------------------------------
# 5) SAVE ALL RESULTS TO FILE
# ----------------------------------------------------------

sink(file.path(output_dir, "H3_variable_specific_anova_by_terms.txt"))

cat("########################################################\n")
cat("VARIABLE-SPECIFIC PERMUTATION TESTS (999 permutations)\n")
cat("########################################################\n\n")

cat("----- FULL ABIOTIC MODEL (A full) -----\n\n")
print(anova_A_full_terms)

cat("\n\n----- FULL ENZYMATIC MODEL (B full) -----\n\n")
print(anova_B_full_terms)

cat("\n\n----- PARTIAL MODEL A | B (Abiotic unique) -----\n\n")
print(anova_A_partial_terms)

cat("\n\n----- PARTIAL MODEL B | A (Enzymatic unique) -----\n\n")
print(anova_B_partial_terms)

sink()

############################################################
# END VARIABLE-SPECIFIC TESTS
############################################################












# 4.1.4 Spearman correlations between environmental variables and Richness,
#       by Condition_Substrate (exploratory)

corr_list_by_cs <- list()

for (cs in unique(meta_df$Condition_Substrate)) {
  idx <- meta_df$Condition_Substrate == cs
  
  # We allow n >= 2, but keep n in the output and treat as exploratory
  if (sum(idx) >= 2) {
    env_sub   <- env_vars[idx, , drop = FALSE]
    rich_sub  <- rich_vector[idx]
    
    # rho values
    cor_vec <- sapply(env_sub, function(x)
      cor(x, rich_sub, method = "spearman", use = "pairwise.complete.obs")
    )
    
    # p-values (will be unstable for n = 2–3, interpret with caution)
    p_vec <- sapply(env_sub, function(x) {
      tmp <- try(cor.test(x, rich_sub, method = "spearman"), silent = TRUE)
      if (inherits(tmp, "try-error")) return(NA_real_)
      tmp$p.value
    })
    
    df_cs <- data.frame(
      Condition_Substrate = cs,
      n_samples           = sum(idx),
      Variable            = names(cor_vec),
      rho                 = as.numeric(cor_vec),
      p_value             = as.numeric(p_vec),
      stringsAsFactors    = FALSE
    )
    
    corr_list_by_cs[[cs]] <- df_cs
  }
}

if (length(corr_list_by_cs) > 0) {
  env_rich_by_cs <- do.call(rbind, corr_list_by_cs)
  write.table(
    env_rich_by_cs,
    file = file.path(output_dir, "H3_env_vs_Richness_correlations_by_Condition_Substrate.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
}

# 4.1.5 Radar of correlations (Richness vs env vars) by Condition_Substrate
#       Colors = Condition (H2), Line type = Substrate (H1)

if (exists("env_rich_by_cs") && nrow(env_rich_by_cs) > 0) {
  
  # Wide matrix: rows = Condition_Substrate, columns = Variables, values = rho
  corr_wide_cs <- env_rich_by_cs |>
    dplyr::select(Condition_Substrate, Variable, rho) |>
    tidyr::pivot_wider(
      names_from  = Variable,
      values_from = rho
    )
  
  # Preserve Condition_Substrate order
  rownames_cs <- corr_wide_cs$Condition_Substrate
  
  # Numeric matrix of correlations
  corr_mat_cs <- as.data.frame(corr_wide_cs[, -1, drop = FALSE])
  rownames(corr_mat_cs) <- rownames_cs
  
  # Replace NA correlations (e.g. no variation) with 0 for plotting
  corr_mat_cs[is.na(corr_mat_cs)] <- 0
  
  # Use theoretical Spearman range [-1, 1] for the radar axes
  corr_radar_scaled_cs <- rbind(
    rep(1,  ncol(corr_mat_cs)),  # max per axis
    rep(-1, ncol(corr_mat_cs)),  # min per axis
    corr_mat_cs
  )
  
  # Split Condition_Substrate into Condition and Substrate
  cs_info <- data.frame(Condition_Substrate = rownames_cs) |>
    tidyr::separate(
      col   = Condition_Substrate,
      into  = c("Condition", "Substrate"),
      sep   = "_",
      remove = FALSE
    )
  
  # Color and line-type maps
  cond_color_map <- c(
    "Mature"     = "blue",
    "Disturbed"  = "red",
    "Plantation" = "yellow"
  )
  
  subs_lty_map <- c(
    "Soil"   = 1,  # solid
    "Litter" = 2   # dashed
  )
  
  # Colors and line types in the same order as rows of corr_mat_cs
  cols_corr_cs <- cond_color_map[cs_info$Condition]
  ltys_corr_cs <- subs_lty_map[cs_info$Substrate]
  
  # Radar plot of correlations (PDF)
  pdf(file.path(output_dir, "H3_Richness_env_correlation_radar_by_Condition_Substrate.pdf"),
      width = 9, height = 9)
  fmsb::radarchart(
    corr_radar_scaled_cs,
    axistype    = 1,
    pcol        = cols_corr_cs,
    plwd        = 3,
    plty        = ltys_corr_cs,
    cglcol      = "grey80",
    cglty       = 1,
    vlcex       = 0.7,
    # Labels explicitly in correlation scale [-1, 1]
    caxislabels = c("-1.0", "-0.5", "0", "0.5", "1.0"),
    axislabcol  = "black",
    title       = "Spearman correlations (Richness vs env vars)\nby Condition_Substrate"
  )
  
  # Legend for Condition (colors)
  legend("topright",
         legend = c("Mature", "Disturbed", "Plantation"),
         col    = cond_color_map[c("Mature", "Disturbed", "Plantation")],
         lty    = 1,
         lwd    = 3,
         bty    = "n",
         title  = "Condition")
  
  # Legend for Substrate (line types)
  legend("topleft",
         legend = c("Soil", "Litter"),
         col    = "black",
         lty    = c(1, 2),
         lwd    = 2,
         bty    = "n",
         title  = "Substrate")
  dev.off()
}

# 4.2 Correlation matrices of environmental variables (INCLUDING Richness) by forest condition

for (cond in unique(meta_df$Condition)) {
  idx <- meta_df$Condition == cond
  
  # Need at least 3 samples per condition for meaningful correlations
  if (sum(idx) >= 3) {
    # Environmental variables + Richness for this condition
    env_sub  <- env_vars[idx, , drop = FALSE]
    rich_sub <- rich_vector[idx]
    
    env_plus_cond <- cbind(env_sub, Richness = rich_sub)
    
    env_corr_cond <- cor(env_plus_cond,
                         method = "spearman",
                         use = "pairwise.complete.obs")
    
    pdf(file.path(output_dir,
                  paste0("H3_env_correlation_by_Condition_", cond, ".pdf")),
        width = 9, height = 9)
    corrplot::corrplot(
      env_corr_cond,
      method = "color",
      type = "upper",
      tl.col = "black",
      addCoef.col = "black",
      number.cex = 0.6,
      main = paste("Environmental correlations (incl. Richness) –", cond)
    )
    dev.off()
  }
}

# 4.3 Automatic VIF-based variable selection for db-RDA

# Standardise (z-score) for db-RDA; note that Richness is not used as predictor here
env_scaled <- scale(env_vars)
env_scaled_df <- as.data.frame(env_scaled)

all_vars <- colnames(env_scaled_df)
vif_threshold <- 10
removed_vars <- c()

repeat {
  cap_tmp <- capscale(dist_bray ~ ., data = env_scaled_df[, all_vars, drop = FALSE])
  vif_values <- vif.cca(cap_tmp)
  
  vif_table <- data.frame(
    Variable = names(vif_values),
    VIF      = as.numeric(vif_values)
  )
  write.table(
    vif_table,
    file = file.path(output_dir, "H3_env_VIF_values_current_iteration.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  
  max_vif <- max(vif_values)
  if (max_vif < vif_threshold) {
    cat("All VIF values are below", vif_threshold, "– stopping variable selection.\n")
    break
  } else {
    var_to_drop <- names(vif_values)[which.max(vif_values)]
    cat("Dropping variable", var_to_drop,
        "with VIF =", round(max_vif, 2), "\n")
    removed_vars <- c(removed_vars, var_to_drop)
    all_vars <- setdiff(all_vars, var_to_drop)
    if (length(all_vars) <= 1) {
      cat("Only one variable left after VIF filtering. Stopping.\n")
      break
    }
  }
}

# Final db-RDA model
cap_final <- capscale(
  dist_bray ~ .,
  data = env_scaled_df[, all_vars, drop = FALSE]
)

# Final VIF values
final_vif <- vif.cca(cap_final)
final_vif_table <- data.frame(
  Variable = names(final_vif),
  VIF      = as.numeric(final_vif)
)
write.table(
  final_vif_table,
  file = file.path(output_dir, "H3_env_VIF_values_final.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# Removed variables (if any)
if (length(removed_vars) > 0) {
  removed_df <- data.frame(Removed_variable = removed_vars)
  write.table(
    removed_df,
    file = file.path(output_dir, "H3_env_VIF_removed_variables.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
}

# Selected variables
selected_df <- data.frame(Selected_variable = all_vars)
write.table(
  selected_df,
  file = file.path(output_dir, "H3_env_VIF_selected_variables.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# Global and term-wise tests
anova_global <- anova(cap_final, permutations = 999)
anova_terms  <- anova(cap_final, by = "terms", permutations = 999)

sink(file.path(output_dir, "H3_dbRDA_anova_results.txt"))
cat("Global db-RDA (CAP) test:\n\n")
print(anova_global)

cat("\ndb-RDA terms (environmental variables):\n\n")
print(anova_terms)
sink()

# Scores for sites and environmental vectors
cap_scores <- scores(
  cap_final,
  display = c("sites", "bp"),
  choices = c(1, 2)
)

site_scores <- as.data.frame(cap_scores$sites)
site_scores <- cbind(site_scores, meta_df)

env_arrows <- as.data.frame(cap_scores$biplot)
env_arrows$Variable <- rownames(env_arrows)
write.table(
  env_arrows,
  file = file.path(output_dir, "H3_dbRDA_environmental_arrows.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# Plot db-RDA (CAP) with sites + environmental vectors
p_H3_cap <- ggplot(site_scores,
                   aes(x = CAP1, y = CAP2,
                       color = Condition, shape = Substrate)) +
  geom_point(size = 3) +
  scale_color_manual(values = condition_colors) +
  scale_shape_manual(values = substrate_shapes) +
  theme_bw() +
  coord_equal() +
  xlab("db-RDA1") +
  ylab("db-RDA2")

arrow_mult <- 1.0

p_H3_cap_arrows <- p_H3_cap +
  geom_segment(
    data = env_arrows,
    aes(x = 0, y = 0,
        xend = CAP1 * arrow_mult,
        yend = CAP2 * arrow_mult),
    arrow = arrow(length = unit(0.2, "cm")),
    inherit.aes = FALSE
  ) +
  geom_text(
    data = env_arrows,
    aes(x = CAP1 * arrow_mult * 1.1,
        y = CAP2 * arrow_mult * 1.1,
        label = Variable),
    size = 3,
    inherit.aes = FALSE
  )

ggsave(
  filename = file.path(output_dir, "H3_dbRDA_sites_with_env_arrows.pdf"),
  plot = p_H3_cap_arrows,
  width = 7, height = 6
)

############################################################
# END OF SCRIPT
############################################################
