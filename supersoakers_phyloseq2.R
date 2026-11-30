# ==============================================================================
# SCRIPT 2: DOWNSTREAM ANALYSIS & VISUALIZATION (Supersoakers Group)
# ==============================================================================

#setwd("H:/My Drive/Classes/Cure Lab Fall 2026/dataset/by_groups/Supersoakers")


# ==============================================================================
# STEP 1: LOAD LIBRARIES & PHYLOSEQ OBJECT
# ==============================================================================
library(tidyverse) 
library(phyloseq)  
library(picante)   
library(microbiome) # Required for aggregate_rare() and plot_composition()

# Load the phyloseq object created in Script 1
in_dir <- "dada2_results_Supersoakers"
ss_ps <- readRDS(file.path(in_dir, "SS_phyloseq_obj.rds"))

# ------------------------------------------------------------------------------
# REORDER EXPERIMENTAL TREATMENTS FOR PLOTTING
# ------------------------------------------------------------------------------
sample_data(ss_ps)$Treatment <- factor(
  sample_data(ss_ps)$Treatment, 
  levels = c("GAB", "GBB", "GCB")
)

cat("--- PHYLOSEQ DATASET SUMMARY ---\n")
print(ss_ps)
cat("\n")


# ==============================================================================
# STEP 2: SEQUENCING DEPTH EVALUATION BY TREATMENT
# ==============================================================================
ss_sample_counts <- sample_sums(ss_ps)

cat("--- SEQUENCING DEPTH SUMMARY ---\n")
cat("Min reads per sample:   ", min(ss_sample_counts), "\n")
cat("Median reads per sample:", median(ss_sample_counts), "\n")
cat("Mean reads per sample:  ", round(mean(ss_sample_counts), 2), "\n")
cat("Max reads per sample:   ", max(ss_sample_counts), "\n\n")

ss_df_seq_depth <- data.frame(
  Sample    = names(ss_sample_counts),
  Reads     = ss_sample_counts,
  Treatment = sample_data(ss_ps)$Treatment
)

# Plot using the custom factor order (GAB, GBB, GCB)
ss_p_depth <- ggplot(ss_df_seq_depth, aes(x = Treatment, y = Reads, fill = Treatment)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8, color = "black") +
  geom_jitter(width = 0.12, size = 2.5, alpha = 0.75) +
  labs(
    title    = "Sequencing Depth Variation Across Treatments",
    subtitle = "Post-QC sequence read yield per experimental treatment",
    x        = "Treatment",
    y        = "Total Read Count per Sample"
  ) +
  theme_bw() +
  theme(legend.position = "none")

print(ss_p_depth)


# ==============================================================================
# STEP 3: ALPHA DIVERSITY (Rarefied to Equal Sequencing Depth)
# ==============================================================================
set.seed(42)
ss_ps_rare <- rarefy_even_depth(ss_ps, rngseed = 42, verbose = FALSE)

ss_alpha_standard <- suppressWarnings(
  estimate_richness(ss_ps_rare, measures = c("Observed", "Shannon"))
)

ss_otu_matrix <- as(otu_table(ss_ps_rare), "matrix")
if (taxa_are_rows(ss_ps_rare)) {
  ss_otu_matrix <- t(ss_otu_matrix)
}

ss_faith_pd <- pd(ss_otu_matrix, phy_tree(ss_ps_rare), include.root = TRUE)

ss_alpha_diversity_summary <- ss_alpha_standard %>%
  mutate(
    Faith_PD  = ss_faith_pd$PD,
    Treatment = sample_data(ss_ps_rare)$Treatment
  )

cat("--- ALPHA DIVERSITY METRICS TABLE (RAREFIED) ---\n")
print(ss_alpha_diversity_summary)
cat("\n")

ss_df_alpha_long <- ss_alpha_diversity_summary %>%
  rownames_to_column(var = "Sample") %>%
  pivot_longer(
    cols      = c("Observed", "Shannon", "Faith_PD"),
    names_to  = "Metric",
    values_to = "Value"
  )

# Ensure Treatment is leveled in the melted dataframe
ss_df_alpha_long$Treatment <- factor(
  ss_df_alpha_long$Treatment, 
  levels = c("GAB", "GBB", "GCB")
)

ss_p_alpha <- ggplot(ss_df_alpha_long, aes(x = Treatment, y = Value, fill = Treatment)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.75, color = "black") +
  geom_jitter(width = 0.15, size = 2.5, alpha = 0.85) +
  facet_wrap(~ Metric, scales = "free_y") +
  theme_bw() +
  theme(
    axis.text.x     = element_text(angle = 45, hjust = 1, size = 10),
    legend.position = "none",
    strip.text      = element_text(face = "bold", size = 11)
  ) +
  labs(
    title    = "Alpha Diversity Metrics Across Treatments",
    subtitle = "Richness (Observed), Evenness/Diversity (Shannon), and Phylogenetic Diversity (Faith's PD)",
    x        = "Treatment",
    y        = "Metric Score"
  )

print(ss_p_alpha)


# ==============================================================================
# STEP 4: BETA DIVERSITY (PCoA on Relative Abundance Bray-Curtis)
# ==============================================================================
ss_ps_rel <- transform_sample_counts(ss_ps, function(x) x / sum(x))

ss_dist_bray <- phyloseq::distance(ss_ps_rel, method = "bray")
ss_ordination_bray <- ordinate(ss_ps_rel, method = "PCoA", distance = ss_dist_bray)

ss_p_beta <- plot_ordination(ss_ps_rel, ss_ordination_bray, color = "Treatment") +
  geom_point(size = 4.5, alpha = 0.85) +
  stat_ellipse(type = "t", linetype = 2, alpha = 0.5) +
  theme_bw() +
  labs(
    title    = "Beta Diversity: PCoA of Bray-Curtis Dissimilarity",
    subtitle = "Computed on relative abundance profiles across treatments",
    color    = "Treatment"
  ) +
  theme(
    plot.title   = element_text(size = 12, face = "bold"),
    legend.title = element_text(face = "bold")
  )

print(ss_p_beta)

# ==============================================================================
# STEP 5: TAXONOMIC COMPOSITION PLOTS (Phylum, Order, Family)
# ==============================================================================

# Transform counts to relative abundance once to use for all three plots
ss_ps_rel <- transform_sample_counts(ss_ps, function(x) x / sum(x))

# ------------------------------------------------------------------------------
# 1. PHYLUM LEVEL PLOT (5% Threshold)
# ------------------------------------------------------------------------------
ss_ps_phylum <- tax_glom(ss_ps_rel, taxrank = "Phylum", NArm = FALSE)
ss_df_phylum <- psmelt(ss_ps_phylum)

ss_df_phylum <- ss_df_phylum %>%
  mutate(
    Phylum = ifelse(is.na(Phylum), "Unclassified", as.character(Phylum)),
    Phylum = gsub("^[a-z]__", "", Phylum)
  )

rare_phyla <- ss_df_phylum %>%
  group_by(Phylum) %>%
  summarize(Mean_Abundance = mean(Abundance), .groups = "drop") %>%
  filter(Mean_Abundance < 0.05) %>%
  pull(Phylum)

ss_df_phylum <- ss_df_phylum %>%
  mutate(Phylum = ifelse(Phylum %in% rare_phyla, "Others < 5%", Phylum)) %>%
  group_by(Sample, Treatment, Phylum) %>%
  summarize(Abundance = sum(Abundance), .groups = "drop")

ordered_phyla <- c(setdiff(unique(ss_df_phylum$Phylum), "Others < 5%"), "Others < 5%")
ss_df_phylum$Phylum <- factor(ss_df_phylum$Phylum, levels = ordered_phyla)

ss_p_phylum <- ggplot(ss_df_phylum, aes(x = Sample, y = Abundance, fill = Phylum)) +
  geom_bar(stat = "identity", position = "stack", width = 1, color = NA) +
  facet_grid(~ Treatment, scales = "free_x", space = "free_x") + 
  xlab("Samples") + ylab("Relative Abundance") +
  scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0.01)) +
  theme_bw() + 
  theme(
    axis.text.x = element_blank(), axis.ticks.x = element_blank(),
    strip.text = element_text(face = "bold", size = 15),
    legend.position = "right", legend.key.size = unit(0.75, "cm"),
    legend.text = element_text(size = 12), panel.spacing = unit(0.2, "lines")
  ) +
  guides(fill = guide_legend(ncol = 2))

print(ss_p_phylum)


# ------------------------------------------------------------------------------
# 2. ORDER LEVEL PLOT (2% Threshold)
# ------------------------------------------------------------------------------
ss_ps_order <- tax_glom(ss_ps_rel, taxrank = "Order", NArm = FALSE)
ss_df_order <- psmelt(ss_ps_order)

ss_df_order <- ss_df_order %>%
  mutate(
    Order = ifelse(is.na(Order), "Unclassified", as.character(Order)),
    Order = gsub("^[a-z]__", "", Order)
  )

rare_orders <- ss_df_order %>%
  group_by(Order) %>%
  summarize(Mean_Abundance = mean(Abundance), .groups = "drop") %>%
  filter(Mean_Abundance < 0.02) %>%
  pull(Order)

ss_df_order <- ss_df_order %>%
  mutate(Order = ifelse(Order %in% rare_orders, "Others < 2%", Order)) %>%
  group_by(Sample, Treatment, Order) %>%
  summarize(Abundance = sum(Abundance), .groups = "drop")

ordered_orders <- c(setdiff(unique(ss_df_order$Order), "Others < 2%"), "Others < 2%")
ss_df_order$Order <- factor(ss_df_order$Order, levels = ordered_orders)

ss_p_order <- ggplot(ss_df_order, aes(x = Sample, y = Abundance, fill = Order)) +
  geom_bar(stat = "identity", position = "stack", width = 1, color = NA) +
  facet_grid(~ Treatment, scales = "free_x", space = "free_x") + 
  xlab("Samples") + ylab("Relative Abundance") +
  scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0.01)) +
  theme_bw() + 
  theme(
    axis.text.x = element_blank(), axis.ticks.x = element_blank(),
    strip.text = element_text(face = "bold", size = 11),
    legend.position = "right", legend.key.size = unit(0.5, "cm"),
    legend.text = element_text(size = 9), panel.spacing = unit(0.2, "lines")
  ) +
  guides(fill = guide_legend(ncol = 2))

print(ss_p_order)


# ------------------------------------------------------------------------------
# 3. FAMILY LEVEL PLOT (1% Threshold, With Custom Colors)
# ------------------------------------------------------------------------------
ss_ps_fam <- tax_glom(ss_ps_rel, taxrank = "Family", NArm = FALSE)
ss_df_fam <- psmelt(ss_ps_fam)

ss_df_fam <- ss_df_fam %>%
  mutate(
    Family = ifelse(is.na(Family), "Unclassified", as.character(Family)),
    Family = gsub("^[a-z]__", "", Family)
  )

rare_families <- ss_df_fam %>%
  group_by(Family) %>%
  summarize(Mean_Abundance = mean(Abundance), .groups = "drop") %>%
  filter(Mean_Abundance < 0.01) %>%
  pull(Family)

ss_df_fam <- ss_df_fam %>%
  mutate(Family = ifelse(Family %in% rare_families, "Others < 1%", Family)) %>%
  group_by(Sample, Treatment, Family) %>%
  summarize(Abundance = sum(Abundance), .groups = "drop")

ordered_families <- c(setdiff(unique(ss_df_fam$Family), "Others < 1%"), "Others < 1%")
ss_df_fam$Family <- factor(ss_df_fam$Family, levels = ordered_families)

custom_family_colors <- c(
  "67-14"                  = "#E31A1C", "Bacillaceae"            = "#1F78B4", 
  "Caulobacteraceae"       = "#33A02C", "Chitinophagaceae"       = "#FF7F00", 
  "Devosiaceae"            = "#6A3D9A", "Flavobacteriaceae"      = "#A6CEE3", 
  "Hyphomicrobiaceae"      = "#B2DF8A", "Isosphaeraceae"         = "#FDBF6F", 
  "JG30-KF-CM45"           = "#CAB2D6", "Microbacteriaceae"      = "#FB9A99", 
  "Microtrichaceae"        = "#FFFF99", "Nocardioidaceae"        = "#B15928", 
  "Paenibacillaceae"       = "#8DD3C7", "Pirellulaceae"          = "#BEBADA", 
  "Pseudomonadaceae"       = "#FB8072", "Pseudonocardiaceae"     = "#80B1D3", 
  "Rhizobiaceae"           = "#FDB462", "Rhodobacteraceae"       = "#B3DE69", 
  "Solirubrobacteraceae"   = "#FCCDE5", "Sphingomonadaceae"      = "#BC80BD", 
  "Staphylococcaceae"      = "#CCEBC5", "Thermoactinomycetaceae" = "#FFED6F", 
  "Trueperaceae"           = "#1B9E77", "Xanthomonadaceae"       = "#D95F02", 
  "Others < 1%"            = "darkgray"
)

ss_p_family <- ggplot(ss_df_fam, aes(x = Sample, y = Abundance, fill = Family)) +
  geom_bar(stat = "identity", position = "stack", width = 1, color = NA) +
  facet_grid(~ Treatment, scales = "free_x", space = "free_x") + 
  xlab("Samples") + ylab("Relative Abundance") +
  scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0.01)) +
  scale_fill_manual(values = custom_family_colors) + 
  theme_bw() + 
  theme(
    axis.text.x = element_blank(), axis.ticks.x = element_blank(),
    strip.text = element_text(face = "bold", size = 11),
    legend.position = "right", legend.key.size = unit(0.5, "cm"),
    legend.text = element_text(size = 9), panel.spacing = unit(0.2, "lines")
  ) +
  guides(fill = guide_legend(ncol = 2))

print(ss_p_family)

# ==============================================================================
# STEP 6: VENN DIAGRAM OF SHARED FAMILIES
# ==============================================================================

library(ggVennDiagram)

# 1. Re-melt the family-level phyloseq object to get all raw families 
# (Before the "Others < 1%" grouping was applied in Step 5)
ss_df_venn <- psmelt(ss_ps_fam)

# Clean Family names and handle NAs
ss_df_venn <- ss_df_venn %>%
  mutate(
    Family = ifelse(is.na(Family), "Unclassified", as.character(Family)),
    Family = gsub("^[a-z]__", "", Family)
  )

# 2. Calculate MEAN relative abundance for each family PER TREATMENT
venn_summary <- ss_df_venn %>%
  group_by(Treatment, Family) %>%
  summarize(Mean_Abundance = mean(Abundance), .groups = "drop")

# 3. Create a list of families present (Mean Abundance > 0) in each treatment
# Using exact custom order: "GAB", "GBB", "GCB"
treatment_levels <- c("GAB", "GBB", "GCB")

venn_list <- lapply(treatment_levels, function(trt) {
  venn_summary %>%
    filter(Treatment == trt & Mean_Abundance > 0) %>%
    pull(Family) %>%
    unique()
})
names(venn_list) <- treatment_levels

# 4. Generate the Venn Diagram
ss_p_venn <- ggVennDiagram(
  venn_list, 
  label_alpha = 0, # Removes the white background boxes behind the numbers
  set_color = "black"
) +
  scale_fill_gradient(low = "white", high = "#1F78B4") + # Adjust colors as desired
  labs(
    title = "Shared Taxonomic Families Across Treatments",
    subtitle = "Based on mean relative abundance > 0 per treatment group"
  ) +
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold", size = 12)
  )

print(ss_p_venn)

