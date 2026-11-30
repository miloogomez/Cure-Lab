# ==============================================================================
# STEP 3B: NON-PARAMETRIC ALPHA DIVERSITY TESTS (KRUSKAL-WALLIS + DUNN)
# ==============================================================================
install.packages("rstatix")
library(rstatix)

alpha_metrics <- c("Observed", "Shannon", "Faith_PD")

# 1. Omnibus Kruskal-Wallis test for each metric
ss_kw_results <- ss_df_alpha_long %>%
  group_by(Metric) %>%
  kruskal_test(Value ~ Treatment) %>%
  mutate(p_adj_across_metrics = p.adjust(p, method = "BH")) %>%
  ungroup()

cat("--- KRUSKAL-WALLIS RESULTS BY METRIC ---\n")
print(ss_kw_results)
cat("\n")

#### Now beta diversity
# ==============================================================================
# STEP 4B: NON-PARAMETRIC BETA DIVERSITY TESTS (PERMANOVA + BETADISPER)
# ==============================================================================
library(vegan)

# Extract sample metadata aligned to cb_dist_bray
ss_meta_beta <- data.frame(sample_data(ss_ps_rel))
ss_meta_beta$Treatment <- factor(
  ss_meta_beta$Treatment,
  levels = c("GAB", "GBB", "GCB")
)

set.seed(42)

# 1. Omnibus PERMANOVA across Treatment (999 permutations)
ss_permanova <- adonis2(
  ss_dist_bray ~ Treatment,
  data = ss_meta_beta,
  permutations = 999
)

cat("--- PERMANOVA (BRAY-CURTIS ~ TREATMENT) ---\n")
print(ss_permanova)
cat("\n")


# ==============================================================================
# STEP 3: STATISTICAL ANALYSIS OF SEQUENCING DEPTH
# ==============================================================================

# Overall comparison among the three treatments
kw_test <- kruskal.test(Reads ~ Treatment, data = ss_df_seq_depth)

cat("--- KRUSKAL-WALLIS TEST ---\n")
print(kw_test)

# Pairwise Wilcoxon tests with Bonferroni correction
pairwise_test <- pairwise.wilcox.test(
  x = ss_df_seq_depth$Reads,
  g = ss_df_seq_depth$Treatment,
  p.adjust.method = "bonferroni",
  exact = FALSE
)

cat("\n--- PAIRWISE WILCOXON TESTS ---\n")
print(pairwise_test)


# ==============================================================================
# STEP 4: CALCULATE EFFECT SIZE (r) FOR EACH PAIRWISE COMPARISON
# ==============================================================================

# Install package if necessary
# install.packages("rstatix")

library(rstatix)

effect_sizes <- ss_df_seq_depth %>%
  pairwise_wilcox_test(
    Reads ~ Treatment,
    p.adjust.method = "bonferroni",
    exact = FALSE
  ) %>%
  mutate(
    N = map2_int(group1, group2, ~ sum(
      ss_df_seq_depth$Treatment %in% c(.x, .y)
    )),
    Z = qnorm(p / 2, lower.tail = FALSE),
    r = Z / sqrt(N)
  )

cat("\n--- PAIRWISE EFFECT SIZES (r) ---\n")
print(effect_sizes %>% select(group1, group2, p, p.adj, r))


# ==============================================================================
# STEP 5: INTERPRETATION OF EFFECT SIZE
# ==============================================================================

effect_sizes <- effect_sizes %>%
  mutate(
    Effect = case_when(
      r < 0.10 ~ "Negligible",
      r < 0.30 ~ "Small",
      r < 0.50 ~ "Medium",
      TRUE ~ "Large"
    )
  )

print(effect_sizes %>% select(group1, group2, p.adj, r, Effect))
