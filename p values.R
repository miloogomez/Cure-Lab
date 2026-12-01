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


