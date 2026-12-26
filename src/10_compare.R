library(Seurat); library(ggplot2); library(dplyr)
# run from the repository root
cd8 <- readRDS("cd8.rds")

states <- c("1"="Effector memory-like", "2"="Naive/memory (TCF7+)",
            "3"="Exhausted (CXCL13+)", "4"="Exhausted-like (CTLA4+)",
            "5"="Stress-response", "6"="Cytotoxic effector",
            "7"="Interferon-responsive", "8"="Cytotoxic effector-memory",
            "9"="GZMK+ effector memory", "10"="Resident-like (ZNF683+)",
            "11"="XCL1+ GNG4+")
cd8$state <- unname(states[as.character(cd8$seurat_clusters)])

# one row per sample, one column per state
tab   <- table(cd8$sample, cd8$state)
keep  <- rownames(tab)[rowSums(tab) >= 20]     # need at least 20 CD8 cells
prop  <- prop.table(tab[keep, , drop = FALSE], 1)
sinfo <- unique(cd8@meta.data[, c("sample", "patient", "timepoint", "response")])
long  <- merge(as.data.frame(prop, responseName = "prop", stringsAsFactors = FALSE) %>%
                 rename(sample = Var1, state = Var2), sinfo, by = "sample")
write.csv(long, "cd8_state_proportions.csv", row.names = FALSE)

# samples kept per group
print(table(sinfo$timepoint[sinfo$sample %in% keep], sinfo$response[sinfo$sample %in% keep]))

# Wilcoxon rank-sum test per state, separately for Pre and Post
res <- long %>%
  group_by(timepoint, state) %>%
  summarise(median_R  = median(prop[response == "Responder"]),
            median_NR = median(prop[response == "Non-responder"]),
            p = tryCatch(wilcox.test(prop[response == "Responder"],
                                     prop[response == "Non-responder"])$p.value,
                         error = function(e) NA_real_), .groups = "drop") %>%
  group_by(timepoint) %>% mutate(padj = p.adjust(p, method = "BH"))
print(as.data.frame(res), digits = 3)
write.csv(res, "cd8_state_tests.csv", row.names = FALSE)

# figures
agg <- long %>% group_by(timepoint, response, state) %>%
  summarise(mean_prop = mean(prop), .groups = "drop")
f1 <- ggplot(agg, aes(response, mean_prop, fill = state)) +
  geom_col() + facet_wrap(~timepoint) + theme_classic() +
  labs(y = "Mean proportion of CD8 T cells", x = NULL)
f2 <- ggplot(subset(long, timepoint == "Pre"), aes(response, prop, colour = response)) +
  geom_boxplot(outlier.shape = NA) + geom_jitter(width = 0.15) +
  facet_wrap(~state, scales = "free_y") + theme_classic() +
  labs(y = "Proportion of CD8 T cells (one dot = one sample)")
f1; f2
ggsave("figures/cd8_states_stackedbar.png", f1, width = 9, height = 5, bg = "white")
ggsave("figures/cd8_states_pre_boxplots.png", f2, width = 12, height = 8, bg = "white")
