library(Seurat); library(dplyr); library(ggplot2)
# run from the repository root
cd8 <- readRDS("cd8.rds")

states <- c("1"="Effector memory-like", "2"="Naive/memory (TCF7+)",
            "3"="Exhausted (CXCL13+)", "4"="Exhausted-like (CTLA4+)",
            "5"="Stress-response", "6"="Cytotoxic effector",
            "7"="Interferon-responsive", "8"="Cytotoxic effector-memory",
            "9"="GZMK+ effector memory", "10"="Resident-like (ZNF683+)",
            "11"="XCL1+ GNG4+")
cd8$state <- unname(states[as.character(cd8$seurat_clusters)])
md <- cd8@meta.data

# ---- Steps 1-2: one Pre sample per patient ----
pre <- md %>% filter(timepoint == "Pre")
per_sample <- pre %>% count(patient, sample, response, name = "n_cd8")
print(per_sample)

one <- per_sample %>% filter(n_cd8 >= 20) %>%
  group_by(patient) %>% slice_max(n_cd8, n = 1, with_ties = FALSE) %>% ungroup()
print(table(one$response))          # patients per group
md1 <- pre %>% filter(sample %in% one$sample)

# exact permutation test (mean difference, Responder - Non-responder)
perm_p <- function(x, g) {
  r   <- g == "Responder"
  obs <- mean(x[r]) - mean(x[!r])
  idx <- combn(length(x), sum(r))
  d   <- apply(idx, 2, function(i) mean(x[i]) - mean(x[-i]))
  c(diff = obs, p_perm = mean(abs(d) >= abs(obs) - 1e-12))
}
auc <- function(x, g) {              # 0.5 = no difference
  r <- g == "Responder"
  unname(wilcox.test(x[r], x[!r], exact = FALSE)$statistic) / (sum(r) * sum(!r))
}

# ---- Step 3: state proportions ----
tab  <- table(md1$sample, md1$state)
prop <- as.data.frame.matrix(prop.table(tab, 1))
prop$sample <- rownames(prop)
prop <- merge(prop, one[, c("sample", "patient", "response")], by = "sample")

# ---- Steps 4-5: sample-level scores ----
sc <- md1 %>% group_by(sample) %>%
  summarise(Exhaustion = mean(Exhaustion), Cytotoxicity = mean(Cytotoxicity),
            Memory = mean(Memory), Interferon = mean(Interferon), .groups = "drop")
sc <- merge(sc, one[, c("sample", "patient", "response")], by = "sample")

# ---- Step 6: tests ----
feat <- c("Exhaustion", "Cytotoxicity", "Memory", "Interferon")
res_sc <- do.call(rbind, lapply(feat, function(f) {
  data.frame(feature = f, t(perm_p(sc[[f]], sc$response)),
             AUC = auc(sc[[f]], sc$response))
}))
sc_states <- c("Exhausted (CXCL13+)", "Naive/memory (TCF7+)", "Effector memory-like")
res_pr <- do.call(rbind, lapply(sc_states, function(s) {
  data.frame(feature = s, t(perm_p(prop[[s]], prop$response)),
             AUC = auc(prop[[s]], prop$response))
}))
res <- rbind(res_sc, res_pr)
print(res, digits = 3)
write.csv(res, "robustness_results.csv", row.names = FALSE)
write.csv(sc, "robustness_sample_scores.csv", row.names = FALSE)

# ---- figure ----
long <- tidyr::pivot_longer(sc, all_of(feat), names_to = "score", values_to = "value")
f <- ggplot(long, aes(response, value, colour = response)) +
  geom_boxplot(outlier.shape = NA) + geom_jitter(width = 0.15, size = 2) +
  facet_wrap(~score, scales = "free_y") + theme_classic() +
  labs(y = "Mean score per sample (one dot = one patient)", x = NULL)
f
ggsave("figures/robustness_scores.png", f, width = 9, height = 6, bg = "white")
