library(readxl); library(dplyr); library(ggplot2); library(tidyr)
# run from the repository root

# ---- 1. expression ----
expr <- as.data.frame(read_excel("data/GSE78220_PatientFPKM.xlsx"))
expr <- expr[!duplicated(expr$Gene), ]
m <- as.matrix(expr[, -1]); rownames(m) <- expr$Gene

# ---- 2. response labels from the series matrix ----
lines  <- readLines(gzfile("data/GSE78220_series_matrix.txt.gz"))
getrow <- function(pat) {
  x <- grep(pat, lines, value = TRUE)[1]
  x <- strsplit(x, "\t")[[1]][-1]
  gsub('^"|"$', "", x)
}
title <- getrow("^!Sample_title")
resp  <- sub(".*: ", "", getrow("anti-pd-1 response"))
print(table(resp))
grp <- ifelse(resp %in% c("Complete Response", "Partial Response"), "Responder",
              ifelse(resp == "Progressive Disease", "Non-responder", NA))

# ---- 3. keep baseline samples, match labels ----
base  <- grep("baseline", colnames(m))
short <- sub("\\..*", "", colnames(m)[base])        # e.g. Pt27A
idx   <- match(short, title)
stopifnot(!any(is.na(idx)))
meta  <- data.frame(sample = colnames(m)[base], title = short,
                    patient = sub("[AB]$", "", short), group = grp[idx])
meta  <- meta[!is.na(meta$group), ]
lm    <- log2(m[, meta$sample] + 1)
print(table(meta$group))

# ---- 4. signatures from your single-cell markers ----
mk  <- read.csv("cd8_markers.csv")
sig <- function(cl, n = 20) {
  g <- mk %>% filter(cluster == cl, p_val_adj < 0.05) %>%
    arrange(desc(avg_log2FC)) %>% pull(gene)
  g <- g[!grepl("^(RP[0-9]|CTD-|AC[0-9]|AL[0-9]|LINC|LOC|MIR|SNOR)", g)]
  g <- intersect(g, rownames(lm))
  g <- g[apply(lm[g, , drop = FALSE], 1, sd) > 0]
  head(g, n)
}
sigs <- list(Exhausted_CXCL13 = sig(3), Memory_TCF7 = sig(2),
             Tcell_content = intersect(c("CD3D", "CD3E", "CD8A", "CD8B"), rownames(lm)))
print(sigs)
write.csv(data.frame(signature = rep(names(sigs), lengths(sigs)),
                     gene = unlist(sigs)), "validation_signatures.csv", row.names = FALSE)

# ---- 5. scores (z-score each gene, average) ----
z <- t(scale(t(lm)))
sc <- data.frame(meta, sapply(sigs, function(g) colMeans(z[g, , drop = FALSE])))
sc$Memory_minus_Exhausted <- sc$Memory_TCF7 - sc$Exhausted_CXCL13
sc$Exhausted_adj <- resid(lm(Exhausted_CXCL13 ~ Tcell_content, data = sc))
sc$Memory_adj    <- resid(lm(Memory_TCF7 ~ Tcell_content, data = sc))

# one row per patient (average Pt27A and Pt27B)
feat <- c("Exhausted_CXCL13", "Memory_TCF7", "Memory_minus_Exhausted",
          "Tcell_content", "Exhausted_adj", "Memory_adj")
pt <- sc %>% group_by(patient, group) %>%
  summarise(across(all_of(feat), mean), .groups = "drop")
print(table(pt$group))

# ---- 6. tests ----
res <- do.call(rbind, lapply(feat, function(f) {
  r <- pt$group == "Responder"
  w <- wilcox.test(pt[[f]][r], pt[[f]][!r], exact = FALSE)
  data.frame(feature = f,
             median_R  = median(pt[[f]][r]),
             median_NR = median(pt[[f]][!r]),
             AUC = unname(w$statistic) / (sum(r) * sum(!r)),
             p_wilcoxon = w$p.value)
}))
print(res, digits = 3)
write.csv(res, "validation_hugo_results.csv", row.names = FALSE)
write.csv(pt, "validation_hugo_patient_scores.csv", row.names = FALSE)

# ---- 7. figure ----
long <- pivot_longer(pt, all_of(feat), names_to = "score", values_to = "value")
f <- ggplot(long, aes(group, value, colour = group)) +
  geom_boxplot(outlier.shape = NA) + geom_jitter(width = 0.12, size = 2) +
  facet_wrap(~score, scales = "free_y") + theme_classic(base_size = 13) +
  theme(legend.position = "none") +
  labs(x = NULL, y = "Signature score (one dot = one patient)")
f
dir.create("figures", showWarnings = FALSE)
ggsave("figures/validation_hugo.png", f, width = 11, height = 6, dpi = 300, bg = "white")
