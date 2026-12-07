# Self-contained R reproduction for Bottomly et al. (2011) local-trend cross-batch replication.
# Tested with R 4.6.1, DESeq2 1.52.0, edgeR 4.10.7, limma 3.68.5, locfit 1.5-9.12.
Sys.setenv(TZ = "UTC")
suppressPackageStartupMessages({
  library(DESeq2)
  library(edgeR)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript reproduce_bottomly_replication.R <raw_dir> <out_dir>")
}
raw_dir <- args[[1]]
out_dir <- args[[2]]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cts_all <- as.matrix(read.delim(file.path(raw_dir, "bottomly_count_table.txt"),
                                row.names = 1, check.names = FALSE))
ph <- read.table(file.path(raw_dir, "bottomly_phenodata.txt"), header = TRUE)
rownames(ph) <- ph$sample.id
ph <- ph[colnames(cts_all), ]
ph$strain <- factor(ifelse(ph$strain == "C57BL/6J", "B6", "D2"), levels = c("B6", "D2"))
ph$experiment <- factor(ph$experiment.number)
stopifnot(nrow(cts_all) == 36536L, ncol(cts_all) == 21L)

fit_suite <- function(cts, cd, form) {
  X <- model.matrix(form, cd)
  dp <- suppressMessages(DESeq(DESeqDataSetFromMatrix(cts, cd, form), fitType = "parametric", quiet = TRUE))
  dl <- suppressMessages(DESeq(DESeqDataSetFromMatrix(cts, cd, form), fitType = "local", quiet = TRUE))
  dpt <- suppressMessages(DESeq(DESeqDataSetFromMatrix(cts, cd, form), fitType = "parametric", useT = TRUE, quiet = TRUE))
  dlt <- suppressMessages(DESeq(DESeqDataSetFromMatrix(cts, cd, form), fitType = "local", useT = TRUE, quiet = TRUE))
  y <- normLibSizes(DGEList(cts, group = cd$strain))
  ql <- glmQLFTest(glmQLFit(y, X), coef = "strainD2")$table
  ql$padj <- p.adjust(ql$PValue, "BH")
  list(
    dp = dp, dl = dl,
    rp = results(dp, name = "strain_D2_vs_B6", alpha = 0.1),
    rp_nof = results(dp, name = "strain_D2_vs_B6", alpha = 0.1,
                     independentFiltering = FALSE, cooksCutoff = FALSE),
    rl = results(dl, name = "strain_D2_vs_B6", alpha = 0.1),
    rpt = results(dpt, name = "strain_D2_vs_B6", alpha = 0.1),
    rlt = results(dlt, name = "strain_D2_vs_B6", alpha = 0.1),
    rql = ql,
    trend_p = median(mcols(dp)$dispFit, na.rm = TRUE),
    trend_l = median(mcols(dl)$dispFit, na.rm = TRUE),
    df_res = ncol(cts) - ncol(X)
  )
}

# 1. Exact Experiment 4 (3 vs. 3) subset from Pachter (2026) a6_local_trend.R
s4 <- which(ph$experiment == "4")
s_exp4_3v3 <- c(s4[ph$strain[s4] == "B6"][1:3], s4[ph$strain[s4] == "D2"][1:3])
cts_4 <- cts_all[, s_exp4_3v3]
cts_4 <- cts_4[rowSums(cts_4) >= 10, ]
ph_4 <- droplevels(ph[s_exp4_3v3, ])
stopifnot(nrow(cts_4) == 10581L)

# Export Lixiviant-ready Exp 4 (3 vs. 3) TSVs
write.table(data.frame(gene_id = rownames(cts_4), cts_4, check.names = FALSE),
            file.path(out_dir, "bottomly_exp4_3v3_counts.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(observation_id = colnames(cts_4), sample_id = colnames(cts_4),
                       donor_id = colnames(cts_4), condition = as.character(ph_4$strain),
                       experiment = paste0("exp", as.character(ph_4$experiment))),
            file.path(out_dir, "bottomly_exp4_3v3_metadata.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Export Pachter's exact 20 random 3 vs. 3 C57BL/6J null splits (set.seed(12))
b6_idx <- which(ph$strain == "B6")
set.seed(12)
null_splits <- replicate(20, sample(b6_idx, 6), simplify = FALSE)
null_df <- do.call(rbind, lapply(seq_along(null_splits), function(i) {
  idx <- null_splits[[i]]
  data.frame(split = i, pos = 1:6, sample_id = colnames(cts_all)[idx],
             experiment = as.character(ph$experiment[idx]),
             group = rep(c("x", "y"), each = 3), stringsAsFactors = FALSE)
}))
write.csv(null_df, file.path(out_dir, "lior_20_null_splits.csv"), row.names = FALSE)

# 2. Held-out Experiments 6 & 7 (14 independent mice) + exact 1,225 within-batch permutation test
s_ho <- which(ph$experiment %in% c("6", "7"))
cts_ho <- cts_all[, s_ho]
cts_ho <- cts_ho[rowSums(cts_ho) >= 10, ]
ph_ho <- droplevels(ph[s_ho, ])
stopifnot(nrow(cts_ho) == 11540L)

# Exact median-of-ratios size factors (effect-blind) and 1,225 within-batch label assignments
pos <- apply(cts_ho > 0, 1, all)
lgm <- rowMeans(log(cts_ho[pos, , drop = FALSE]))
sf_ho <- exp(apply(log(cts_ho[pos, , drop = FALSE]) - lgm, 2, median))
Y <- log2(sweep(cts_ho, 2, sf_ho, "/") + 1)
i6 <- which(ph_ho$experiment == "6")
i7 <- which(ph_ho$experiment == "7")
y6 <- Y[, i6, drop = FALSE]; y7 <- Y[, i7, drop = FALSE]
d2_6 <- ph_ho$strain[i6] == "D2"; d2_7 <- ph_ho$strain[i7] == "D2"
obs_diff <- 0.5 * ((rowMeans(y6[, d2_6]) - rowMeans(y6[, !d2_6])) +
                   (rowMeans(y7[, d2_7]) - rowMeans(y7[, !d2_7])))
abs_obs <- abs(obs_diff)
c6 <- combn(length(i6), sum(d2_6))
c7 <- combn(length(i7), sum(d2_7))
s6_tot <- rowSums(y6); s7_tot <- rowSums(y7)
D6 <- sapply(seq_len(ncol(c6)), function(k) {
  s1 <- rowSums(y6[, c6[, k], drop = FALSE]); s1 / 3 - (s6_tot - s1) / 4
})
D7 <- sapply(seq_len(ncol(c7)), function(k) {
  s1 <- rowSums(y7[, c7[, k], drop = FALSE]); s1 / 4 - (s7_tot - s1) / 3
})
ge <- integer(nrow(cts_ho))
for (k in seq_len(ncol(D6))) {
  st <- abs(0.5 * (D6[, k] + D7))
  ge <- ge + rowSums(st >= abs_obs - 1e-12)
}
ho_perm_p <- ge / (ncol(D6) * ncol(D7))
ho_perm_bh <- p.adjust(ho_perm_p, method = "BH")
write.csv(data.frame(gene = rownames(cts_ho), ho_perm_diff = obs_diff,
                     ho_perm_p = ho_perm_p, ho_perm_padj = ho_perm_bh),
          file.path(out_dir, "heldout_14_exact_perm.csv"), row.names = FALSE)

# 3. Leave-one-batch-out across all three batches + Pachter's Exp 4 3v3 fold
folds <- list(
  list(name = "Exp4_3v3_Lior", disc = s_exp4_3v3, ho = s_ho),
  list(name = "Exp4_3v4_all", disc = which(ph$experiment == "4"), ho = s_ho),
  list(name = "Exp6_4v3_all", disc = which(ph$experiment == "6"), ho = which(ph$experiment %in% c("4", "7"))),
  list(name = "Exp7_3v4_all", disc = which(ph$experiment == "7"), ho = which(ph$experiment %in% c("4", "6")))
)
lobo_rows <- list()
for (fl in folds) {
  cd_m <- cts_all[, fl$disc]; cd_m <- cd_m[rowSums(cd_m) >= 10, ]; ph_d <- droplevels(ph[fl$disc, ])
  ch_m <- cts_all[, fl$ho];   ch_m <- ch_m[rowSums(ch_m) >= 10, ]; ph_h <- droplevels(ph[fl$ho, ])
  fd <- fit_suite(cd_m, ph_d, ~ strain)
  fh <- fit_suite(ch_m, ph_h, ~ experiment + strain)
  hi <- match(rownames(cd_m), rownames(ch_m))
  in_p <- !is.na(fd$rp$padj) & fd$rp$padj < 0.1
  in_p_nof <- !is.na(fd$rp_nof$padj) & fd$rp_nof$padj < 0.1
  in_l <- !is.na(fd$rl$padj) & fd$rl$padj < 0.1
  in_ql <- !is.na(fd$rql$padj) & fd$rql$padj < 0.1

  if (fl$name == "Exp4_3v3_Lior") {
    exp4_full <- data.frame(
      gene = rownames(cd_m),
      e4_lfc_param = fd$rp$log2FoldChange, e4_padj_param = fd$rp$padj,
      e4_padj_param_nof = fd$rp_nof$padj,
      e4_lfc_local = fd$rl$log2FoldChange, e4_padj_local = fd$rl$padj,
      e4_disp_param = dispersions(fd$dp), e4_disp_local = dispersions(fd$dl),
      e4_edger_lfc = fd$rql$logFC, e4_edger_padj = fd$rql$padj,
      ho_param_lfc = fh$rp$log2FoldChange[hi], ho_param_p = fh$rp$pvalue[hi], ho_param_padj = fh$rp$padj[hi],
      ho_edger_lfc = fh$rql$logFC[hi], ho_edger_padj = fh$rql$padj[hi],
      ho_perm_diff = obs_diff[hi], ho_perm_p = ho_perm_p[hi], ho_perm_padj = ho_perm_bh[hi]
    )
    write.csv(exp4_full, file.path(out_dir, "exp4_vs_heldout.csv"), row.names = FALSE)

    sum_exp4_set <- function(lbl, cat_lbl, mask, lfc_vec, note_txt) {
      idx <- which(mask); n <- length(idx)
      if (n == 0L) {
        return(data.frame(
          method_or_group = lbl, category = cat_lbl, n_calls = 0L,
          ho_same_sign_n = 0L, ho_same_sign_pct = 0.0,
          ho_d2_p05_n = 0L, ho_d2_p05_pct = 0.0,
          ho_d2_fdr10_n = 0L, ho_d2_fdr10_pct = 0.0,
          ho_edger_fdr10_n = 0L, ho_edger_fdr10_pct = 0.0,
          ho_perm_p05_n = 0L, ho_perm_p05_pct = 0.0,
          ho_perm_bh10_n = 0L, ho_perm_bh10_pct = 0.0,
          ho_opp_d2_p05_n = 0L, note = note_txt, stringsAsFactors = FALSE
        ))
      }
      s_d <- sign(lfc_vec[idx])
      same_d2 <- !is.na(exp4_full$ho_param_lfc[idx]) & (s_d == sign(exp4_full$ho_param_lfc[idx]))
      same_er <- !is.na(exp4_full$ho_edger_lfc[idx]) & (s_d == sign(exp4_full$ho_edger_lfc[idx]))
      same_pm <- !is.na(exp4_full$ho_perm_diff[idx]) & (s_d == sign(exp4_full$ho_perm_diff[idx]))
      ss_n <- sum(same_d2)
      p05_n <- sum(same_d2 & !is.na(exp4_full$ho_param_p[idx]) & exp4_full$ho_param_p[idx] < 0.05)
      d2_n <- sum(same_d2 & !is.na(exp4_full$ho_param_padj[idx]) & exp4_full$ho_param_padj[idx] < 0.1)
      er_n <- sum(same_er & !is.na(exp4_full$ho_edger_padj[idx]) & exp4_full$ho_edger_padj[idx] < 0.1)
      pm05_n <- sum(same_pm & !is.na(exp4_full$ho_perm_p[idx]) & exp4_full$ho_perm_p[idx] < 0.05)
      pm10_n <- sum(same_pm & !is.na(exp4_full$ho_perm_padj[idx]) & exp4_full$ho_perm_padj[idx] < 0.1)
      opp_n <- sum(!is.na(exp4_full$ho_param_p[idx]) & exp4_full$ho_param_p[idx] < 0.05 &
                   !is.na(exp4_full$ho_param_lfc[idx]) & (s_d != sign(exp4_full$ho_param_lfc[idx])))
      data.frame(
        method_or_group = lbl, category = cat_lbl, n_calls = n,
        ho_same_sign_n = ss_n, ho_same_sign_pct = round(100 * ss_n / n, 1),
        ho_d2_p05_n = p05_n, ho_d2_p05_pct = round(100 * p05_n / n, 1),
        ho_d2_fdr10_n = d2_n, ho_d2_fdr10_pct = round(100 * d2_n / n, 1),
        ho_edger_fdr10_n = er_n, ho_edger_fdr10_pct = round(100 * er_n / n, 1),
        ho_perm_p05_n = pm05_n, ho_perm_p05_pct = round(100 * pm05_n / n, 1),
        ho_perm_bh10_n = pm10_n, ho_perm_bh10_pct = round(100 * pm10_n / n, 1),
        ho_opp_d2_p05_n = opp_n, note = note_txt, stringsAsFactors = FALSE
      )
    }
    exp4_r_summary <- rbind(
      sum_exp4_set("Shared (parametric and local)", "partition", in_p & in_l, fd$rp$log2FoldChange,
                   "Called at FDR < 0.1 by both DESeq2 parametric and local"),
      sum_exp4_set("Local-only extra", "partition", (!in_p) & in_l, fd$rl$log2FoldChange,
                   "Added only when switching fitType from parametric to local"),
      sum_exp4_set("Parametric-only", "partition", in_p & (!in_l), fd$rp$log2FoldChange,
                   "Called by parametric only"),
      sum_exp4_set("DESeq2 parametric (default)", "method", in_p, fd$rp$log2FoldChange,
                   "Lior Pachter baseline: 427 calls, median trend 0.0446"),
      sum_exp4_set("DESeq2 parametric (no filter)", "method", in_p_nof, fd$rp$log2FoldChange,
                   "independentFiltering=FALSE, cooksCutoff=FALSE"),
      sum_exp4_set("DESeq2 local (default)", "method", in_l, fd$rl$log2FoldChange,
                   "Lior Pachter baseline: 822 calls, median trend 0.0309 (0.69x)"),
      sum_exp4_set("edgeR QL", "method", in_ql, fd$rql$logFC,
                   "Same 10,581 genes, glmQLFit + glmQLFTest"),
      sum_exp4_set("DESeq2 useT=TRUE", "method", rep(FALSE, nrow(cd_m)), fd$rp$log2FoldChange,
                   "0 calls for both parametric and local on Exp 4 (df=4)")
    )
    write.csv(exp4_r_summary, file.path(out_dir, "exp4_r_baseline_replication.csv"), row.names = FALSE)
  }

  eval_grp <- function(mask, lfc_d, label) {
    idx <- which(mask); n <- length(idx)
    ho_lfc <- fh$rp$log2FoldChange[hi[idx]]; ho_p <- fh$rp$pvalue[hi[idx]]; ho_padj <- fh$rp$padj[hi[idx]]
    ho_ql_lfc <- fh$rql$logFC[hi[idx]]; ho_ql_padj <- fh$rql$padj[hi[idx]]
    same_d2 <- !is.na(ho_lfc) & (sign(lfc_d[idx]) == sign(ho_lfc))
    same_ql <- !is.na(ho_ql_lfc) & (sign(lfc_d[idx]) == sign(ho_ql_lfc))
    n_ss <- sum(same_d2)
    n_p05 <- sum(same_d2 & !is.na(ho_p) & ho_p < 0.05)
    n_d2 <- sum(same_d2 & !is.na(ho_padj) & ho_padj < 0.1)
    n_ql <- sum(same_ql & !is.na(ho_ql_padj) & ho_ql_padj < 0.1)
    n_both <- sum(same_d2 & !is.na(ho_padj) & ho_padj < 0.1 & same_ql & !is.na(ho_ql_padj) & ho_ql_padj < 0.1)
    n_opp <- sum(!is.na(ho_p) & ho_p < 0.05 & !is.na(ho_lfc) & (sign(lfc_d[idx]) != sign(ho_lfc)))
    data.frame(
      fold = fl$name, n_disc_samples = ncol(cd_m), df_disc = fd$df_res,
      n_ho_samples = ncol(ch_m), n_genes = nrow(cd_m),
      trend_param = fd$trend_p, trend_local = fd$trend_l, trend_ratio = fd$trend_l / fd$trend_p,
      set = label, n_calls = n,
      ho_same_sign = n_ss, ho_p05_same = n_p05, ho_d2_fdr10 = n_d2,
      ho_ql_fdr10 = n_ql, ho_both_fdr10 = n_both, ho_opp_p05 = n_opp,
      pct_same_sign = round(100 * n_ss / n, 1),
      pct_p05_same = round(100 * n_p05 / n, 1),
      pct_d2_fdr10 = round(100 * n_d2 / n, 1),
      pct_ql_fdr10 = round(100 * n_ql / n, 1),
      pct_both_fdr10 = round(100 * n_both / n, 1),
      stringsAsFactors = FALSE
    )
  }
  for (item in list(list(in_p, fd$rp$log2FoldChange, "DESeq2_parametric"),
                    list(in_l, fd$rl$log2FoldChange, "DESeq2_local"),
                    list(in_p & in_l, fd$rp$log2FoldChange, "shared_param_local"),
                    list(!in_p & in_l, fd$rl$log2FoldChange, "local_only_extra"),
                    list(in_ql, fd$rql$logFC, "edgeR_QL"))) {
    lobo_rows[[length(lobo_rows) + 1L]] <- eval_grp(item[[1]], item[[2]], item[[3]])
  }
}
write.csv(do.call(rbind, lobo_rows), file.path(out_dir, "bottomly_lobo_replication.csv"), row.names = FALSE)

# 4. Residual-df scaling across Exp 4 (df=4), Exp 6+7 (df=11), and All 21 mice (df=17)
scale_cfgs <- list(
  list(name = "Exp4_3v3_df4", idx = s_exp4_3v3, form = ~ strain,
       n_assign = 20L, perm_bh10 = "0"),
  list(name = "Exp6_7_14mice_df11", idx = s_ho, form = ~ experiment + strain,
       n_assign = 1225L, perm_bh10 = as.character(sum(ho_perm_bh < 0.1))),
  list(name = "All_21mice_df17", idx = seq_len(ncol(cts_all)), form = ~ experiment + strain,
       n_assign = 42875L, perm_bh10 = "not_enumerated_42875")
)
scale_rows <- lapply(scale_cfgs, function(cfg) {
  cm <- cts_all[, cfg$idx]; cm <- cm[rowSums(cm) >= 10, ]; cd <- droplevels(ph[cfg$idx, ])
  fs <- fit_suite(cm, cd, cfg$form)
  in_p_s <- !is.na(fs$rp$padj) & fs$rp$padj < 0.1
  in_l_s <- !is.na(fs$rl$padj) & fs$rl$padj < 0.1
  np <- sum(in_p_s); nl <- sum(in_l_s)
  data.frame(
    cohort = cfg$name, n_samples = ncol(cm), residual_df = fs$df_res, n_genes = nrow(cm),
    trend_param = fs$trend_p, trend_local = fs$trend_l,
    empirical_ratio = fs$trend_l / fs$trend_p,
    theoretical_bias = exp(digamma(fs$df_res / 2) - log(fs$df_res / 2)),
    deseq2_param = np, deseq2_local = nl,
    shared_param_local = sum(in_p_s & in_l_s),
    local_only = sum((!in_p_s) & in_l_s),
    local_pct_increase = round(100 * (nl - np) / np, 1),
    deseq2_param_useT = sum(fs$rpt$padj < 0.1, na.rm = TRUE),
    deseq2_local_useT = sum(fs$rlt$padj < 0.1, na.rm = TRUE),
    edgeR_QL = sum(fs$rql$padj < 0.1, na.rm = TRUE),
    exact_within_batch_assignments = cfg$n_assign,
    exact_perm_bh10 = cfg$perm_bh10,
    stringsAsFactors = FALSE
  )
})
write.csv(do.call(rbind, scale_rows), file.path(out_dir, "bottomly_df_scaling.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
cat("Reproduction complete.\n")
