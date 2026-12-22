#' ---
#' title: "Analyses and tables of the research (R)"
#' author: "Shrouk Hesham Mahmoud Abdelhamid"
#' date: "December 2026"
#' output:
#'   html_document:
#'     toc: true
#'     toc_float: true
#'     toc_depth: 2
#'     number_sections: true
#'     theme: flatly
#'     self_contained: true
#' ---
#'
#' <div style="text-align:center; line-height:1.7; padding:10px 10px 18px 10px">
#' <div style="font-size:20px; font-weight:700">High-Resolution Variant Profiling of Breast Cancer:<br>
#' A Calibrated Framework for Driver Discovery and Molecular Treatment</div>
#' <div style="height:22px"></div>
#' <div style="font-size:16px"><b>Shrouk Hesham Mahmoud Abdelhamid</b><br>
#' Master of Science in Bioengineering</div>
#' <div style="height:20px"></div>
#' <div style="font-size:14px">
#' <b>Dr. Hawra Adnan Alghafli</b> &mdash; Advisor<br>
#' <b>Dr. Alexis Nzila</b> &mdash; Co-Advisor and Committee Member<br>
#' <b>Dr. Mohammed Almasni</b> &mdash; Committee Member</div>
#' <div style="height:20px"></div>
#' <div style="font-size:13px">College of Graduate and Interdisciplinary Studies<br>
#' King Fahd University of Petroleum and Minerals<br>
#' Dhahran 31261, Saudi Arabia</div>
#' </div>
#'
#' ---
#'
#' All the statistics of the research are in this file. It reads the tables in `project/`,
#' recomputes the results and prints them. Part A runs on every knit. Part B holds the slow
#' analyses and runs only with `RUN_LONG <- TRUE`. Part C is the command-line pipeline from the
#' NCBI download to the annotated calls. Part D prints the tables the research reports. The code
#' of the 23 figures is in `Thesis_Report_Figures.ipynb`.
#'
#' Part A is an R rewrite of analyses first written in Python, so a value that depends on random
#' draws can differ slightly from the reported one.
#'
#' Set the working directory to `Thesis_Code` and knit.

#+ setup
knitr::opts_chunk$set(warning = FALSE, message = FALSE, comment = "")
suppressPackageStartupMessages({library(data.table); library(survival); library(knitr)})
set.seed(2026)
RUN_LONG <- FALSE                                   # TRUE = also run Part B (hours; needs the reference files named there)
D    <- "project/Phases of Analysis/"
P10  <- paste0(D, "phase10 - Revision and Reconciliation/master_tables/")
P13  <- paste0(D, "phase13 - F2E rebuild/tables/")
P11  <- paste0(D, "phase11 - Structural Pharmacology/tables/")
rd   <- function(f, p = P10) { p <- paste0(p, f)
  if (grepl("gz$", p)) as.data.table(read.delim(gzfile(p), na.strings = c("", "NA"), quote = "", colClasses = c(chr = "character", ref = "character", alt = "character"))) else fread(p, sep = "\t", na.strings = c("", "NA")) }
show <- function(x, caption = NULL, digits = 3, n = 60) { x <- as.data.frame(x); kable(head(x, n), caption = caption, digits = digits, row.names = FALSE) }

#' # Call sets of the South Korean cohort (F0, F1, F2E)
#' F0 is the original Mutect2 PASS set with the population screen. F1 and F2 add read support; the E-versions use contamination-aware
#' re-filtering. F2E is the primary set.
#+ callsets
calls <- rd("S16_calls_v2_recalled_contamination.tsv.gz"); calls[, chr := as.character(chr)]
for (k in c("is_snv", "qualifying", "F0", "F1", "F2", "F1E", "F2E")) calls[, (k) := as.logical(get(k))]
pats <- sort(unique(calls$patient)); np <- length(pats)
resp <- ifelse(grepl("_NR$", pats), "NR", "R"); names(resp) <- pats; table(resp)
CODING <- c("missense", "nonsense", "frameshift", "in-frame", "splice", "start/stop-loss"); cod <- calls[consequence %in% CODING]
per_patient <- function(d) { v <- d[, .N, by = patient]; o <- v$N[match(pats, v$patient)]; o[is.na(o)] <- 0; setNames(o, pats) }
funnel <- rbindlist(lapply(c("F0", "F1", "F1E", "F2", "F2E"), function(s) {
  d <- cod[get(s) == TRUE]; sn <- calls[get(s) == TRUE & is_snv == TRUE]
  ct <- (sn$ref == "C" & sn$alt == "T") | (sn$ref == "G" & sn$alt == "A")
  fsh <- per_patient(calls[get(s) == TRUE & consequence == "frameshift"]); pp <- per_patient(d)
  data.table(call_set = s, coding_calls = nrow(d), median_per_patient = median(pp), min = min(pp), max = max(pp),
             median_VAF = median(d$vaf, na.rm = TRUE), pct_C_to_T = 100 * mean(ct), median_frameshifts = median(fsh)) }))
show(funnel, "Coding calls by call set (43 pairs)")

#' # Gene universe and gene-by-patient matrices
#' One patient counts once per gene. The universe holds genes with a gnomAD expected damaging count above zero.
#+ matrices
gl <- rd("S16_gene_patient_counts_final.tsv")[, .(gene, gene_length, exp_damaging_full, is_flags)]; gl <- gl[exp_damaging_full > 0]
gl[, is_flags := as.logical(is_flags)]; G <- gl$gene; ng <- length(G); e <- gl$exp_damaging_full; fl <- gl$is_flags; span <- gl$gene_length
drv <- rd("Drivers_IntOGen_breast_nonTCGA.tsv"); D44 <- drv[n_nonTCGA_breast_cohorts >= 2]$symbol; mk <- G %in% D44
c(genes = ng, FLAGS = sum(fl), drivers_in_universe = sum(mk))
gmat <- function(set, d = calls[qualifying == TRUE]) {
  x <- unique(d[get(set) == TRUE & gene %in% G, .(patient, gene)]); M <- matrix(0L, np, ng, dimnames = list(pats, G))
  M[cbind(match(x$patient, pats), match(x$gene, G))] <- 1L; M }
MAT <- list(F0 = gmat("F0"), F1E = gmat("F1E"), F2E = gmat("F2E")); NN <- lapply(MAT, colSums)
pg <- rd("P2E_gene_table.tsv")
top <- lapply(c("F0", "F2E"), function(s) { o <- order(-NN[[s]])[1:20]; data.table(call_set = s, gene = G[o], patients = NN[[s]][o], pct = round(100 * NN[[s]][o] / np, 1), FLAGS = fl[o], driver = mk[o]) })
show(rbindlist(top), "Top 20 recurrent genes before (F0) and after (F2E) read support")
rec3 <- sapply(NN, function(n) sum(n >= 3)); rec3

#' # Identity and contamination
#' Foreign DNA is the minor-allele fraction at homozygous sites. The second estimate is GATK CalculateContamination.
#' The two are compared by Spearman correlation.
#+ identity
id <- rd("Fig29_identity_BAM_level_per_pair.tsv")
show(id[, .(patient, sites_both_homozygous, best_match_is_own, tumour_foreign_fraction, bam_identity, bam_contamination)], "Identity and contamination per South Korean pair")
con <- rd("Fig36_contamination_per_pair.tsv"); cc <- con[!is.na(gatk_contamination) & !is.na(tumour_foreign_fraction)]
c(pairs = nrow(cc)); cor.test(cc$gatk_contamination, cc$tumour_foreign_fraction, method = "spearman", exact = FALSE)
table(id$bam_identity, id$bam_contamination)

#' # Mutation spectra: CLR, PCA, variance explained by study, LISI
#' Units are 57 independent tumour units (43 South Korean patients, one Saudi pair, three United States patients, ten Japanese pools).
#' Counts of six substitution classes are transformed by the centred log-ratio (pseudocount 0.5) and standardised. The basis is fixed on the unfiltered spectra.
#+ spectra
CL <- c("C>A", "C>G", "C>T", "T>A", "T>C", "T>G"); cmp <- c(A = "T", T = "A", C = "G", G = "C")
cls <- function(r, a) ifelse(r %in% names(cmp) & a %in% names(cmp), ifelse(r %in% c("A", "G"), paste0(cmp[r], ">", cmp[a]), paste0(r, ">", a)), NA)
tab6 <- function(k) as.numeric(table(factor(k, CL)))
vcf6 <- function(f) {
  x <- readLines(gzfile(f)); x <- x[substr(x, 1, 1) != "#"]; if (!length(x)) return(list(all = rep(0, 6), pass = rep(0, 6)))
  s <- tstrsplit(x, "\t", fixed = TRUE, keep = c(4, 5, 7)); k <- cls(s[[1]], s[[2]]); list(all = tab6(k), pass = tab6(k[s[[3]] == "PASS"])) }
t6 <- fread("project/Some trials/tables/T06_S16_spectra_three_stages.tsv")
kor <- function(st) { d <- t6[stage == st]; m <- as.matrix(d[, ..CL]) * d$n_SNV / 100; rownames(m) <- d$sample; m }
ka <- kor("All calls"); kp <- kor("PASS"); kp <- kp[rownames(ka), ]
sa <- vcf6("project/S11-Saudi Paired WES Cohort/Final Bioinformatics Work/PRJNA606980_CSF2RB_WES/06_mutect2/KAIMRC1_TUMOR_vs_KAIMRC1_PBMC.filtered.vcf.gz")
J <- "project/S26-RND1 Targeted Cohort/"; pm <- fread(paste0(J, "S26_Final_Analysis/table_01_pool_metadata.csv"))[tissue_class == "tumor"]
jb <- paste0(J, "RND1-S26_Bioinformatics Work/40_mutect2_rnd1_pipeline/")
jp <- lapply(pm$run_id, function(r) c(vcf6(sprintf("%s01_calling/%s.unfiltered.vcf.gz", jb, r))$all, vcf6(sprintf("%s02_filtered/final_vcfs/%s.filtered.vcf.gz", jb, r))$pass))
jp <- rowsum(do.call(rbind, jp), pm$pool_label)
us <- fread(paste0(D, "phase3 - Harmonized Master Tables/master_tables/master_S4.tsv")); uu <- c("JuP1", "JuP2", "JuP3-IDC")
us <- t(sapply(uu, function(s) tab6(cls(us[sample_id == s]$ref, us[sample_id == s]$alt))))
B <- rbind(ka, KAIMRC1_TUMOR = sa$all, jp[, 1:6], us); A <- rbind(kp, KAIMRC1_TUMOR = sa$pass, jp[, 7:12], us); colnames(A) <- colnames(B) <- CL
lab <- rep(c("South Korea", "Saudi Arabia", "Japan", "United States"), c(nrow(ka), 1, nrow(jp), 3)); table(lab)
clr <- function(X) { L <- log(X + 0.5); L - rowMeans(L) }
r2  <- function(X, l) { sst <- sum(sweep(X, 2, colMeans(X))^2); ssw <- sum(sapply(unique(l), function(g) { Y <- X[l == g, , drop = FALSE]; sum(sweep(Y, 2, colMeans(Y))^2) })); (sst - ssw) / sst }
lisi <- function(X, l, k = 10) { d <- as.matrix(dist(X)); diag(d) <- Inf; mean(sapply(seq_len(nrow(X)), function(i) { w <- order(d[i, ])[1:k]; 1 / sum(prop.table(table(l[w]))^2) })) }
bootr2 <- function(X, l, B = 1000) quantile(replicate(B, { i <- unlist(lapply(unique(l), function(g) { w <- which(l == g); w[sample.int(length(w), replace = TRUE)] })); r2(X[i, ], l[i]) }), c(.025, .975))
sdp <- function(x) sqrt(mean((x - mean(x))^2)); mu <- colMeans(clr(B)); sg <- apply(clr(B), 2, sdp)
sc <- function(X, m = mu, s = sg) sweep(sweep(clr(X), 2, m), 2, s, "/")
Zb <- sc(B); Za <- sc(A); pca <- prcomp(Zb, center = TRUE, scale. = FALSE)
show(data.table(class = CL, pca$rotation[, 1:2]), "PCA loadings"); round(100 * summary(pca)$importance[2, 1:2], 1)
ok <- rowSums(B) >= 10 & rowSums(A) >= 10; wes <- lab != "Japan"
one <- function(tag, use, bb, aa) rbindlist(lapply(c("before", "after"), function(s) {
  X <- (if (s == "before") bb else aa)[use, ]; l <- lab[use]; ci <- bootr2(X, l)
  data.table(analysis = tag, stage = s, units = sum(use), R2 = r2(X, l), low = ci[1], high = ci[2], LISI = lisi(X, l), LISI_permuted = mean(replicate(100, lisi(X, sample(l))))) }))
own <- function(use) { m <- colMeans(clr(B)[use, ]); s <- apply(clr(B)[use, ], 2, sdp); list(sc(B, m, s), sc(A, m, s)) }
wb <- own(wes); wo <- own(ok); all57 <- rep(TRUE, nrow(B))
pcr <- rbind(one("all 57 units", all57, Zb, Za), one("units with at least 10 SNVs", ok, wo[[1]], wo[[2]]), one("exome cohorts only", wes, wb[[1]], wb[[2]]))
show(pcr, "Variance associated with study (R2), bootstrap interval and LISI")
pa <- predict(pca, Za)[, 1:2]
show(data.table(unit = rownames(B), cohort = lab, before_PC1 = pca$x[, 1], before_PC2 = pca$x[, 2], after_PC1 = pa[, 1], after_PC2 = pa[, 2]), "PCA coordinates of the 57 units")

#' ## Paired change of the spectrum (Wilcoxon signed-rank, Benjamini-Hochberg)
#+ wilcoxon
stg <- c("All calls", "PASS", "Population-screened")
P6 <- lapply(stg, function(s) { d <- t6[stage == s]; m <- as.matrix(d[, ..CL]); rownames(m) <- d$sample; m[order(rownames(m)), ] })
wx <- rbindlist(lapply(list(c(1, 2), c(2, 3), c(1, 3)), function(ij) rbindlist(lapply(CL, function(k) {
  x <- P6[[ij[1]]][, k]; y <- P6[[ij[2]]][, k]
  data.table(comparison = paste(stg[ij[1]], "->", stg[ij[2]]), class = k, median_change_points = median(y - x), p = wilcox.test(y, x, paired = TRUE)$p.value) }))))
wx[, q_BH := p.adjust(p, "BH")]; show(wx, "Paired Wilcoxon tests", 5)

#' # Recurrence, gene length and background models
#' Model B: quasi-Poisson, log mean = b0 + b1 log10(genomic span) + b2 FLAGS. Model C: Poisson mean with offset log(gnomAD expected damaging count)
#' and a FLAGS term. The dispersion is the Pearson chi-squared divided by its degrees of freedom. The rank score is the Poisson upper tail.
#+ models
modC <- function(N) { E <- numeric(ng); for (g in list(fl, !fl)) E[g] <- e[g] * sum(N[g]) / sum(e[g]); list(E = E, phi = sum((N - E)^2 / E) / (ng - 2)) }
tailS <- function(N, E) -log10(pmax(ppois(N - 1, E, lower.tail = FALSE), 1e-300))
auc <- function(s, m = mk) { r <- rank(s); n1 <- sum(m); (sum(r[m]) - n1 * (n1 + 1) / 2) / (n1 * (length(s) - n1)) }
XX <- data.frame(lsp = log10(span), fl = as.integer(fl))
modB <- function(N, tr = rep(TRUE, ng)) { f <- glm(N ~ lsp + fl, family = quasipoisson, data = cbind(N = N, XX)[tr, ]); list(fit = f, mu = predict(f, XX, type = "response"), phi = summary(f)$dispersion) }
sp <- function(a, b) cor(a, b, method = "spearman")
mdl <- rbindlist(lapply(names(NN), function(s) {
  N <- NN[[s]]; b <- modB(N); c_ <- modC(N); rb <- (N - b$mu) / sqrt(b$phi * b$mu); rc <- (N - c_$E) / sqrt(c_$phi * c_$E)
  data.table(call_set = s, genes_with_call = sum(N > 0), rho_N_span = sp(N, span), rho_N_proxy = sp(N, e), B_slope = coef(b$fit)[2], B_dispersion = b$phi, rho_resB_span = sp(rb, span),
             C_dispersion = c_$phi, rho_resC_proxy = sp(rc, e), AUC_raw = auc(N), AUC_resB = auc(rb), AUC_resC = auc(rc), AUC_tailC = auc(tailS(N, c_$E))) }))
show(mdl, "Length dependence and background models by call set")

#' ## Calibration (ten bins, in-sample and five-fold cross-fitted)
#+ calibration
N <- NN$F2E; fold <- sample(0:4, ng, TRUE); cvB <- cvC <- numeric(ng); muB <- modB(N)$mu; muC <- modC(N)$E
for (f in 0:4) { te <- fold == f; cvB[te] <- modB(N, !te)$mu[te]; for (g in list(fl, !fl)) cvC[g & te] <- e[g & te] * sum(N[g & !te]) / sum(e[g & !te]) }
bin <- function(m) cut(rank(m, ties.method = "first"), 10, labels = FALSE)
cal <- rbindlist(Map(function(m, nm) data.table(m = m, N = N, b = bin(m))[, .(predicted = mean(m), observed = mean(N), se = sd(N) / sqrt(.N)), keyby = b][, model := nm], list(muB, cvB, muC, cvC), c("B in-sample", "B cross-fitted", "C in-sample", "C cross-fitted")))
show(cal, "Calibration of models B and C (F2E)", 4)

#' ## Tail simulation (Poisson and patient-level Bernoulli, 300 simulations)
#+ tail
phiC <- modC(N)$phi; rC <- (N - muC) / sqrt(phiC * muC); TH <- c(3, 4, 5, 6, 8, 10); w <- rowSums(MAT$F2E) / sum(MAT$F2E)
exc <- function(n) { m <- modC(n); r <- (n - m$E) / sqrt(m$phi * m$E); sapply(TH, function(t) sum(r > t)) }
sims <- replicate(300, { mS <- muC; for (g in list(fl, !fl)) { tot <- sum(N[g]); mS[g] <- muC[g] * max(rnorm(1, tot, sqrt(phiC * tot)), 1) / tot }
  n2 <- numeric(ng); for (i in 1:np) n2 <- n2 + (runif(ng) < -expm1(-mS * w[i])); c(exc(rpois(ng, mS)), exc(n2)) })
qs <- apply(sims, 1, quantile, c(.5, .025, .975))
tl <- data.table(threshold = TH, observed = sapply(TH, function(t) sum(rC > t)), poisson_median = qs[1, 1:6], poisson_low = qs[2, 1:6], poisson_high = qs[3, 1:6], bernoulli_median = qs[1, 7:12], bernoulli_low = qs[2, 7:12], bernoulli_high = qs[3, 7:12])
show(tl, "Observed and simulated numbers of extreme genes", 1)

#' # Jackknife: rank stability and intervals
#' Each of the 43 patients is left out in turn. Expected counts are scaled by 42/43.
#+ jackknife
Eg <- pg$expected[match(G, pg$gene)]; rk <- function(s) rank(-s, ties.method = "min")
full <- rk(tailS(N, Eg)); loo <- sapply(1:np, function(i) rk(tailS(N - MAT$F2E[i, ], Eg * 42 / 43))); o <- order(full)[1:20]
js <- data.table(gene = G[o], patients = N[o], rank_full = full[o], rank_min = apply(loo[o, ], 1, min), rank_median = apply(loo[o, ], 1, median), rank_max = apply(loo[o, ], 1, max), driver = mk[o], FLAGS = fl[o])
show(js, "Rank stability of the top 20 (leave one patient out)")
jk <- function(M, f) { th <- sapply(seq_len(nrow(M)), function(i) f(colSums(M[-i, ]))); est <- f(colSums(M)); se <- sqrt((nrow(M) - 1) / nrow(M) * sum((th - mean(th))^2)); c(est = est, low = est - 1.96 * se, high = est + 1.96 * se) }
ja <- jk(MAT$F2E, auc); ja

#' # Driver recovery in the four cohorts (ROC AUC)
#' Intervals use the Hanley-McNeil standard error with genes as units. Size-matched draws take 43 patients without replacement.
#+ auc
ext <- function(f) { t <- rd(f); t <- t[!mutationType %in% c("Splice_Region", "Silent", "Synonymous") & gene %in% G]; unique(t[, .(p = patientId, g = match(gene, G))]) }
EX <- list(`TCGA-BRCA` = ext("TCGA_BRCA_mutations_flat.tsv"), `SMC 2018` = ext("TEST_brca_smc_2018_mutations_flat.tsv"), `INSERM 2016` = ext("TEST_brca_igr_2015_mutations_flat.tsv"))
hm <- function(a, n1, n0) { q1 <- a / (2 - a); q2 <- 2 * a^2 / (1 + a); se <- sqrt((a * (1 - a) + (n1 - 1) * (q1 - a^2) + (n0 - 1) * (q2 - a^2)) / (n1 * n0)); c(max(a - 1.96 * se, 0), min(a + 1.96 * se, 1)) }
aucs <- rbindlist(lapply(c("South Korea F2E", names(EX)), function(k) {
  Nk <- if (k == "South Korea F2E") N else tabulate(EX[[k]]$g, ng); nn <- if (k == "South Korea F2E") np else uniqueN(EX[[k]]$p); m <- modC(Nk)
  s <- list(`raw count` = Nk, `Pearson residual` = (Nk - m$E) / sqrt(m$phi * m$E), `Poisson tail` = tailS(Nk, m$E))
  rbindlist(lapply(names(s), function(z) { a <- auc(s[[z]]); h <- hm(a, sum(mk), sum(!mk)); data.table(cohort = k, patients = nn, score = z, AUC = a, low = h[1], high = h[2], drivers_in_top20 = sum(mk[order(-s[[z]])[1:20]])) })) }))
show(aucs, "Recovery of 44 reference drivers")
draw <- function(E, n = 43, B = 300) { pp <- unique(E$p); s <- replicate(B, auc(tabulate(E[p %in% sample(pp, n)]$g, ng))); quantile(s, c(.5, .025, .975)) }
show(rbindlist(lapply(names(EX), function(k) data.table(cohort = k, t(draw(EX[[k]]))))), "Raw-count AUC in 300 size-matched draws of 43 patients")

#' # Read-support threshold grid
#' Other rules of F1 are fixed (tumour depth at least 20, normal depth at least 10, at most one ALT read in the normal). The grid is descriptive.
#+ grid
bs <- calls[qualifying == TRUE & F0 == TRUE & t_depth >= 20 & n_depth >= 10 & n_alt <= 1]
grid <- rbindlist(lapply(c(3, 4, 5, 6, 8), function(a) rbindlist(lapply(c(.03, .05, .10), function(v) { y <- bs[t_alt >= a & vaf >= v]; n_ <- colSums(gmat("F0", y))
  data.table(min_ALT_reads = a, min_VAF = v, median_calls = median(per_patient(y)), genes_ge3 = sum(n_ >= 3), driver_AUC = auc(tailS(n_, modC(n_)$E))) }))))
show(grid, "Threshold grid, 43 pairs")

#' # Insertions and deletions
#+ indels
ind <- calls[is_snv == FALSE]
show(rbindlist(lapply(c("F0", "F1", "F2E"), function(s) { d <- ind[get(s) == TRUE]; a <- sum(d$consequence == "frameshift"); b <- sum(d$consequence == "in-frame"); data.table(call_set = s, frameshift = a, in_frame = b, ratio = a / b) })), "Frameshift to in-frame ratio, 43 pairs")

#' # Extracellular-matrix and Rho pathways (matched-null permutation)
#' Genes are drawn without replacement within strata of mutability decile and FLAGS status (10,000 draws); BH over five pathways.
#+ ecm
ps <- rd("C_reactome_human_pathway_genesets.tsv")
PW <- c("ECM proteoglycans" = "R-HSA-3000178", "Laminin interactions" = "R-HSA-3000157", "MET activates PTK2 signaling" = "R-HSA-8874081", "RHO GTPase cycle" = "R-HSA-9012999", "Signaling by Rho GTPases" = "R-HSA-194315")
st <- as.integer(cut(log10(e), quantile(log10(e), 0:10 / 10), include.lowest = TRUE)) * 2 + fl; lst <- N >= 3; S <- unique(st)
ecm <- rbindlist(lapply(names(PW), function(k) { inp <- G %in% ps[pathway_id == PW[k]]$symbol
  K <- sapply(S, function(s) sum(inp & st == s)); Ns <- sapply(S, function(s) sum(st == s)); n <- sapply(S, function(s) sum(lst & st == s)); ob <- sum(inp & lst); ex <- sum(K * n / Ns)
  sim <- rowSums(sapply(seq_along(S), function(i) rhyper(10000, K[i], Ns[i] - K[i], n[i]))); data.table(pathway = k, observed = ob, expected = ex, fold = ob / ex, p = (1 + sum(sim >= ob)) / 10001) }))
ecm[, q_BH := p.adjust(p, "BH")]; show(ecm, "Recurrent F2E genes in the five pathways")

#' # Gene pairs: Fisher exact test and Benjamini-Hochberg
#+ interactions
g3 <- G[N >= 3]; cb <- combn(length(g3), 2); X <- MAT$F2E[, g3]
fi <- rbindlist(lapply(seq_len(ncol(cb)), function(k) { a <- X[, cb[1, k]] == 1; b <- X[, cb[2, k]] == 1; t <- matrix(c(sum(a & b), sum(a & !b), sum(!a & b), sum(!a & !b)), 2)
  data.table(gene1 = g3[cb[1, k]], gene2 = g3[cb[2, k]], both = t[1], only1 = t[2], only2 = t[3], neither = t[4], odds_ratio = t[1] * t[4] / (t[2] * t[3]), p = fisher.test(t)$p.value) }))
fi[, q := p.adjust(p, "BH")]; show(fi[order(p)][1:20], "Twenty smallest p-values among pairs of genes mutated in at least three patients (F2E)")
#' The 18 driver genes of the interaction heat map (Figure 18); pairs are tested only for drivers with at least one F2E carrier.
#+ interactions18
d18 <- c("KMT2C","PIK3CA","NF1","MAP3K1","NCOR1","TP53","ARID1A","RB1","CDH1","AKT1","RUNX1","TBX3","GATA3","MAP2K4","PTEN","PIK3R1","CBFB","FOXA1"); x <- unique(cod[F2E == TRUE & gene %in% d18, .(patient, gene)])
d18 <- names(sort(table(x$gene), decreasing = TRUE)); M18 <- sapply(d18, function(g) pats %in% x[gene == g]$patient); cb <- combn(length(d18), 2)
f18 <- rbindlist(lapply(seq_len(ncol(cb)), function(k) { a <- M18[, cb[1, k]]; b <- M18[, cb[2, k]]; t <- matrix(c(sum(a & b), sum(a & !b), sum(!a & b), sum(!a & !b)), 2); data.table(gene1 = d18[cb[1, k]], gene2 = d18[cb[2, k]], both = t[1], odds_ratio = t[1] * t[4] / (t[2] * t[3]), p = fisher.test(t)$p.value) })); f18[, q := p.adjust(p, "BH")]; colSums(M18); show(f18[order(p)][1:15], "Driver-gene pairs (F2E), all 43 patients in the denominator")

#' # Response: Fisher, burden-adjusted logistic, Mann-Whitney, Cochran-Mantel-Haenszel
#' Exploratory; no gene was selected for inference from these tests.
#+ response
R_ <- resp == "R"; bq <- per_patient(calls[qualifying == TRUE & F2E == TRUE]); wt <- wilcox.test(bq[R_], bq[!R_], exact = FALSE); c(median_R = median(bq[R_]), median_NR = median(bq[!R_]), p = wt$p.value)
rr <- rbindlist(lapply(G[N >= 4], function(g) { x <- MAT$F2E[, g]; t <- matrix(c(sum(x[R_]), sum(!x[R_]), sum(x[!R_]), sum(!x[!R_])), 2); f <- suppressWarnings(glm(x ~ R_ + log(bq + 1), family = binomial))
  data.table(gene = g, mutated_R = t[1], mutated_NR = t[3], odds_ratio = t[1] * t[4] / (t[2] * t[3]), p = fisher.test(t)$p.value, p_burden_adjusted = coef(summary(f))[2, 4]) }))
rr[, q := p.adjust(p, "BH")][, q_adjusted := p.adjust(p_burden_adjusted, "BH")]; show(rr[order(p)], "Genes mutated in at least four patients against response (exploratory)")
#' ## Stratified test on the earlier call set (tertiles of Ti/Tv and burden)
#+ cmh
bx <- fread(paste0(P10, "S16_gene_by_patient_binary_final.tsv")); Bm <- as.matrix(bx[, -1]); rownames(Bm) <- bx[[1]]
tech <- fread(paste0(D, "phase8 - Final Results and Figures/master_tables/S16_sample_level_technical_burden_panels.tsv")); tech <- tech[match(colnames(Bm), sample)]
ter <- function(v) cut(v, quantile(v, 0:3 / 3), include.lowest = TRUE, labels = FALSE); isR <- factor(grepl("_R$", colnames(Bm)), c(TRUE, FALSE))
pan <- intersect(c("PIK3CA", "KMT2C", "NF1", "MAP3K1", "NCOR1", "TP53", "RB1", "ARID1A", "CDH1", "AKT1", "RUNX1", "TBX3", "GATA3", "PTEN", "PIK3R1", "MAP2K4", "CBFB", "FOXA1", "RND1"), rownames(Bm))
cm <- rbindlist(lapply(pan, function(g) { x <- factor(Bm[g, ], 1:0); cp <- function(s) tryCatch(mantelhaen.test(table(isR, x, s))$p.value, error = function(e) NA_real_)
  data.table(gene = g, R = sum(Bm[g, isR == TRUE]), NR = sum(Bm[g, isR == FALSE]), p_Fisher = fisher.test(table(isR, x))$p.value, p_CMH_TiTv = cp(ter(tech$titv_ratio)), p_CMH_burden = cp(ter(tech$n_somatic_candidates))) }))
show(cm, "Fisher and Cochran-Mantel-Haenszel tests, panel genes")

#' # RND1: read support, prevalence, expression, survival, detection limits
#+ rnd1
au <- rd("Fig7_RND1_read_support_audit.tsv"); au[, n_dec := tumour_alt + tumour_ref]; cp <- t(mapply(function(x, n) binom.test(x, n)$conf.int[1:2], au$tumour_alt, au$tumour_depth)); au[, `:=`(cp_low = cp[, 1], cp_high = cp[, 2])]
show(au[, .(sample, pos, ref, alt, tumour_alt, tumour_depth, tumour_VAF, cp_low, cp_high)], "RND1 records and Clopper-Pearson intervals")
wilson <- function(x, n, z = qnorm(.975)) { p <- x / n; d <- 1 + z^2 / n; (p + z^2 / (2 * n) + c(-1, 1) * z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / d }
rnd <- rbindlist(c(list(data.table(cohort = "South Korea F2E", carriers = as.numeric(N[G == "RND1"]), patients = 43)), lapply(names(EX), function(k) data.table(cohort = k, carriers = sum(EX[[k]]$g == match("RND1", G)), patients = uniqueN(EX[[k]]$p)))))
ci <- mapply(wilson, rnd$carriers, rnd$patients); rnd[, `:=`(low = ci[1, ], high = ci[2, ])]; show(rnd, "Patients with a coding RND1 mutation (Wilson interval)", 4)
x <- fread(paste0(P10, "Fig26_RND1_TCGA_expression_cn_clinical.tsv"), na.strings = c("", "NA")); x[, sub := factor(sub, c("LumA", "LumB", "Her2", "Basal", "Normal"))]
kruskal.test(lexp ~ sub, x); exs <- x[!is.na(sub), .(n = .N, median_log2 = median(lexp)), keyby = sub]
pw <- sapply(levels(x$sub)[-1], function(s) wilcox.test(x[sub == "LumA"]$lexp, x[sub == s]$lexp, exact = FALSE)$p.value); exs[, holm_p_vs_LumA := c(NA, p.adjust(pw, "holm"))]; show(exs, "RND1 expression by subtype (TCGA-BRCA)", 5)
dc <- x[!is.na(log2cna) & !is.na(lexp) & !is.na(sub)]; rho <- sp(dc$log2cna, dc$lexp); c(n = nrow(dc), rho = rho)
sv <- x[!is.na(time) & !is.na(event) & !is.na(lexp) & time > 0]; sv[, z := (lexp - mean(lexp)) / sd(lexp)]; sv[, tert := cut(lexp, quantile(lexp, 0:3 / 3), c("low", "middle", "high"), include.lowest = TRUE)]
survdiff(Surv(time, event) ~ tert, droplevels(sv[tert != "middle"])); survfit(Surv(time, event) ~ tert, sv)
cx1 <- coxph(Surv(time, event) ~ z, sv, ties = "breslow"); cx2 <- coxph(Surv(time, event) ~ z + age + sub, sv, ties = "breslow")
cxt <- rbindlist(lapply(list(unadjusted = cx1, adjusted = cx2), function(m) { s <- summary(m); data.table(n = s$n, deaths = s$nevent, HR = s$conf.int[1, 1], low = s$conf.int[1, 3], high = s$conf.int[1, 4], p = s$coefficients[1, 5]) }), idcol = "model"); show(cxt, "Cox regression, RND1 expression per standard deviation")
#' ## Planning calculations: reads for amplicon sequencing and DNA for droplet PCR
#+ power
need <- function(v, err = .001, a = .001) { n <- 20; repeat { if (pbinom(qbinom(a, n, err, lower.tail = FALSE), n, v, lower.tail = FALSE) >= .95) return(n); n <- n + 20 } }
dd <- function(v) { ngd <- 10^seq(-1.5, 2, length.out = 400); ngd[which(ppois(2, 303 * ngd * v, lower.tail = FALSE) >= .95)[1]] }
vv <- c(.02, .05, .08, .15); show(data.table(true_VAF = vv, reads_for_95pct = sapply(vv, need), ng_DNA_for_95pct = sapply(vv, dd)), "Idealised detection requirements")
show(rd("Fig28rev_detection_limits.tsv"), "Detection limits in the Japanese pools")

#' # Driver selection, signatures and benchmark: result tables
#' The code that produced the first seven tables is in Part B.
#+ selection
ds <- rd("P2E_dNdScv_gene_selection.tsv"); ds <- unique(ds[order(qglobal_cv)], by = "gene")
show(ds[1:15, intersect(c("gene", "n_syn", "n_mis", "n_non", "n_spl", "n_ind", "pglobal_cv", "qglobal_cv"), names(ds)), with = FALSE], "dNdScv, F2E: fifteen smallest q-values", 5)
show(rd("P2E_dNdScv_global.tsv"), "Global dN/dS (F2E)"); gs <- rd("P2E_gene_set_dNdS.tsv"); show(gs[name == "wall"], "Set-level dN/dS, all coding classes")
tc <- rd("Fig32_TCGA_dNdScv_gene_selection.tsv"); tc <- unique(tc[order(qglobal_cv)], by = "gene"); show(tc[1:15, intersect(c("gene", "n_syn", "n_mis", "n_non", "pglobal_cv", "qglobal_cv"), names(tc)), with = FALSE], "dNdScv, TCGA-BRCA (968 patients)", 5)
vp <- pg[N_F2E > 0, .(gene, N_F2E, expected, log2_ratio = log2((N_F2E + .5) / (expected + .5)))]; vp[, p_dNdScv := ds$pglobal_cv[match(gene, ds$gene)]]; show(vp[order(p_dNdScv)][1:15], "Observed against expected, with selection p", 5)
m96 <- rd("P2E_96channel.tsv"); six <- m96[, .(SNVs = sum(pooled)), by = .(class = substr(channel, 3, 5))]; six[, pct := 100 * SNVs / sum(SNVs)]; show(six, "Pooled F2E spectrum"); show(rd("P2E_signature_fit_summary.tsv"), "Signature refit summary (descriptive)", 3, 44)
#' ## Planted-driver benchmark, summarised again from the replicates
#+ bench
bp <- rd("P2E_benchmark_replicates.tsv"); mc <- c("AUC", "recall_top50", "calls_q10", "true_calls", "false_calls", "recall_top50_hotspot", "recall_top50_truncating", "longest5pct_among_top50_nonplanted")
bsu <- bp[, lapply(.SD, function(v) mean(as.numeric(v), na.rm = TRUE)), by = .(scenario, method), .SDcols = mc]; show(bsu, "Mean over replicates")
show(rd("Fig10_ComBatseq_audit_final_matrix.tsv"), "ComBat-seq audit (code in Part B); diagnostic only, not used for inference")

#' # Treatment matching, docking and structure
#+ docking, results = "asis"
show(rd("therapeutic_landscape_summary.tsv", P11), "Tiers of drug evidence (F2E, 43 patients)"); aa <- rd("F2E_calls_with_AAChange.tsv", P11)
al <- c("p.E542K", "p.E545K", "p.Q546K", "p.H1047R", "p.C420R", "p.N345K"); pk <- aa[gene == "PIK3CA" & aa %in% al]; pk[, response := resp[patient]]
hot <- dcast(pk[, .(n = uniqueN(patient)), by = .(allele = aa, response)], allele ~ response, value.var = "n", fill = 0); show(hot, "PIK3CA hotspot alleles by response (Figure 19)")
sc_ <- rd("docking_scores_all.tsv", P11); show(dcast(sc_, drug + cls ~ target, value.var = "best"), "Best docking score, kcal/mol", 1, 40)
emw <- function(a, b) { v <- c(a, b); U <- function(i) sum(outer(v[i], v[-i], function(p, q) (p < q) + .5 * (p == q))); u <- apply(combn(length(v), length(a)), 2, U); mean(u >= U(seq_along(a)) - 1e-9) }
k0 <- rd("known_vs_control_mannwhitney.tsv", P11)
mw <- rbindlist(lapply(seq_len(nrow(k0)), function(i) { a <- sc_[target == k0$target[i] & cls == k0$drug_class[i] & !is.na(best)]$best; b <- sc_[target == k0$target[i] & cls == "control" & !is.na(best)]$best
  data.table(target = k0$target[i], class = k0$drug_class[i], n_known = length(a), n_control = length(b), median_known = median(a), median_control = median(b), AUC = mean(outer(a, b, function(p, q) (p < q) + .5 * (p == q))), p_exact_permutation = emw(a, b), p_project = k0$p_exact_one_sided[i]) }))
show(mw, "Known drugs against controls (one-sided exact test; the project value ignores ties)", 4)
for (f in c("redocking_rmsd.tsv", "redocking_sensitivity.tsv", "mutation_to_ligand_distance.tsv", "ER_helix12_shift.tsv", "AKT1_E17_kinase_contacts.tsv")) { cat("\n\n"); print(show(rd(f, P11), f)) }

#' # Part B: slow R analyses (full code)
#' These blocks are the R code that wrote the tables shown in Part A. They run only when `RUN_LONG <- TRUE`.

#' ## Gene sets of human Reactome pathways
#' Source file: `13a_export_human_pathway_genesets.R`
#+ partB1, eval = RUN_LONG
suppressMessages({library(reactome.db); library(org.Hs.eg.db); library(data.table)})
OUT <- "project/Phases of Analysis/phase10 - Revision and Reconciliation/master_tables/"
nm <- unlist(as.list(reactomePATHID2NAME)); nm <- nm[grepl("^R-HSA-", names(nm))]
ex <- as.list(reactomePATHID2EXTID); ex <- ex[names(ex) %in% names(nm)]
dt <- rbindlist(lapply(names(ex), function(p) data.table(pathway_id = p, entrez = unique(ex[[p]]))))
dt <- dt[!is.na(entrez)]; sym <- mapIds(org.Hs.eg.db, unique(dt$entrez), "SYMBOL", "ENTREZID", multiVals = "first")
dt[, symbol := sym[entrez]]; dt <- unique(dt[!is.na(symbol), .(pathway_id, symbol)]); dt[, pathway_name := sub("^Homo sapiens: ", "", nm[pathway_id])]
fwrite(dt, paste0(OUT, "C_reactome_human_pathway_genesets.tsv"), sep = "\t"); cat("pathways:", uniqueN(dt$pathway_id), " rows:", nrow(dt), "\n")

#' ## dNdScv: GRCh38 reference and first selection run
#' Source file: `40c_dndscv_build_ref_and_run.R`
#+ partB2, eval = RUN_LONG
suppressMessages({library(dndscv); library(BSgenome.Hsapiens.UCSC.hg38); library(Biostrings); library(Rsamtools)})
R <- "project/Phases of Analysis/phase10 - Revision and Reconciliation/"; OUT <- paste0(R, "master_tables/"); REF <- paste0(R, "external_reference/dndscv_hg38/"); dir.create(REF, showWarnings = FALSE)
fa <- file.path(Sys.getenv("TEMP"), "hg38_primary_nochr.fa"); rd <- paste0(REF, "RefCDS_GRCh38_GENCODEv44_MANE.rda")
if (!file.exists(rd)) {
  # Rsamtools on Windows cannot seek beyond 2 GB in one FASTA, so the genome is split into two FASTA files (<2 GB each); buildref() runs per chunk and the RefCDS lists are concatenated.
  chunks <- list(A = as.character(1:8), B = c(as.character(9:22), "X", "Y")); parts <- list()
  for (nm in names(chunks)) {
    fa <- file.path(Sys.getenv("TEMP"), paste0("hg38_chunk", nm, ".fa")); for (f in c(fa, paste0(fa, ".fai"))) if (file.exists(f)) file.remove(f)
    con <- file(fa, "wb")   # binary mode: plain LF line endings
    for (ch in chunks[[nm]]) { sq <- as.character(getSeq(BSgenome.Hsapiens.UCSC.hg38, paste0("chr", ch))); n <- nchar(sq); st <- seq(1, n, by = 80); writeLines(c(paste0(">", ch), substring(sq, st, pmin(st + 79, n))), con, sep = "
", useBytes = TRUE); rm(sq, st) }
    close(con); indexFa(fa); message("chunk ", nm, " fasta: ", round(file.size(fa) / 1e9, 2), " GB")
    po <- paste0(REF, "RefCDS_part", nm, ".rda")
    buildref(cdsfile = paste0(OUT, "dNdScv_input_CDS_table_GENCODEv44.tsv"), genomefile = fa, outfile = po, onlychrs = chunks[[nm]], useids = TRUE)
    e <- new.env(); load(po, e); parts[[nm]] <- list(RefCDS = e$RefCDS, gr = e$gr_genes); file.remove(fa, paste0(fa, ".fai"))
  }
  RefCDS <- c(parts$A$RefCDS, parts$B$RefCDS); gr_genes <- c(parts$A$gr, parts$B$gr); save(RefCDS, gr_genes, file = rd)
  message("RefCDS genes: ", length(RefCDS))
}
mut <- read.delim(paste0(OUT, "dNdScv_input_mutations_S16_final.tsv"), stringsAsFactors = FALSE); mut$chr <- as.character(mut$chr)
run <- function(m, tag) {
  d <- dndscv(m, refdb = rd, cv = NULL, max_coding_muts_per_sample = 20000, max_muts_per_gene_per_sample = 3, use_indel_sites = FALSE, outmats = TRUE)
  g <- d$sel_cv; write.table(g, paste0(OUT, "Fig23_dNdScv_gene_selection_", tag, ".tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(d$globaldnds, paste0(OUT, "Fig23_dNdScv_global_dNdS_", tag, ".tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(d$annotmuts, paste0(OUT, "Fig23_dNdScv_annotated_mutations_", tag, ".tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  cat("\n==", tag, "==\npatients:", length(unique(m$sampleID)), "| SNVs:", nrow(m), "| coding SNVs kept:", nrow(d$annotmuts), "\n"); print(d$globaldnds); cat("sel_cv columns:", paste(names(g), collapse = ", "), "
"); gg <- g[order(g$qallsubs_cv), ]; gg$gene <- sub("^[^:]*:", "", gg$gene_name); print(head(gg[, intersect(c("gene", "n_syn", "n_mis", "n_non", "n_spl", "n_ind", "wmis_cv", "wnon_cv", "pallsubs_cv", "qallsubs_cv"), names(gg))], 20))
  d }
d1 <- run(mut, "all43")
cod <- table(d1$annotmuts$sampleID); keep <- names(cod)[cod <= 10000]; cat("patients with <= 10000 coding SNVs:", length(keep), "\n")
d2 <- run(mut[mut$sampleID %in% keep, ], "le10000coding")
save(d1, d2, file = paste0(REF, "dndscv_results_S16.rda"))

#' ## dNdScv by call set, and 96-class contexts
#' Source file: `51a_sensitivity_dndscv_contexts.R`
#+ partB3, eval = RUN_LONG
suppressMessages({library(dndscv); library(MutationalPatterns); library(BSgenome.Hsapiens.UCSC.hg38); library(GenomicRanges); library(GenomeInfoDb)})
R <- "project/Phases of Analysis/phase10 - Revision and Reconciliation/"; MT <- paste0(R, "master_tables/"); rd <- paste0(R, "external_reference/dndscv_hg38/RefCDS_GRCh38_GENCODEv44_MANE.rda")
d <- read.delim(gzfile(paste0(MT, "S16_PASS_calls_repaired_counts.tsv.gz")), stringsAsFactors = FALSE, colClasses = c(chr = "character", ref = "character", alt = "character")); d <- d[d$vclass != "swapped pair" & d$chr %in% c(1:22, "X", "Y"), ]
tf <- function(x) x %in% c("True", "TRUE", TRUE); d$F0 <- tf(d$F0); d$F1 <- tf(d$F1); d$F2 <- tf(d$F2); cat("calls (41 pairs): F0", sum(d$F0), "F1", sum(d$F1), "F2", sum(d$F2), "\n")
conv <- function(x) { r <- x$ref; a <- x$alt; nr <- nchar(r); na <- nchar(a); snv <- nr == 1 & na == 1; del <- nr > 1 & na == 1 & substr(r, 1, 1) == a; ins <- nr == 1 & na > 1 & substr(a, 1, 1) == r
  out <- rbind(data.frame(sampleID = x$patient[snv], chr = x$chr[snv], pos = x$pos[snv], ref = r[snv], mut = a[snv]), data.frame(sampleID = x$patient[del], chr = x$chr[del], pos = x$pos[del] + 1L, ref = substr(r[del], 2, nr[del]), mut = "-"), data.frame(sampleID = x$patient[ins], chr = x$chr[ins], pos = x$pos[ins], ref = "-", mut = substr(a[ins], 2, na[ins])))
  cat("  dNdScv input: SNV", sum(snv), "deletions", sum(del), "insertions", sum(ins), "left out (complex/MNV)", sum(!(snv | del | ins)), "\n"); out }
for (tag in c("F1", "F2")) {
  cat("==", tag, "==\n"); m <- conv(d[d[[tag]], ]); o <- dndscv(m, refdb = rd, cv = NULL, outmats = FALSE); g <- o$sel_cv; g$gene <- sub("^[^:]*:", "", g$gene_name)
  write.table(g, paste0(MT, "Fig31_dNdScv_", tag, "_gene_selection.tsv"), sep = "\t", quote = FALSE, row.names = FALSE); write.table(o$globaldnds, paste0(MT, "Fig31_dNdScv_", tag, "_global.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  qc <- intersect(c("qglobal_cv", "qallsubs_cv"), names(g))[1]; gg <- g[order(g[[qc]]), ]; print(o$globaldnds); cat("ranking by", qc, "\n"); print(head(gg[, intersect(c("gene", "n_syn", "n_mis", "n_non", "n_spl", "n_ind", "wmis_cv", "wnon_cv", "wind_cv", "qallsubs_cv", "qind_cv", "qglobal_cv"), names(gg))], 15), row.names = FALSE)
  cat("annotated coding mutations:", nrow(o$annotmuts), "| samples:", length(unique(o$annotmuts$sampleID)), "\n")
  s <- d[d[[tag]] & nchar(d$ref) == 1 & nchar(d$alt) == 1, ]; gl <- GRangesList(lapply(split(s, s$patient), function(x) { gr <- GRanges(paste0("chr", x$chr), IRanges(x$pos, width = 1)); gr$REF <- x$ref; gr$ALT <- x$alt; genome(gr) <- "hg38"; gr }))
  mm <- mut_matrix(gl, BSgenome.Hsapiens.UCSC.hg38); write.table(data.frame(channel = rownames(mm), mm, check.names = FALSE), paste0(MT, "Fig31_96channel_", tag, ".tsv"), sep = "\t", quote = FALSE, row.names = FALSE); cat("96-channel matrix:", ncol(mm), "patients, median SNVs", median(colSums(mm)), "\n")
}

#' ## dNdScv, set-level dN/dS, 96-class matrix and signature refit on F2E
#' Source file: `59a_primary_F2E_dndscv_signatures.R`
#+ partB4, eval = RUN_LONG
suppressMessages({library(dndscv); library(MutationalPatterns); library(BSgenome.Hsapiens.UCSC.hg38); library(GenomicRanges); library(GenomeInfoDb)}); set.seed(5959)
R <- "project/Phases of Analysis/phase10 - Revision and Reconciliation/"; MT <- paste0(R, "master_tables/"); rd <- paste0(R, "external_reference/dndscv_hg38/RefCDS_GRCh38_GENCODEv44_MANE.rda")
d <- read.delim(gzfile(paste0(MT, "S16_calls_v2_recalled_contamination.tsv.gz")), stringsAsFactors = FALSE, colClasses = c(chr = "character", ref = "character", alt = "character"))
d <- d[d$F2E %in% c("True", "TRUE", TRUE) & d$chr %in% c(1:22, "X", "Y"), ]; cat("F2E calls:", nrow(d), "| patients:", length(unique(d$patient)), "\n")
conv <- function(x) { r <- x$ref; a <- x$alt; nr <- nchar(r); na <- nchar(a); snv <- nr == 1 & na == 1; del <- nr > 1 & na == 1 & substr(r, 1, 1) == a; ins <- nr == 1 & na > 1 & substr(a, 1, 1) == r
  rbind(data.frame(sampleID = x$patient[snv], chr = x$chr[snv], pos = x$pos[snv], ref = r[snv], mut = a[snv]), data.frame(sampleID = x$patient[del], chr = x$chr[del], pos = x$pos[del] + 1L, ref = substr(r[del], 2, nr[del]), mut = "-"), data.frame(sampleID = x$patient[ins], chr = x$chr[ins], pos = x$pos[ins], ref = "-", mut = substr(a[ins], 2, na[ins]))) }
m <- conv(d); o <- dndscv(m, refdb = rd, cv = NULL, outmats = FALSE); g <- o$sel_cv; g$gene <- sub("^[^:]*:", "", g$gene_name)
write.table(g, paste0(MT, "P2E_dNdScv_gene_selection.tsv"), sep = "\t", quote = FALSE, row.names = FALSE); write.table(o$globaldnds, paste0(MT, "P2E_dNdScv_global.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(o$globaldnds); print(head(g[order(g$qglobal_cv), c("gene", "n_syn", "n_mis", "n_non", "n_spl", "n_ind", "qglobal_cv")], 12), row.names = FALSE); cat("coding mutations annotated:", nrow(o$annotmuts), "\n")
load(rd); allg <- sapply(RefCDS, function(x) x$gene_name); sym <- sub("^[^:]*:", "", allg); rm(RefCDS, gr_genes); invisible(gc())
ps <- read.delim(paste0(MT, "C_reactome_human_pathway_genesets.tsv"), stringsAsFactors = FALSE)
PRE <- c("ECM proteoglycans" = "R-HSA-3000178", "Laminin interactions" = "R-HSA-3000157", "MET activates PTK2 signaling" = "R-HSA-8874081", "RHO GTPase cycle" = "R-HSA-9012999", "Signaling by Rho GTPases" = "R-HSA-194315")
dv <- read.delim(paste0(MT, "Drivers_IntOGen_breast_nonTCGA.tsv"), stringsAsFactors = FALSE); DRV <- dv$symbol[dv$n_nonTCGA_breast_cohorts >= 2]
sets <- c(lapply(PRE, function(id) unique(ps$symbol[ps$pathway_id == id])), list("Breast drivers, IntOGen non-TCGA (44)" = DRV))
one <- function(genes, label) { gl <- allg[sym %in% genes]; if (length(gl) < 5) return(NULL); r <- tryCatch(dndscv(m, refdb = rd, cv = NULL, gene_list = gl, outmats = FALSE, outp = 1), error = function(e) NULL); if (is.null(r)) return(NULL)
  x <- r$globaldnds; data.frame(set = label, n_genes = length(gl), name = x$name, mle = x$mle, cilow = x$cilow, cihigh = x$cihigh, n_coding_mut = nrow(r$annotmuts)) }
res <- do.call(rbind, lapply(names(sets), function(nm) one(sets[[nm]], nm))); sig <- g$gene[g$qglobal_cv < 0.1]
res <- rbind(res, do.call(rbind, lapply(names(PRE), function(nm) one(setdiff(sets[[nm]], c(sig, DRV)), paste0(nm, " | drivers and significant genes removed")))))
bg <- setdiff(sym, c(sig, DRV)); nE <- length(intersect(sets[["ECM proteoglycans"]], sym)); nul <- list()
for (i in 1:200) { x <- one(sample(bg, nE), paste0("random_", i)); if (!is.null(x)) nul[[length(nul) + 1]] <- x }
nul <- do.call(rbind, nul); write.table(nul, paste0(MT, "P2E_random_sets_dNdS.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
w <- nul$mle[nul$name == "wall"]; res$p_vs_random <- ifelse(res$name == "wall", sapply(res$mle, function(v) (1 + sum(w >= v)) / (1 + length(w))), NA)
write.table(res, paste0(MT, "P2E_gene_set_dNdS.tsv"), sep = "\t", quote = FALSE, row.names = FALSE); print(res[res$name == "wall", ], row.names = FALSE); cat("random sets wall: median", median(w), "95% range", quantile(w, c(.025, .975)), "\n")
s <- d[nchar(d$ref) == 1 & nchar(d$alt) == 1, ]; grl <- GRangesList(lapply(split(s, s$patient), function(x) { gr <- GRanges(paste0("chr", x$chr), IRanges(x$pos, width = 1)); gr$REF <- x$ref; gr$ALT <- x$alt; genome(gr) <- "hg38"; gr }))
mm <- mut_matrix(grl, BSgenome.Hsapiens.UCSC.hg38); mm <- cbind(mm, pooled = rowSums(mm)); write.table(data.frame(channel = rownames(mm), mm, check.names = FALSE), paste0(MT, "P2E_96channel.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
sg <- read.delim(paste0(MT, "Fig25_COSMIC_v32_exome_rescaled_signatures.tsv"), check.names = FALSE); sig <- as.matrix(sg[, -1]); rownames(sig) <- sg$channel; sig <- sig[rownames(mm), ]
fit <- fit_to_signatures_strict(mm, sig, max_delta = 0.004, method = "backward"); co <- fit$fit_res$contribution; rec <- fit$fit_res$reconstructed
cs <- sapply(seq_len(ncol(mm)), function(j) cos_sim(mm[, j], rec[, j])); ex <- data.frame(signature = rownames(co), co, check.names = FALSE); write.table(ex, paste0(MT, "P2E_signature_exposures.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
fs <- data.frame(sample = colnames(mm), snvs = colSums(mm), cosine = cs); write.table(fs, paste0(MT, "P2E_signature_fit_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("SNVs per patient: median", median(colSums(mm[, -ncol(mm)])), "| pooled cosine", round(cs[ncol(mm)], 3), "| median per-patient cosine", round(median(cs[-ncol(mm)]), 3), "\n"); p <- co[, "pooled"]; print(round(sort(p[p > 0] / sum(p), decreasing = TRUE), 3))

#' ## dNdScv matched design (F2E, 43 pairs; TCGA draws)
#' Source file: `60a_dndscv_matched_F2E.R`
#+ partB5, eval = RUN_LONG
suppressMessages(library(dndscv)); set.seed(6060)
R <- "project/Phases of Analysis/phase10 - Revision and Reconciliation/"; MT <- paste0(R, "master_tables/"); rd <- paste0(R, "external_reference/dndscv_hg38/RefCDS_GRCh38_GENCODEv44_MANE.rda")
d <- read.delim(gzfile(paste0(MT, "S16_calls_v2_recalled_contamination.tsv.gz")), stringsAsFactors = FALSE, colClasses = c(chr = "character", ref = "character", alt = "character")); d <- d[d$chr %in% c(1:22, "X", "Y"), ]
tf <- function(x) x %in% c("True", "TRUE", TRUE); for (k in c("F0", "F1E", "F2E")) d[[k]] <- tf(d[[k]])
conv <- function(x, indels) { r <- x$ref; a <- x$alt; nr <- nchar(r); na <- nchar(a); snv <- nr == 1 & na == 1; del <- nr > 1 & na == 1 & substr(r, 1, 1) == a; ins <- nr == 1 & na > 1 & substr(a, 1, 1) == r
  out <- data.frame(sampleID = x$patient[snv], chr = x$chr[snv], pos = x$pos[snv], ref = r[snv], mut = a[snv])
  if (indels) out <- rbind(out, data.frame(sampleID = x$patient[del], chr = x$chr[del], pos = x$pos[del] + 1L, ref = substr(r[del], 2, nr[del]), mut = "-"), data.frame(sampleID = x$patient[ins], chr = x$chr[ins], pos = x$pos[ins], ref = "-", mut = substr(a[ins], 2, na[ins])))
  attr(out, "left_out") <- sum(!(snv | del | ins)); out }
run <- function(m) dndscv(m, refdb = rd, cv = NULL, outmats = FALSE, max_coding_muts_per_sample = Inf, max_muts_per_gene_per_sample = Inf)
tidy <- function(o, indels) { g <- o$sel_cv; g$gene <- sub("^[^:]*:", "", g$gene_name); if (!"n_ind" %in% names(g)) g$n_ind <- 0L
  pc <- if (indels && "pglobal_cv" %in% names(g)) "pglobal_cv" else "pallsubs_cv"; qc <- sub("^p", "q", pc); data.frame(gene = g$gene, n_syn = g$n_syn, n_mis = g$n_mis, n_non = g$n_non, n_spl = g$n_spl, n_ind = g$n_ind, wmis = g$wmis_cv, wnon = g$wnon_cv, p = g[[pc]], q = g[[qc]], p_column = pc, q_column = qc) }
G <- list(); GL <- list()
for (sub in c("43 pairs", "34 clean pairs")) { dd <- if (sub == "43 pairs") d else d[d$vclass == "clean", ]
  for (k in c("F0", "F1E", "F2E")) { if (sub != "43 pairs" && k == "F0") next
    for (ind in c(FALSE, TRUE)) { m <- conv(dd[dd[[k]], ], ind); cls <- if (ind) "substitutions + indels" else "substitutions only"; cat("==", sub, k, cls, "| input rows", nrow(m), "| complex/MNV left out", attr(m, "left_out"), "\n"); o <- run(m)
      g <- tidy(o, ind); g <- cbind(subset = sub, call_set = k, classes = cls, patients = length(unique(o$annotmuts$sampleID)), coding_mutations = nrow(o$annotmuts), g); G[[length(G) + 1]] <- g[g$n_syn + g$n_mis + g$n_non + g$n_spl + g$n_ind > 0 | g$q < 0.5, ]
      GL[[length(GL) + 1]] <- cbind(subset = sub, call_set = k, classes = cls, o$globaldnds); s <- g[order(g$q), ]; cat("   q<0.05:", sum(g$q < 0.05), "|", paste(head(s$gene[s$q < 0.05], 12), collapse = ", "), "| top p:", paste(sprintf("%s(%.1e)", head(s$gene, 5), head(s$p, 5)), collapse = " "), "\n") } } }
write.table(do.call(rbind, G), paste0("project/Phases of Analysis/phase13 - F2E rebuild/tables/", "Fig38_dNdScv_matched_genes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE); write.table(do.call(rbind, GL), paste0("project/Phases of Analysis/phase13 - F2E rebuild/tables/", "Fig38_dNdScv_matched_global.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
t <- read.delim(paste0(MT, "TCGA_GDC_BRCA_dndscv_input.tsv"), stringsAsFactors = FALSE, colClasses = "character"); t$pos <- as.integer(t$pos); ids <- unique(t$sampleID); cat("TCGA patients:", length(ids), "\n"); D <- list(); GF <- list()
for (i in 1:30) { s <- sample(ids, 43); mm <- t[t$sampleID %in% s, ]
  for (ind in c(TRUE, FALSE)) { m <- if (ind) mm else mm[mm$ref != "-" & mm$mut != "-" & nchar(mm$ref) == 1 & nchar(mm$mut) == 1, ]; o <- tryCatch(run(m), error = function(e) NULL); if (is.null(o)) next; g <- tidy(o, ind); cls <- if (ind) "substitutions + indels" else "substitutions only"; sig <- g$gene[g$q < 0.05]
    D[[length(D) + 1]] <- data.frame(draw = i, classes = cls, coding_mutations = nrow(o$annotmuts), median_coding_per_patient = median(table(factor(o$annotmuts$sampleID, levels = s))), genes_q05 = length(sig), genes = paste(sig, collapse = ","), wall = o$globaldnds["wall", "mle"])
    kk <- g[g$gene %in% c("PIK3CA", "TP53", "GATA3", "CDH1", "MAP3K1", "PTEN", "KMT2C", "RND1"), c("gene", "p", "q")]; GF[[length(GF) + 1]] <- cbind(draw = i, classes = cls, kk) }
  cat("draw", i, "done\n") }
D <- do.call(rbind, D); write.table(D, paste0("project/Phases of Analysis/phase13 - F2E rebuild/tables/", "Fig38_TCGA_draws_of_41.tsv"), sep = "\t", quote = FALSE, row.names = FALSE); write.table(do.call(rbind, GF), paste0("project/Phases of Analysis/phase13 - F2E rebuild/tables/", "Fig38_TCGA_draws_gene_frequency.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(aggregate(genes_q05 ~ classes, D, function(x) c(median = median(x), min = min(x), max = max(x)))); print(sort(table(unlist(strsplit(D$genes[D$classes == "substitutions + indels"], ","))), decreasing = TRUE))
cat("ALLDONE\n")

#' ## dNdScv in TCGA-BRCA and pathway selection
#' Source file: `53b_tcga_dndscv_ECM_selection.R`
#+ partB6, eval = RUN_LONG
suppressMessages(library(dndscv)); set.seed(5353)
R <- "project/Phases of Analysis/phase10 - Revision and Reconciliation/"; MT <- paste0(R, "master_tables/"); rd <- paste0(R, "external_reference/dndscv_hg38/RefCDS_GRCh38_GENCODEv44_MANE.rda")
load(rd); allg <- sapply(RefCDS, function(x) x$gene_name); sym <- sub("^[^:]*:", "", allg); rm(RefCDS, gr_genes); gc()
m <- read.delim(paste0(MT, "TCGA_GDC_BRCA_dndscv_input.tsv"), stringsAsFactors = FALSE, colClasses = "character"); m$pos <- as.integer(m$pos)
o <- dndscv(m, refdb = rd, cv = NULL, outmats = FALSE); g <- o$sel_cv; g$gene <- sub("^[^:]*:", "", g$gene_name); write.table(g, paste0(MT, "Fig32_TCGA_dNdScv_gene_selection.tsv"), sep = "\t", quote = FALSE, row.names = FALSE); write.table(o$globaldnds, paste0(MT, "Fig32_TCGA_dNdScv_global.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("TCGA: coding mutations used", nrow(o$annotmuts), "| samples", length(unique(o$annotmuts$sampleID)), "\n"); print(o$globaldnds); sig <- g$gene[g$qglobal_cv < 0.1]; cat("genes q<0.1:", length(sig), "| q<0.05:", sum(g$qglobal_cv < 0.05), "\n"); print(head(g[order(g$qglobal_cv), c("gene", "n_syn", "n_mis", "n_non", "n_spl", "n_ind", "qglobal_cv")], 40), row.names = FALSE)
ps <- read.delim(paste0(MT, "C_reactome_human_pathway_genesets.tsv"), stringsAsFactors = FALSE)
PRE <- c("ECM proteoglycans" = "R-HSA-3000178", "Laminin interactions" = "R-HSA-3000157", "MET activates PTK2 signaling" = "R-HSA-8874081", "RHO GTPase cycle" = "R-HSA-9012999", "Signaling by Rho GTPases" = "R-HSA-194315")
DRV <- c("PIK3CA", "TP53", "GATA3", "CDH1", "MAP3K1", "KMT2C", "PTEN", "NF1", "RB1", "CBFB", "AKT1", "MAP2K4", "PIK3R1", "CTCF", "ARID1A", "TBX3", "RUNX1", "NCOR1", "FOXA1", "SF3B1", "ERBB2", "CDKN1B", "ARID1B", "CASP8")
sets <- c(lapply(PRE, function(id) unique(ps$symbol[ps$pathway_id == id])), list("Known breast drivers (24)" = DRV))
one <- function(mm, genes, label, cohort) { gl <- allg[sym %in% genes]; if (length(gl) < 5) return(NULL)
  r <- tryCatch(dndscv(mm, refdb = rd, cv = NULL, gene_list = gl, outmats = FALSE, outp = 1), error = function(e) NULL); if (is.null(r)) return(NULL)
  d <- r$globaldnds; nmut <- sum(mm$chr != "") ; data.frame(cohort = cohort, set = label, n_genes = length(gl), name = d$name, mle = d$mle, cilow = d$cilow, cihigh = d$cihigh) }
res <- list()
for (nm in names(sets)) { res[[length(res) + 1]] <- one(m, sets[[nm]], nm, "TCGA-BRCA"); res[[length(res) + 1]] <- one(m, setdiff(sets[[nm]], sig), paste0(nm, " | significant genes removed"), "TCGA-BRCA") }
bg <- setdiff(sym, c(sig, DRV)); nE <- length(intersect(sets[["ECM proteoglycans"]], sym)); nul <- list()
for (i in 1:200) { x <- one(m, sample(bg, nE), paste0("random_", i), "TCGA-BRCA"); if (!is.null(x)) nul[[i]] <- x }
nul <- do.call(rbind, nul); write.table(nul, paste0(MT, "Fig32_TCGA_random_sets_dNdS.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
k <- read.delim(gzfile(paste0(MT, "S16_PASS_calls_repaired_counts.tsv.gz")), stringsAsFactors = FALSE, colClasses = c(chr = "character", ref = "character", alt = "character")); k <- k[k$vclass != "swapped pair" & k$F1 %in% c("True", "TRUE", TRUE) & nchar(k$ref) == 1 & nchar(k$alt) == 1, ]
km <- data.frame(sampleID = k$patient, chr = k$chr, pos = k$pos, ref = k$ref, mut = k$alt)
for (nm in names(sets)) res[[length(res) + 1]] <- one(km, sets[[nm]], nm, "South Korea F1 (41 pairs, SNVs)")
res <- do.call(rbind, res); write.table(res, paste0(MT, "Fig32_gene_set_dNdS.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
w <- res[res$name == "wall", ]; w$p_vs_random <- NA
for (i in seq_len(nrow(w))) if (w$cohort[i] == "TCGA-BRCA") w$p_vs_random[i] <- (1 + sum(nul$mle[nul$name == "wall"] >= w$mle[i])) / (1 + sum(nul$name == "wall"))
print(w[, c("cohort", "set", "n_genes", "mle", "cilow", "cihigh", "p_vs_random")], row.names = FALSE); cat("random sets (wall): median", median(nul$mle[nul$name == "wall"]), "95% range", quantile(nul$mle[nul$name == "wall"], c(.025, .975)), "\n")
ecm <- g[g$gene %in% sets[["ECM proteoglycans"]], c("gene", "n_syn", "n_mis", "n_non", "n_spl", "n_ind", "wmis_cv", "qglobal_cv")]; print(head(ecm[order(ecm$qglobal_cv), ], 10), row.names = FALSE)

#' ## Planted-driver benchmark on the F2E background
#' Source file: `61a_benchmark_F2E_planted.R`
#+ partB7, eval = RUN_LONG
suppressMessages({library(dndscv); library(Biostrings)}); set.seed(6161); args <- commandArgs(TRUE); NREP <- if (length(args)) as.integer(args[1]) else 15
R <- "project/Phases of Analysis/phase10 - Revision and Reconciliation/"; MT <- paste0(R, "master_tables/"); rd <- paste0(R, "external_reference/dndscv_hg38/RefCDS_GRCh38_GENCODEv44_MANE.rda")
load(rd); sym <- sub("^[^:]*:", "", sapply(RefCDS, `[[`, "gene_name")); cdsl <- sapply(RefCDS, `[[`, "CDS_length")
gl <- read.delim(paste0(MT, "S16_gene_patient_counts_final.tsv"), stringsAsFactors = FALSE)[, c("gene", "exp_damaging_full", "is_flags", "gene_length")]; gl <- gl[gl$exp_damaging_full > 0 & !duplicated(gl$gene), ]
U <- data.frame(gene = sym, cds = cdsl, idx = seq_along(sym), stringsAsFactors = FALSE); U <- U[!duplicated(U$gene), ]; U <- merge(U, gl, by = "gene"); U$flags <- U$is_flags %in% c("True", "TRUE", TRUE)
dv <- read.delim(paste0(MT, "Drivers_IntOGen_breast_nonTCGA.tsv"), stringsAsFactors = FALSE); DRV <- unique(c(dv$symbol[dv$n_nonTCGA_breast_cohorts >= 2], "PIK3CA", "TP53", "GATA3"))
d <- read.delim(gzfile(paste0(MT, "S16_calls_v2_recalled_contamination.tsv.gz")), stringsAsFactors = FALSE, colClasses = c(chr = "character", ref = "character", alt = "character"))
d <- d[d$F2E %in% c("True", "TRUE", TRUE) & d$chr %in% c(1:22, "X", "Y") & !(d$gene %in% DRV), ]; pats <- sort(unique(d$patient))
conv <- function(x) { r <- x$ref; a <- x$alt; nr <- nchar(r); na <- nchar(a); snv <- nr == 1 & na == 1; del <- nr > 1 & na == 1 & substr(r, 1, 1) == a; ins <- nr == 1 & na > 1 & substr(a, 1, 1) == r
  rbind(data.frame(sampleID = x$patient[snv], chr = x$chr[snv], pos = x$pos[snv], ref = r[snv], mut = a[snv]), data.frame(sampleID = x$patient[del], chr = x$chr[del], pos = x$pos[del] + 1L, ref = substr(r[del], 2, nr[del]), mut = "-"), data.frame(sampleID = x$patient[ins], chr = x$chr[ins], pos = x$pos[ins], ref = "-", mut = substr(a[ins], 2, na[ins]))) }
BASE <- conv(d); cat("background mutations:", nrow(BASE), "| patients:", length(pats), "| universe genes:", nrow(U), "\n")
comp <- c(A = "T", C = "G", G = "C", T = "A")
gpos <- function(g) { x <- RefCDS[[g]]; p <- unlist(mapply(seq, x$intervals_cds[, 1], x$intervals_cds[, 2], SIMPLIFY = FALSE)); if (x$strand == -1) p <- rev(p); p }
genomic <- function(g, j, cb, ab) { x <- RefCDS[[g]]; p <- gpos(g)[j]; if (x$strand == 1) c(p, cb, ab) else c(p, comp[cb], comp[ab]) }
codons <- function(g) { s <- as.character(RefCDS[[g]]$seq_cds); n <- floor(nchar(s) / 3) - 1; list(s = s, n = n) }   # last codon (stop) excluded
GC <- as.list(Biostrings::GENETIC_CODE)
hotspot <- function(g) { cs <- codons(g); for (t in 1:200) { c0 <- sample(1:cs$n, 1); cod <- substr(cs$s, 3 * c0 - 2, 3 * c0); w <- sample(1:3, 1); b <- substr(cod, w, w); alt <- sample(setdiff(c("A", "C", "G", "T"), b), 1); nc <- cod; substr(nc, w, w) <- alt
  if (!grepl("N", cod) && GC[[cod]] != GC[[nc]] && GC[[nc]] != "*" && GC[[cod]] != "*") return(genomic(g, 3 * c0 - 3 + w, b, alt)) }; NULL }
nonsense <- function(g) { cs <- codons(g); for (t in 1:400) { c0 <- sample(1:cs$n, 1); cod <- substr(cs$s, 3 * c0 - 2, 3 * c0); if (grepl("N", cod) || GC[[cod]] == "*") next; w <- sample(1:3, 1); b <- substr(cod, w, w)
  for (alt in sample(setdiff(c("A", "C", "G", "T"), b))) { nc <- cod; substr(nc, w, w) <- alt; if (GC[[nc]] == "*") return(genomic(g, 3 * c0 - 3 + w, b, alt)) } }; NULL }
randsnv <- function(g) { s <- as.character(RefCDS[[g]]$seq_cds); j <- sample(1:nchar(s), 1); b <- substr(s, j, j); if (!(b %in% names(comp))) return(NULL); genomic(g, j, b, sample(setdiff(names(comp), b), 1)) }
row <- function(g, smp, v) data.frame(sampleID = smp, chr = RefCDS[[g]]$chr, pos = as.integer(v[1]), ref = unname(v[2]), mut = unname(v[3]))
pool <- U[!(U$gene %in% DRV) & U$cds >= 300, ]; SHORT <- pool$gene[pool$cds < 1500]; LONG <- pool$gene[pool$cds > 4000]
plant <- function(types) { genes <- c(sample(SHORT, 10), sample(LONG, 10)); out <- list(); info <- list()
  for (i in seq_along(genes)) { g <- genes[i]; gi <- U$idx[U$gene == g]; tp <- types[i]; k <- sample(2:5, 1); who <- sample(pats, k)
    if (tp == "hotspot") { v <- hotspot(gi); if (is.null(v)) next; for (p in who) out[[length(out) + 1]] <- row(gi, p, v) } else { for (p in who) { v <- nonsense(gi); if (!is.null(v)) out[[length(out) + 1]] <- row(gi, p, v) } }
    info[[length(info) + 1]] <- data.frame(gene = g, type = tp, size = ifelse(g %in% SHORT, "short", "long"), k = k) }
  list(m = do.call(rbind, out), info = do.call(rbind, info)) }
noise <- function(n = 3000) { gs <- sample(U$idx, n, replace = TRUE, prob = U$cds); do.call(rbind, lapply(gs, function(gi) { v <- randsnv(gi); if (is.null(v)) NULL else row(gi, sample(pats, 1), v) })) }
ptail <- function(N, off, fl) { E <- numeric(length(N)); for (g in list(fl, !fl)) E[g] <- off[g] * sum(N[g]) / sum(off[g]); p <- ppois(N - 1, E, lower.tail = FALSE); list(p = p, s = -log10(pmax(p, 1e-300)), E = E) }
auc <- function(s, y) { r <- rank(s); n1 <- sum(y); n0 <- sum(!y); (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
L5 <- U$cds >= quantile(U$cds, .95)
evalrep <- function(m, info, scen, rep) {
  o <- dndscv(m, refdb = rd, cv = NULL, outmats = FALSE); am <- o$annotmuts; am$gene <- sub("^[^:]*:", "", am$gene); ns <- unique(am[am$impact != "Synonymous", c("sampleID", "gene")])
  N <- as.numeric(table(factor(ns$gene, levels = U$gene))); sel <- o$sel_cv; sel$gene <- sub("^[^:]*:", "", sel$gene_name); dq <- sel$qglobal_cv[match(U$gene, sel$gene)]; dp <- sel$pglobal_cv[match(U$gene, sel$gene)]; dq[is.na(dq)] <- 1; dp[is.na(dp)] <- 1
  m2 <- ptail(N, U$exp_damaging_full, U$flags); m3 <- ptail(N, U$exp_damaging_full, rep(FALSE, nrow(U))); m4 <- ptail(N, U$cds, U$flags); m5 <- ptail(N, U$gene_length, U$flags)
  sc2 <- sum((N - m2$E)^2 / m2$E) / (nrow(U) - 2); pr <- (N - m2$E) / sqrt(m2$E * sc2)
  S <- list(M1_raw_count = list(s = N, q = NULL), M2_poisson_gnomAD_FLAGS = list(s = m2$s, q = p.adjust(m2$p, "BH")), M3_no_FLAGS = list(s = m3$s, q = p.adjust(m3$p, "BH")), M4_CDS_length_offset = list(s = m4$s, q = p.adjust(m4$p, "BH")),
            M5_genomic_span_offset = list(s = m5$s, q = p.adjust(m5$p, "BH")), M6_pearson_residual = list(s = pr, q = NULL), M7_dNdScv = list(s = -log10(pmax(dp, 1e-300)), q = dq))
  y <- U$gene %in% if (is.null(info)) character(0) else info$gene; res <- list()
  for (k in names(S)) { s <- S[[k]]$s + runif(length(N), 0, 1e-9); o_ <- order(-s); t20 <- U$gene[o_[1:20]]; t50 <- U$gene[o_[1:50]]; npl <- U$gene[o_][!y[o_]][1:50]
    q <- S[[k]]$q; called <- if (is.null(q)) NA else sum(q < .1); tp <- if (is.null(q)) NA else sum(q < .1 & y)
    rr <- data.frame(scenario = scen, rep = rep, method = k, planted = sum(y), AUC = if (sum(y)) auc(s, y) else NA, recall_top20 = if (sum(y)) mean(info$gene %in% t20) else NA, recall_top50 = if (sum(y)) mean(info$gene %in% t50) else NA,
      calls_q10 = called, true_calls = tp, false_calls = called - tp, FDP = if (is.na(called) || called == 0) NA else (called - tp) / called, longest5pct_among_top50_nonplanted = mean(npl %in% U$gene[L5]))
    if (!is.null(info)) for (grp in list(c("type", "hotspot"), c("type", "truncating"), c("size", "short"), c("size", "long"))) { gg <- info$gene[info[[grp[1]]] == grp[2]]; rr[[paste0("recall_top50_", grp[2])]] <- if (length(gg)) mean(gg %in% t50) else NA; rr[[paste0("called_q10_", grp[2])]] <- if (length(gg) && !is.null(q)) mean(q[match(gg, U$gene)] < .1) else NA }
    res[[k]] <- rr }
  do.call(rbind, lapply(res, function(z) { for (cc in c("recall_top50_hotspot", "called_q10_hotspot", "recall_top50_truncating", "called_q10_truncating", "recall_top50_short", "called_q10_short", "recall_top50_long", "called_q10_long")) if (!cc %in% names(z)) z[[cc]] <- NA; z })) }
SC <- list(S0_null = NULL, S1_hotspot = rep("hotspot", 20), S2_truncating = rep("truncating", 20), S3_mixed = rep(c("hotspot", "truncating"), 10), S4_mixed_plus_noise = rep(c("hotspot", "truncating"), 10), S5_null_plus_noise = NULL)
out <- list(); pinfo <- list(); f <- paste0(MT, "P2E_benchmark_replicates.tsv")
for (rep in 1:NREP) for (sc in names(SC)) { t0 <- Sys.time(); m <- BASE; info <- NULL
  if (!is.null(SC[[sc]])) { pl <- plant(SC[[sc]]); m <- rbind(m, pl$m); info <- pl$info; pinfo[[length(pinfo) + 1]] <- cbind(scenario = sc, rep = rep, info) }
  if (grepl("noise", sc)) m <- rbind(m, noise())
  r <- tryCatch(evalrep(m, info, sc, rep), error = function(e) { cat("ERROR", sc, rep, conditionMessage(e), "\n"); NULL }); if (!is.null(r)) out[[length(out) + 1]] <- r
  write.table(do.call(rbind, out), f, sep = "\t", quote = FALSE, row.names = FALSE); if (length(pinfo)) write.table(do.call(rbind, pinfo), paste0(MT, "P2E_benchmark_planted_genes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  cat(sprintf("rep %d %-20s mutations %d  %.0fs\n", rep, sc, nrow(m), as.numeric(difftime(Sys.time(), t0, units = "secs")))); flush.console() }
cat("DONE\n")

#' ## COSMIC v3.2 signature refit by stage
#' Source file: `43a_signature_fit_COSMIC.R`
#+ partB8, eval = RUN_LONG
suppressMessages({library(MutationalPatterns); library(BSgenome.Hsapiens.UCSC.hg38); library(data.table); library(GenomicRanges); library(Biostrings); library(GenomeInfoDb)})
R <- "project/"; B <- paste0(R, "Bioinformatics_All Resulted Studies_Merged Tables/"); OUT <- paste0(R, "Phases of Analysis/phase10 - Revision and Reconciliation/master_tables/"); ref <- BSgenome.Hsapiens.UCSC.hg38
sig <- get_known_signatures(muttype = "snv", source = "COSMIC", sig_type = "reference", incl_poss_artifacts = TRUE, genome = "GRCh38")
# get_known_signatures() returns no row names in this version: take the channel labels from the bundled reference file (identical values, checked) and verify against the mutation-matrix channel order below.
cf <- read.delim(file.path(system.file("extdata/signatures", package = "MutationalPatterns"), "snv_COSMIC_v3.2_reference_GRCh38.txt"), check.names = FALSE); stopifnot(isTRUE(all.equal(as.numeric(sig[, "SBS1"]), cf$SBS1)), isTRUE(all.equal(as.numeric(sig[, "SBS5"]), cf$SBS5)))
rownames(sig) <- paste0(substr(cf$Subtype, 1, 1), "[", cf$Type, "]", substr(cf$Subtype, 3, 3)); sig_tri <- cf$Subtype
chrs <- c(1:22, "X", "Y"); cds <- fread(paste0(OUT, "dNdScv_input_CDS_table_GENCODEv44.tsv")); gr <- reduce(GRanges(paste0("chr", cds$chr), IRanges(cds$chr.coding.start, cds$chr.coding.end)))
cdsseq <- getSeq(ref, gr); f_ex <- colSums(oligonucleotideFrequency(cdsseq, 3)); f_gn <- Reduce(`+`, lapply(paste0("chr", chrs), function(ch) colSums(oligonucleotideFrequency(DNAStringSet(getSeq(ref, ch)), 3))))
canon <- function(tri) { rc <- as.character(reverseComplement(DNAStringSet(tri))); ifelse(substr(tri, 2, 2) %in% c("C", "T"), tri, rc) }
col32 <- function(f) { tapply(f, canon(names(f)), sum) }; r32 <- col32(f_ex) / sum(f_ex) / (col32(f_gn) / sum(f_gn))
tri_of <- function(rn) paste0(substr(rn, 1, 1), substr(rn, 3, 3), substr(rn, 7, 7)); mult <- r32[sig_tri]; stopifnot(!anyNA(mult))
sigx <- sweep(sig, 1, as.numeric(mult), `*`); sigx <- sweep(sigx, 2, colSums(sigx), `/`)
write.table(data.frame(trinucleotide = names(r32), exome_over_genome = as.numeric(r32)), paste0(OUT, "Fig25_exome_over_genome_trinucleotide_ratio.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
c0 <- fread(paste0(B, "S16_01_cohort_merged_final.tsv"), select = c("sample", "CHROM", "POS", "REF", "ALT", "FILTER"), colClasses = "character"); c0[, CHROM := sub("^chr", "", CHROM)]
a0 <- fread(paste0(B, "S16_final_real_filtered_annovar.hg38_multianno.txt"), select = c("Chr", "Start", "Ref", "Alt", "AF_popmax"), colClasses = "character"); a0[, CHROM := sub("^chr", "", Chr)]; setnames(a0, c("Start", "Ref", "Alt"), c("POS", "REF", "ALT")); a0 <- unique(a0, by = c("CHROM", "POS", "REF", "ALT")); a0[, popmax := suppressWarnings(as.numeric(AF_popmax))]
m <- merge(c0, a0[, .(CHROM, POS, REF, ALT, popmax)], by = c("CHROM", "POS", "REF", "ALT"), all.x = TRUE); m <- m[nchar(REF) == 1 & nchar(ALT) == 1 & CHROM %in% chrs & REF %in% c("A", "C", "G", "T") & ALT %in% c("A", "C", "G", "T")]
m[, pass := FILTER == "PASS"]; m[, popok := is.na(popmax) | popmax < 0.01]
sets <- list(all = m, pass = m[pass == TRUE], pop = m[pass == TRUE & popok == TRUE]); pooled <- list(removed_by_PASS_filter = m[pass == FALSE], removed_by_population_screen = m[pass == TRUE & popok == FALSE])
cat("SNVs: all", nrow(sets$all), "| PASS", nrow(sets$pass), "| final", nrow(sets$pop), "| removed by PASS", nrow(pooled[[1]]), "| removed by population screen", nrow(pooled[[2]]), "\n")
tog <- function(d) { g <- GRanges(paste0("chr", d$CHROM), IRanges(as.integer(d$POS), width = 1)); g$REF <- d$REF; g$ALT <- d$ALT; GenomeInfoDb::genome(g) <- "hg38"; g }
mm <- function(d, bysample = TRUE) { if (bysample) { l <- split(d, d$sample); gl <- GRangesList(lapply(l, tog)) } else gl <- GRangesList(all = tog(d)); mt <- mut_matrix(gl, ref); stopifnot(identical(rownames(mt), rownames(sigx))); mt }
summ <- list(); contrib_all <- list()
for (nm in names(sets)) {
  mat <- mm(sets[[nm]]); write.table(data.frame(channel = rownames(mat), mat, check.names = FALSE), paste0(OUT, "Fig25_96channel_matrix_", nm, ".tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  fit <- fit_to_signatures_strict(mat, sigx, max_delta = 0.004, method = "backward"); co <- fit$fit_res$contribution; rec <- fit$fit_res$reconstructed
  cs <- sapply(seq_len(ncol(mat)), function(j) cos_sim(mat[, j], rec[, j])); write.table(data.frame(signature = rownames(co), co, check.names = FALSE), paste0(OUT, "Fig25_exposures_", nm, ".tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  summ[[nm]] <- data.frame(stage = nm, sample = colnames(mat), n_snv = colSums(mat), cosine_reconstruction = cs, n_signatures_used = colSums(co > 0)); cat(nm, "patients:", ncol(mat), "| median SNVs", median(colSums(mat)), "| median reconstruction cosine", round(median(cs), 3), "\n")
}
for (nm in names(pooled)) {
  mat <- mm(pooled[[nm]], FALSE); write.table(data.frame(channel = rownames(mat), mat, check.names = FALSE), paste0(OUT, "Fig25_96channel_matrix_", nm, ".tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  fit <- fit_to_signatures_strict(mat, sigx, max_delta = 0.004, method = "backward"); co <- fit$fit_res$contribution; rec <- fit$fit_res$reconstructed; cs <- cos_sim(mat[, 1], rec[, 1])
  write.table(data.frame(signature = rownames(co), co, check.names = FALSE), paste0(OUT, "Fig25_exposures_", nm, ".tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  top <- cos_sim_matrix(mat, sigx); topn <- sort(top[1, ], decreasing = TRUE)[1:6]; cat(nm, "SNVs:", sum(mat), "| reconstruction cosine", round(cs, 3), "| best raw cosines:", paste(names(topn), round(topn, 2), collapse = ", "), "\n")
  summ[[nm]] <- data.frame(stage = nm, sample = "pooled", n_snv = sum(mat), cosine_reconstruction = cs, n_signatures_used = sum(co > 0))
}
write.table(do.call(rbind, summ), paste0(OUT, "Fig25_fit_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(channel = rownames(sigx), sigx, check.names = FALSE), paste0(OUT, "Fig25_COSMIC_v32_exome_rescaled_signatures.tsv"), sep = "	", quote = FALSE, row.names = FALSE)

#' ## Local indel annotation against MANE
#' Source file: `45a_indel_annotation_local.R`
#+ partB9, eval = RUN_LONG
suppressMessages({library(data.table); library(GenomicRanges); library(Biostrings); library(BSgenome.Hsapiens.UCSC.hg38)})
R <- "project/"; B <- paste0(R, "Bioinformatics_All Resulted Studies_Merged Tables/"); OUT <- paste0(R, "Phases of Analysis/phase10 - Revision and Reconciliation/master_tables/"); ref <- BSgenome.Hsapiens.UCSC.hg38
c0 <- fread(paste0(B, "S16_01_cohort_merged_final.tsv"), select = c("sample", "CHROM", "POS", "REF", "ALT", "FILTER"), colClasses = "character"); c0[, CHROM := sub("^chr", "", CHROM)]; c0 <- c0[FILTER == "PASS" & CHROM %in% c(1:22, "X", "Y")]; c0[, POS := as.integer(POS)]
ind <- c0[nchar(REF) != nchar(ALT)]; mnv <- c0[nchar(REF) == nchar(ALT) & nchar(REF) > 1]; cat("PASS records: indels (length changes)", nrow(ind), "| MNVs (equal length >1)", nrow(mnv), "| patients with indels", uniqueN(ind$sample), "\n")
fwrite(mnv, paste0(OUT, "Fig27_mnv_records.tsv"), sep = "\t")
trim <- function(r, a, p) { rs <- strsplit(r, ""); as <- strsplit(a, ""); n <- length(r); sfx <- integer(n); pfx <- integer(n)
  for (i in seq_len(n)) { x <- rs[[i]]; y <- as[[i]]; lx <- length(x); ly <- length(y); k <- 0L; while (k < min(lx, ly) && x[lx - k] == y[ly - k]) k <- k + 1L; sfx[i] <- k
    lx2 <- lx - k; ly2 <- ly - k; j <- 0L; while (j < min(lx2, ly2) && x[j + 1] == y[j + 1]) j <- j + 1L; pfx[i] <- j }
  data.table(pos_n = p + pfx, ref_n = substr(r, pfx + 1, nchar(r) - sfx), alt_n = substr(a, pfx + 1, nchar(a) - sfx)) }
ind <- cbind(ind, trim(ind$REF, ind$ALT, ind$POS)); ind[, type := fifelse(ref_n == "", "insertion", fifelse(alt_n == "", "deletion", "complex"))]; ind[, net_len := nchar(alt_n) - nchar(ref_n)]
# left-alignment check (pure indels): could the indel still be shifted left?
pu <- ind[type != "complex"]; unit <- fifelse(pu$type == "deletion", pu$ref_n, pu$alt_n); lastb <- substring(unit, nchar(unit), nchar(unit)); prevb <- as.character(getSeq(ref, GRanges(paste0("chr", pu$CHROM), IRanges(pu$pos_n - 1L, width = 1L))))
cat("pure indels that could still be shifted left (should be ~0 for GATK output):", sum(lastb == prevb), "of", nrow(pu), "\n")
cds <- fread(paste0(OUT, "dNdScv_input_CDS_table_GENCODEv44.tsv")); setnames(cds, c("gene.id", "gene.name", "cds.id", "chr.coding.start", "chr.coding.end", "cds.start", "cds.end"), c("gene_id", "gene", "tx", "gs", "ge", "cs", "ce")); cds[, chr := as.character(chr)]
seg <- GRanges(cds$chr, IRanges(cds$gs, cds$ge)); mcols(seg) <- cds[, .(gene, strand, cs, ce, length)]
left_int <- ifelse(cds$strand == 1, cds$cs > 1, cds$ce < cds$length); right_int <- ifelse(cds$strand == 1, cds$ce < cds$length, cds$cs > 1)
spl <- c(GRanges(cds$chr[left_int], IRanges(cds$gs[left_int] - 2L, cds$gs[left_int] - 1L)), GRanges(cds$chr[right_int], IRanges(cds$ge[right_int] + 1L, cds$ge[right_int] + 2L))); spl$gene <- c(cds$gene[left_int], cds$gene[right_int])
iv <- GRanges(ind$CHROM, IRanges(ifelse(ind$type == "insertion", ind$pos_n - 1L, ind$pos_n), ifelse(ind$type == "insertion", ind$pos_n, ind$pos_n + pmax(nchar(ind$ref_n), 1L) - 1L)))
ov <- findOverlaps(iv, seg); sp <- findOverlaps(iv, spl); ind[, `:=`(gene = NA_character_, cls = "non-coding")]
hit_cds <- data.table(i = queryHits(ov), j = subjectHits(ov)); hit_cds[, `:=`(gene = seg$gene[j], s = start(seg)[j], e = end(seg)[j])]
hit_cds[, `:=`(qs = start(iv)[i], qe = end(iv)[i])]; hit_cds[, inside := qs >= s & qe <= e]; hit_cds <- hit_cds[order(i, -inside)][!duplicated(i)]
ind[hit_cds$i, gene := hit_cds$gene]; ind[hit_cds$i, cls := ifelse(hit_cds$inside, ifelse(ind$net_len[hit_cds$i] %% 3 != 0, "frameshift", "in-frame"), "CDS-boundary (spans exon edge)")]
# an insertion exactly at the first/last base of a segment is a boundary event, not inside; handled by 'inside' (needs both flanking bases)
shits <- data.table(i = queryHits(sp), g = spl$gene[subjectHits(sp)]); shits <- shits[!duplicated(i)]; ind[shits$i, `:=`(gene = fifelse(is.na(gene), shits$g, gene), cls = fifelse(cls %in% c("non-coding", "in-frame", "CDS-boundary (spans exon edge)"), "splice-site", cls))]
ind[cls == "frameshift" & !is.na(gene), lof_like := TRUE]; ind[cls %in% c("splice-site", "CDS-boundary (spans exon edge)"), lof_like := TRUE]
u <- fifelse(ind$type == "deletion", ind$ref_n, fifelse(ind$type == "insertion", ind$alt_n, "")); ind[, unit := u]; ind[, unit_len := nchar(unit)]
cand <- which(ind$type != "complex" & ind$unit_len >= 1 & ind$unit_len <= 6); nxt <- as.character(getSeq(ref, GRanges(paste0("chr", ind$CHROM[cand]), IRanges(ind$pos_n[cand], width = 80L))))
cop <- integer(length(cand)); for (k in seq_along(cand)) { un <- ind$unit[cand[k]]; ul <- nchar(un); s <- nxt[k]; n <- 0L; while ((n + 1L) * ul <= nchar(s) && substr(s, n * ul + 1L, (n + 1L) * ul) == un) n <- n + 1L; cop[k] <- n }
ind[, `:=`(copies = NA_integer_, tract_len = NA_integer_)]; ind[cand, copies := cop]; ind[cand, tract_len := cop * ind$unit_len[cand]]; ind[, str_like := !is.na(tract_len) & ((unit_len == 1 & tract_len >= 6) | (unit_len > 1 & tract_len >= 8))]
ind[, site := paste(CHROM, pos_n, ref_n, alt_n, sep = ":")]; ind[, n_patients_site := uniqueN(sample), by = site]
fwrite(ind[, .(sample, chrom = CHROM, pos_vcf = POS, ref_vcf = REF, alt_vcf = ALT, pos_n, ref_n, alt_n, type, net_len, gene, cls, lof_like, unit_len, copies, tract_len, str_like, n_patients_site)], paste0(OUT, "Fig27_indels_annotated.tsv"), sep = "\t")
s <- ind[, .N, by = .(cls, type)][order(-N)]; fwrite(s, paste0(OUT, "Fig27_indel_class_summary.tsv"), sep = "\t"); print(s)
cod <- ind[cls %in% c("frameshift", "in-frame", "splice-site", "CDS-boundary (spans exon edge)")]; cat("coding-region indels:", nrow(cod), "| patients:", uniqueN(cod$sample), "| genes:", uniqueN(cod$gene), "\n")
cat("coding indels STR-like:", sum(cod$str_like), "(", round(100 * mean(cod$str_like), 1), "%) | recurrent site (>=2 patients):", sum(cod$n_patients_site >= 2), "\n"); print(cod[cls == "frameshift", .N, by = .(str_like)])

#' ## RND1 windows for assay design
#' Source file: `44a_RND1_amplicon_windows.R`
#+ partB10, eval = RUN_LONG
suppressMessages({library(BSgenome.Hsapiens.UCSC.hg38); library(Biostrings); library(data.table)})
R <- "project/Phases of Analysis/phase10 - Revision and Reconciliation/master_tables/"
a <- fread(paste0(R, "Fig7_RND1_read_support_audit.tsv")); a <- a[kind != "intronic" | grepl("deletion", label) | nchar(ref) > 1 | nchar(alt) > 1]
a <- a[!duplicated(label)]; ref <- BSgenome.Hsapiens.UCSC.hg38
res <- rbindlist(lapply(seq_len(nrow(a)), function(i) { p <- a$pos[i]; s <- p - 150; e <- p + max(nchar(a$ref[i]), 1) - 1 + 150; sq <- as.character(getSeq(ref, "chr12", s, e)); chk <- as.character(getSeq(ref, "chr12", p, p + nchar(a$ref[i]) - 1))
  data.table(label = a$label[i], sample = a$sample[i], kind = a$kind[i], pos_hg38 = p, ref_len = nchar(a$ref[i]), ref_matches_genome = identical(toupper(chk), toupper(a$ref[i])), window_start = s, window_end = e, variant_offset_in_window = p - s + 1, gc_fraction = round(mean(strsplit(sq, "")[[1]] %in% c("G", "C")), 3), window_plus_strand = sq) }))
fwrite(res, paste0(R, "Fig26_RND1_amplicon_windows.tsv"), sep = "\t"); print(res[, !"window_plus_strand"])

#' ## ComBat-seq audit
#' Source file: `18_combatseq_audit.R`
#+ partB11, eval = RUN_LONG
suppressMessages({library(sva); library(data.table)}); set.seed(11)
ROOT <- "project/Phases of Analysis/"; OUT <- paste0(ROOT, "phase10 - Revision and Reconciliation/master_tables/")
d0 <- fread(paste0(OUT, "S16_gene_by_patient_counts_final.tsv")); X <- as.matrix(d0[, -1]); rownames(X) <- d0[[1]]; mode(X) <- "numeric"; grp <- ifelse(grepl("_R$", colnames(X)), "R", "NR")
ft <- fread(paste0(ROOT, "phase2 - QC and Technical Metrics/master_tables/A3_s16_feature_matrix.tsv")); batch <- ifelse(ft$avgLength[match(colnames(X), ft$sample)] < 180, "short", "long")
tab <- table(batch, grp); print(tab); ch <- fisher.test(tab)
keep <- rowSums(X > 0) >= 3; Xk <- X[keep, ]; storage.mode(Xk) <- "integer"
res <- tryCatch({ adj <- suppressWarnings(ComBat_seq(Xk, batch = batch, group = grp)); list(ok = TRUE, adj = adj, msg = "ran without error") }, error = function(e) list(ok = FALSE, adj = NULL, msg = conditionMessage(e)))
cat("ComBat_seq:", res$msg, "\n")
fisher_p <- function(M) { b <- M > 0; r <- grp == "R"; apply(b, 1, function(x) { a <- sum(x[r]); c_ <- sum(x[!r]); fisher.test(matrix(c(a, sum(r) - a, c_, sum(!r) - c_), 2))$p.value }) }
rows <- list(); p_raw <- fisher_p(Xk)
if (res$ok) {
  adj <- res$adj; chg <- sum(adj != Xk); pres_chg <- sum((adj > 0) != (Xk > 0)); p_adj <- fisher_p(adj)
  sh <- Xk; bsh <- sample(batch); adj2 <- tryCatch(suppressWarnings(ComBat_seq(Xk, batch = bsh, group = grp)), error = function(e) NULL); p_sh <- if (!is.null(adj2)) fisher_p(adj2) else rep(NA, nrow(Xk))
  rows <- list(data.table(metric = c("genes with >= 3 carriers entering ComBat-seq", "patients", "batch (read-length class) x group: short/R, short/NR, long/R, long/NR", "Fisher p for batch x group independence", "count cells changed by ComBat-seq", "of total cells", "present/absent cells changed (binarised)", "genes with Fisher p < 0.05: raw", "genes with Fisher p < 0.05: after ComBat-seq", "genes with Fisher p < 0.05: after ComBat-seq with SHUFFLED batch", "genes with BH q < 0.05: raw / after / shuffled", "max |p_raw - p_adj|"),
    value = c(nrow(Xk), ncol(Xk), paste(tab["short", "R"], tab["short", "NR"], tab["long", "R"], tab["long", "NR"], sep = "/"), signif(ch$p.value, 3), chg, length(Xk), pres_chg, sum(p_raw < .05), sum(p_adj < .05), sum(p_sh < .05, na.rm = TRUE), paste(sum(p.adjust(p_raw, "BH") < .05), sum(p.adjust(p_adj, "BH") < .05), sum(p.adjust(p_sh, "BH") < .05, na.rm = TRUE), sep = " / "), signif(max(abs(p_raw - p_adj)), 3))))
} else rows <- list(data.table(metric = "ComBat_seq", value = res$msg))
out <- rbindlist(rows); fwrite(out, paste0(OUT, "Fig10_ComBatseq_audit_final_matrix.tsv"), sep = "\t"); print(out)

#' # Part C: command-line pipeline, NCBI download to annotated calls
#' Shell code as used on the Linux server (home folder shown as `$HOME`). It is shown and not run by this file, because it needs the raw reads (several terabytes of input and output).

#' ## South Korea: SRA download, validation, FASTQ, FastQC, BWA-MEM, sorting, duplicates
#' Source file: `S16_parallel_pipeline.sh`
#'
#' ```bash
#' #!/bin/bash
#' set -uo pipefail

#' source ~/miniconda/etc/profile.d/conda.sh
#' conda activate base

#' REF="$HOME/reference/hg38.fa"

#' mkdir -p fastq qc bam logs tmp raw_data

#' process_sample() {
#'     SRR=$1
#'     echo "==== Processing $SRR ===="

#'     # Skip completed sample
#'     if [ -f bam/${SRR}.dedup.bam ] && [ -f bam/${SRR}.dedup.bam.bai ]; then
#'         echo "$SRR already completed. Skipping."
#'         return 0
#'     fi

#'     # Clean only temporary/intermediate files
#'     rm -f tmp/${SRR}.sam
#'     rm -f tmp/${SRR}_sorttmp*
#'     rm -f bam/${SRR}.sorted.bam
#'     rm -f fastq/${SRR}_1.fastq
#'     rm -f fastq/${SRR}_2.fastq

#'     ########################################
#'     # 1) Ensure local SRA exists
#'     ########################################
#'     if [ ! -f raw_data/${SRR}/${SRR}.sra ]; then
#'         echo "$SRR : local SRA missing, trying prefetch..." | tee -a logs/prefetch.log

#'         if ! prefetch "${SRR}" --output-directory raw_data; then
#'             echo "$SRR : PREFETCH FAILED" | tee -a logs/invalid_srrs.txt
#'             return 0
#'         fi
#'     fi

#'     ########################################
#'     # 2) Confirm SRA exists after prefetch
#'     ########################################
#'     if [ ! -f raw_data/${SRR}/${SRR}.sra ]; then
#'         echo "$SRR : SRA STILL MISSING AFTER PREFETCH" | tee -a logs/invalid_srrs.txt
#'         return 0
#'     fi

#'     ########################################
#'     # 3) Validate SRA
#'     ########################################
#'     if ! vdb-validate raw_data/${SRR}/${SRR}.sra; then
#'         echo "$SRR : SRA VALIDATION FAILED" | tee -a logs/invalid_srrs.txt
#'         return 0
#'     fi

#'     ########################################
#'     # 4) Convert SRA -> FASTQ
#'     ########################################
#'     if ! fasterq-dump raw_data/${SRR}/${SRR}.sra \
#'         -O fastq \
#'         --split-files \
#'         --threads 6 \
#'         --temp tmp; then
#'         echo "$SRR : FASTERQ-DUMP FAILED" | tee -a logs/invalid_srrs.txt
#'         rm -f fastq/${SRR}_1.fastq fastq/${SRR}_2.fastq
#'         return 0
#'     fi

#'     ########################################
#'     # 5) Validate FASTQ exists + non-empty
#'     ########################################
#'     if [ -f fastq/${SRR}_1.fastq ] && [ -f fastq/${SRR}_2.fastq ]; then
#'         if [ ! -s fastq/${SRR}_1.fastq ] || [ ! -s fastq/${SRR}_2.fastq ]; then
#'             echo "$SRR : FASTQ ZERO-LENGTH (paired)" | tee -a logs/invalid_srrs.txt
#'             rm -f fastq/${SRR}_1.fastq fastq/${SRR}_2.fastq
#'             return 0
#'         fi
#'     elif [ -f fastq/${SRR}_2.fastq ]; then
#'         if [ ! -s fastq/${SRR}_2.fastq ]; then
#'             echo "$SRR : FASTQ ZERO-LENGTH (single)" | tee -a logs/invalid_srrs.txt
#'             rm -f fastq/${SRR}_2.fastq
#'             return 0
#'         fi
#'     else
#'         echo "$SRR : FASTQ MISSING" | tee -a logs/invalid_srrs.txt
#'         rm -f fastq/${SRR}_1.fastq fastq/${SRR}_2.fastq
#'         return 0
#'     fi

#'     ########################################
#'     # 6) Quality Control
#'     ########################################
#'     if [ -f fastq/${SRR}_1.fastq ] && [ -f fastq/${SRR}_2.fastq ]; then
#'         fastqc fastq/${SRR}_1.fastq fastq/${SRR}_2.fastq -o qc || {
#'             echo "$SRR : FASTQC FAILED" | tee -a logs/invalid_srrs.txt
#'             return 0
#'         }
#'     elif [ -f fastq/${SRR}_2.fastq ]; then
#'         fastqc fastq/${SRR}_2.fastq -o qc || {
#'             echo "$SRR : FASTQC FAILED" | tee -a logs/invalid_srrs.txt
#'             return 0
#'         }
#'     fi

#'     ########################################
#'     # 7) Alignment (NO PIPE)
#'     ########################################
#'     if [ -f fastq/${SRR}_1.fastq ] && [ -f fastq/${SRR}_2.fastq ]; then
#'         echo "Paired-end detected for $SRR"

#'         if ! bwa mem -t 8 \
#'             -R "@RG\tID:${SRR}\tSM:${SRR}\tPL:ILLUMINA\tLB:lib1\tPU:unit1" \
#'             "$REF" \
#'             fastq/${SRR}_1.fastq fastq/${SRR}_2.fastq \
#'             > tmp/${SRR}.sam; then
#'             echo "$SRR : BWA FAILED" | tee -a logs/invalid_srrs.txt
#'             return 0
#'         fi

#'     elif [ -f fastq/${SRR}_2.fastq ]; then
#'         echo "Single-end detected for $SRR"

#'         if ! bwa mem -t 8 \
#'             -R "@RG\tID:${SRR}\tSM:${SRR}\tPL:ILLUMINA\tLB:lib1\tPU:unit1" \
#'             "$REF" \
#'             fastq/${SRR}_2.fastq \
#'             > tmp/${SRR}.sam; then
#'             echo "$SRR : BWA FAILED" | tee -a logs/invalid_srrs.txt
#'             return 0
#'         fi
#'     fi

#'     if [ ! -f tmp/${SRR}.sam ] || [ ! -s tmp/${SRR}.sam ]; then
#'         echo "$SRR : SAM FAILED" | tee -a logs/invalid_srrs.txt
#'         return 0
#'     fi

#'     ########################################
#'     # 8) Sort
#'     ########################################
#'     if ! samtools sort -@ 4 \
#'         -T tmp/${SRR}_sorttmp \
#'         -o bam/${SRR}.sorted.bam \
#'         tmp/${SRR}.sam; then
#'         echo "$SRR : SORT FAILED" | tee -a logs/invalid_srrs.txt
#'         return 0
#'     fi

#'     if [ ! -f bam/${SRR}.sorted.bam ] || [ ! -s bam/${SRR}.sorted.bam ]; then
#'         echo "$SRR : SORT OUTPUT MISSING" | tee -a logs/invalid_srrs.txt
#'         return 0
#'     fi

#'     ########################################
#'     # 9) MarkDuplicates
#'     ########################################
#'     if ! gatk MarkDuplicates \
#'         -I bam/${SRR}.sorted.bam \
#'         -O bam/${SRR}.dedup.bam \
#'         -M bam/${SRR}.metrics.txt; then
#'         echo "$SRR : MARKDUP FAILED" | tee -a logs/invalid_srrs.txt
#'         return 0
#'     fi

#'     if ! samtools index bam/${SRR}.dedup.bam; then
#'         echo "$SRR : BAM INDEX FAILED" | tee -a logs/invalid_srrs.txt
#'         return 0
#'     fi

#'     if [ ! -f bam/${SRR}.dedup.bam ] || [ ! -s bam/${SRR}.dedup.bam ]; then
#'         echo "$SRR : DEDUP FAILED" | tee -a logs/invalid_srrs.txt
#'         return 0
#'     fi

#'     ########################################
#'     # 10) Clean temporary files only
#'     ########################################
#'     rm -f fastq/${SRR}_1.fastq
#'     rm -f fastq/${SRR}_2.fastq
#'     rm -f tmp/${SRR}.sam
#'     rm -f tmp/${SRR}_sorttmp*
#'     rm -f bam/${SRR}.sorted.bam

#'     echo "==== $SRR DONE ===="
#'     return 0
#' }

#' while read -r SRR; do
#'     if [ -n "$SRR" ]; then
#'         process_sample "$SRR"
#'     fi
#' done < sra_list.txt 2>&1 | tee logs/full_parallel.log
#' ```

#' ## South Korea: rescue of failed runs
#' Source file: `rescue_failed_samples_v2.sh`
#'
#' ```bash
#' #!/bin/bash
#' set -uo pipefail

#' source ~/miniconda/etc/profile.d/conda.sh
#' conda activate base

#' REF="$HOME/reference/hg38.fa"

#' mkdir -p fastq qc bam logs tmp raw_data

#' process_sample() {
#'     SRR=$1
#'     echo "==== Rescuing $SRR ===="

#'     # Skip completed sample
#'     if [ -f bam/${SRR}.dedup.bam ] && [ -f bam/${SRR}.dedup.bam.bai ]; then
#'         echo "$SRR already completed. Skipping."
#'         return 0
#'     fi

#'     # Clean only temporary/intermediate files
#'     rm -f tmp/${SRR}.sam
#'     rm -f tmp/${SRR}_sorttmp*
#'     rm -f bam/${SRR}.sorted.bam
#'     rm -f fastq/${SRR}.fastq
#'     rm -f fastq/${SRR}_1.fastq
#'     rm -f fastq/${SRR}_2.fastq

#'     ########################################
#'     # 1) Ensure local SRA exists
#'     ########################################
#'     if [ ! -f raw_data/${SRR}/${SRR}.sra ]; then
#'         echo "$SRR : local SRA missing, trying prefetch..." | tee -a logs/rescue_failed.log
#'         if ! prefetch "${SRR}" --output-directory raw_data; then
#'             echo "$SRR : PREFETCH FAILED" | tee -a logs/rescue_failed.log
#'             return 0
#'         fi
#'     fi

#'     ########################################
#'     # 2) Validate SRA
#'     ########################################
#'     if ! vdb-validate raw_data/${SRR}/${SRR}.sra; then
#'         echo "$SRR : SRA VALIDATION FAILED" | tee -a logs/rescue_failed.log
#'         return 0
#'     fi

#'     ########################################
#'     # 3) Convert SRA -> FASTQ
#'     ########################################
#'     if ! fasterq-dump raw_data/${SRR}/${SRR}.sra \
#'         -O fastq \
#'         --split-files \
#'         --threads 6 \
#'         --temp tmp; then
#'         echo "$SRR : FASTERQ-DUMP FAILED" | tee -a logs/rescue_failed.log
#'         return 0
#'     fi

#'     ########################################
#'     # 4) Detect FASTQ type
#'     ########################################
#'     FASTQ_MODE=""
#'     READ1=""
#'     READ2=""

#'     if [ -f fastq/${SRR}_1.fastq ] && [ -f fastq/${SRR}_2.fastq ]; then
#'         if [ -s fastq/${SRR}_1.fastq ] && [ -s fastq/${SRR}_2.fastq ]; then
#'             FASTQ_MODE="paired"
#'             READ1="fastq/${SRR}_1.fastq"
#'             READ2="fastq/${SRR}_2.fastq"
#'         else
#'             echo "$SRR : FASTQ ZERO-LENGTH (paired)" | tee -a logs/rescue_failed.log
#'             return 0
#'         fi

#'     elif [ -f fastq/${SRR}.fastq ]; then
#'         if [ -s fastq/${SRR}.fastq ]; then
#'             FASTQ_MODE="single_plain"
#'             READ1="fastq/${SRR}.fastq"
#'         else
#'             echo "$SRR : FASTQ ZERO-LENGTH (single plain)" | tee -a logs/rescue_failed.log
#'             return 0
#'         fi

#'     elif [ -f fastq/${SRR}_2.fastq ]; then
#'         if [ -s fastq/${SRR}_2.fastq ]; then
#'             FASTQ_MODE="single_2"
#'             READ1="fastq/${SRR}_2.fastq"
#'         else
#'             echo "$SRR : FASTQ ZERO-LENGTH (single _2)" | tee -a logs/rescue_failed.log
#'             return 0
#'         fi

#'     else
#'         echo "$SRR : FASTQ MISSING AFTER EXTRACTION" | tee -a logs/rescue_failed.log
#'         return 0
#'     fi

#'     ########################################
#'     # 5) QC
#'     ########################################
#'     if [ "$FASTQ_MODE" = "paired" ]; then
#'         fastqc "$READ1" "$READ2" -o qc || {
#'             echo "$SRR : FASTQC FAILED" | tee -a logs/rescue_failed.log
#'             return 0
#'         }
#'     else
#'         fastqc "$READ1" -o qc || {
#'             echo "$SRR : FASTQC FAILED" | tee -a logs/rescue_failed.log
#'             return 0
#'         }
#'     fi

#'     ########################################
#'     # 6) Alignment
#'     ########################################
#'     if [ "$FASTQ_MODE" = "paired" ]; then
#'         echo "Paired-end detected for $SRR"
#'         if ! bwa mem -t 8 \
#'             -R "@RG\tID:${SRR}\tSM:${SRR}\tPL:ILLUMINA\tLB:lib1\tPU:unit1" \
#'             "$REF" \
#'             "$READ1" "$READ2" \
#'             > tmp/${SRR}.sam; then
#'             echo "$SRR : BWA FAILED" | tee -a logs/rescue_failed.log
#'             return 0
#'         fi
#'     else
#'         echo "Single-end detected for $SRR"
#'         if ! bwa mem -t 8 \
#'             -R "@RG\tID:${SRR}\tSM:${SRR}\tPL:ILLUMINA\tLB:lib1\tPU:unit1" \
#'             "$REF" \
#'             "$READ1" \
#'             > tmp/${SRR}.sam; then
#'             echo "$SRR : BWA FAILED" | tee -a logs/rescue_failed.log
#'             return 0
#'         fi
#'     fi

#'     if [ ! -f tmp/${SRR}.sam ] || [ ! -s tmp/${SRR}.sam ]; then
#'         echo "$SRR : SAM FAILED" | tee -a logs/rescue_failed.log
#'         return 0
#'     fi

#'     ########################################
#'     # 7) Sort
#'     ########################################
#'     if ! samtools sort -@ 4 \
#'         -T tmp/${SRR}_sorttmp \
#'         -o bam/${SRR}.sorted.bam \
#'         tmp/${SRR}.sam; then
#'         echo "$SRR : SORT FAILED" | tee -a logs/rescue_failed.log
#'         return 0
#'     fi

#'     ########################################
#'     # 8) MarkDuplicates
#'     ########################################
#'     if ! gatk MarkDuplicates \
#'         -I bam/${SRR}.sorted.bam \
#'         -O bam/${SRR}.dedup.bam \
#'         -M bam/${SRR}.metrics.txt; then
#'         echo "$SRR : MARKDUP FAILED" | tee -a logs/rescue_failed.log
#'         return 0
#'     fi

#'     if ! samtools index bam/${SRR}.dedup.bam; then
#'         echo "$SRR : BAM INDEX FAILED" | tee -a logs/rescue_failed.log
#'         return 0
#'     fi

#'     ########################################
#'     # 9) Clean temporary files only
#'     ########################################
#'     rm -f fastq/${SRR}.fastq
#'     rm -f fastq/${SRR}_1.fastq
#'     rm -f fastq/${SRR}_2.fastq
#'     rm -f tmp/${SRR}.sam
#'     rm -f tmp/${SRR}_sorttmp*
#'     rm -f bam/${SRR}.sorted.bam

#'     echo "==== $SRR RESCUE DONE ===="
#'     return 0
#' }

#' while read -r SRR; do
#'     if [ -n "$SRR" ]; then
#'         process_sample "$SRR"
#'     fi
#' done < failed_samples.txt 2>&1 | tee logs/rescue_failed.log
#' ```

#' ## South Korea: Mutect2 matched calling and filtering
#' Source file: `run_full_mutect2_pipeline.sh`
#'
#' ```bash
#' #!/bin/bash
#' set -euo pipefail

#' cd $HOME/S16_PRJNA700464

#' source mutect2/resources/mutect2_paths.sh

#' MANIFEST="mutect2/pairing/final_pair_manifest_with_sm.tsv"
#' TODO_MANIFEST="mutect2/pairing/final_pair_manifest_with_sm.todo.tsv"

#' RAW_DIR="mutect2/vcf/raw"
#' FILTERED_DIR="mutect2/vcf/filtered"
#' LOG_DIR="mutect2/vcf/logs"
#' TABLE_DIR="mutect2/vcf/tables"
#' SUMMARY_DIR="summary"

#' THREADS_PER_JOB=4
#' MAX_PARALLEL_JOBS=2

#' mkdir -p "$RAW_DIR" "$FILTERED_DIR" "$LOG_DIR" "$TABLE_DIR" "$SUMMARY_DIR"

#' echo "[INFO] Rebuilding TODO manifest based on completed raw files..."

#' awk 'BEGIN{FS=OFS="\t"}
#' NR==1{print; next}
#' {
#'   sample=$5
#'   raw="mutect2/vcf/raw/" sample ".raw.vcf.gz"
#'   stats=raw ".stats"
#'   tbi=raw ".tbi"
#'   cmd="[ -s \"" raw "\" ] && [ -s \"" stats "\" ] && [ -s \"" tbi "\" ]"
#'   if (system(cmd) != 0) print
#' }' "$MANIFEST" > "$TODO_MANIFEST"

#' echo "[INFO] Remaining samples:"
#' tail -n +2 "$TODO_MANIFEST" | wc -l

#' run_one_sample() {
#'     tumor_bam="$1"
#'     normal_bam="$2"
#'     tumor_sm="$3"
#'     normal_sm="$4"
#'     out_sample="$5"

#'     raw_vcf="${RAW_DIR}/${out_sample}.raw.vcf.gz"
#'     raw_stats="${raw_vcf}.stats"
#'     raw_tbi="${raw_vcf}.tbi"

#'     filtered_vcf="${FILTERED_DIR}/${out_sample}.filtered.vcf.gz"
#'     filtered_tbi="${filtered_vcf}.tbi"

#'     mutect_log="${LOG_DIR}/${out_sample}.Mutect2.log"
#'     filter_log="${LOG_DIR}/${out_sample}.FilterMutectCalls.log"

#'     final_table="${TABLE_DIR}/${out_sample}.final.tsv"

#'     echo "[START] ${out_sample} $(date)"

#'     # -------------------------
#'     # Step 1: Mutect2
#'     # -------------------------
#'     if [ -s "$raw_vcf" ] && [ -s "$raw_stats" ] && [ -s "$raw_tbi" ]; then
#'         echo "[SKIP] Mutect2 already completed for ${out_sample}"
#'     else
#'         rm -f "$raw_vcf" "$raw_stats" "$raw_tbi"

#'         gatk Mutect2 \
#'           -R "$REF" \
#'           -I "$tumor_bam" -tumor "$tumor_sm" \
#'           -I "$normal_bam" -normal "$normal_sm" \
#'           --native-pair-hmm-threads "$THREADS_PER_JOB" \
#'           --germline-resource "$DBSNP" \
#'           -O "$raw_vcf" \
#'           > "$mutect_log" 2>&1
#'     fi

#'     # -------------------------
#'     # Step 2: FilterMutectCalls
#'     # -------------------------
#'     if [ -s "$filtered_vcf" ] && [ -s "$filtered_tbi" ]; then
#'         echo "[SKIP] FilterMutectCalls already completed for ${out_sample}"
#'     else
#'         rm -f "$filtered_vcf" "$filtered_tbi"

#'         gatk FilterMutectCalls \
#'           -R "$REF" \
#'           -V "$raw_vcf" \
#'           -O "$filtered_vcf" \
#'           > "$filter_log" 2>&1
#'     fi

#'     # -------------------------
#'     # Step 3: Final TSV table
#'     # -------------------------
#'     if [ -s "$final_table" ]; then
#'         echo "[SKIP] Final table already exists for ${out_sample}"
#'     else
#'         bcftools query \
#'           -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t[%GT]\t[%AD]\t[%AF]\t[%DP]\n' \
#'           "$filtered_vcf" \
#'           > "$final_table.tmp"

#'         {
#'           echo -e "CHROM\tPOS\tREF\tALT\tFILTER\tGT\tAD\tAF\tDP"
#'           cat "$final_table.tmp"
#'         } > "$final_table"

#'         rm -f "$final_table.tmp"
#'     fi

#'     echo "[DONE] ${out_sample} $(date)"
#' }

#' export -f run_one_sample
#' export REF REF_FAI REF_DICT DBSNP MILLS RAW_DIR FILTERED_DIR LOG_DIR TABLE_DIR SUMMARY_DIR THREADS_PER_JOB

#' echo "[INFO] Starting parallel execution..."

#' tail -n +2 "$TODO_MANIFEST" | \
#' while IFS=$'\t' read -r tumor_bam normal_bam tumor_sm normal_sm out_sample; do

#'     while [ "$(jobs -rp | wc -l)" -ge "$MAX_PARALLEL_JOBS" ]; do
#'         sleep 20
#'     done

#'     bash -c "run_one_sample \"$tumor_bam\" \"$normal_bam\" \"$tumor_sm\" \"$normal_sm\" \"$out_sample\"" &
#' done

#' wait

#' echo "[INFO] Building summary files..."

#' # 1) Raw status summary
#' {
#' echo -e "sample\traw_vcf\traw_stats\traw_tbi\tstatus"
#' tail -n +2 "$MANIFEST" | while IFS=$'\t' read -r tumor_bam normal_bam tumor_sm normal_sm out_sample; do
#'     raw_vcf="${RAW_DIR}/${out_sample}.raw.vcf.gz"
#'     raw_stats="${raw_vcf}.stats"
#'     raw_tbi="${raw_vcf}.tbi"

#'     if [ -s "$raw_vcf" ] && [ -s "$raw_stats" ] && [ -s "$raw_tbi" ]; then
#'         status="completed"
#'     elif [ -s "$raw_vcf" ]; then
#'         status="partial"
#'     else
#'         status="missing"
#'     fi

#'     echo -e "${out_sample}\t${raw_vcf}\t${raw_stats}\t${raw_tbi}\t${status}"
#' done
#' } > "${SUMMARY_DIR}/07_mutect2_raw_status.tsv"

#' # 2) Filtered status summary
#' {
#' echo -e "sample\tfiltered_vcf\tfiltered_tbi\tstatus"
#' tail -n +2 "$MANIFEST" | while IFS=$'\t' read -r tumor_bam normal_bam tumor_sm normal_sm out_sample; do
#'     filtered_vcf="${FILTERED_DIR}/${out_sample}.filtered.vcf.gz"
#'     filtered_tbi="${filtered_vcf}.tbi"

#'     if [ -s "$filtered_vcf" ] && [ -s "$filtered_tbi" ]; then
#'         status="completed"
#'     elif [ -s "$filtered_vcf" ]; then
#'         status="partial"
#'     else
#'         status="missing"
#'     fi

#'     echo -e "${out_sample}\t${filtered_vcf}\t${filtered_tbi}\t${status}"
#' done
#' } > "${SUMMARY_DIR}/08_mutect2_filtered_status.tsv"

#' # 3) Final table status summary
#' {
#' echo -e "sample\tfinal_table\tstatus"
#' tail -n +2 "$MANIFEST" | while IFS=$'\t' read -r tumor_bam normal_bam tumor_sm normal_sm out_sample; do
#'     final_table="${TABLE_DIR}/${out_sample}.final.tsv"

#'     if [ -s "$final_table" ]; then
#'         status="completed"
#'     else
#'         status="missing"
#'     fi

#'     echo -e "${out_sample}\t${final_table}\t${status}"
#' done
#' } > "${SUMMARY_DIR}/09_final_table_status.tsv"

#' # 4) Overall counts
#' {
#' echo -e "metric\tcount"
#' echo -e "manifest_samples\t$(tail -n +2 "$MANIFEST" | wc -l)"
#' echo -e "todo_samples_at_start\t$(tail -n +2 "$TODO_MANIFEST" | wc -l)"
#' echo -e "raw_vcf_count\t$(ls ${RAW_DIR}/*.raw.vcf.gz 2>/dev/null | wc -l)"
#' echo -e "raw_stats_count\t$(ls ${RAW_DIR}/*.raw.vcf.gz.stats 2>/dev/null | wc -l)"
#' echo -e "raw_tbi_count\t$(ls ${RAW_DIR}/*.raw.vcf.gz.tbi 2>/dev/null | wc -l)"
#' echo -e "filtered_vcf_count\t$(ls ${FILTERED_DIR}/*.filtered.vcf.gz 2>/dev/null | wc -l)"
#' echo -e "filtered_tbi_count\t$(ls ${FILTERED_DIR}/*.filtered.vcf.gz.tbi 2>/dev/null | wc -l)"
#' echo -e "final_table_count\t$(ls ${TABLE_DIR}/*.final.tsv 2>/dev/null | wc -l)"
#' } > "${SUMMARY_DIR}/10_pipeline_counts.tsv"

#' # 5) Merge all final tables into one combined table
#' first_done=0
#' combined="${SUMMARY_DIR}/11_all_samples_combined_variants.tsv"
#' rm -f "$combined"

#' for f in ${TABLE_DIR}/*.final.tsv; do
#'     [ -e "$f" ] || continue
#'     sample=$(basename "$f" .final.tsv)

#'     if [ "$first_done" -eq 0 ]; then
#'         awk -v s="$sample" 'BEGIN{FS=OFS="\t"} NR==1{print $0,"sample"} NR>1{print $0,s}' "$f" > "$combined"
#'         first_done=1
#'     else
#'         awk -v s="$sample" 'BEGIN{FS=OFS="\t"} NR>1{print $0,s}' "$f" >> "$combined"
#'     fi
#' done

#' echo "[INFO] Pipeline finished successfully."
#' ```

#' ## South Korea: missing pairs re-run
#' Source file: `rerun_missing_samples_parallel.sh`
#'
#' ```bash
#' #!/bin/bash
#' set -euo pipefail

#' cd $HOME/S16_PRJNA700464

#' source mutect2/resources/mutect2_paths.sh

#' MANIFEST="mutect2/pairing/final_pair_manifest_with_sm.tsv"
#' COMPLETION_MATRIX="summary/12_completion_matrix.tsv"

#' RERUN_MANIFEST="mutect2/pairing/rerun_missing_manifest.tsv"

#' RAW_DIR="mutect2/vcf/raw"
#' FILTERED_DIR="mutect2/vcf/filtered"
#' TABLE_DIR="mutect2/vcf/tables"
#' LOG_DIR="mutect2/vcf/logs"
#' SUMMARY_DIR="summary"

#' THREADS_PER_JOB=4
#' MAX_PARALLEL_JOBS=2

#' mkdir -p "$RAW_DIR" "$FILTERED_DIR" "$TABLE_DIR" "$LOG_DIR" "$SUMMARY_DIR" mutect2/pairing

#' echo "[INFO] Starting missing-sample recovery pipeline"
#' date

#' # --------------------------------------------------
#' # Step 1: Build rerun list from completion matrix
#' # --------------------------------------------------
#' if [ ! -s "$COMPLETION_MATRIX" ]; then
#'     echo "[ERROR] Missing completion matrix: $COMPLETION_MATRIX"
#'     exit 1
#' fi

#' awk 'BEGIN{FS=OFS="\t"}
#' NR==1 {next}
#' $2!="complete" || $3!="complete" || $4!="complete" {print $1}
#' ' "$COMPLETION_MATRIX" > summary/incomplete_samples.list

#' INCOMPLETE_COUNT=$(wc -l < summary/incomplete_samples.list | tr -d ' ')
#' echo "[INFO] Incomplete samples detected: $INCOMPLETE_COUNT"

#' if [ "$INCOMPLETE_COUNT" -eq 0 ]; then
#'     echo "[INFO] No incomplete samples found. Rebuilding summaries only."
#'     bash mutect2/rebuild_summaries.sh
#'     exit 0
#' fi

#' # --------------------------------------------------
#' # Step 2: Build rerun manifest from master manifest
#' # --------------------------------------------------
#' awk 'BEGIN{FS=OFS="\t"}
#' NR==FNR {need[$1]=1; next}
#' FNR==1 {print; next}
#' ($5 in need) {print}
#' ' summary/incomplete_samples.list "$MANIFEST" > "$RERUN_MANIFEST"

#' echo "[INFO] Rerun manifest written to: $RERUN_MANIFEST"
#' echo "[INFO] Samples to rerun:"
#' cat summary/incomplete_samples.list

#' # --------------------------------------------------
#' # Step 3: Per-sample recovery function
#' # --------------------------------------------------
#' run_one_sample() {
#'     tumor_bam="$1"
#'     normal_bam="$2"
#'     tumor_sm="$3"
#'     normal_sm="$4"
#'     out_sample="$5"

#'     raw_vcf="${RAW_DIR}/${out_sample}.raw.vcf.gz"
#'     raw_stats="${raw_vcf}.stats"
#'     raw_tbi="${raw_vcf}.tbi"

#'     filtered_vcf="${FILTERED_DIR}/${out_sample}.filtered.vcf.gz"
#'     filtered_tbi="${filtered_vcf}.tbi"

#'     final_table="${TABLE_DIR}/${out_sample}.final.tsv"

#'     mutect_log="${LOG_DIR}/${out_sample}.Mutect2.rerun.log"
#'     filter_log="${LOG_DIR}/${out_sample}.FilterMutectCalls.rerun.log"
#'     table_log="${LOG_DIR}/${out_sample}.Table.rerun.log"

#'     echo "[START] ${out_sample} $(date)"

#'     # ----------------------------------------------
#'     # Clean stale/inconsistent outputs for this sample
#'     # ----------------------------------------------
#'     rm -f \
#'       "$raw_vcf" "$raw_stats" "$raw_tbi" \
#'       "$filtered_vcf" "$filtered_tbi" \
#'       "$final_table" "${final_table}.tmp"

#'     # ----------------------------------------------
#'     # Step 1: Mutect2
#'     # ----------------------------------------------
#'     gatk Mutect2 \
#'       -R "$REF" \
#'       -I "$tumor_bam" -tumor "$tumor_sm" \
#'       -I "$normal_bam" -normal "$normal_sm" \
#'       --native-pair-hmm-threads "$THREADS_PER_JOB" \
#'       --germline-resource "$DBSNP" \
#'       -O "$raw_vcf" \
#'       > "$mutect_log" 2>&1

#'     if [ ! -s "$raw_vcf" ] || [ ! -s "$raw_stats" ] || [ ! -s "$raw_tbi" ]; then
#'         echo "[ERROR] Mutect2 incomplete for ${out_sample}" | tee -a "$mutect_log"
#'         return 1
#'     fi

#'     # ----------------------------------------------
#'     # Step 2: FilterMutectCalls
#'     # ----------------------------------------------
#'     gatk FilterMutectCalls \
#'       -R "$REF" \
#'       -V "$raw_vcf" \
#'       -O "$filtered_vcf" \
#'       > "$filter_log" 2>&1

#'     if [ ! -s "$filtered_vcf" ] || [ ! -s "$filtered_tbi" ]; then
#'         echo "[ERROR] FilterMutectCalls incomplete for ${out_sample}" | tee -a "$filter_log"
#'         return 1
#'     fi

#'     # ----------------------------------------------
#'     # Step 3: Final TSV
#'     # ----------------------------------------------
#'     bcftools query \
#'       -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t[%GT]\t[%AD]\t[%AF]\t[%DP]\n' \
#'       "$filtered_vcf" \
#'       > "${final_table}.tmp" \
#'       2> "$table_log"

#'     {
#'       echo -e "CHROM\tPOS\tREF\tALT\tFILTER\tGT\tAD\tAF\tDP"
#'       cat "${final_table}.tmp"
#'     } > "$final_table"

#'     rm -f "${final_table}.tmp"

#'     if [ ! -s "$final_table" ]; then
#'         echo "[ERROR] Final TSV missing for ${out_sample}" | tee -a "$table_log"
#'         return 1
#'     fi

#'     echo "[DONE] ${out_sample} $(date)"
#' }

#' export -f run_one_sample
#' export REF REF_FAI REF_DICT DBSNP MILLS RAW_DIR FILTERED_DIR TABLE_DIR LOG_DIR SUMMARY_DIR THREADS_PER_JOB

#' # --------------------------------------------------
#' # Step 4: Run incomplete samples in parallel
#' # IMPORTANT: process substitution, not pipe
#' # --------------------------------------------------
#' echo "[INFO] Launching rerun jobs in parallel"
#' echo "[INFO] Max parallel jobs: ${MAX_PARALLEL_JOBS}"
#' echo "[INFO] Threads per job: ${THREADS_PER_JOB}"

#' while IFS=$'\t' read -r tumor_bam normal_bam tumor_sm normal_sm out_sample; do
#'     while [ "$(jobs -rp | wc -l)" -ge "$MAX_PARALLEL_JOBS" ]; do
#'         sleep 20
#'     done

#'     bash -c "run_one_sample \"$tumor_bam\" \"$normal_bam\" \"$tumor_sm\" \"$normal_sm\" \"$out_sample\"" &
#' done < <(tail -n +2 "$RERUN_MANIFEST")

#' wait

#' echo "[INFO] All rerun jobs finished"
#' date

#' # --------------------------------------------------
#' # Step 5: Rebuild completion matrix
#' # --------------------------------------------------
#' echo -e "sample\traw\tfiltered\ttable" > summary/12_completion_matrix.tsv

#' while IFS=$'\t' read -r tumor_bam normal_bam tumor_sm normal_sm out_sample; do
#'     raw="missing"
#'     filtered="missing"
#'     table="missing"

#'     [ -s "mutect2/vcf/raw/${out_sample}.raw.vcf.gz" ] && \
#'     [ -s "mutect2/vcf/raw/${out_sample}.raw.vcf.gz.stats" ] && \
#'     [ -s "mutect2/vcf/raw/${out_sample}.raw.vcf.gz.tbi" ] && raw="complete"

#'     [ -s "mutect2/vcf/filtered/${out_sample}.filtered.vcf.gz" ] && \
#'     [ -s "mutect2/vcf/filtered/${out_sample}.filtered.vcf.gz.tbi" ] && filtered="complete"

#'     [ -s "mutect2/vcf/tables/${out_sample}.final.tsv" ] && table="complete"

#'     echo -e "${out_sample}\t${raw}\t${filtered}\t${table}"
#' done < <(tail -n +2 "$MANIFEST") >> summary/12_completion_matrix.tsv

#' # --------------------------------------------------
#' # Step 6: Rebuild all summaries
#' # --------------------------------------------------
#' bash mutect2/rebuild_summaries.sh

#' # --------------------------------------------------
#' # Step 7: Final missing report
#' # --------------------------------------------------
#' awk 'NR==1 || $2!="complete" || $3!="complete" || $4!="complete"' \
#'   summary/12_completion_matrix.tsv > summary/13_remaining_incomplete_after_rerun.tsv

#' echo "[INFO] Remaining incomplete samples after rerun:"
#' cat summary/13_remaining_incomplete_after_rerun.tsv

#' echo "[INFO] Missing-sample recovery pipeline finished"
#' date
#' ```

#' ## South Korea: recovery of two pairs
#' Source file: `final_chr_recovery_pt8r_pt9r.sh`
#'
#' ```bash
#' #!/bin/bash
#' set -euo pipefail

#' cd $HOME/S16_PRJNA700464

#' REF="$HOME/reference/assembly38_nonchr/Homo_sapiens_assembly38.fasta"
#' DBSNP="mutect2/resources/Homo_sapiens_assembly38.dbsnp138.vcf.gz"

#' RAW_DIR="mutect2/vcf/raw"
#' FILTERED_DIR="mutect2/vcf/filtered"
#' TABLE_DIR="mutect2/vcf/tables"
#' LOG_DIR="mutect2/vcf/logs"
#' SUMMARY_DIR="summary"

#' THREADS=4

#' mkdir -p "$RAW_DIR" "$FILTERED_DIR" "$TABLE_DIR" "$LOG_DIR" "$SUMMARY_DIR"

#' run_one_sample() {
#'     sample="$1"
#'     tumor_bam="$2"
#'     normal_bam="$3"
#'     tumor_sm="$4"
#'     normal_sm="$5"

#'     raw_vcf="${RAW_DIR}/${sample}.raw.vcf.gz"
#'     raw_tbi="${raw_vcf}.tbi"
#'     raw_stats="${raw_vcf}.stats"

#'     filtered_vcf="${FILTERED_DIR}/${sample}.filtered.vcf.gz"
#'     filtered_tbi="${filtered_vcf}.tbi"

#'     final_tsv="${TABLE_DIR}/${sample}.final.tsv"

#'     mutect_log="${LOG_DIR}/${sample}.Mutect2.chr.final.log"
#'     filter_log="${LOG_DIR}/${sample}.FilterMutectCalls.chr.final.log"
#'     table_log="${LOG_DIR}/${sample}.Table.chr.final.log"

#'     echo "[START] ${sample} $(date)"

#'     # -----------------------------
#'     # Clean old partial/bad outputs
#'     # -----------------------------
#'     rm -f \
#'       "$raw_vcf" "$raw_tbi" "$raw_stats" \
#'       "$filtered_vcf" "$filtered_tbi" \
#'       "$final_tsv"

#'     # -----------------------------
#'     # Verify BAM indexes exist
#'     # -----------------------------
#'     [ -s "${tumor_bam}.bai" ] || samtools index "$tumor_bam"
#'     [ -s "${normal_bam}.bai" ] || samtools index "$normal_bam"

#'     # -----------------------------
#'     # Step 1: Mutect2
#'     # -----------------------------
#'     gatk Mutect2 \
#'       -R "$REF" \
#'       -I "$tumor_bam" -tumor "$tumor_sm" \
#'       -I "$normal_bam" -normal "$normal_sm" \
#'       --native-pair-hmm-threads "$THREADS" \
#'       --germline-resource "$DBSNP" \
#'       -O "$raw_vcf" \
#'       > "$mutect_log" 2>&1

#'     if [ ! -s "$raw_vcf" ] || [ ! -s "$raw_tbi" ] || [ ! -s "$raw_stats" ]; then
#'         echo "[ERROR] Mutect2 output incomplete for ${sample}" | tee -a "$mutect_log"
#'         return 1
#'     fi

#'     # -----------------------------
#'     # Step 2: FilterMutectCalls
#'     # -----------------------------
#'     gatk FilterMutectCalls \
#'       -R "$REF" \
#'       -V "$raw_vcf" \
#'       -O "$filtered_vcf" \
#'       > "$filter_log" 2>&1

#'     if [ ! -s "$filtered_vcf" ] || [ ! -s "$filtered_tbi" ]; then
#'         echo "[ERROR] FilterMutectCalls output incomplete for ${sample}" | tee -a "$filter_log"
#'         return 1
#'     fi

#'     # -----------------------------
#'     # Step 3: Final TSV
#'     # -----------------------------
#'     bcftools query \
#'       -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t[%GT]\t[%AD]\t[%AF]\t[%DP]\n' \
#'       "$filtered_vcf" \
#'       > "$final_tsv" \
#'       2> "$table_log"

#'     if [ ! -s "$final_tsv" ]; then
#'         echo "[ERROR] Final TSV missing for ${sample}" | tee -a "$table_log"
#'         return 1
#'     fi

#'     echo "[DONE] ${sample} $(date)"
#' }

#' export -f run_one_sample

#' # ---------------------------------
#' # Run the 2 missing samples in parallel
#' # ---------------------------------
#' run_one_sample \
#'   "Pt8_R" \
#'   "mutect2/merged/tumor/Pt8_R.tumor.clean.bam" \
#'   "mutect2/merged/normal/Pt8_R.normal.clean.bam" \
#'   "SRR13857283" \
#'   "SRR13857285" &

#' PID1=$!

#' run_one_sample \
#'   "Pt9_R" \
#'   "mutect2/merged/tumor/Pt9_R.tumor.clean.bam" \
#'   "mutect2/merged/normal/Pt9_R.normal.clean.bam" \
#'   "SRR13857281" \
#'   "SRR13857282" &

#' PID2=$!

#' FAIL=0
#' wait $PID1 || FAIL=1
#' wait $PID2 || FAIL=1

#' echo "[INFO] Sample jobs finished $(date)"

#' # ---------------------------------
#' # Rebuild completion matrix
#' # ---------------------------------
#' MANIFEST="mutect2/pairing/final_pair_manifest_with_sm.tsv"

#' echo -e "sample\traw\tfiltered\ttable" > summary/12_completion_matrix.tsv

#' while IFS=$'\t' read -r tumor_bam normal_bam tumor_sm normal_sm out_sample; do
#'     raw="missing"
#'     filtered="missing"
#'     table="missing"

#'     [ -s "mutect2/vcf/raw/${out_sample}.raw.vcf.gz" ] && \
#'     [ -s "mutect2/vcf/raw/${out_sample}.raw.vcf.gz.tbi" ] && \
#'     [ -s "mutect2/vcf/raw/${out_sample}.raw.vcf.gz.stats" ] && raw="complete"

#'     [ -s "mutect2/vcf/filtered/${out_sample}.filtered.vcf.gz" ] && \
#'     [ -s "mutect2/vcf/filtered/${out_sample}.filtered.vcf.gz.tbi" ] && filtered="complete"

#'     [ -s "mutect2/vcf/tables/${out_sample}.final.tsv" ] && table="complete"

#'     echo -e "${out_sample}\t${raw}\t${filtered}\t${table}"
#' done < <(tail -n +2 "$MANIFEST") >> summary/12_completion_matrix.tsv

#' # ---------------------------------
#' # Remaining incomplete report
#' # ---------------------------------
#' awk 'NR==1 || $2!="complete" || $3!="complete" || $4!="complete"' \
#'   summary/12_completion_matrix.tsv > summary/13_remaining_incomplete_after_chr_fix.tsv

#' # ---------------------------------
#' # Counts summary
#' # ---------------------------------
#' {
#' echo -e "metric\tcount"
#' echo -e "raw_vcf_count\t$(ls ${RAW_DIR}/*.raw.vcf.gz 2>/dev/null | wc -l)"
#' echo -e "raw_tbi_count\t$(ls ${RAW_DIR}/*.raw.vcf.gz.tbi 2>/dev/null | wc -l)"
#' echo -e "raw_stats_count\t$(ls ${RAW_DIR}/*.raw.vcf.gz.stats 2>/dev/null | wc -l)"
#' echo -e "filtered_vcf_count\t$(ls ${FILTERED_DIR}/*.filtered.vcf.gz 2>/dev/null | wc -l)"
#' echo -e "filtered_tbi_count\t$(ls ${FILTERED_DIR}/*.filtered.vcf.gz.tbi 2>/dev/null | wc -l)"
#' echo -e "final_tsv_count\t$(ls ${TABLE_DIR}/*.final.tsv 2>/dev/null | wc -l)"
#' } > summary/10_pipeline_counts.tsv

#' echo "[INFO] Remaining incomplete samples after chr fix:"
#' cat summary/13_remaining_incomplete_after_chr_fix.tsv

#' if [ "$FAIL" -ne 0 ]; then
#'     echo "[ERROR] One or more sample jobs failed $(date)"
#'     exit 1
#' fi

#' echo "[FINAL DONE] $(date)"
#' ```

#' ## South Korea: ANNOVAR annotation
#' Source file: `RUN_ANNOVAR_FROM_REAL_FILTERED_VCFS.sh`
#'
#' ```bash
#' #!/usr/bin/env bash
#' set -euo pipefail

#' PROJECT=$HOME/S16_PRJNA700464
#' ANNOVAR=$HOME/tools/annovar.latest/annovar
#' HUMANDB=$ANNOVAR/humandb
#' OUTDIR=$PROJECT/summary/final/annotation/annovar_real_vcfs

#' mkdir -p "$OUTDIR" "$OUTDIR/logs"
#' cd "$PROJECT"

#' echo "[1] Collecting real filtered VCFs"

#' find mutect2/vcf/filtered -maxdepth 1 -name "*.filtered.vcf.gz" \
#'     ! -name "Pt8_R.filtered.vcf.gz" \
#'     | sort > "$OUTDIR/vcf_list.txt"

#' echo "[INFO] VCF count:"
#' wc -l "$OUTDIR/vcf_list.txt"

#' echo "[2] Extract PASS variants from all VCFs"

#' : > "$OUTDIR/all_variants.raw.tsv"

#' while read -r vcf; do
#'     sample=$(basename "$vcf" .filtered.vcf.gz)
#'     echo "[INFO] Processing $sample"

#'     bcftools query \
#'         -f "${sample}\t%CHROM\t%POS\t%REF\t%ALT\t%FILTER\n" \
#'         "$vcf" \
#'         >> "$OUTDIR/all_variants.raw.tsv"
#' done < "$OUTDIR/vcf_list.txt"

#' echo "[3] Keep PASS variants only and make unique variant sites"

#' awk -F'\t' '
#' BEGIN{OFS="\t"}
#' $6=="PASS"{
#'     chr=$2
#'     pos=$3
#'     ref=$4
#'     alt=$5

#'     if(chr !~ /^chr/) chr="chr" chr

#'     split(alt,a,",")
#'     for(i in a){
#'         print chr,pos,pos,ref,a[i]
#'     }
#' }
#' ' "$OUTDIR/all_variants.raw.tsv" \
#' | sort -u \
#' > "$OUTDIR/final_real_filtered_unique_sites.avinput"

#' echo "[INFO] ANNOVAR input line count:"
#' wc -l "$OUTDIR/final_real_filtered_unique_sites.avinput"

#' if [[ ! -s "$OUTDIR/final_real_filtered_unique_sites.avinput" ]]; then
#'     echo "[ERROR] ANNOVAR input is empty. Stop."
#'     exit 1
#' fi

#' echo "[4] Run ANNOVAR"

#' cd "$ANNOVAR"

#' perl table_annovar.pl \
#'     "$OUTDIR/final_real_filtered_unique_sites.avinput" \
#'     "$HUMANDB" \
#'     -buildver hg38 \
#'     -out "$OUTDIR/final_real_filtered_annovar" \
#'     -remove \
#'     -protocol refGene,avsnp150,clinvar_20240917,gnomad211_exome \
#'     -operation g,f,f,f \
#'     -nastring . \
#'     -polish \
#'     -otherinfo \
#'     > "$OUTDIR/logs/table_annovar.stdout.log" \
#'     2> "$OUTDIR/logs/table_annovar.stderr.log"

#' echo "[5] Check annotation output"

#' ANN="$OUTDIR/final_real_filtered_annovar.hg38_multianno.txt"

#' ls -lh "$ANN"

#' echo
#' echo "[Functional classes]"
#' cut -f6 "$ANN" | tail -n +2 | sort | uniq -c | sort -nr | head -20

#' echo
#' echo "[Gene column preview]"
#' cut -f7 "$ANN" | tail -n +2 | sort | uniq -c | sort -nr | head -20

#' echo "[DONE]"
#' ```

#' ## South Korea: settings of the audit jobs
#' Source file: `config.sh`
#'
#' ```bash
#' #!/bin/bash
#' # Fill in once on the server. Nothing here is a secret; never put passwords in this file.
#' export VCF_DIR=/path/to/S16/mutect2/filtered          # the 43 *.filtered.vcf.gz (output of FilterMutectCalls)
#' export REF=/path/to/Homo_sapiens_assembly38.fasta     # same reference as the original pipeline
#' export ANNOVAR_DIR=/path/to/annovar                   # contains convert2annovar.pl and table_annovar.pl
#' export HUMANDB=/path/to/annovar/humandb               # hg38_refGene.txt, hg38_gnomad211_exome.txt (or the gnomAD file you have)
#' export BAM_DIR=/path/to/S16/bams
#' export PAIR_TABLE=/path/to/pair_table.tsv             # header line, then: pair<TAB>tumour_bam<TAB>normal_bam
#' export CDS_BED=/path/to/MANE_or_refGene_CDS.hg38.bed  # requires permission to download if not already on the server
#' export CAPTURE_BED=                                   # optional: the real exome capture kit BED (leave empty if unknown)
#' export MIN_DEPTH_T=20
#' export MIN_DEPTH_N=10
#' export THREADS=8
#' export OUTDIR=$HOME/s16_phase10_server_results
#' ```

#' ## South Korea: indel normalisation and annotation
#' Source file: `10_indel_normalise_and_annotate.sh`
#'
#' ```bash
#' #!/bin/bash
#' # Job A: left-align/normalise the S16 Mutect2 filtered VCFs (indels included), annotate indels with ANNOVAR (or VEP), and write a per-sample table of qualifying coding/LoF calls.
#' # NOT RUN YET. Needs: bcftools, tabix, ANNOVAR (+ humandb hg38_refGene, hg38_gnomad*), or Ensembl VEP, on the Linux server. Edit config.sh first.
#' # Why: ANNOVAR rejected 45,026 sites as invalid input because VCF-style indels (REF longer than ALT) were passed without conversion, so the S16 annotation has no frameshift deletion/insertion class.
#' set -euo pipefail
#' source "$(dirname "$0")/config.sh"      # defines VCF_DIR (the *.filtered.vcf.gz of the 43 pairs), REF (hg38.fa), ANNOVAR_DIR, HUMANDB, OUTDIR, THREADS
#' mkdir -p "$OUTDIR/norm" "$OUTDIR/avinput" "$OUTDIR/anno"
#' for vcf in "$VCF_DIR"/*.filtered.vcf.gz; do
#'   s=$(basename "$vcf" .filtered.vcf.gz)
#'   # 1) split multiallelics, left-align indels against the reference, keep PASS only
#'   bcftools norm -m -any -f "$REF" "$vcf" -Ou | bcftools view -f PASS -Oz -o "$OUTDIR/norm/$s.norm.vcf.gz"
#'   tabix -p vcf "$OUTDIR/norm/$s.norm.vcf.gz"
#'   # 2) convert to ANNOVAR input with the official converter (handles indels: REF/ALT become '-' notation)
#'   perl "$ANNOVAR_DIR/convert2annovar.pl" -format vcf4old -includeinfo "$OUTDIR/norm/$s.norm.vcf.gz" > "$OUTDIR/avinput/$s.avinput"
#' done
#' cat "$OUTDIR"/avinput/*.avinput | cut -f1-5 | sort -u > "$OUTDIR/all_unique_sites.avinput"
#' # 3) annotate once for all unique sites (refGene gives frameshift/nonframeshift deletion/insertion; gnomAD gives AF_popmax)
#' perl "$ANNOVAR_DIR/table_annovar.pl" "$OUTDIR/all_unique_sites.avinput" "$HUMANDB" -buildver hg38 -out "$OUTDIR/anno/s16_indel_fixed" -remove -protocol refGene,gnomad211_exome -operation g,f -nastring . -polish
#' echo "invalid input after conversion (should be ~0):"; wc -l "$OUTDIR/anno/s16_indel_fixed.refGene.invalid_input" 2>/dev/null || echo 0
#' # Alternative with VEP (use the MANE/canonical transcript and record the release):
#' #   vep -i $OUTDIR/norm/all.vcf --cache --offline --assembly GRCh38 --mane --canonical --symbol --af_gnomadg --everything -o $OUTDIR/vep.txt   # record: vep --help | head -3
#' # Files to copy back to the PC (small): anno/s16_indel_fixed.hg38_multianno.txt, all_unique_sites.avinput, the per-sample norm VCF list (names only), and the ANNOVAR/VEP version lines.
#' ```

#' ## South Korea: callable bases per gene
#' Source file: `20_callable_bases_per_gene.sh`
#'
#' ```bash
#' #!/bin/bash
#' # Job C: callable coding bases per gene = CDS bases with enough depth in BOTH tumour and matched normal, per pair; then the per-gene minimum/median across the 43 pairs.
#' # NOT RUN YET. Needs: mosdepth, bedtools, the final BAMs (or CRAMs) of tumour and normal, and a CDS BED (MANE or refGene exons, hg38).
#' # Downloading the CDS BED (UCSC/Ensembl MANE) needs the user's permission. If the real capture-kit BED of the S16 exomes is available, intersect with it first (see CAPTURE_BED).
#' set -euo pipefail
#' source "$(dirname "$0")/config.sh"      # BAM_DIR, CDS_BED, CAPTURE_BED (optional), MIN_DEPTH_T=20, MIN_DEPTH_N=10, OUTDIR, THREADS
#' mkdir -p "$OUTDIR/callable"
#' if [ -n "${CAPTURE_BED:-}" ]; then bedtools intersect -a "$CDS_BED" -b "$CAPTURE_BED" > "$OUTDIR/callable/cds_in_capture.bed"; CDS_USE="$OUTDIR/callable/cds_in_capture.bed"; else CDS_USE="$CDS_BED"; fi
#' tail -n +2 "$PAIR_TABLE" | while IFS=$'\t' read -r pair tumour_bam normal_bam; do      # PAIR_TABLE: pair<TAB>tumour_bam<TAB>normal_bam
#'   mosdepth -t "$THREADS" --by "$CDS_USE" --quantize 0:${MIN_DEPTH_N}:${MIN_DEPTH_T}: "$OUTDIR/callable/${pair}_T" "$tumour_bam"
#'   mosdepth -t "$THREADS" --by "$CDS_USE" --quantize 0:${MIN_DEPTH_N}:${MIN_DEPTH_T}: "$OUTDIR/callable/${pair}_N" "$normal_bam"
#'   # callable = tumour depth >= MIN_DEPTH_T and normal depth >= MIN_DEPTH_N
#'   zcat "$OUTDIR/callable/${pair}_T.quantized.bed.gz" | awk '$4=="'"${MIN_DEPTH_T}:inf"'"' > "$OUTDIR/callable/${pair}_T.ok.bed"
#'   zcat "$OUTDIR/callable/${pair}_N.quantized.bed.gz" | awk '$4=="'"${MIN_DEPTH_N}:${MIN_DEPTH_T}"'" || $4=="'"${MIN_DEPTH_T}:inf"'"' > "$OUTDIR/callable/${pair}_N.ok.bed"
#'   bedtools intersect -a "$OUTDIR/callable/${pair}_T.ok.bed" -b "$OUTDIR/callable/${pair}_N.ok.bed" | bedtools intersect -a "$CDS_USE" -b - -wo | awk -v p="$pair" '{b[$4]+=$NF} END {for (g in b) print p"\t"g"\t"b[g]}' > "$OUTDIR/callable/${pair}.callable_bp_per_cds_feature.tsv"
#' done
#' # Copy back: callable/*.callable_bp_per_cds_feature.tsv (small) and the CDS BED version/source line. The PC step sums features per gene symbol and replaces exp_damaging_full as the offset (new figure 2 model).
#' # If only the capture BED is missing: run mosdepth without --by on the coding regions and use depth-based callability alone (state this in the caption).
#' ```

#' ## South Korea: identity and foreign-DNA read counts
#' Source file: `30_jobB_identity_bcftools.sh`
#'
#' ```bash
#' #!/bin/bash
#' # Phase 10, server job B: tumour-normal identity check of all South Korea (S16) pairs with bcftools only (no Somalier needed).
#' # 1) pick about 25,000 common exome SNPs (gnomAD exome AF 0.2-0.8 and East Asian AF 0.25-0.75) from the ANNOVAR gnomAD table already on the server;
#' # 2) count REF/ALT reads at those sites in every tumour and normal BAM of the pair manifest (12 BAMs in parallel);
#' # 3) pack the small count tables into one file to copy back. Read-only on the BAMs; writes only under ~/phase10_server/jobB.
#' set -uo pipefail
#' W=$HOME/phase10_server/jobB; mkdir -p "$W/counts"; cd "$HOME/S16_PRJNA700464" || exit 1
#' exec > "$W/log.txt" 2>&1
#' REF=$HOME/reference/assembly38_nonchr/Homo_sapiens_assembly38.fasta
#' GN=$HOME/tools/annovar.latest/annovar/humandb/hg38_gnomad211_exome.txt
#' MAN=summary/final/02_final_pair_manifest.tsv
#' echo "START $(date)"; ls -la "$REF" "$REF.fai" "$GN" "$MAN"; head -1 "$REF.fai"; head -2 "$GN" | cut -f1-15; head -3 "$MAN"
#' awk -F'\t' 'NR==1{for(i=1;i<=NF;i++){if($i=="AF")a=i; if($i=="AF_eas")e=i}; next} {c=$1; sub(/^chr/,"",c)} c~/^[0-9]+$/ && length($4)==1 && length($5)==1 && $4!="-" && $5!="-" && $a!="." && $e!="." && $a>=0.2 && $a<=0.8 && $e>=0.25 && $e<=0.75 {print c"\t"$2"\t"$4"\t"$5"\t"$a"\t"$e}' "$GN" > "$W/common_all.tsv"
#' echo "common exome SNPs: $(wc -l < "$W/common_all.tsv")"
#' shuf -n 25000 --random-source=<(yes) "$W/common_all.tsv" | sort -k1,1V -k2,2n > "$W/sites.tsv"
#' cut -f1,2 "$W/sites.tsv" > "$W/sites.regions.tsv"; echo "sites used: $(wc -l < "$W/sites.tsv")"
#' awk -F'\t' 'NR==1{for(i=1;i<=NF;i++){if($i=="tumor_sm")t=i; if($i=="normal_sm")n=i; if($i=="out_sample")o=i}; next} {print $o"\t"$t"\t"$n}' "$MAN" > "$W/pairs.tsv"
#' cut -f2,3 "$W/pairs.tsv" | tr '\t' '\n' | sort -u > "$W/srr.txt"; echo "pairs: $(wc -l < "$W/pairs.tsv") | BAMs: $(wc -l < "$W/srr.txt")"
#' run() { s=$1; b=bam/$s.dedup.bam
#'   if [ ! -s "$b" ]; then echo "MISSING $b"; return; fi
#'   bcftools mpileup -f "$REF" -R "$W/sites.regions.tsv" -a AD,DP -q 20 -Q 20 -d 2000 -Ou "$b" 2>/dev/null | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t[%DP\t%AD]\n' > "$W/counts/$s.tsv"
#'   echo "done $s $(wc -l < "$W/counts/$s.tsv") $(date +%H:%M)"; }
#' export -f run; export W REF
#' xargs -P 12 -I{} bash -c 'run {}' < "$W/srr.txt"
#' tar -czf "$HOME/phase10_server/jobB_results.tar.gz" -C "$W" counts sites.tsv pairs.tsv log.txt
#' ls -la "$HOME/phase10_server/jobB_results.tar.gz"; echo "ALLDONE $(date)"
#' ```

#' ## South Korea: read counts, gnomAD frequency and indels for every call
#' Source file: `40_jobA_calls_vaf_gnomad_indels.sh`
#'
#' ```bash
#' #!/bin/bash
#' # Phase 10, server job A: (1) one clean call table per patient from the final Mutect2 filtered VCF, with the REAL tumour and normal read counts (repairs the malformed VAF columns of the merged table),
#' # multi-allelic records split and indels left-normalised (bcftools norm), plus the gnomAD allele frequency of every call, indels included (bcftools annotate with the af-only-gnomad file);
#' # (2) ANNOVAR annotation (refGene, gnomAD exome with popmax and East Asian AF, dbSNP, ClinVar) of all PASS non-SNV sites, through -vcfinput so that indels are accepted.
#' # Handles both chromosome namings (1 / chr1). Read-only on the project; writes only under ~/phase10_server/jobA.
#' set -uo pipefail
#' W=$HOME/phase10_server/jobA; mkdir -p "$W/calls"; cd "$HOME/S16_PRJNA700464" || exit 1
#' exec > "$W/log.txt" 2>&1
#' echo "START $(date)"; bcftools --version | head -1
#' run() { f=$1; p=$(basename "$f" .filtered.vcf.gz)
#'   T=$(bcftools view -h "$f" | grep '^##tumor_sample=' | cut -d= -f2); N=$(bcftools view -h "$f" | grep '^##normal_sample=' | cut -d= -f2)
#'   c1=$(bcftools view -h "$f" | grep -m1 '^##contig=<ID=' | sed 's/.*ID=\([^,>]*\).*/\1/')
#'   if [ "$c1" = "chr1" ]; then REF=$HOME/reference/assembly38_nonchr/Homo_sapiens_assembly38.fasta; GN=$HOME/reference/somatic_hg38/af-only-gnomad.hg38.vcf.gz; else REF=$HOME/reference/hg38.fa; GN=$HOME/reference/somatic_hg38/af-only-gnomad.hg38.nochr.vcf.gz; fi
#'   bcftools norm -m -any -f "$REF" "$f" -Ou 2>>"$W/err.txt" | bcftools annotate -a "$GN" -c INFO/GNOMAD_AF:=INFO/AF -Ou 2>>"$W/err.txt" | bcftools query -s "$T,$N" -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t%INFO/TLOD\t%INFO/POPAF\t%INFO/GNOMAD_AF[\t%GT\t%AD\t%AF\t%DP]\n' 2>>"$W/err.txt" | sed 's/^chr//' | gzip > "$W/calls/$p.calls.tsv.gz"
#'   echo "done $p naming=$c1 tumour=$T normal=$N rows=$(zcat "$W/calls/$p.calls.tsv.gz" | wc -l) $(date +%H:%M)"; }
#' export -f run; export W
#' ls mutect2/vcf/filtered/*.filtered.vcf.gz | xargs -P 4 -I{} bash -c 'run {}'
#' echo "patients: $(ls "$W/calls" | wc -l)"
#' ( printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'; zcat "$W"/calls/*.calls.tsv.gz | awk -F'\t' '$5=="PASS" && (length($3)!=1 || length($4)!=1) {print $1"\t"$2"\t.\t"$3"\t"$4"\t.\t.\t."}' | sort -u | sort -k1,1V -k2,2n ) > "$W/pass_nonSNV_sites.vcf"
#' echo "PASS non-SNV sites: $(grep -vc '^#' "$W/pass_nonSNV_sites.vcf")"
#' A=$HOME/tools/annovar.latest/annovar
#' perl "$A/table_annovar.pl" "$W/pass_nonSNV_sites.vcf" "$A/humandb" -buildver hg38 -out "$W/pass_nonSNV" -remove -protocol refGene,gnomad211_exome,avsnp150,clinvar_20240917 -operation g,f,f,f -nastring . -vcfinput -polish >> "$W/annovar.log" 2>&1
#' ls -la "$W"; [ -s "$W/pass_nonSNV.hg38_multianno.txt" ] && cut -f9 "$W/pass_nonSNV.hg38_multianno.txt" | sort | uniq -c | sort -rn | head -12
#' gzip -f "$W/pass_nonSNV.hg38_multianno.txt" 2>/dev/null
#' tar -czf "$HOME/phase10_server/jobA_results.tar.gz" -C "$W" calls log.txt err.txt annovar.log pass_nonSNV.hg38_multianno.txt.gz 2>/dev/null
#' ls -la "$HOME/phase10_server/jobA_results.tar.gz"; echo "ALLDONE $(date)"
#' ```

#' ## South Korea: re-calling of the two swapped pairs
#' Source file: `50_jobD_recall_swapped_pairs.sh`
#'
#' ```bash
#' #!/bin/bash
#' # Phase 10, server job D: re-call the two swapped pairs with the corrected pairing (BAM-level identity check, step 49):
#' #   Pt6_NR tumour (SRR13857322) with the normal that matches it, SRR13857319 (filed as Pt8_NR normal);
#' #   Pt8_NR tumour (SRR13857318) with the normal that matches it, SRR13857323 (filed as Pt6_NR normal).
#' # Same commands and settings as the original pipeline (run_full_mutect2_pipeline.sh): gatk Mutect2 with --germline-resource dbSNP, then FilterMutectCalls; GATK 4.6.2.
#' # Then the same clean call table as job A (bcftools norm, gnomAD AF, real read counts) and ANNOVAR for the PASS non-SNV sites.
#' # Writes only under ~/phase10_server/jobD_recall; the original VCFs are not touched. About 7 hours (the original runs took 418 and 308 minutes).
#' set -uo pipefail
#' cd "$HOME/S16_PRJNA700464" || exit 1; source mutect2/resources/mutect2_paths.sh
#' W=$HOME/phase10_server/jobD_recall; mkdir -p "$W"; exec > "$W/log.txt" 2>&1
#' echo "START $(date)"; gatk --version 2>&1 | tail -3; GN=$HOME/reference/somatic_hg38/af-only-gnomad.hg38.nochr.vcf.gz
#' run() { name=$1; tb=$2; tsm=$3; nb=$4; nsm=$5
#'   echo "[START] $name tumour=$tsm normal=$nsm $(date)"
#'   gatk Mutect2 -R "$REF" -I "$tb" -tumor "$tsm" -I "$nb" -normal "$nsm" --native-pair-hmm-threads 4 --germline-resource "$DBSNP" -O "$W/$name.raw.vcf.gz" > "$W/$name.Mutect2.log" 2>&1
#'   gatk FilterMutectCalls -R "$REF" -V "$W/$name.raw.vcf.gz" -O "$W/$name.filtered.vcf.gz" > "$W/$name.FilterMutectCalls.log" 2>&1
#'   bcftools norm -m -any -f "$REF" "$W/$name.filtered.vcf.gz" -Ob -o "$W/$name.norm.bcf" 2>>"$W/err.txt"; bcftools index -f "$W/$name.norm.bcf"
#'   bcftools annotate -a "$GN" -c INFO/GNOMAD_AF:=INFO/AF "$W/$name.norm.bcf" -Ou 2>>"$W/err.txt" | bcftools query -s "$tsm,$nsm" -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t%INFO/TLOD\t%INFO/POPAF\t%INFO/GNOMAD_AF[\t%GT\t%AD\t%AF\t%DP]\n' 2>>"$W/err.txt" | gzip > "$W/$name.calls.tsv.gz"
#'   rm -f "$W/$name.norm.bcf" "$W/$name.norm.bcf.csi"
#'   echo "[DONE] $name rows=$(zcat "$W/$name.calls.tsv.gz" | wc -l) PASS=$(zcat "$W/$name.calls.tsv.gz" | awk -F'\t' '$5=="PASS"' | wc -l) $(date)"; }
#' run Pt6_NR_fixed mutect2/merged/tumor/Pt6_NR.tumor.bam SRR13857322 mutect2/merged/normal/Pt8_NR.normal.bam SRR13857319 &
#' run Pt8_NR_fixed mutect2/merged/tumor/Pt8_NR.tumor.bam SRR13857318 mutect2/merged/normal/Pt6_NR.normal.bam SRR13857323 &
#' wait
#' ( printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'; zcat "$W"/*.calls.tsv.gz | awk -F'\t' '$5=="PASS" && (length($3)!=1 || length($4)!=1) {print $1"\t"$2"\t.\t"$3"\t"$4"\t.\t.\t."}' | sort -u | sort -k1,1V -k2,2n ) > "$W/pass_nonSNV_sites.vcf"
#' A=$HOME/tools/annovar.latest/annovar
#' ( printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'; zcat "$W"/*.calls.tsv.gz | awk -F'\t' '$5=="PASS" {print $1"\t"$2"\t.\t"$3"\t"$4"\t.\t.\t."}' | sort -u | sort -k1,1V -k2,2n ) > "$W/pass_all_sites.vcf"
#' perl "$A/table_annovar.pl" "$W/pass_all_sites.vcf" "$A/humandb" -buildver hg38 -out "$W/pass_all" -remove -protocol refGene,gnomad211_exome,avsnp150,clinvar_20240917 -operation g,f,f,f -nastring . -vcfinput -polish >> "$W/annovar.log" 2>&1
#' gzip -f "$W/pass_all.hg38_multianno.txt" 2>/dev/null
#' tar -czf "$HOME/phase10_server/jobD_results.tar.gz" -C "$W" Pt6_NR_fixed.calls.tsv.gz Pt8_NR_fixed.calls.tsv.gz pass_all.hg38_multianno.txt.gz log.txt err.txt annovar.log Pt6_NR_fixed.filtered.vcf.gz.filteringStats.tsv Pt8_NR_fixed.filtered.vcf.gz.filteringStats.tsv 2>/dev/null
#' ls -la "$HOME/phase10_server/jobD_results.tar.gz"; echo "ALLDONE $(date)"
#' ```

#' ## South Korea: callable bases and contamination-aware re-filtering
#' Source file: `60_jobs_C_E_as_run.sh`
#'
#' ```bash
#' # Jobs C (callable coding bases per BAM) and E (GATK contamination + FilterMutectCalls), as pasted on ai-4 on 2026-11-14.

#' cat > ~/phase10_server/jobC_callable.sh <<'EOF'
#' #!/bin/bash
#' set -uo pipefail
#' W=$HOME/phase10_server/jobC; mkdir -p "$W/counts"; cd "$HOME/S16_PRJNA700464" || exit 1; exec > "$W/log.txt" 2>&1
#' echo "START $(date)"; P=$HOME/phase10_server/prep
#' awk -F'\t' '{print $2" 20"; print $3" 10"}' $HOME/phase10_server/jobB/pairs.tsv | sort -u > "$W/todo.txt"; echo "BAMs: $(wc -l < "$W/todo.txt")"
#' run() { s=$1; thr=$2; b=bam/$s.dedup.bam; bed=$P/cds.bed; [ "$(samtools view -H $b 2>/dev/null | grep -m1 '^@SQ' | cut -f2)" = "SN:chr1" ] && bed=$P/cds.chr.bed
#'   samtools bedcov -Q 20 -d $thr "$bed" "$b" 2>>"$W/err.txt" | awk -F'\t' '{l[$4]+=$3-$2; s[$4]+=$5; c[$4]+=$6} END{for(g in l) print g"\t"l[g]"\t"s[g]"\t"c[g]}' > "$W/counts/$s.thr$thr.tsv"
#'   echo "done $s thr=$thr genes=$(wc -l < "$W/counts/$s.thr$thr.tsv") $(date +%H:%M)"; }
#' export -f run; export W P
#' xargs -P 4 -L 1 bash -c 'run $0 $1' < "$W/todo.txt"
#' tar -czf $HOME/phase10_server/jobC_results.tar.gz -C "$W" counts log.txt err.txt -C $HOME/phase10_server/prep cds.bed 2>/dev/null
#' ls -la $HOME/phase10_server/jobC_results.tar.gz; echo "ALLDONE $(date)"
#' EOF
#' cat > ~/phase10_server/jobE_contamination.sh <<'EOF'
#' #!/bin/bash
#' set -uo pipefail
#' W=$HOME/phase10_server/jobE; mkdir -p "$W/tables" "$W/calls" "$W/logs" "$W/vcf"; cd "$HOME/S16_PRJNA700464" || exit 1; exec > "$W/log.txt" 2>&1
#' echo "START $(date)"; P=$HOME/phase10_server/prep; G=$HOME/reference/somatic_hg38
#' bcftools view -R $P/cds.bed -v snps -m2 -M2 -i 'INFO/AF>=0.05 && INFO/AF<=0.95' $G/af-only-gnomad.hg38.nochr.vcf.gz -Ou | bcftools norm -d exact -Oz -o "$W/common.nochr.vcf.gz" && bcftools index -t -f "$W/common.nochr.vcf.gz"
#' bcftools view -R $P/cds.chr.bed -v snps -m2 -M2 -i 'INFO/AF>=0.05 && INFO/AF<=0.95' $G/af-only-gnomad.hg38.vcf.gz -Ou | bcftools norm -d exact -Oz -o "$W/common.chr.vcf.gz" && bcftools index -t -f "$W/common.chr.vcf.gz"
#' echo "common coding SNPs: nochr $(bcftools index -n "$W/common.nochr.vcf.gz") chr $(bcftools index -n "$W/common.chr.vcf.gz")"
#' run() { p=$1; t=$2; n=$3; raw=mutect2/vcf/raw/$p.raw.vcf.gz
#'   if [ ! -s "$raw" ] || [ ! -s "$raw.stats" ]; then echo "SKIP $p (raw VCF or stats missing)"; return; fi
#'   if bcftools view -h "$raw" | grep -q '##contig=<ID=chr1,'; then REF=$HOME/reference/assembly38_nonchr/Homo_sapiens_assembly38.fasta; C=$W/common.chr.vcf.gz; else REF=$HOME/reference/hg38.fa; C=$W/common.nochr.vcf.gz; fi
#'   for s in $t $n; do gatk --java-options -Xmx8g GetPileupSummaries -I bam/$s.dedup.bam -V "$C" -L "$C" -O "$W/tables/$s.pileups.table" > "$W/logs/$s.pileup.log" 2>&1; done
#'   gatk CalculateContamination -I "$W/tables/$t.pileups.table" -matched "$W/tables/$n.pileups.table" -O "$W/tables/$p.contamination.table" --tumor-segmentation "$W/tables/$p.segments.table" > "$W/logs/$p.contam.log" 2>&1
#'   gatk FilterMutectCalls -R "$REF" -V "$raw" --contamination-table "$W/tables/$p.contamination.table" --tumor-segmentation "$W/tables/$p.segments.table" -O "$W/vcf/$p.refiltered.vcf.gz" > "$W/logs/$p.filter.log" 2>&1
#'   bcftools norm -m -any -f "$REF" "$W/vcf/$p.refiltered.vcf.gz" -Ou 2>/dev/null | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER\n' | sed 's/^chr//' | gzip > "$W/calls/$p.filters.tsv.gz"
#'   echo "done $p contamination=$(tail -1 "$W/tables/$p.contamination.table" 2>/dev/null | cut -f2,3) PASS=$(zcat "$W/calls/$p.filters.tsv.gz" | awk -F'\t' '$5=="PASS"' | wc -l) $(date +%H:%M)"; }
#' export -f run; export W
#' grep -v -E "^Pt6_NR|^Pt8_NR" $HOME/phase10_server/jobB/pairs.tsv | xargs -P 4 -L 1 bash -c 'run $0 $1 $2'
#' cat "$W"/tables/*.contamination.table | grep -v "^sample" > "$W/all_contamination.tsv"
#' tar -czf $HOME/phase10_server/jobE_results.tar.gz -C "$W" calls all_contamination.tsv log.txt
#' ls -la $HOME/phase10_server/jobE_results.tar.gz; echo "ALLDONE $(date)"
#' EOF
#' screen -dmS p10_callable bash ~/phase10_server/jobC_callable.sh; screen -dmS p10_contam bash ~/phase10_server/jobE_contamination.sh; sleep 150; screen -ls | grep p10; echo "--- C"; cat ~/phase10_server/jobC/log.txt | cut -c1-120; head -3 ~/phase10_server/jobC/err.txt 2>/dev/null; echo "--- E"; cat ~/phase10_server/jobE/log.txt | cut -c1-160; tail -2 ~/phase10_server/jobE/logs/*.pileup.log 2>/dev/null | tail -4 | cut -c1-160
#' ```

#' ## Saudi Arabia: download, quality control, alignment, Mutect2, VEP
#' Source file: `run_PRJNA606980_wes.sh`
#'
#' ```bash
#' #!/usr/bin/env bash
#' set -euo pipefail

#' ############################################
#' # Project: PRJNA606980
#' # Aim: Somatic WES analysis of KAIMRC1 tumor-normal pair
#' # Platform: Ion Torrent Proton, single-end
#' # Reference: hg38 (local)
#' ############################################

#' ############################
#' # USER VARIABLES
#' ############################
#' PROJECT_DIR=$HOME/projects/PRJNA606980_CSF2RB_WES
#' REF=$HOME/reference/hg38.fa
#' DICT=$HOME/reference/hg38.dict
#' FAI=$HOME/reference/hg38.fa.fai
#' GERMLINE_RESOURCE=$HOME/reference/somatic_hg38/af-only-gnomad.hg38.vcf.gz
#' THREADS=16
#' TMPDIR=${PROJECT_DIR}/tmp

#' # IMPORTANT: verify final SRR mapping before full run
#' TUMOR_ID=SRR11094133
#' NORMAL_ID=SRR11094132

#' TUMOR_NAME=KAIMRC1_TUMOR
#' NORMAL_NAME=KAIMRC1_PBMC

#' # output dirs
#' LOGDIR=${PROJECT_DIR}/00_logs
#' SRADIR=${PROJECT_DIR}/01_sra
#' FASTQDIR=${PROJECT_DIR}/02_fastq
#' QCDIR=${PROJECT_DIR}/03_qc
#' ALIGNDIR=${PROJECT_DIR}/04_align
#' POSTDIR=${PROJECT_DIR}/05_postproc
#' M2DIR=${PROJECT_DIR}/06_mutect2
#' ANNDIR=${PROJECT_DIR}/07_annotation
#' REACTDIR=${PROJECT_DIR}/08_reactome
#' SUMDIR=${PROJECT_DIR}/09_summary

#' mkdir -p $LOGDIR $SRADIR $FASTQDIR $QCDIR $ALIGNDIR $POSTDIR $M2DIR $ANNDIR $REACTDIR $SUMDIR $TMPDIR

#' ############################
#' # LOGGING
#' ############################
#' exec > >(tee -i ${LOGDIR}/pipeline_$(date +%Y%m%d_%H%M%S).log)
#' exec 2>&1

#' echo "=== Pipeline started at $(date) ==="
#' echo "Project directory: $PROJECT_DIR"
#' echo "Reference: $REF"
#' echo "Tumor: $TUMOR_ID ($TUMOR_NAME)"
#' echo "Normal: $NORMAL_ID ($NORMAL_NAME)"

#' ############################
#' # STEP 1: DOWNLOAD SRA
#' ############################
#' echo "=== STEP 1: Download SRA ==="
#' cd $SRADIR

#' prefetch $TUMOR_ID --max-size 100G
#' prefetch $NORMAL_ID --max-size 100G

#' ############################
#' # STEP 2: CONVERT TO FASTQ
#' # Ion Torrent WES is SINGLE-end
#' ############################
#' echo "=== STEP 2: Convert SRA to FASTQ ==="
#' fasterq-dump $TUMOR_ID -O $FASTQDIR -e $THREADS -t $TMPDIR
#' fasterq-dump $NORMAL_ID -O $FASTQDIR -e $THREADS -t $TMPDIR

#' gzip -f ${FASTQDIR}/${TUMOR_ID}.fastq
#' gzip -f ${FASTQDIR}/${NORMAL_ID}.fastq

#' ln -sf ${FASTQDIR}/${TUMOR_ID}.fastq.gz ${FASTQDIR}/${TUMOR_NAME}.fastq.gz
#' ln -sf ${FASTQDIR}/${NORMAL_ID}.fastq.gz ${FASTQDIR}/${NORMAL_NAME}.fastq.gz

#' ############################
#' # STEP 3: FASTQ QC
#' ############################
#' echo "=== STEP 3: FASTQ QC ==="
#' fastqc -t $THREADS -o $QCDIR ${FASTQDIR}/${TUMOR_NAME}.fastq.gz ${FASTQDIR}/${NORMAL_NAME}.fastq.gz
#' multiqc $QCDIR -o $QCDIR

#' ############################
#' # OPTIONAL STEP 3B: SIMPLE READ TRIMMING
#' # Keep conservative trimming for Ion Torrent
#' ############################
#' echo "=== STEP 3B: Optional read trimming skipped by default ==="
#' echo "If needed, use fastp/cutadapt after inspecting FastQC."

#' ############################
#' # STEP 4: ALIGNMENT WITH BWA-MEM
#' ############################
#' echo "=== STEP 4: Alignment with BWA-MEM ==="

#' bwa mem -M -t $THREADS -R "@RG\tID:${TUMOR_ID}\tSM:${TUMOR_NAME}\tPL:IONTORRENT\tLB:WES\tPU:${TUMOR_ID}" \
#'     $REF ${FASTQDIR}/${TUMOR_NAME}.fastq.gz \
#'     | samtools view -@ $THREADS -bS - \
#'     > ${ALIGNDIR}/${TUMOR_NAME}.unsorted.bam

#' bwa mem -M -t $THREADS -R "@RG\tID:${NORMAL_ID}\tSM:${NORMAL_NAME}\tPL:IONTORRENT\tLB:WES\tPU:${NORMAL_ID}" \
#'     $REF ${FASTQDIR}/${NORMAL_NAME}.fastq.gz \
#'     | samtools view -@ $THREADS -bS - \
#'     > ${ALIGNDIR}/${NORMAL_NAME}.unsorted.bam

#' ############################
#' # STEP 5: SORT / INDEX
#' ############################
#' echo "=== STEP 5: Sort and index BAM ==="
#' samtools sort -@ $THREADS -o ${POSTDIR}/${TUMOR_NAME}.sorted.bam ${ALIGNDIR}/${TUMOR_NAME}.unsorted.bam
#' samtools sort -@ $THREADS -o ${POSTDIR}/${NORMAL_NAME}.sorted.bam ${ALIGNDIR}/${NORMAL_NAME}.unsorted.bam

#' samtools index ${POSTDIR}/${TUMOR_NAME}.sorted.bam
#' samtools index ${POSTDIR}/${NORMAL_NAME}.sorted.bam

#' ############################
#' # STEP 6: MARK DUPLICATES
#' ############################
#' echo "=== STEP 6: MarkDuplicates ==="
#' gatk MarkDuplicates \
#'     -I ${POSTDIR}/${TUMOR_NAME}.sorted.bam \
#'     -O ${POSTDIR}/${TUMOR_NAME}.markdup.bam \
#'     -M ${POSTDIR}/${TUMOR_NAME}.markdup.metrics.txt \
#'     --CREATE_INDEX true

#' gatk MarkDuplicates \
#'     -I ${POSTDIR}/${NORMAL_NAME}.sorted.bam \
#'     -O ${POSTDIR}/${NORMAL_NAME}.markdup.bam \
#'     -M ${POSTDIR}/${NORMAL_NAME}.markdup.metrics.txt \
#'     --CREATE_INDEX true

#' ############################
#' # STEP 7: BAM QC
#' ############################
#' echo "=== STEP 7: Alignment QC ==="
#' samtools flagstat ${POSTDIR}/${TUMOR_NAME}.markdup.bam > ${QCDIR}/${TUMOR_NAME}.flagstat.txt
#' samtools flagstat ${POSTDIR}/${NORMAL_NAME}.markdup.bam > ${QCDIR}/${NORMAL_NAME}.flagstat.txt

#' samtools stats ${POSTDIR}/${TUMOR_NAME}.markdup.bam > ${QCDIR}/${TUMOR_NAME}.samtools.stats.txt
#' samtools stats ${POSTDIR}/${NORMAL_NAME}.markdup.bam > ${QCDIR}/${NORMAL_NAME}.samtools.stats.txt

#' gatk CollectAlignmentSummaryMetrics \
#'     -R $REF \
#'     -I ${POSTDIR}/${TUMOR_NAME}.markdup.bam \
#'     -O ${QCDIR}/${TUMOR_NAME}.alignment_summary_metrics.txt

#' gatk CollectAlignmentSummaryMetrics \
#'     -R $REF \
#'     -I ${POSTDIR}/${NORMAL_NAME}.markdup.bam \
#'     -O ${QCDIR}/${NORMAL_NAME}.alignment_summary_metrics.txt

#' gatk CollectHsMetrics \
#'     -BI /dev/null \
#'     -TI /dev/null \
#'     -I ${POSTDIR}/${TUMOR_NAME}.markdup.bam \
#'     -O ${QCDIR}/${TUMOR_NAME}.hs_metrics.txt || true

#' gatk CollectHsMetrics \
#'     -BI /dev/null \
#'     -TI /dev/null \
#'     -I ${POSTDIR}/${NORMAL_NAME}.markdup.bam \
#'     -O ${QCDIR}/${NORMAL_NAME}.hs_metrics.txt || true

#' ############################
#' # STEP 8: CALL SOMATIC VARIANTS WITH MUTECT2
#' ############################
#' echo "=== STEP 8: Mutect2 somatic calling ==="

#' gatk Mutect2 \
#'     -R $REF \
#'     -I ${POSTDIR}/${TUMOR_NAME}.markdup.bam \
#'     -I ${POSTDIR}/${NORMAL_NAME}.markdup.bam \
#'     -tumor ${TUMOR_NAME} \
#'     -normal ${NORMAL_NAME} \
#'     --native-pair-hmm-threads $THREADS \
#'     -O ${M2DIR}/${TUMOR_NAME}_vs_${NORMAL_NAME}.unfiltered.vcf.gz \
#'     --f1r2-tar-gz ${M2DIR}/${TUMOR_NAME}_vs_${NORMAL_NAME}.f1r2.tar.gz

#' ############################
#' # STEP 9: LEARN READ ORIENTATION MODEL
#' ############################
#' echo "=== STEP 9: LearnReadOrientationModel ==="
#' gatk LearnReadOrientationModel \
#'     -I ${M2DIR}/${TUMOR_NAME}_vs_${NORMAL_NAME}.f1r2.tar.gz \
#'     -O ${M2DIR}/${TUMOR_NAME}_vs_${NORMAL_NAME}.read-orientation-model.tar.gz

#' ############################
#' # STEP 10: ESTIMATE CONTAMINATION
#' ############################
#' echo "=== STEP 10: Contamination estimation ==="

#' gatk GetPileupSummaries \
#'     -I ${POSTDIR}/${TUMOR_NAME}.markdup.bam \
#'     -V ${GERMLINE_RESOURCE} \
#'     -L ${GERMLINE_RESOURCE} \
#'     -O ${M2DIR}/${TUMOR_NAME}.pileups.table

#' gatk GetPileupSummaries \
#'     -I ${POSTDIR}/${NORMAL_NAME}.markdup.bam \
#'     -V ${GERMLINE_RESOURCE} \
#'     -L ${GERMLINE_RESOURCE} \
#'     -O ${M2DIR}/${NORMAL_NAME}.pileups.table

#' gatk CalculateContamination \
#'     -I ${M2DIR}/${TUMOR_NAME}.pileups.table \
#'     -matched ${M2DIR}/${NORMAL_NAME}.pileups.table \
#'     -O ${M2DIR}/${TUMOR_NAME}.contamination.table \
#'     --tumor-segmentation ${M2DIR}/${TUMOR_NAME}.segments.table

#' ############################
#' # STEP 11: FILTER MUTECT2 CALLS
#' ############################
#' echo "=== STEP 11: FilterMutectCalls ==="
#' gatk FilterMutectCalls \
#'     -R $REF \
#'     -V ${M2DIR}/${TUMOR_NAME}_vs_${NORMAL_NAME}.unfiltered.vcf.gz \
#'     --contamination-table ${M2DIR}/${TUMOR_NAME}.contamination.table \
#'     --ob-priors ${M2DIR}/${TUMOR_NAME}_vs_${NORMAL_NAME}.read-orientation-model.tar.gz \
#'     -O ${M2DIR}/${TUMOR_NAME}_vs_${NORMAL_NAME}.filtered.vcf.gz

#' tabix -p vcf ${M2DIR}/${TUMOR_NAME}_vs_${NORMAL_NAME}.filtered.vcf.gz

#' ############################
#' # STEP 12: KEEP PASS ONLY
#' ############################
#' echo "=== STEP 12: Extract PASS variants ==="
#' bcftools view -f PASS \
#'     -O z \
#'     -o ${M2DIR}/${TUMOR_NAME}_vs_${NORMAL_NAME}.PASS.vcf.gz \
#'     ${M2DIR}/${TUMOR_NAME}_vs_${NORMAL_NAME}.filtered.vcf.gz

#' tabix -p vcf ${M2DIR}/${TUMOR_NAME}_vs_${NORMAL_NAME}.PASS.vcf.gz

#' ############################
#' # STEP 13: BASIC VARIANT STATS
#' ############################
#' echo "=== STEP 13: Variant statistics ==="
#' bcftools stats ${M2DIR}/${TUMOR_NAME}_vs_${NORMAL_NAME}.filtered.vcf.gz > ${SUMDIR}/mutect2.filtered.stats.txt
#' bcftools stats ${M2DIR}/${TUMOR_NAME}_vs_${NORMAL_NAME}.PASS.vcf.gz > ${SUMDIR}/mutect2.PASS.stats.txt

#' bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t[%GT]\t[%AD]\t[%AF]\n' \
#'     ${M2DIR}/${TUMOR_NAME}_vs_${NORMAL_NAME}.PASS.vcf.gz \
#'     > ${SUMDIR}/PASS_variants.tsv

#' ############################
#' # STEP 14A: ANNOVAR ANNOTATION
#' ############################
#' echo "=== STEP 14A: ANNOVAR annotation ==="
#' convert2annovar.pl -format vcf4 ${M2DIR}/${TUMOR_NAME}_vs_${NORMAL_NAME}.PASS.vcf.gz \
#'     > ${ANNDIR}/${TUMOR_NAME}_vs_${NORMAL_NAME}.PASS.avinput

#' table_annovar.pl ${ANNDIR}/${TUMOR_NAME}_vs_${NORMAL_NAME}.PASS.avinput /path/to/annovar/humandb/ \
#'     -buildver hg38 \
#'     -out ${ANNDIR}/${TUMOR_NAME}_vs_${NORMAL_NAME}.annovar \
#'     -remove \
#'     -protocol refGene,cytoBand,clinvar_20240917,gnomad41_exome,dbnsfp47a,cosmic70 \
#'     -operation g,r,f,f,f,f \
#'     -nastring . \
#'     -polish \
#'     -xref /path/to/annovar/example/gene_xref.txt

#' ############################
#' # STEP 14B: OPTIONAL VEP
#' ############################
#' echo "=== STEP 14B: VEP optional step skipped unless installed ==="

#' ############################
#' # STEP 15: EXTRACT GENE LIST FOR PATHWAY ANALYSIS
#' ############################
#' echo "=== STEP 15: Gene list extraction ==="

#' ANN_FILE=${ANNDIR}/${TUMOR_NAME}_vs_${NORMAL_NAME}.annovar.hg38_multianno.txt

#' python3 - << 'PY'
#' import pandas as pd
#' ann = pd.read_csv("${ANN_FILE}", sep="\t", low_memory=False)
#' gene_col = None
#' for c in ann.columns:
#'     if c in ["Gene.refGene", "Gene"]:
#'         gene_col = c
#'         break
#' if gene_col is None:
#'     raise ValueError("Gene column not found in ANNOVAR output.")
#' genes = set()
#' for x in ann[gene_col].dropna().astype(str):
#'     for g in x.replace(";", ",").split(","):
#'         g = g.strip()
#'         if g and g != "." and g != "UNKNOWN":
#'             genes.add(g)
#' pd.Series(sorted(genes)).to_csv("${REACTDIR}/mutated_genes.txt", index=False, header=False)
#' print(f"Extracted {len(genes)} genes.")
#' PY

#' ############################
#' # STEP 16: REACTOME ENRICHMENT IN R
#' ############################
#' echo "=== STEP 16: Reactome enrichment ==="
#' cat > ${REACTDIR}/run_reactome.R << 'RSCRIPT'
#' library(ReactomePA)
#' library(clusterProfiler)
#' library(org.Hs.eg.db)
#' library(readr)

#' genes <- read_lines("${REACTDIR}/mutated_genes.txt")
#' genes <- unique(genes[genes != ""])

#' entrez <- mapIds(org.Hs.eg.db,
#'                  keys=genes,
#'                  column="ENTREZID",
#'                  keytype="SYMBOL",
#'                  multiVals="first")

#' entrez <- na.omit(unique(entrez))

#' if (length(entrez) > 0) {
#'   enr <- enrichPathway(gene=entrez, organism="human", pAdjustMethod="BH",
#'                        pvalueCutoff=0.05, qvalueCutoff=0.2, readable=TRUE)
#'   write.csv(as.data.frame(enr), file="${REACTDIR}/reactome_enrichment.csv", row.names=FALSE)
#' } else {
#'   writeLines("No valid Entrez IDs found.", "${REACTDIR}/reactome_enrichment.txt")
#' }
#' RSCRIPT

#' Rscript ${REACTDIR}/run_reactome.R

#' ############################
#' # STEP 17: PRIORITIZE ACTIONABLE / DRIVER-LIKE EVENTS
#' ############################
#' echo "=== STEP 17: Prioritization ==="
#' python3 - << 'PY'
#' import pandas as pd
#' f = "${ANNDIR}/${TUMOR_NAME}_vs_${NORMAL_NAME}.annovar.hg38_multianno.txt"
#' df = pd.read_csv(f, sep="\t", low_memory=False)

#' keep_cols = [c for c in df.columns if c in [
#'     "Chr","Start","End","Ref","Alt",
#'     "Func.refGene","Gene.refGene","ExonicFunc.refGene","AAChange.refGene",
#'     "avsnp151","cosmic70","CLNSIG","gnomAD_exome_ALL"
#' ]]
#' out = df[keep_cols].copy() if keep_cols else df.copy()

#' # simple prioritization
#' priority_terms = ["nonsynonymous", "stopgain", "frameshift", "splicing", "nonframeshift"]
#' mask = pd.Series(False, index=df.index)
#' for c in df.columns:
#'     if "ExonicFunc" in c or "Func." in c:
#'         s = df[c].astype(str).str.lower()
#'         for t in priority_terms:
#'             mask = mask | s.str.contains(t, na=False)

#' out2 = out.loc[mask].copy()
#' out2.to_csv("${SUMDIR}/prioritized_variants.tsv", sep="\t", index=False)
#' print("Prioritized variants written.")
#' PY

#' ############################
#' # STEP 18: FINAL SUMMARY REPORT
#' ############################
#' echo "=== STEP 18: Final summary report ==="

#' PASS_COUNT=$(zgrep -vc "^#" ${M2DIR}/${TUMOR_NAME}_vs_${NORMAL_NAME}.PASS.vcf.gz || true)
#' FILTERED_COUNT=$(zgrep -vc "^#" ${M2DIR}/${TUMOR_NAME}_vs_${NORMAL_NAME}.filtered.vcf.gz || true)

#' cat > ${SUMDIR}/FINAL_REPORT.txt << EOF
#' Project: PRJNA606980
#' Tumor sample: ${TUMOR_NAME} (${TUMOR_ID})
#' Normal sample: ${NORMAL_NAME} (${NORMAL_ID})
#' Reference: ${REF}

#' Final filtered variants: ${FILTERED_COUNT}
#' PASS variants: ${PASS_COUNT}

#' Main outputs:
#' - Filtered VCF: ${M2DIR}/${TUMOR_NAME}_vs_${NORMAL_NAME}.filtered.vcf.gz
#' - PASS VCF: ${M2DIR}/${TUMOR_NAME}_vs_${NORMAL_NAME}.PASS.vcf.gz
#' - ANNOVAR annotation: ${ANNDIR}/${TUMOR_NAME}_vs_${NORMAL_NAME}.annovar.hg38_multianno.txt
#' - Prioritized variants: ${SUMDIR}/prioritized_variants.tsv
#' - Reactome enrichment: ${REACTDIR}/reactome_enrichment.csv

#' Recommended manual inspection:
#' 1. Review CSF2RB locus and candidate hotspot variants
#' 2. Confirm tumor/normal allele balance
#' 3. Check Ion Torrent strand/homopolymer artifacts
#' 4. IGV validation for top candidates
#' EOF

#' echo "=== Pipeline completed successfully at $(date) ==="
#' ```

#' ## Saudi Arabia: later steps
#' Source file: `continue_from_step10.sh`
#'
#' ```bash
#' #!/usr/bin/env bash
#' set -euo pipefail

#' PROJECT=$HOME/projects/PRJNA606980_CSF2RB_WES
#' REF=$HOME/reference/hg38.fa
#' FAI=$HOME/reference/hg38.fa.fai
#' SOMATIC=$HOME/reference/somatic_hg38
#' M2=${PROJECT}/06_mutect2
#' POST=${PROJECT}/05_postproc

#' cd ${SOMATIC}

#' cat > chr_rename_map.txt << 'MAP'
#' chr1 1
#' chr2 2
#' chr3 3
#' chr4 4
#' chr5 5
#' chr6 6
#' chr7 7
#' chr8 8
#' chr9 9
#' chr10 10
#' chr11 11
#' chr12 12
#' chr13 13
#' chr14 14
#' chr15 15
#' chr16 16
#' chr17 17
#' chr18 18
#' chr19 19
#' chr20 20
#' chr21 21
#' chr22 22
#' chrX X
#' chrY Y
#' chrM MT
#' MAP

#' echo "[1/10] Rename chr-style contigs"
#' bcftools annotate \
#'   --rename-chrs chr_rename_map.txt \
#'   -Oz \
#'   -o af-only-gnomad.hg38.nochr.vcf.gz \
#'   af-only-gnomad.hg38.vcf.gz

#' echo "[2/10] Index renamed resource"
#' tabix -f -p vcf af-only-gnomad.hg38.nochr.vcf.gz

#' echo "[3/10] Build reference contig list from FASTA index"
#' CONTIGS=$(cut -f1 ${FAI} | paste -sd, -)
#' echo "${CONTIGS}" > ref_contigs.comma.txt

#' echo "[4/10] Keep only contigs present in local reference"
#' bcftools view \
#'   -r "${CONTIGS}" \
#'   -Oz \
#'   -o af-only-gnomad.hg38.matchref.vcf.gz \
#'   af-only-gnomad.hg38.nochr.vcf.gz

#' echo "[5/10] Index matched resource"
#' tabix -f -p vcf af-only-gnomad.hg38.matchref.vcf.gz

#' cd ${PROJECT}

#' echo "[6/10] GetPileupSummaries tumor"
#' gatk GetPileupSummaries \
#'   -I ${POST}/KAIMRC1_TUMOR.markdup.bam \
#'   -V ${SOMATIC}/af-only-gnomad.hg38.matchref.vcf.gz \
#'   -L ${SOMATIC}/af-only-gnomad.hg38.matchref.vcf.gz \
#'   -O ${M2}/KAIMRC1_TUMOR.pileups.table

#' echo "[7/10] GetPileupSummaries normal"
#' gatk GetPileupSummaries \
#'   -I ${POST}/KAIMRC1_PBMC.markdup.bam \
#'   -V ${SOMATIC}/af-only-gnomad.hg38.matchref.vcf.gz \
#'   -L ${SOMATIC}/af-only-gnomad.hg38.matchref.vcf.gz \
#'   -O ${M2}/KAIMRC1_PBMC.pileups.table

#' echo "[8/10] CalculateContamination"
#' gatk CalculateContamination \
#'   -I ${M2}/KAIMRC1_TUMOR.pileups.table \
#'   -matched ${M2}/KAIMRC1_PBMC.pileups.table \
#'   -O ${M2}/KAIMRC1_TUMOR.contamination.table \
#'   --tumor-segmentation ${M2}/KAIMRC1_TUMOR.segments.table

#' echo "[9/10] FilterMutectCalls"
#' gatk FilterMutectCalls \
#'   -R ${REF} \
#'   -V ${M2}/KAIMRC1_TUMOR_vs_KAIMRC1_PBMC.unfiltered.vcf.gz \
#'   --contamination-table ${M2}/KAIMRC1_TUMOR.contamination.table \
#'   --ob-priors ${M2}/KAIMRC1_TUMOR_vs_KAIMRC1_PBMC.read-orientation-model.tar.gz \
#'   -O ${M2}/KAIMRC1_TUMOR_vs_KAIMRC1_PBMC.filtered.vcf.gz

#' tabix -f -p vcf ${M2}/KAIMRC1_TUMOR_vs_KAIMRC1_PBMC.filtered.vcf.gz

#' echo "[10/10] Extract PASS calls"
#' bcftools view -f PASS \
#'   -Oz \
#'   -o ${M2}/KAIMRC1_TUMOR_vs_KAIMRC1_PBMC.PASS.vcf.gz \
#'   ${M2}/KAIMRC1_TUMOR_vs_KAIMRC1_PBMC.filtered.vcf.gz

#' tabix -f -p vcf ${M2}/KAIMRC1_TUMOR_vs_KAIMRC1_PBMC.PASS.vcf.gz

#' echo
#' echo "DONE"
#' echo "Filtered count:"
#' zgrep -vc '^#' ${M2}/KAIMRC1_TUMOR_vs_KAIMRC1_PBMC.filtered.vcf.gz || true
#' echo "PASS count:"
#' zgrep -vc '^#' ${M2}/KAIMRC1_TUMOR_vs_KAIMRC1_PBMC.PASS.vcf.gz || true
#' ```

#' ## Japan: download, fastp, alignment, coverage
#' Source file: `run_S26.sh`
#'
#' ```bash
#' #!/usr/bin/env bash
#' set -euo pipefail
#' shopt -s nullglob

#' source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/config.sh"

#' log() {
#'   mkdir -p "$LOG_DIR"
#'   echo "[$(date '+%F %T')] $*" | tee -a "$LOG_DIR/pipeline.log"
#' }

#' die() {
#'   echo "[ERROR] $*" >&2
#'   exit 1
#' }

#' need_cmd() {
#'   command -v "$1" >/dev/null 2>&1 || die "Required command not found in PATH: $1"
#' }

#' abspath() {
#'   local p="$1"
#'   if [[ -z "$p" || "$p" == "NA" ]]; then
#'     echo "NA"
#'     return
#'   fi
#'   if [[ "$p" = /* ]]; then
#'     echo "$p"
#'   else
#'     echo "${PROJECT_ROOT}/${p}"
#'   fi
#' }

#' sample_rows() {
#'   awk 'BEGIN{FS=OFS="\t"} NR>1 && $1!="" && $1!~/^#/ {print $0}' "$SAMPLES_TSV"
#' }

#' prepare_dirs() {
#'   mkdir -p \
#'     "$RAW_DIR" \
#'     "$QC_DIR/raw_fastqc" \
#'     "$QC_DIR/trimmed_fastqc" \
#'     "$QC_DIR/bam_qc" \
#'     "$TRIM_DIR" \
#'     "$ALIGN_DIR" \
#'     "$BAM_DIR" \
#'     "$M2_DIR/raw" \
#'     "$M2_DIR/f1r2" \
#'     "$M2_DIR/filtered" \
#'     "$M2_DIR/pass" \
#'     "$M2_DIR/pon" \
#'     "$ANN_DIR/annovar_input" \
#'     "$ANN_DIR/annovar_output" \
#'     "$ANN_DIR/vep" \
#'     "$CNV_DIR/reference" \
#'     "$CNV_DIR/batch" \
#'     "$CLONAL_DIR/vaf_tables" \
#'     "$RESULT_DIR/cohort_tables" \
#'     "$LOG_DIR"
#' }

#' check_inputs() {
#'   [[ -f "$SAMPLES_TSV" ]] || die "Missing samples.tsv: $SAMPLES_TSV"
#'   [[ -f "$REF" ]] || die "Missing reference FASTA: $REF"
#'   [[ -f "$TARGET_BED" ]] || die "Missing target BED: $TARGET_BED"
#'   [[ -f "$GERMLINE_RESOURCE" ]] || log "WARNING: Germline resource not found yet: $GERMLINE_RESOURCE"
#' }

#' require_tools() {
#'   local cmds=(bwa samtools gatk bcftools bedtools awk sort grep sed)
#'   (( RUN_FASTQC == 1 )) && cmds+=(fastqc)
#'   (( RUN_FASTP == 1 )) && cmds+=(fastp)
#'   (( RUN_MULTIQC == 1 )) && cmds+=(multiqc)
#'   (( RUN_VEP == 1 )) && cmds+=(vep)
#'   (( RUN_CNVKIT == 1 )) && cmds+=(cnvkit.py)

#'   local c
#'   for c in "${cmds[@]}"; do
#'     need_cmd "$c"
#'   done

#'   if (( RUN_ANNOVAR == 1 )); then
#'     [[ -f "${ANNOVAR_HOME}/convert2annovar.pl" ]] || die "ANNOVAR convert2annovar.pl not found in ${ANNOVAR_HOME}"
#'     [[ -f "${ANNOVAR_HOME}/table_annovar.pl" ]] || die "ANNOVAR table_annovar.pl not found in ${ANNOVAR_HOME}"
#'   fi
#' }

#' prepare_reference() {
#'   log "Preparing reference and interval files"

#'   [[ -f "${REF}.fai" ]] || samtools faidx "$REF"
#'   [[ -f "$REF_DICT" ]] || gatk CreateSequenceDictionary -R "$REF" -O "$REF_DICT"

#'   if [[ ! -f "${REF}.bwt" && ! -f "${REF}.0123" ]]; then
#'     bwa index "$REF"
#'   fi

#'   sort -k1,1 -k2,2n "$TARGET_BED" > "$TARGETS_SORTED"
#'   bedtools merge -i "$TARGETS_SORTED" > "$TARGETS_MERGED"

#'   gatk BedToIntervalList \
#'     -I "$TARGETS_SORTED" \
#'     -O "$TARGET_INTERVALS" \
#'     -SD "$REF_DICT"

#'   if [[ -f "$GERMLINE_RESOURCE" && ! -f "${GERMLINE_RESOURCE}.tbi" ]]; then
#'     gatk IndexFeatureFile -I "$GERMLINE_RESOURCE" || true
#'   fi
#' }

#' raw_fastqc() {
#'   if (( RUN_FASTQC != 1 )); then
#'     log "Skipping raw FastQC"
#'     return
#'   fi

#'   log "Running raw FastQC"
#'   while IFS=$'\t' read -r sample patient status fastq_r1 fastq_r2 matched_normal panel platform; do
#'     local_r1="$(abspath "$fastq_r1")"
#'     local_r2="$(abspath "$fastq_r2")"

#'     [[ "$local_r1" != "NA" ]] || die "FASTQ R1 is NA for sample ${sample}. Fix samples.tsv."
#'     [[ -f "$local_r1" ]] || die "FASTQ not found for sample ${sample}: $local_r1"

#'     fastqc -o "$QC_DIR/raw_fastqc" "$local_r1"
#'     if [[ "$local_r2" != "NA" ]]; then
#'       [[ -f "$local_r2" ]] || die "FASTQ R2 not found for sample ${sample}: $local_r2"
#'       fastqc -o "$QC_DIR/raw_fastqc" "$local_r2"
#'     fi
#'   done < <(sample_rows)

#'   if (( RUN_MULTIQC == 1 )); then
#'     multiqc "$QC_DIR/raw_fastqc" -o "$QC_DIR/raw_multiqc" || true
#'   fi
#' }

#' trim_reads() {
#'   if (( RUN_FASTP != 1 )); then
#'     log "Skipping trimming"
#'     return
#'   fi

#'   log "Running fastp"
#'   while IFS=$'\t' read -r sample patient status fastq_r1 fastq_r2 matched_normal panel platform; do
#'     local_r1="$(abspath "$fastq_r1")"
#'     local_r2="$(abspath "$fastq_r2")"

#'     if [[ "$local_r2" == "NA" ]]; then
#'       fastp \
#'         -i "$local_r1" \
#'         -o "$TRIM_DIR/${sample}_R1.trim.fastq.gz" \
#'         --thread "$THREADS" \
#'         --html "$QC_DIR/${sample}.fastp.html" \
#'         --json "$QC_DIR/${sample}.fastp.json"
#'     else
#'       fastp \
#'         -i "$local_r1" \
#'         -I "$local_r2" \
#'         -o "$TRIM_DIR/${sample}_R1.trim.fastq.gz" \
#'         -O "$TRIM_DIR/${sample}_R2.trim.fastq.gz" \
#'         --thread "$THREADS" \
#'         --html "$QC_DIR/${sample}.fastp.html" \
#'         --json "$QC_DIR/${sample}.fastp.json"
#'     fi
#'   done < <(sample_rows)

#'   if (( RUN_FASTQC == 1 )); then
#'     log "Running FastQC on trimmed FASTQ"
#'     for fq in "$TRIM_DIR"/*.fastq.gz; do
#'       fastqc -o "$QC_DIR/trimmed_fastqc" "$fq"
#'     done
#'     if (( RUN_MULTIQC == 1 )); then
#'       multiqc "$QC_DIR/trimmed_fastqc" -o "$QC_DIR/trimmed_multiqc" || true
#'     fi
#'   fi
#' }

#' align_all() {
#'   log "Running BWA-MEM alignment"

#'   while IFS=$'\t' read -r sample patient status fastq_r1 fastq_r2 matched_normal panel platform; do
#'     panel="${panel:-$DEFAULT_PANEL}"
#'     platform="${platform:-$DEFAULT_PLATFORM}"

#'     if (( RUN_FASTP == 1 )); then
#'       local_r1="$TRIM_DIR/${sample}_R1.trim.fastq.gz"
#'       if [[ -f "$TRIM_DIR/${sample}_R2.trim.fastq.gz" ]]; then
#'         local_r2="$TRIM_DIR/${sample}_R2.trim.fastq.gz"
#'       else
#'         local_r2="NA"
#'       fi
#'     else
#'       local_r1="$(abspath "$fastq_r1")"
#'       local_r2="$(abspath "$fastq_r2")"
#'     fi

#'     [[ "$local_r1" != "NA" ]] || die "Input FASTQ R1 is NA for ${sample}. Fix samples.tsv."
#'     [[ -f "$local_r1" ]] || die "Input read file missing for ${sample}: $local_r1"

#'     if [[ -f "$BAM_DIR/${sample}.final.bam" ]]; then
#'       log "Final BAM already exists, skipping alignment for ${sample}"
#'       continue
#'     fi

#'     rg="@RG\tID:${sample}\tSM:${sample}\tLB:${panel}\tPL:${platform}\tPU:${sample}"

#'     if [[ "$local_r2" == "NA" ]]; then
#'       bwa mem -M -t "$THREADS" -R "$rg" "$REF" "$local_r1" \
#'         | samtools view -@ "$THREADS" -b -o "$ALIGN_DIR/${sample}.unsorted.bam" -
#'     else
#'       bwa mem -M -t "$THREADS" -R "$rg" "$REF" "$local_r1" "$local_r2" \
#'         | samtools view -@ "$THREADS" -b -o "$ALIGN_DIR/${sample}.unsorted.bam" -
#'     fi
#'   done < <(sample_rows)
#' }

#' process_bams() {
#'   log "Processing BAMs with samtools sort/fixmate/markdup/index"

#'   while IFS=$'\t' read -r sample patient status fastq_r1 fastq_r2 matched_normal panel platform; do
#'     if [[ -f "$BAM_DIR/${sample}.final.bam" ]]; then
#'       log "Processed BAM already exists for ${sample}"
#'       continue
#'     fi

#'     [[ -f "$ALIGN_DIR/${sample}.unsorted.bam" ]] || die "Missing unsorted BAM for ${sample}"

#'     samtools sort -@ "$THREADS" -n \
#'       -o "$ALIGN_DIR/${sample}.namesort.bam" \
#'       "$ALIGN_DIR/${sample}.unsorted.bam"

#'     samtools fixmate -@ "$THREADS" -m \
#'       "$ALIGN_DIR/${sample}.namesort.bam" \
#'       "$ALIGN_DIR/${sample}.fixmate.bam"

#'     samtools sort -@ "$THREADS" \
#'       -o "$BAM_DIR/${sample}.sorted.bam" \
#'       "$ALIGN_DIR/${sample}.fixmate.bam"

#'     samtools markdup -@ "$THREADS" \
#'       "$BAM_DIR/${sample}.sorted.bam" \
#'       "$BAM_DIR/${sample}.final.bam"

#'     samtools index -@ "$THREADS" "$BAM_DIR/${sample}.final.bam"

#'     rm -f \
#'       "$ALIGN_DIR/${sample}.unsorted.bam" \
#'       "$ALIGN_DIR/${sample}.namesort.bam" \
#'       "$ALIGN_DIR/${sample}.fixmate.bam" \
#'       "$BAM_DIR/${sample}.sorted.bam"
#'   done < <(sample_rows)
#' }

#' bam_qc() {
#'   log "Running BAM QC"

#'   while IFS=$'\t' read -r sample patient status fastq_r1 fastq_r2 matched_normal panel platform; do
#'     bam="$BAM_DIR/${sample}.final.bam"
#'     [[ -f "$bam" ]] || die "Missing BAM for QC: $bam"

#'     samtools flagstat "$bam" > "$QC_DIR/bam_qc/${sample}.flagstat.txt"
#'     samtools idxstats "$bam" > "$QC_DIR/bam_qc/${sample}.idxstats.txt"
#'     samtools depth -b "$TARGETS_SORTED" "$bam" > "$QC_DIR/bam_qc/${sample}.target.depth.txt"
#'   done < <(sample_rows)

#'   : > "$QC_DIR/bam_qc/mean_target_depth.tsv"
#'   while IFS=$'\t' read -r sample patient status fastq_r1 fastq_r2 matched_normal panel platform; do
#'     awk -v s="$sample" '{sum+=$3; n+=1} END{if(n>0) print s"\t"sum/n; else print s"\t0"}' \
#'       "$QC_DIR/bam_qc/${sample}.target.depth.txt" >> "$QC_DIR/bam_qc/mean_target_depth.tsv"
#'   done < <(sample_rows)
#' }

#' build_pon() {
#'   if (( BUILD_PON != 1 )); then
#'     log "Skipping PoN build"
#'     return
#'   fi

#'   [[ -f "$GERMLINE_RESOURCE" ]] || die "GERMLINE_RESOURCE required for PoN build: $GERMLINE_RESOURCE"

#'   mapfile -t normal_ids < <(sample_rows | awk -F'\t' '$3=="normal"{print $1}')

#'   if (( ${#normal_ids[@]} < 2 )); then
#'     log "Fewer than 2 normal samples found; skipping PoN build"
#'     return
#'   fi

#'   log "Building Panel of Normals"

#'   local sample
#'   for sample in "${normal_ids[@]}"; do
#'     if [[ ! -f "$PON_DIR/${sample}.normal.vcf.gz" ]]; then
#'       gatk Mutect2 \
#'         -R "$REF" \
#'         -I "$BAM_DIR/${sample}.final.bam" \
#'         -L "$TARGETS_SORTED" \
#'         --germline-resource "$GERMLINE_RESOURCE" \
#'         --genotype-germline-sites true \
#'         --max-mnp-distance 0 \
#'         -O "$PON_DIR/${sample}.normal.vcf.gz"
#'     fi
#'   done

#'   mapfile -t pon_inputs < <(find "$PON_DIR" -maxdepth 1 -name "*.normal.vcf.gz" | sort)

#'   if (( ${#pon_inputs[@]} < 2 )); then
#'     log "Not enough normal VCFs for CreateSomaticPanelOfNormals"
#'     return
#'   fi

#'   cmd=(gatk CreateSomaticPanelOfNormals)
#'   for vcf in "${pon_inputs[@]}"; do
#'     cmd+=(--vcfs "$vcf")
#'   done
#'   cmd+=(-O "$PON_VCF")
#'   "${cmd[@]}"
#' }

#' run_mutect2() {
#'   [[ -f "$GERMLINE_RESOURCE" ]] || die "GERMLINE_RESOURCE required for Mutect2: $GERMLINE_RESOURCE"

#'   log "Running Mutect2"

#'   while IFS=$'\t' read -r sample patient status fastq_r1 fastq_r2 matched_normal panel platform; do
#'     [[ "$status" == "tumor" ]] || continue

#'     tumor_bam="$BAM_DIR/${sample}.final.bam"
#'     [[ -f "$tumor_bam" ]] || die "Missing tumor BAM: $tumor_bam"

#'     out_vcf="$M2_DIR/raw/${sample}.unfiltered.vcf.gz"
#'     f1r2="$M2_DIR/f1r2/${sample}.f1r2.tar.gz"
#'     orm="$M2_DIR/f1r2/${sample}.read-orientation-model.tar.gz"
#'     filt_vcf="$M2_DIR/filtered/${sample}.filtered.vcf.gz"

#'     if [[ ! -f "$out_vcf" ]]; then
#'       cmd=(gatk Mutect2
#'         -R "$REF"
#'         -I "$tumor_bam" -tumor "$sample"
#'         -L "$TARGETS_SORTED"
#'         --germline-resource "$GERMLINE_RESOURCE"
#'         --f1r2-tar-gz "$f1r2"
#'         --native-pair-hmm-threads "$THREADS"
#'         --max-mnp-distance 0
#'         -O "$out_vcf"
#'       )

#'       if [[ "$matched_normal" != "NA" && -n "$matched_normal" ]]; then
#'         normal_bam="$BAM_DIR/${matched_normal}.final.bam"
#'         [[ -f "$normal_bam" ]] || die "Matched normal BAM missing for ${sample}: $normal_bam"
#'         cmd+=(-I "$normal_bam" -normal "$matched_normal")
#'       fi

#'       if [[ -f "$PON_VCF" ]]; then
#'         cmd+=(--panel-of-normals "$PON_VCF")
#'       fi

#'       "${cmd[@]}"
#'     fi

#'     if [[ ! -f "$orm" ]]; then
#'       gatk LearnReadOrientationModel \
#'         -I "$f1r2" \
#'         -O "$orm"
#'     fi

#'     if [[ ! -f "$filt_vcf" ]]; then
#'       gatk FilterMutectCalls \
#'         -R "$REF" \
#'         -V "$out_vcf" \
#'         --ob-priors "$orm" \
#'         -O "$filt_vcf"
#'     fi
#'   done < <(sample_rows)
#' }

#' extract_pass_calls() {
#'   log "Extracting PASS variants"

#'   while IFS=$'\t' read -r sample patient status fastq_r1 fastq_r2 matched_normal panel platform; do
#'     [[ "$status" == "tumor" ]] || continue

#'     filt_vcf="$M2_DIR/filtered/${sample}.filtered.vcf.gz"
#'     pass_vcf="$M2_DIR/pass/${sample}.PASS.vcf.gz"

#'     [[ -f "$filt_vcf" ]] || die "Missing filtered VCF: $filt_vcf"

#'     bcftools view -f PASS "$filt_vcf" -Oz -o "$pass_vcf"
#'     tabix -f -p vcf "$pass_vcf"

#'     bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t[%GT\t%AD\t%DP\t%AF]\n' \
#'       "$pass_vcf" > "$M2_DIR/pass/${sample}.PASS.fields.tsv"
#'   done < <(sample_rows)
#' }

#' annotate_annovar() {
#'   if (( RUN_ANNOVAR != 1 )); then
#'     log "Skipping ANNOVAR"
#'     return
#'   fi

#'   log "Running ANNOVAR"

#'   for vcf in "$M2_DIR"/pass/*.PASS.vcf.gz; do
#'     sample="$(basename "$vcf" .PASS.vcf.gz)"

#'     perl "${ANNOVAR_HOME}/convert2annovar.pl" -format vcf4old "$vcf" \
#'       > "$ANN_DIR/annovar_input/${sample}.avinput"

#'     perl "${ANNOVAR_HOME}/table_annovar.pl" \
#'       "$ANN_DIR/annovar_input/${sample}.avinput" \
#'       "$ANNOVAR_DB" \
#'       -buildver "$ANNOVAR_BUILD" \
#'       -out "$ANN_DIR/annovar_output/${sample}" \
#'       -remove \
#'       -protocol "$ANNOVAR_PROTOCOLS" \
#'       -operation "$ANNOVAR_OPERATIONS" \
#'       -nastring . \
#'       -polish
#'   done

#'   grep -H -w "RND1" "$ANN_DIR"/annovar_output/*.hg38_multianno.txt > "$RESULT_DIR/RND1_annotated_variants_annovar.txt" || true
#' }

#' annotate_vep() {
#'   if (( RUN_VEP != 1 )); then
#'     log "Skipping VEP"
#'     return
#'   fi

#'   log "Running VEP"

#'   for vcf in "$M2_DIR"/pass/*.PASS.vcf.gz; do
#'     sample="$(basename "$vcf" .PASS.vcf.gz)"

#'     vep \
#'       -i "$vcf" \
#'       -o "$ANN_DIR/vep/${sample}.vep.vcf" \
#'       --vcf \
#'       --cache \
#'       --offline \
#'       --assembly "$VEP_ASSEMBLY" \
#'       --everything \
#'       --fork "$THREADS" \
#'       --force_overwrite
#'   done
#' }

#' run_cnvkit() {
#'   if (( RUN_CNVKIT != 1 )); then
#'     log "Skipping CNVkit"
#'     return
#'   fi

#'   log "Running CNVkit"

#'   mapfile -t normal_bams < <(sample_rows | awk -F'\t' '$3=="normal"{print $1}' | while read -r s; do echo "$BAM_DIR/${s}.final.bam"; done)
#'   mapfile -t tumor_bams < <(sample_rows | awk -F'\t' '$3=="tumor"{print $1}' | while read -r s; do echo "$BAM_DIR/${s}.final.bam"; done)

#'   if (( ${#tumor_bams[@]} == 0 )); then
#'     log "No tumor BAMs for CNVkit"
#'     return
#'   fi

#'   cmd=(cnvkit.py batch)
#'   cmd+=("${tumor_bams[@]}")

#'   if (( ${#normal_bams[@]} > 0 )); then
#'     cmd+=(--normal "${normal_bams[@]}")
#'   fi

#'   cmd+=(
#'     --targets "$TARGETS_SORTED"
#'     --fasta "$REF"
#'     --output-reference "$CNV_DIR/reference/S26_reference.cnn"
#'     --output-dir "$CNV_DIR/batch"
#'     --diagram
#'     --scatter
#'   )

#'   "${cmd[@]}"

#'   for cns in "$CNV_DIR"/batch/*.cns; do
#'     sample="$(basename "$cns" .cns)"
#'     cnvkit.py call "$cns" -o "$CNV_DIR/batch/${sample}.call.cns"
#'   done
#' }

#' extract_vaf_tables() {
#'   log "Creating VAF tables"

#'   : > "$CLONAL_DIR/all_samples_vaf.tsv"

#'   while IFS=$'\t' read -r sample patient status fastq_r1 fastq_r2 matched_normal panel platform; do
#'     [[ "$status" == "tumor" ]] || continue
#'     pass_vcf="$M2_DIR/pass/${sample}.PASS.vcf.gz"
#'     [[ -f "$pass_vcf" ]] || continue

#'     bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t[%AD]\t[%DP]\t[%AF]\n' \
#'       "$pass_vcf" > "$CLONAL_DIR/vaf_tables/${sample}.vaf.tsv"

#'     bcftools query -f "${sample}\t%CHROM\t%POS\t%REF\t%ALT\t[%AD]\t[%DP]\t[%AF]\n" \
#'       "$pass_vcf" >> "$CLONAL_DIR/all_samples_vaf.tsv"
#'   done < <(sample_rows)
#' }

#' cohort_summary() {
#'   log "Creating cohort summary tables"

#'   : > "$RESULT_DIR/cohort_tables/S26_PASS_variant_counts.tsv"
#'   echo -e "sample_id\tpass_variant_count" > "$RESULT_DIR/cohort_tables/S26_PASS_variant_counts.tsv"

#'   : > "$RESULT_DIR/cohort_tables/S26_all_samples_PASS_variants.tsv"
#'   echo -e "sample_id\tchrom\tpos\tref\talt\tfilter\tdp\taf" > "$RESULT_DIR/cohort_tables/S26_all_samples_PASS_variants.tsv"

#'   while IFS=$'\t' read -r sample patient status fastq_r1 fastq_r2 matched_normal panel platform; do
#'     [[ "$status" == "tumor" ]] || continue
#'     pass_vcf="$M2_DIR/pass/${sample}.PASS.vcf.gz"
#'     [[ -f "$pass_vcf" ]] || continue

#'     count=$(bcftools view -H "$pass_vcf" | wc -l | awk '{print $1}')
#'     echo -e "${sample}\t${count}" >> "$RESULT_DIR/cohort_tables/S26_PASS_variant_counts.tsv"

#'     bcftools query -f "${sample}\t%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t[%DP]\t[%AF]\n" \
#'       "$pass_vcf" >> "$RESULT_DIR/cohort_tables/S26_all_samples_PASS_variants.tsv"
#'   done < <(sample_rows)
#' }

#' main() {
#'   log "S26 pipeline started"
#'   prepare_dirs
#'   require_tools
#'   check_inputs
#'   prepare_reference
#'   raw_fastqc
#'   trim_reads
#'   align_all
#'   process_bams
#'   bam_qc
#'   build_pon
#'   run_mutect2
#'   extract_pass_calls
#'   annotate_annovar
#'   annotate_vep
#'   run_cnvkit
#'   extract_vaf_tables
#'   cohort_summary
#'   log "S26 pipeline completed successfully"
#' }

#' main "$@"
#' ```

#' ## Japan: bam-readcount
#' Source file: `02_run_bam_readcount.sh`
#'
#' ```bash
#' #!/usr/bin/env bash
#' set -euo pipefail
#' source "$1"

#' mkdir -p 21_candidate_cleanup/bam_readcount_raw

#' while IFS=$'\t' read -r run_id gsm_id gsm_title batch pool_label tissue_class pool_size platform model spots bases; do
#'     [[ "$run_id" == "run_id" ]] && continue
#'     bam="${BAM_DIR}/${run_id}.sorted.bam"
#'     out="21_candidate_cleanup/bam_readcount_raw/${run_id}.readcount.tsv"

#'     echo "[INFO] bam-readcount ${run_id}"
#'     bam-readcount \
#'       -f "${REF}" \
#'       -l 21_candidate_cleanup/candidate_universe_1bp.bed \
#'       "${bam}" > "${out}"
#' done < "${POOL_META}"
#' ```

#' ## Japan: Mutect2 tumour-only on RND1
#' Source file: `03_run_mutect2_per_sample.sh`
#'
#' ```bash
#' #!/usr/bin/env bash
#' set -euo pipefail

#' source "$HOME/S26/40_mutect2_rnd1_pipeline/config/pipeline.conf"

#' mkdir -p "$CALL_DIR"
#' mkdir -p "$LOG_DIR"

#' sample_sheet="$PROJECT_ROOT/40_mutect2_rnd1_pipeline/05_tables/01_sample_sheet.tsv"

#' if [[ ! -f "$sample_sheet" ]]; then
#'     echo "[ERROR] Missing sample sheet: $sample_sheet"
#'     exit 1
#' fi

#' tail -n +2 "$sample_sheet" | while IFS=$'\t' read -r run_id batch pool_label tissue_class sample_id bam bam_exists
#' do
#'     echo "=================================================="
#'     echo "[INFO] run_id       : $run_id"
#'     echo "[INFO] batch        : $batch"
#'     echo "[INFO] pool_label   : $pool_label"
#'     echo "[INFO] tissue_class : $tissue_class"
#'     echo "[INFO] sample_id    : $sample_id"
#'     echo "[INFO] bam          : $bam"
#'     echo "[INFO] bam_exists   : $bam_exists"

#'     if [[ "$bam_exists" != "True" ]]; then
#'         echo "[WARN] skipping $run_id because bam_exists != True"
#'         continue
#'     fi

#'     if [[ ! -f "$bam" ]]; then
#'         echo "[WARN] skipping $run_id because BAM file not found: $bam"
#'         continue
#'     fi

#'     if [[ -f "${bam}.bai" ]]; then
#'         bai="${bam}.bai"
#'     elif [[ -f "${bam%.bam}.bai" ]]; then
#'         bai="${bam%.bam}.bai"
#'     else
#'         echo "[WARN] skipping $run_id because BAM index not found for: $bam"
#'         continue
#'     fi

#'     out_vcf="$CALL_DIR/${run_id}.unfiltered.vcf.gz"
#'     out_f1r2="$CALL_DIR/${run_id}.f1r2.tar.gz"
#'     out_stats="$CALL_DIR/${run_id}.unfiltered.vcf.gz.stats"

#'     echo "[INFO] running Mutect2 for $run_id"

#'     gatk --java-options "-Xmx8g" Mutect2 \
#'         -R "$REF" \
#'         -I "$bam" \
#'         -tumor "$sample_id" \
#'         --germline-resource "$GERMLINE_RESOURCE" \
#'         $( [[ -n "${PON_VCF:-}" ]] && echo "--panel-of-normals $PON_VCF" ) \
#'         -L "$RND1_BED" \
#'         --f1r2-tar-gz "$out_f1r2" \
#'         -O "$out_vcf"

#'     echo "[INFO] finished $run_id"
#'     ls -lh "$out_vcf" "$out_vcf.tbi" "$out_f1r2" "$out_stats"
#' done
#' ```

#' ## Japan: read-orientation model
#' Source file: `04_learn_read_orientation_model.sh`
#'
#' ```bash
#' #!/usr/bin/env bash
#' set -euo pipefail

#' source "$HOME/S26/40_mutect2_rnd1_pipeline/config/pipeline.conf"

#' mkdir -p "$FILT_DIR/orientation"

#' for f1r2 in "$CALL_DIR"/*.f1r2.tar.gz
#' do
#'     base=$(basename "$f1r2" .f1r2.tar.gz)
#'     out="$FILT_DIR/orientation/${base}.artifact-priors.tar.gz"
#'     echo "[INFO] LearnReadOrientationModel: $base"

#'     gatk --java-options "-Xmx4g" LearnReadOrientationModel \
#'         -I "$f1r2" \
#'         -O "$out"

#'     ls -lh "$out"
#' done
#' ```

#' ## Japan: contamination
#' Source file: `05_calculate_contamination.sh`
#'
#' ```bash
#' #!/usr/bin/env bash
#' set -euo pipefail

#' source "$HOME/S26/40_mutect2_rnd1_pipeline/config/pipeline.conf"

#' mkdir -p "$PROJECT_ROOT/40_mutect2_rnd1_pipeline/02_filtered/contamination"
#' mkdir -p "$LOG_DIR"

#' sample_sheet="$PROJECT_ROOT/40_mutect2_rnd1_pipeline/05_tables/01_sample_sheet.tsv"

#' tail -n +2 "$sample_sheet" | while IFS=$'\t' read -r run_id batch pool_label tissue_class sample_id bam bam_exists
#' do
#'     if [[ "$tissue_class" != "tumor" ]]; then
#'         continue
#'     fi

#'     tumor_pileups="$PROJECT_ROOT/40_mutect2_rnd1_pipeline/02_filtered/pileups/${run_id}.tumor.pileups.table"
#'     normal_pileups="$PROJECT_ROOT/40_mutect2_rnd1_pipeline/02_filtered/pileups/${run_id}.normal.pileups.table"

#'     out_table="$PROJECT_ROOT/40_mutect2_rnd1_pipeline/02_filtered/contamination/${run_id}.contamination.table"
#'     out_segments="$PROJECT_ROOT/40_mutect2_rnd1_pipeline/02_filtered/contamination/${run_id}.segments.table"

#'     echo "[INFO] CalculateContamination for $run_id"

#'     gatk CalculateContamination \
#'         -I "$tumor_pileups" \
#'         -matched "$normal_pileups" \
#'         -O "$out_table" \
#'         --tumor-segmentation "$out_segments"

#'     ls -lh "$out_table" "$out_segments"
#' done
#' ```

#' ## Japan: pileups
#' Source file: `06_get_pileups.sh`
#'
#' ```bash
#' #!/usr/bin/env bash
#' set -euo pipefail

#' source "$HOME/S26/40_mutect2_rnd1_pipeline/config/pipeline.conf"

#' pair_table="$PROJECT_ROOT/40_mutect2_rnd1_pipeline/05_tables/02_tumor_normal_pairs.tsv"

#' tail -n +2 "$pair_table" | while IFS=$'\t' read -r tumor_run_id batch pool_label tumor_sample_id tumor_bam normal_run_id normal_sample_id normal_bam
#' do
#'   echo "============================================"
#'   echo "[INFO] tumor_run_id      : $tumor_run_id"
#'   echo "[INFO] tumor_sample_id   : $tumor_sample_id"
#'   echo "[INFO] normal_run_id     : $normal_run_id"
#'   echo "[INFO] normal_sample_id  : $normal_sample_id"

#'   gatk GetPileupSummaries \
#'     -I "$tumor_bam" \
#'     -V "$GERMLINE_RESOURCE" \
#'     -L "$RND1_BED" \
#'     -O "$PROJECT_ROOT/40_mutect2_rnd1_pipeline/02_filtered/pileups/${tumor_run_id}.tumor.pileups.table"

#'   gatk GetPileupSummaries \
#'     -I "$normal_bam" \
#'     -V "$GERMLINE_RESOURCE" \
#'     -L "$RND1_BED" \
#'     -O "$PROJECT_ROOT/40_mutect2_rnd1_pipeline/02_filtered/pileups/${tumor_run_id}.normal.pileups.table"

#'   echo "[INFO] finished pileups for $tumor_run_id"
#' done
#' ```

#' ## Japan: filtering
#' Source file: `05_filter_mutect_calls.sh`
#'
#' ```bash
#' #!/usr/bin/env bash
#' set -euo pipefail

#' source "$HOME/S26/40_mutect2_rnd1_pipeline/config/pipeline.conf"

#' sample_sheet="$PROJECT_ROOT/40_mutect2_rnd1_pipeline/05_tables/02_tumor_only_sample_sheet.tsv"
#' orientation_model="$PROJECT_ROOT/40_mutect2_rnd1_pipeline/02_filtered/orientation/read-orientation-model.tar.gz"
#' outdir="$PROJECT_ROOT/40_mutect2_rnd1_pipeline/02_filtered/final_vcfs"

#' mkdir -p "$outdir" "$LOG_DIR"

#' if [[ ! -f "$sample_sheet" ]]; then
#'   echo "[ERROR] Missing tumor-only sample sheet: $sample_sheet"
#'   exit 1
#' fi

#' if [[ ! -f "$orientation_model" ]]; then
#'   echo "[ERROR] Missing orientation model: $orientation_model"
#'   exit 1
#' fi

#' tail -n +2 "$sample_sheet" | while IFS=$'\t' read -r run_id batch pool_label tissue_class sample_id bam bam_exists
#' do
#'   echo "=================================================="
#'   echo "[INFO] run_id      : $run_id"
#'   echo "[INFO] sample_id   : $sample_id"
#'   echo "[INFO] pool_label  : $pool_label"
#'   echo "[INFO] tissue      : $tissue_class"

#'   unfiltered_vcf="$PROJECT_ROOT/40_mutect2_rnd1_pipeline/01_calling/${run_id}.unfiltered.vcf.gz"
#'   contamination_table="$PROJECT_ROOT/40_mutect2_rnd1_pipeline/02_filtered/contamination/${run_id}.contamination.table"
#'   segments_table="$PROJECT_ROOT/40_mutect2_rnd1_pipeline/02_filtered/contamination/${run_id}.segments.table"
#'   filtered_vcf="$outdir/${run_id}.filtered.vcf.gz"

#'   [[ -f "$unfiltered_vcf" ]] || { echo "[ERROR] Missing $unfiltered_vcf"; exit 1; }
#'   [[ -f "$contamination_table" ]] || { echo "[ERROR] Missing $contamination_table"; exit 1; }
#'   [[ -f "$segments_table" ]] || { echo "[ERROR] Missing $segments_table"; exit 1; }

#'   gatk FilterMutectCalls \
#'     -R "$REF" \
#'     -V "$unfiltered_vcf" \
#'     --contamination-table "$contamination_table" \
#'     --tumor-segmentation "$segments_table" \
#'     --ob-priors "$orientation_model" \
#'     -O "$filtered_vcf"

#'   tabix -f -p vcf "$filtered_vcf"

#'   echo "[INFO] finished filtering $run_id"
#'   ls -lh "$filtered_vcf" "${filtered_vcf}.tbi"
#' done
#' ```

#' # Part D: tables of the research
#'
#' Each table as it is printed in the research, and under it the table in `project/` that its
#' numbers come from. Tables 1, 2, 3 and 5 report published work, the cohorts and the pipeline,
#' so they have no computed source.

#+ tables-helper
PRJ <- "project/"
stored <- function(nums) rbindlist(lapply(nums, function(n)
  fread(sprintf("tables/Table_%02d/Table_%02d.tsv", n, n), sep = "\t", header = TRUE,
        colClasses = "character", na.strings = NULL)), fill = TRUE)
src <- function(path, sheet = NULL) {
  p <- paste0(PRJ, path)
  if (!file.exists(p)) return(NULL)
  if (!is.null(sheet)) as.data.table(readxl::read_excel(p, sheet = sheet, skip = 1))
  else if (grepl("[.]csv$", p)) fread(p, sep = ",") else fread(p, sep = "\t")
}
report_table <- function(n, title, nums = NULL, source = NULL, sheet = NULL) {
  cat("\n**Table ", n, "** - ", title, "\n\n", sep = "")
  if (!is.null(nums)) print(kable(stored(nums), row.names = FALSE))
  if (!is.null(source)) {
    e <- src(source, sheet)
    if (is.null(e)) { cat("\nsource not in project/: ", source, "\n", sep = ""); return(invisible(NULL)) }
    cat("\n*Source in `project/`:* `", source, "` - ", format(nrow(e), big.mark = ","),
        " rows, ", ncol(e), " columns\n\n", sep = "")
    print(kable(utils::head(as.data.frame(e), 30), row.names = FALSE, digits = 4))
  }
  invisible(NULL)
}
MT   <- "Phases of Analysis/phase10 - Revision and Reconciliation/master_tables/"
P11T <- "Phases of Analysis/phase11 - Structural Pharmacology/tables/"
P13T <- "Phases of Analysis/phase13 - F2E rebuild/tables/"
SUP  <- "Phases of Analysis/phase27 - Thesis figures and tables/outputs/Supplementary_Tables.xlsx"

#' ## Table 1. Previous studies of batch effects, tumor-only calling and germline susceptibility
#+ table-01, results='asis'
report_table("1", "Previous studies of batch effects, tumor-only calling and germline susceptibility", nums = c(1, 2, 3))

#' ## Table 2. Previous studies that the four datasets were obtained from
#+ table-02, results='asis'
report_table("2", "Previous studies that the four datasets were obtained from", nums = 4)

#' ## Table 3. Cohorts and assays
#+ table-03, results='asis'
report_table("3", "Cohorts and assays", nums = 5)

#' ## Table 4. Characteristics of the cohorts analysed in this study
#+ table-04, results='asis'
report_table("4", "Characteristics of the cohorts analysed in this study", nums = 6, source = paste0(MT, "sample_manifest_master.tsv"))

#' ## Table 5. Processing pipeline of each cohort
#+ table-05, results='asis'
report_table("5", "Processing pipeline of each cohort", nums = 8)

#' ## Table 6. Effect of read-support filtering
#+ table-06, results='asis'
report_table("6", "Effect of read-support filtering", nums = 17, source = paste0(MT, "Fig30_callset_funnel_repaired.tsv"))

#' ## Table 7. Gene-based tests of positive selection (dNdScv)
#+ table-07, results='asis'
report_table("7", "Gene-based tests of positive selection (dNdScv) and mutation frequency of each gene in all cohorts", nums = 19, source = paste0(MT, "P2E_dNdScv_gene_selection.tsv"))

#' ## Table 8. Genes shared between cohorts
#+ table-08, results='asis'
report_table("8", "Genes shared between cohorts", nums = 23, source = paste0(P13T, "Comparative_UpSet_genes_F2E_membership.tsv"))

#' ## Table 9. Clinical and sequencing characteristics by response group
#+ table-09, results='asis'
report_table("9", "Clinical and sequencing characteristics of the 43 South Korean tumor-normal pairs by response group", nums = 24, source = paste0(MT, "Fig30_per_patient_callsets.tsv"))

#' ## Table 10. Actionable alterations and matched drugs (F2E, 43 pairs)
#+ table-10, results='asis'
report_table("10", "Actionable alterations and matched drugs (F2E, 43 pairs)", nums = 26, source = paste0(P11T, "therapeutic_landscape_summary.tsv"))

#' ## Table 11. Predicted binding scores and ligand efficiencies of 29 compounds across seven drug pockets
#' Rebuilt from the docking table: one row per compound, one column per pocket, each cell the best
#' score in kcal/mol with the ligand efficiency in brackets.
#+ table-11, results='asis'
d <- src(paste0(P11T, "docking_scores_all.tsv"))
POCKETS <- c(PI3Ka_E542K = "PI3Ka E542K (8GUA)", PI3Ka_H1047R = "PI3Ka H1047R (8GUB)",
             AKT1_WT = "AKT1 kinase (4GV1)", ERa_WT_antag = "ERa WT antagonist",
             ERa_Y537S_antag = "ERa Y537S antagonist", ERa_Y537S_agon = "ERa Y537S agonist",
             ERa_SERD = "ERa SERD-bound")
BLOCK <- c(PI3K = "A  Phosphoinositide 3-kinase inhibitors", AKT = "B  AKT inhibitors",
           ER = "C  Antihormones and selective estrogen receptor degraders",
           control = "D  Control compounds")
d[, lab := sprintf("-%.1f (%.2f)", abs(best), LE)]
rows <- list()
for (cl in names(BLOCK)) {
  rows[[length(rows) + 1]] <- c(BLOCK[[cl]], rep("", length(POCKETS) + 2))
  sub <- d[cls == cl]
  for (g in sort(unique(sub$drug))) {
    v <- vapply(names(POCKETS), function(t) { x <- sub[drug == g & target == t, lab]
      if (length(x)) x[1] else "-" }, character(1))
    rows[[length(rows) + 1]] <- c(paste0(toupper(substring(g, 1, 1)), substring(g, 2)),
                                  cl, as.character(sub[drug == g, heavy][1]), v)
  }
}
t11 <- as.data.table(do.call(rbind, rows))
setnames(t11, c("Compound", "Class", "HA", unname(POCKETS)))
cat("\n**Table 11** - Predicted binding scores and ligand efficiencies of 29 compounds across seven drug pockets  \n",
    "*Built from* `", P11T, "docking_scores_all.tsv` - ", uniqueN(d$drug), " compounds, ",
    uniqueN(d$target), " pockets, ", nrow(d), " docked pairs\n\n", sep = "")
print(kable(t11, row.names = FALSE))

#' ## Supplementary Table S1. Association by variant class and driver gene
#+ table-s1, results='asis'
report_table("S1", "Association results by variant class (mask) and driver gene for treatment response", nums = 25, source = paste0(MT, "P2E_response.tsv"))

#' ## Supplementary Table S2. Comprehensive summary of cases and controls
#+ table-s2, results='asis'
report_table("S2", "Comprehensive summary of cases and controls, receptor subtype, stage, pathways and genes", source = SUP, sheet = "S42")

#' ## Supplementary Table S3. Pathway and gene alterations by receptor subtype
#+ table-s3, results='asis'
report_table("S3", "Pathway and gene alterations by receptor subtype in every cohort", source = SUP, sheet = "S43")

#' # Session
#+ session
sessionInfo()

