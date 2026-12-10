#!/usr/bin/env Rscript
# How the loci of tasks 09_susie and 10_coloc were simulated, as one self-contained script
# (base R and data.table).  Use it to make further loci in the layout of data/finemap/<set>
# with their truth, for example to check a Track B idea on more data than `dev` has.
#
# For each locus (a window of consecutive variants of a PLINK fileset):
#   * the genotypes X of the panel (n individuals x p variants) define the LD matrix R;
#   * each of T traits gets 0-5 causal variants, drawn partly from a pool of candidates
#     shared between the traits of the locus (so that some trait pairs share a causal
#     variant and others have distinct ones);
#   * GWAS z-scores for a study of N individuals whose LD is exactly R:
#         z = sqrt(N) R b + Xs' e / sqrt(n),   e ~ N(0, I_n),   Xs = standardised X
#     (so Cov(z) = R), the non-centrality N b_j^2 of each causal variant drawn
#     log-uniformly in --ncp (default 25-400: |z| of 5 to 20 for a causal variant alone)
#     and N log-uniformly in --N.
#
# usage:
#   Rscript simulate_loci.R --bfile PREFIX --set-dir DIR --truth-dir DIR[,DIR2] --prefix NAME
#        [--n-loci 6] [--p 1000,2000,5000] [--traits 8] [--seed 1] [--group insample]
#        [--panel all|half] [--n-synth 0] [--keep-traits 0] [--append 0]
#        [--ncp 25,400] [--N 50000,500000] [--maf 0.01] [--max-causal 5] [--p-shared 0.5] [--seg-len 300]
#
#   --bfile      PLINK fileset to cut windows from.  If PREFIX.frq exists (plink --freq),
#                only variants with MAF >= --maf are used; otherwise all variants.
#   --set-dir    receives <locus>/geno.{bed,bim,fam}, <locus>/zscores.tsv.gz,
#                <locus>/traits.tsv and loci.tsv           (the layout of data/finemap/<set>)
#   --truth-dir  receives loci.tsv, causal.tsv, ldclass.tsv.gz, pairs.tsv
#                                                          (the layout of truth/<set>)
#   --prefix     loci are named <prefix>_001, <prefix>_002, ...
#   --panel half the genotypes written are a random half of the individuals, while the
#                z-scores come from the LD of all of them (a mismatched reference panel)
#   --n-synth N  replace the panel by N mosaic individuals (segments of geometric length,
#                mean --seg-len variants, copied from random panel individuals)
#   --keep-traits K   write only the first K traits (0: all)
#   --append 1   add the loci to loci.tsv and the truth files already in the directories
#
# To score against the new loci, call them a set of their own, e.g. `mysim`:
#   --set-dir $DATA/finemap/mysim --truth-dir tasks/09_susie/truth/mysim,tasks/10_coloc/truth/mysim
# Track B of score.py then needs nothing else; Track A needs the published program's outputs
# for the set (reference.sh mysim OUTDIR).
#
# The shipped loci were made by this procedure (R 4.5.1) from the 1000 Genomes Phase 3
# European panel distributed with LDSC (1000G.EUR.QC.<chr>, 489 individuals, with its .frq
# files), with the default parameters; the many-trait loci with --traits 200 or 400.  For
# example, six more loci like those of `dev`, from a chromosome of the panel that is in
# data/ldsc with its genotypes:
#   Rscript simulate_loci.R --bfile $DATA/ldsc/1000G.EUR.QC.22 --seed 1 --prefix my22 \
#       --set-dir $DATA/finemap/mysim --truth-dir tasks/09_susie/truth/mysim,tasks/10_coloc/truth/mysim
# The seed is shifted by a constant (SEED_SHIFT below), so the loci made here are new ones:
# they do not repeat the shipped loci.  Random numbers are also drawn for an individual-level
# phenotype that these tasks do not use; the draws are kept so that the procedure is unchanged.
suppressMessages(library(data.table))
args <- commandArgs(TRUE)
opt <- list(bfile = NULL, `set-dir` = NULL, `truth-dir` = NULL, prefix = "sim", group = "insample",
            `n-loci` = "6", p = "1000,2000,5000", traits = "8", seed = "1", panel = "all",
            `keep-traits` = "0", append = "0",
            ncp = "25,400", h2 = "0.05,0.5", N = "50000,500000", maf = "0.01",
            `max-causal` = "5", `p-shared` = "0.5", `n-synth` = "0", `seg-len` = "300")
i <- 1
while (i <= length(args)) { opt[[sub("^--", "", args[i])]] <- args[i + 1]; i <- i + 2 }
if (is.null(opt$bfile) || is.null(opt$`set-dir`) || is.null(opt$`truth-dir`))
  stop("usage: simulate_loci.R --bfile PREFIX --set-dir DIR --truth-dir DIR [options]; see the head of the script")
num <- function(s) as.numeric(strsplit(s, ",")[[1]])

# ---- genotype files -----------------------------------------------------------------------
# selected variants of a PLINK .bed -> n x k matrix of copies of A1 (missing calls: column mean)
read_region <- function(bfile, bim, fam, idx) {
  n <- nrow(fam); bps <- (n + 3) %/% 4; lo <- min(idx); hi <- max(idx)
  con <- file(paste0(bfile, ".bed"), "rb"); on.exit(close(con))
  stopifnot(identical(readBin(con, "raw", 3), as.raw(c(0x6c, 0x1b, 0x01))))
  seek(con, 3 + (lo - 1) * bps)
  b <- matrix(as.integer(readBin(con, "raw", bps * (hi - lo + 1))), bps)[, idx - lo + 1, drop = FALSE]
  lut <- c(2, NA, 1, 0)                                   # bits 00 -> 2, 01 -> missing, 10 -> 1, 11 -> 0
  X <- matrix(0, 4 * bps, length(idx))
  for (k in 0:3) X[seq(k + 1, 4 * bps, by = 4), ] <- lut[(b %/% 4L^k) %% 4L + 1L]
  X <- X[seq_len(n), , drop = FALSE]
  if (anyNA(X)) { mu <- colMeans(X, na.rm = TRUE); w <- which(is.na(X), arr.ind = TRUE); X[w] <- mu[w[, 2]] }
  dimnames(X) <- list(fam[[2]], bim$snp[idx])
  list(X = X, bim = bim[idx, ])
}
write_bed <- function(X, prefix, bim, ids) {
  n <- nrow(X); p <- ncol(X)
  code <- matrix(c(3L, 2L, 0L)[X + 1L], n, p)             # copies of A1: 0 -> 11, 1 -> 10, 2 -> 00
  if (n %% 4) code <- rbind(code, matrix(0L, 4 - n %% 4, p))
  r <- seq(1, nrow(code), by = 4)
  b <- code[r, , drop = FALSE] + 4L * code[r + 1, , drop = FALSE] + 16L * code[r + 2, , drop = FALSE] + 64L * code[r + 3, , drop = FALSE]
  con <- file(paste0(prefix, ".bed"), "wb"); writeBin(as.raw(c(0x6c, 0x1b, 0x01)), con); writeBin(as.raw(b), con); close(con)
  fwrite(bim[, c("chr", "snp", "cm", "bp", "a1", "a2")], paste0(prefix, ".bim"), sep = "\t", col.names = FALSE)
  fwrite(data.table(ids, ids, 0, 0, 0, -9), paste0(prefix, ".fam"), sep = " ", col.names = FALSE)
}
# groups of variants with identical genotype vectors up to swapping the alleles (integer
# projections of the canonical orientation; the random stream of the simulation is left untouched)
ldclass <- function(X) {
  old <- get(".Random.seed", envir = globalenv()); on.exit(assign(".Random.seed", old, envir = globalenv()))
  first <- apply(X != 1, 2, function(v) which(v)[1])
  flip <- X[cbind(first, seq_len(ncol(X)))] == 2
  Xc <- X; Xc[, flip] <- 2 - Xc[, flip]
  set.seed(1); r <- matrix(sample.int(1e6, nrow(X) * 2, TRUE), ncol = 2)
  k <- crossprod(Xc, r); key <- paste(k[, 1], k[, 2])
  match(key, unique(key))
}

# ---- simulation ---------------------------------------------------------------------------
SEED_SHIFT <- 1000003L
set.seed(as.integer(opt$seed) + SEED_SHIFT)
bim <- read.table(paste0(opt$bfile, ".bim"), col.names = c("chr", "snp", "cm", "bp", "a1", "a2"),
                  stringsAsFactors = FALSE, comment.char = "")
fam <- read.table(paste0(opt$bfile, ".fam"), header = FALSE, stringsAsFactors = FALSE, comment.char = "")
frq <- if (file.exists(paste0(opt$bfile, ".frq"))) read.table(paste0(opt$bfile, ".frq"), header = TRUE) else NULL
common <- if (!is.null(frq)) which(frq$MAF >= as.numeric(opt$maf)) else seq_len(nrow(bim))
ps <- num(opt$p)
nl <- as.integer(opt$`n-loci`)
T <- as.integer(opt$traits)
ncp <- num(opt$ncp); h2r <- num(opt$h2); Nr <- num(opt$N)
keep_traits <- as.integer(opt$`keep-traits`)
loci <- list(); causal_rows <- list(); pair_rows <- list(); class_rows <- list()
for (k in seq_len(nl)) {
  p <- ps[(k - 1) %% length(ps) + 1]
  if (length(common) <= p) stop("the fileset has too few variants for a window of ", p)
  s <- sample(length(common) - p, 1)
  idx <- common[s:(s + p - 1)]
  d <- read_region(opt$bfile, bim, fam, idx)
  X <- d$X
  if (as.integer(opt$`n-synth`) > 0) {
    ns <- as.integer(opt$`n-synth`); p0 <- ncol(X); Xn <- matrix(0, ns, p0)
    for (i in seq_len(ns)) {
      pos <- 1L
      while (pos <= p0) {
        len <- 1L + rgeom(1, 1 / as.numeric(opt$`seg-len`))
        end <- min(p0, pos + len - 1L)
        Xn[i, pos:end] <- X[sample.int(nrow(X), 1), pos:end]
        pos <- end + 1L
      }
    }
    dimnames(Xn) <- list(paste0("synth", seq_len(ns)), colnames(X))
    X <- Xn
  }
  keep <- apply(X, 2, sd) > 0
  X <- X[, keep]; idx <- idx[keep]; p <- ncol(X); n <- nrow(X)
  lbim <- d$bim[keep, ]
  Xs <- scale(X) * sqrt(n / (n - 1))            # unit variance (1/n)
  R <- crossprod(Xs) / n
  half <- sort(sample(n, n %/% 2))             # the individuals of the "half" panel
  # causal configurations: a pool of candidate causal variants; each trait picks 0..max
  maxc <- as.integer(opt$`max-causal`)
  pool <- sort(sample(p, maxc))
  Z <- matrix(0, p, T); N <- numeric(T); truth <- vector("list", T)
  for (t in seq_len(T)) {
    K <- sample(0:maxc, 1, prob = c(0.1, 0.35, 0.25, 0.15, 0.1, 0.05)[seq_len(maxc + 1)])
    causal <- integer(0)
    if (K > 0) {
      shared <- pool[runif(maxc) < as.numeric(opt$`p-shared`)]
      causal <- head(unique(c(sample(shared, min(length(shared), K)), sample(p, K))), K)
    }
    N[t] <- round(exp(runif(1, log(Nr[1]), log(Nr[2]))))
    b <- numeric(p)
    if (K > 0) b[causal] <- sqrt(exp(runif(K, log(ncp[1]), log(ncp[2]))) / N[t]) * sample(c(-1, 1), K, TRUE)
    Z[, t] <- drop(R %*% (sqrt(N[t]) * b)) + drop(crossprod(Xs, rnorm(n))) / sqrt(n)
    # draws of the unused individual-level phenotype (see the head of the script)
    if (K > 0) { runif(1, h2r[1], h2r[2]); rnorm(K) }
    rnorm(n)
    truth[[t]] <- causal
  }

  # ---- write the locus --------------------------------------------------------------------
  loc <- sprintf("%s_%03d", opt$prefix, k)
  if (keep_traits > 0) { tt <- seq_len(min(keep_traits, T)); Z <- Z[, tt, drop = FALSE]; N <- N[tt]; truth <- truth[tt] }
  stopifnot(all(X == round(X)), all(X >= 0 & X <= 2))      # no missing calls in the panel
  ids <- rownames(X)
  full_class <- ldclass(X)
  rows <- if (opt$panel == "half") half else seq_len(n)
  Xp <- X[rows, , drop = FALSE]
  kp <- which(apply(Xp, 2, function(v) any(v != v[1])))     # polymorphic in the panel that is written
  snp <- as.character(lbim$snp)
  stopifnot(!anyDuplicated(snp))
  out <- file.path(opt$`set-dir`, loc); dir.create(out, recursive = TRUE, showWarnings = FALSE)
  write_bed(Xp[, kp, drop = FALSE], file.path(out, "geno"), as.data.table(lbim)[kp], ids[rows])
  traits <- paste0("trait", seq_len(ncol(Z)))
  z <- as.data.table(Z[kp, , drop = FALSE]); setnames(z, traits)
  fwrite(cbind(SNP = snp[kp], z), file.path(out, "zscores.tsv.gz"), sep = "\t")
  fwrite(data.table(trait = traits, N = sprintf("%.0f", N)), file.path(out, "traits.tsv"), sep = "\t")
  loci[[loc]] <- data.table(locus = loc, group = opt$group, chr = lbim$chr[1], bp_from = min(lbim$bp[kp]), bp_to = max(lbim$bp[kp]),
                            n_variants = length(kp), n_panel = length(rows), n_traits = length(traits))
  class_rows[[loc]] <- data.table(locus = loc, SNP = snp[kp], ldclass = ldclass(Xp[, kp, drop = FALSE]))
  for (t in seq_along(traits)) {
    cz <- truth[[t]]
    if (length(cz)) causal_rows[[paste(loc, t)]] <- data.table(locus = loc, group = opt$group, trait = traits[t], SNP = snp[cz], in_data = as.integer(cz %in% kp))
  }
  if (length(traits) > 1) {
    pr <- t(combn(length(traits), 2))
    pair_rows[[loc]] <- rbindlist(lapply(seq_len(nrow(pr)), function(i) {
      c1 <- truth[[pr[i, 1]]]; c2 <- truth[[pr[i, 2]]]
      ns <- length(intersect(full_class[c1], full_class[c2]))      # the same variant, or one with identical genotypes
      data.table(locus = loc, group = opt$group, trait1 = traits[pr[i, 1]], trait2 = traits[pr[i, 2]], n_causal1 = length(c1), n_causal2 = length(c2),
                 n_shared = ns, n_shared_same_variant = length(intersect(c1, c2)),
                 class = if (ns > 0) "shared" else if (length(c1) && length(c2)) "distinct" else if (length(c1) || length(c2)) "one" else "none")
    }))
  }
  cat(sprintf("%s: chr%s %d-%d  variants %d  panel n=%d  causal per trait: %s\n", loc, lbim$chr[1],
              min(lbim$bp[kp]), max(lbim$bp[kp]), length(kp), length(rows), paste(sapply(truth, length), collapse = " ")))
}

# ---- tables of the set and its truth --------------------------------------------------------
put <- function(x, file) {
  if (opt$append == "1" && file.exists(file)) {
    old <- as.data.table(read.delim(if (grepl("\\.gz$", file)) gzfile(file) else file, check.names = FALSE,
                                    stringsAsFactors = FALSE, colClasses = sapply(x, function(v) class(v)[1])))
    x <- rbind(old[!locus %in% x$locus], x)
  }
  fwrite(x, file, sep = "\t")
}
loci <- rbindlist(loci)
causal <- if (length(causal_rows)) rbindlist(causal_rows) else
  data.table(locus = character(), group = character(), trait = character(), SNP = character(), in_data = integer())
put(loci, file.path(opt$`set-dir`, "loci.tsv"))
for (td in strsplit(opt$`truth-dir`, ",")[[1]]) {
  dir.create(td, recursive = TRUE, showWarnings = FALSE)
  put(loci, file.path(td, "loci.tsv"))
  put(rbindlist(class_rows), file.path(td, "ldclass.tsv.gz"))
  put(causal, file.path(td, "causal.tsv"))
  if (length(pair_rows)) put(rbindlist(pair_rows), file.path(td, "pairs.tsv"))
}
