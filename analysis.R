# Compare assay combinations using training-only standardisation.
dir.create("data", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)
path <- "data/breast.TCGA.rda"
if (!file.exists(path)) {
  download.file("https://raw.githubusercontent.com/mixOmicsTeam/mixOmics/master/data/breast.TCGA.rda",
                path, mode = "wb")
}
stopifnot(unname(tools::md5sum(path)) == "3910a4e4c17072f14c563716a2d22e12")
load(path)
train <- breast.TCGA$data.train
test <- breast.TCGA$data.test

verify <- function(d) {
  ids <- rownames(d$mrna)
  stopifnot(!anyDuplicated(ids), length(ids) == length(d$subtype), !anyNA(d$subtype))
  for (block in setdiff(names(d), "subtype")) {
    x <- d[[block]]
    stopifnot(identical(rownames(x), ids), all(is.finite(x)), !anyDuplicated(colnames(x)))
  }
}
verify(train)
verify(test)
stopifnot(length(intersect(rownames(train$mrna), rownames(test$mrna))) == 0)
classes <- levels(train$subtype)

# Each block contributes its mean squared distance, regardless of feature count.
distances <- function(x, y, new) {
  stopifnot(identical(colnames(x), colnames(new)), length(y) == nrow(x))
  spread <- apply(x, 2, sd)
  ok <- spread > 0
  z <- scale(x[, ok, drop = FALSE])
  v <- scale(new[, ok, drop = FALSE], center = attr(z, "scaled:center"),
             scale = attr(z, "scaled:scale"))
  sapply(levels(y), function(k) {
    centre <- colMeans(z[y == k, , drop = FALSE])
    rowMeans(sweep(v, 2, centre)^2)
  })
}

evaluate <- function(d, truth, model, split) {
  predicted <- factor(classes[max.col(-d, ties.method = "first")], levels = classes)
  tab <- table(actual = truth, predicted = predicted)
  recall <- diag(tab) / rowSums(tab)
  list(metrics = data.frame(split, model, accuracy = sum(diag(tab))/sum(tab),
                            balanced = mean(recall), Basal = recall[1], Her2 = recall[2], LumA = recall[3]),
       confusion = data.frame(split, model, as.data.frame(tab)))
}

# Use identical stratified folds for every training comparison.
set.seed(43)
fold <- integer(length(train$subtype))
for (k in classes) {
  idx <- which(train$subtype == k)
  fold[idx] <- sample(rep(1:5, length.out = length(idx)))
}
cv <- function(block) {
  x <- train[[block]]
  out <- matrix(NA_real_, nrow(x), length(classes))
  for (i in 1:5) {
    valid <- fold == i
    out[valid, ] <- distances(x[!valid, ], train$subtype[!valid], x[valid, ])
  }
  out
}
blocks <- c("mrna", "mirna", "protein")
scores <- setNames(lapply(blocks, cv), blocks)
scores$paired_RNA <- (scores$mrna + scores$mirna)/2
scores$all_three <- (2 * scores$paired_RNA + scores$protein)/3
results <- lapply(names(scores), function(m) evaluate(scores[[m]], train$subtype, m, "five_fold"))
held <- list()
for (m in c("mrna", "mirna")) {
  held[[m]] <- distances(train[[m]], train$subtype, test[[m]])
}
held$paired_RNA <- (held$mrna + held$mirna)/2
results <- c(results, lapply(names(held), function(m) evaluate(held[[m]], test$subtype, m, "holdout")))
export <- function(x, file) write.csv(x, paste0("results/", file, ".csv"), row.names = FALSE)
metrics <- do.call(rbind, lapply(results, "[[", "metrics"))
confusions <- do.call(rbind, lapply(results, "[[", "confusion"))
export(metrics, "metrics")
export(confusions, "confusion")
print(metrics)

# Cross-assay correlations can reflect differing subtype means.
# Remove subtype means from each ranked feature before recomputing correlations.
ranks <- function(x) apply(x, 2, rank)
design <- model.matrix(~ subtype, train)
x <- ranks(train$mrna)
y <- ranks(train$protein)
raw <- cor(x, y)
adjusted <- cor(qr.resid(qr(design), x), qr.resid(qr(design), y))
pairs <- expand.grid(transcript = rownames(raw), protein = colnames(raw))
pairs$rho <- as.vector(raw)
pairs$partial <- as.vector(adjusted)
stopifnot(nrow(pairs) == 28400, all(is.finite(pairs$partial)))
export(head(pairs[order(-abs(pairs$rho)), ], 25), "strongest_pooled")
export(head(pairs[order(-abs(pairs$partial)), ], 25), "strongest_adjusted")
print(head(pairs[order(-abs(pairs$rho)), ], 3))

# Validate a simple known geometry, assay order and confusion totals.
toy <- cbind(a = c(0, 1, 9, 10), b = 1)
toy_y <- factor(c("A", "A", "B", "B"))
stopifnot(all(max.col(-distances(toy, toy_y, toy)) == c(1, 1, 2, 2)))
stopifnot(inherits(try(distances(toy, toy_y, toy[, 2:1]), silent = TRUE), "try-error"))
stopifnot(all(vapply(results, function(r) sum(r$confusion$Freq), numeric(1)) == c(rep(150, 5), rep(70, 3))))
stopifnot(all(metrics$balanced >= 0 & metrics$balanced <= 1))

# A common 0–100 scale makes the small difference between RNA models visible.
labels <- c("mRNA", "microRNA", "Protein", "Both RNA assays", "All three assays",
            "mRNA", "microRNA", "Both RNA assays")
svg <- c('<svg xmlns="http://www.w3.org/2000/svg" width="800" height="450" viewBox="0 0 800 450">',
         '<rect width="800" height="450" fill="white"/>',
         '<g font-family="sans-serif" fill="#17354d">',
         '<text x="22" y="36" font-size="23" font-weight="bold">Breast tumour subtype classification</text>',
         '<text x="22" y="64" font-size="15">Balanced accuracy across Basal, Her2 and LumA</text>',
         '<text x="22" y="99" font-weight="bold">Five-fold cross-validation · 150 samples</text>',
         '<text x="22" y="310" font-weight="bold">Held-out comparison · 70 samples</text>')
for (i in seq_len(nrow(metrics))) {
  y <- 133 + (i-1) * 34 + ifelse(i>5, 42, 0)
  col <- ifelse(i>5, "#00796b", "#31597d")
  svg <- c(svg, sprintf('<text x="22" y="%d">%s</text>', y, labels[i]),
           sprintf('<rect x="185" y="%d" width="510" height="16" fill="#eaf0f4"/>', y-14),
           sprintf('<rect x="185" y="%d" width="%.1f" height="16" fill="%s"/>', y-14, 510*metrics$balanced[i], col),
           sprintf('<text x="712" y="%d">%.1f%%</text>', y, 100*metrics$balanced[i]))
}
writeLines(c(svg, '</g></svg>'), "results/comparison.svg")
