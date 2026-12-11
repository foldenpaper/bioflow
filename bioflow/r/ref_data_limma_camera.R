# Reference data for bioflow verify-official: the example of limma's ?camera help page (Wu & Smyth 2012):
# 1000 genes x 6 samples of N(0,1), groups 0,0,0,1,1,1; genes 1-20 (set1) raised by 1 in group 1, genes 21-40
# (set2) not DE. The help page draws without a seed; set.seed(2012) is added so the data are fixed.
main <- function(inp, params) {
  set.seed(2012)
  y <- matrix(rnorm(1000 * 6), 1000, 6)
  design <- cbind(Intercept = 1, Group = c(0, 0, 0, 1, 1, 1))
  index1 <- 1:20
  y[index1, 4:6] <- y[index1, 4:6] + 1
  index2 <- 21:40
  rownames(y) <- paste0("g", seq_len(nrow(y)))
  colnames(y) <- paste0("s", 1:6)
  list(tables = list(values = as.data.frame(t(y)),
                     samples = data.frame(row.names = colnames(y), condition = ifelse(design[, 2] == 1, "B", "A")),
                     sets = data.frame(set = rep(c("set1", "set2"), each = 20), gene = rownames(y)[c(index1, index2)])),
       packages = "limma")
}
