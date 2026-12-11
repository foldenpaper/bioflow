# Reference for bioflow verify-official: the decoupleR vignette call (TF activity from bulk, "tf_bk"):
# run_ulm(mat = deg, net = net, .source = "source", .target = "target", .mor = "mor", minsize = 5), with the
# same network the card used (CollecTRI or PROGENy from bioflow's resource cache; mor = its weight column).
main <- function(inp, params) {
  suppressPackageStartupMessages(library(decoupleR))
  deg <- as.matrix(data.frame(row.names = as.character(inp$de$gene), t = as.numeric(inp$de$stat)))
  net <- data.frame(source = as.character(inp$net$source), target = as.character(inp$net$target),
                    mor = as.numeric(inp$net$weight))
  acts <- as.data.frame(run_ulm(mat = deg, net = net, .source = "source", .target = "target", .mor = "mor",
                                minsize = params$minsize))
  rownames(acts) <- acts$source
  list(tables = list(res = acts), packages = "decoupleR")
}
