# KSEA (Casado et al. 2013; Wiredja et al. 2017) with the authors' R package KSEAapp: KSEA.Scores().
# The network is laid out as KSEAapp's KSData (its 14 columns, Source = PhosphoSitePlus) and the sites as its PX table.
main <- function(inp, params) {
  suppressPackageStartupMessages(library(KSEAapp))
  net <- inp$net
  ks <- data.frame(KINASE = net$kinase, KIN_ACC_ID = net$kinase, GENE = net$kinase, KIN_ORGANISM = "any",
                   SUBSTRATE = net$gene, SUB_GENE_ID = NA, SUB_ACC_ID = net$gene, SUB_GENE = net$gene,
                   SUB_ORGANISM = "any", SUB_MOD_RSD = net$residue, SITE_GRP_ID = NA, SITE_...7_AA = NA,
                   networkin_score = Inf, Source = "PhosphoSitePlus", stringsAsFactors = FALSE)
  px <- data.frame(Protein = inp$px$gene, Gene = inp$px$gene, Peptide = "NA", Residue.Both = inp$px$residue,
                   p = "NULL", FC = 2^as.numeric(inp$px$lfc), stringsAsFactors = FALSE)
  sc <- KSEA.Scores(ks, px, NetworKIN = FALSE, NetworKIN.cutoff = 0)
  out <- data.frame(kinase = as.character(sc$Kinase.Gene), mS = sc$mS, Enrichment = sc$Enrichment,
                    m = as.integer(sc$m), z.score = sc$z.score, p.value = sc$p.value, FDR = sc$FDR)
  rownames(out) <- out$kinase
  list(tables = list(scores = out), values = list(), packages = "KSEAapp")
}
