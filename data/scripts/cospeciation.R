# В RStudio нажмите Source.
# install.packages(c("ape", "paco", "phytools"))
args <- if (sys.nframe() == 0L) commandArgs(trailingOnly = TRUE) else character()
base <- path.expand("~/Desktop/lab/Astroviridae_database/data")
tree_dir <- if (length(args)) args[1] else file.path(base, "host_analysis/CYTB_results")
region <- "1B"
pair_file <- if (length(args)) args[2] else file.path(
  base, "snakemake/constants", paste0("host_virus_short.csv")
)
out <- if (length(args)) args[3] else file.path(base, "host_analysis", paste0(region, "_97"))
nperm <- 999L

host <- ape::read.tree(file.path(tree_dir, "CYTB_fasttree_LG_outgroup.nwk"))
virus <- ape::read.tree(file.path(tree_dir, paste0("Aves_", region, "_removed_97_cytb_hosts_aa_fasttree_LG.nwk")))
sep <- if (tolower(tools::file_ext(pair_file)) == "tsv") "\t" else ","
pairs <- read.table(pair_file, header = TRUE, sep = sep, quote = "\"",
                    comment.char = "", colClasses = "character", fileEncoding = "UTF-8-BOM")
pairs <- unique(data.frame(host = trimws(pairs$host), virus = trimws(pairs$virus)))

# Патристические расстояния и матрица наблюдаемых связей.
H_full <- ape::cophenetic.phylo(host)
V_full <- ape::cophenetic.phylo(virus)
missing <- c(setdiff(pairs$host, rownames(H_full)), setdiff(pairs$virus, rownames(V_full)))
if (length(missing)) stop("Метки из таблицы отсутствуют в деревьях: ", paste(missing, collapse = ", "))

hosts <- intersect(rownames(H_full), pairs$host)
viruses <- intersect(rownames(V_full), pairs$virus)
H <- H_full[hosts, hosts, drop = FALSE]
V <- V_full[viruses, viruses, drop = FALSE]
HP <- matrix(0L, length(hosts), length(viruses), dimnames = list(hosts, viruses))
HP[cbind(match(pairs$host, hosts), match(pairs$virus, viruses))] <- 1L
stopifnot(identical(dimnames(H), rep(list(rownames(HP)), 2)),
          identical(dimnames(V), rep(list(colnames(HP)), 2)))

dir.create(out, recursive = TRUE, showWarnings = FALSE)
matrices <- list(host_dist_full = H_full, virus_dist_full = V_full,
                 host_dist_analysis = H, virus_dist_analysis = V, host_virus_links = HP)
for (name in names(matrices)) {
  write.table(matrices[[name]], file.path(out, paste0(name, ".tsv")), sep = "\t", col.names = NA)
}

# Дерево хозяев слева, дерево вирусов справа.
figure <- phytools::cophylo(ape::keep.tip(host, hosts), ape::keep.tip(virus, viruses),
                           assoc = as.matrix(pairs), rotate.multi = TRUE)
grDevices::pdf(file.path(out, "cophylo.pdf"), width = 30,
               height = max(8, 0.14 * max(length(hosts), length(viruses))))
tryCatch({
  plot(figure, link.type = "straight", link.lty = 1,
       link.lwd = 0.7, link.col = "blue", fsize = c(0.7, 0.55), ylim = c(0, 1.06))
  text(x = c(-0.25, 0.25), y = 1.04,
       labels = c("host_cytb", "orf1b_97"),
       font = 2)
  
  for (i in 1:2) {
    tree <- figure$trees[[i]]
    support <- as.numeric(tree$node.label)
    nodes <- ape::Ntip(tree) + which(support > 0.95)
    
    if (length(nodes)) {
      phytools::nodelabels.cophylo(
        node = nodes,
        which = c("left", "right")[i],
        pch = 21,
        bg = "pink",
        col = "deeppink3",
        cex = 0.8
      )
    }
  }
}, finally = grDevices::dev.off())

# Глобальные тесты с одинаковым числом перестановок.
pf <- ape::parafit(H, V, HP, nperm = nperm, seed = 42L,
                   correction = "lingoes", silent = TRUE)
D <- paco::prepare_paco_data(H, V, HP)
D <- paco::add_pcoord(D, correction = "lingoes")
fit <- paco::PACo(D, nperm = nperm, seed = 42L, method = "c0",
                  symmetric = TRUE, shuffled = TRUE)
fit$gof
paco_p <- (1 + sum(fit$shuffled <= fit$gof$ss)) / (nperm + 1)

results <- data.frame(test = c("ParaFit", "PACo"), statistic = c("ParaFitGlobal", "m2"),
                      value = c(pf$ParaFitGlobal, fit$gof$ss),
                      p_value = c(pf$p.global, paco_p), permutations = nperm)
write.table(results, file.path(out, "global_tests.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
print(results, row.names = FALSE)

