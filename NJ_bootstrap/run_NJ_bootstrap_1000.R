library(ape)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2 || length(args) > 3) {
  stop('Usage: Rscript run_NJ_bootstrap_1000.R MATRIX_DIR OUTGROUP_ID [METADATA_TSV]')
}
indir <- args[1]
outgroup <- args[2]
ids <- readLines(file.path(indir, 'sample_ids.txt'))
stopifnot(length(ids) >= 3, !anyDuplicated(ids), outgroup %in% ids)
read_nj <- function(file) {
  d <- as.matrix(read.table(file))
  stopifnot(nrow(d) == length(ids), ncol(d) == length(ids), all(is.finite(d)))
  rownames(d) <- colnames(d) <- ids
  nj(as.dist(d))
}
tree <- read_nj(file.path(indir, 'original.mdist'))
trees <- lapply(1:1000, function(i) {
  read_nj(file.path(indir, sprintf('rep%03d.mdist', i)))
})
tree <- root(tree, outgroup = outgroup, resolve.root = TRUE)
trees <- lapply(trees, function(x) root(x, outgroup = outgroup, resolve.root = TRUE))
support <- prop.clades(tree, trees) / length(trees) * 100
# Hide undefined support and the trivial root label without changing support.
lab <- ifelse(is.na(support), '', as.character(round(support, 1)))
lab[1] <- ''
tree$node.label <- lab
write.tree(tree, file = file.path(indir, 'WGS_NJ_bootstrap1000.nwk'))
tipcols <- rep('black', length(ids))
if (length(args) == 3) {
  meta <- read.delim(args[3], colClasses = 'character')
  stopifnot(all(c('sample_id','population') %in% names(meta)), !anyDuplicated(meta$sample_id))
  pops <- setNames(meta$population, meta$sample_id)
  cols <- c(Inawashiro='#E64B35', Kitakata='#EFC000', Tajima='#00A087', Hakusan='#4DBBD5', Kashira='#3C5488', AgaRiv='#7E6148', Akkeshi_PO='#DC0000')
  tipcols <- unname(cols[pops[tree$tip.label]])
  stopifnot(!anyNA(tipcols))
}
pdf(file.path(indir, 'WGS_NJ_bootstrap1000.pdf'), width=12, height=13)
plot(tree, type='phylogram', tip.color=tipcols, cex=0.6)
plot_labels <- ifelse(!is.na(support) & support >= 50, as.character(round(support)), '')
plot_labels[1] <- ''
nodelabels(text=plot_labels, frame='none', cex=0.55, col='blue')
add.scale.bar()
dev.off()
cat('Bootstrap completed\n')
