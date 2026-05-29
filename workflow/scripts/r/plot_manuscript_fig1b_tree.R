library(here)
library(ape)
library(ggtree)
library(ggplot2)
library(stringr)

source(here("workflow", "scripts", "r", "plot_helpers.R"))

file_out = smk_path("output", "pdf", here("results", "figures", "main", "manuscript_Fig1_B_euk_tree.pdf"))
tree_file = smk_path("input", "tree", here("data", "processed", "metaanalysis", "euk_tree_sanitized.nwk"))
dir.create(dirname(file_out), recursive = TRUE, showWarnings = FALSE)

tree = read.tree(tree_file) %>% ladderize()
tree = drop.tip(tree, tree$tip.label[grepl("^mrcaott", tree$tip.label)])
if("Myxococcus xanthus" %in% tree$tip.label){
  tree = root(tree, outgroup = "Myxococcus xanthus", resolve.root = TRUE)
}
tree$tip.label = str_replace_all(tree$tip.label, "_", " ")

p = ggtree(tree, size = 0.3) +
  geom_tiplab(align = TRUE, linetype = "dotted", linesize = 0.2, size = 2.1, offset = 0.04) +
  theme_tree2() +
  theme(
    plot.margin = margin(4, 16, 4, 4)
  )

ggsave(file_out, p, width = 170, height = 135, units = "mm")
