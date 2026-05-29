library(here)
library(tidyverse)
library(ape)
library(ggtree)
library(ggplot2)

source(here("workflow", "scripts", "r", "plot_helpers.R"))

file_out = smk_path("output", "pdf", here("results", "figures", "main", "manuscript_Fig1_A_bacteria_tree.pdf"))
tree_file = smk_path("input", "tree", here("data", "raw", "metaanalysis", "gtdb_all_families_tree_class_labeled.nwk"))
phylum_file = smk_path("input", "phylum", here("data", "raw", "metaanalysis", "gtdb_collapsed_classes_phylum_ladderized.tsv"))
annot_file = smk_path("input", "annot", here("data", "raw", "metaanalysis", "gtdb_all_classes_itol_binary.txt"))
variant = smk_value("params", "variant", "main") %>% as.character()
dir.create(dirname(file_out), recursive = TRUE, showWarnings = FALSE)

descendants_of = function(tree, node_id){
  kids = split(tree$edge[, 2], tree$edge[, 1])
  stack = node_id
  out = integer(0)
  while(length(stack) > 0){
    node = stack[[1]]
    stack = stack[-1]
    next_ids = kids[[as.character(node)]]
    if(is.null(next_ids)) next
    out = c(out, next_ids)
    stack = c(stack, next_ids)
  }
  out
}

read_class_tree = function(tree_file, phylum_file, annot_file){
  tree = read.tree(tree_file) %>% ladderize()
  class_map = read_tsv(phylum_file, show_col_types = FALSE) %>% distinct(class_label, phylum_label)
  class_annot = read_tsv(
    annot_file,
    skip = 8,
    col_names = c("class_label", "plasm", "alkyl", "agps"),
    show_col_types = FALSE
  ) %>%
    mutate(across(plasm:agps, ~ .x == 1L))

  depths = node.depth.edgelength(tree)
  n_tips = length(tree$tip.label)
  class_nodes = tibble(
    class_label = tree$node.label,
    node_id = seq_len(tree$Nnode) + n_tips
  ) %>%
    filter(class_label %in% class_map$class_label)

  rep_tips = class_nodes %>%
    rowwise() %>%
    mutate(
      tip_id = {
        desc = descendants_of(tree, node_id)
        tip_ids = desc[desc <= n_tips]
        tip_ids[which.min(depths[tip_ids] - depths[node_id])]
      }
    ) %>%
    ungroup() %>%
    distinct(class_label, tip_id, .keep_all = TRUE)

  plot_tree = keep.tip(tree, tree$tip.label[rep_tips$tip_id]) %>% ladderize()
  tip_lookup = rep_tips %>%
    mutate(original_tip = tree$tip.label[tip_id]) %>%
    select(original_tip, class_label) %>%
    deframe()
  plot_tree$tip.label = unname(tip_lookup[plot_tree$tip.label])

  tree_df = tibble(label = plot_tree$tip.label) %>%
    left_join(class_map %>% rename(label = class_label), by = "label") %>%
    left_join(class_annot %>% rename(label = class_label), by = "label") %>%
    mutate(across(plasm:agps, ~ replace_na(.x, FALSE)))

  list(tree = plot_tree, annot = tree_df)
}

build_scratch_plot = function(plot_tree, tree_df){
  phylum_levels = tree_df$phylum_label %>% unique() %>% na.omit()
  phylum_cols = setNames(scales::hue_pal(l = 55, c = 90)(length(phylum_levels)), phylum_levels)

  p = ggtree(plot_tree, size = 0.25) %<+% tree_df +
    geom_tiplab(
      aes(color = phylum_label),
      align = TRUE,
      linetype = "dotted",
      linesize = 0.2,
      size = 2,
      offset = 0.03
    ) +
    scale_color_manual(values = phylum_cols, na.value = "black") +
    theme_tree2() +
    theme(
      legend.position = "none",
      plot.margin = margin(4, 28, 4, 4)
    )

  tip_df = p$data %>%
    filter(isTip) %>%
    transmute(label, x, y) %>%
    left_join(tree_df, by = "label")
  x0 = max(tip_df$x, na.rm = TRUE) + 0.18
  box_cols = c(plasm = "#1b9e77", alkyl = "#d95f02", agps = "#7570b3")
  ann_df = imap_dfr(box_cols, function(col, nm){
    tip_df %>%
      transmute(
        x = x0 + 0.11 * (match(nm, names(box_cols)) - 1),
        y,
        fill_col = if_else(.data[[nm]], col, "white")
      )
  })

  p = p +
    geom_point(
      data = ann_df,
      aes(x = x, y = y, fill = fill_col),
      shape = 22,
      size = 1.9,
      stroke = 0.22,
      color = "black",
      inherit.aes = FALSE
    ) +
    scale_fill_identity()

  for(i in seq_along(box_cols)){
    p = p + annotate("text", x = x0 + 0.11 * (i - 1), y = max(tip_df$y) + 2.2, label = names(box_cols)[[i]], size = 2)
  }

  list(plot = p, width = 165, height = 190)
}

build_main_tree = function(plot_tree, tree_df){
  clade_specs = tribble(
    ~group_label, ~display_label, ~start_idx, ~end_idx, ~label_offset, ~y_shift,
    "Pseudomonadota", "Pseudomonadota", 1L, 4L, 0.28, -0.05,
    "Desulfobacteriota", "Desulfobacteriota", 8L, 23L, 0.24, 0.00,
    "Myxococcota", "Myxococcota", 30L, 33L, 0.26, 0.00,
    "Acidobacteriota", "Acidobacteriota", 43L, 49L, 0.44, 0.07,
    "FCB", "FCB", 50L, 63L, 0.22, 0.00,
    "Planctomycetota", "Planctomycetota", 81L, 86L, 0.22, 0.00,
    "Actinobacteriota", "Actinobacteriota", 97L, 104L, 0.22, 0.00,
    "Bacillota", "Bacillota", 125L, 148L, 0.22, 0.00,
    "Spirochaeta + Campylobacterota", "Spirochaeta +\nCampylobacterota", 173L, 181L, 0.30, 0.00
  )

  tree_depth = node.depth.edgelength(plot_tree)
  tip_order = tibble(idx = seq_along(plot_tree$tip.label), label = plot_tree$tip.label)
  collapsed_meta = vector("list", nrow(clade_specs))
  main_tree = plot_tree

  for(i in seq_len(nrow(clade_specs))){
    spec = clade_specs[i, ]
    group_labels = tip_order %>%
      filter(idx >= spec$start_idx, idx <= spec$end_idx) %>%
      pull(label)
    group_ids = match(group_labels, plot_tree$tip.label)
    mrca = getMRCA(plot_tree, group_ids)
    rep_id = group_ids[which.min(tree_depth[group_ids] - tree_depth[mrca])]
    rep_label = plot_tree$tip.label[[rep_id]]
    collapsed_meta[[i]] = tree_df %>%
      filter(label %in% group_labels) %>%
      summarize(
        label = spec$group_label,
        display_label = spec$display_label,
        label_offset = spec$label_offset,
        y_shift = spec$y_shift,
        plasm = any(plasm),
        alkyl = any(alkyl),
        agps = any(agps),
        is_group = TRUE,
        .groups = "drop"
      ) %>%
      mutate(rep_label = rep_label)
    main_tree = drop.tip(main_tree, setdiff(group_labels, rep_label))
    main_tree$tip.label[match(rep_label, main_tree$tip.label)] = spec$group_label
  }

  collapsed_df = bind_rows(collapsed_meta)
  standalone_df = tree_df %>%
    filter(!(label %in% tip_order$label[unlist(map2(clade_specs$start_idx, clade_specs$end_idx, seq))])) %>%
    transmute(
      label,
      display_label = NA_character_,
      label_offset = NA_real_,
      y_shift = NA_real_,
      plasm,
      alkyl,
      agps,
      is_group = FALSE
    )

  entity_df = bind_rows(
    collapsed_df %>% select(-rep_label),
    standalone_df
  ) %>%
    mutate(
      display_label = replace_na(display_label, ""),
      label_offset = replace_na(label_offset, 0),
      y_shift = replace_na(y_shift, 0),
      plasm = replace_na(plasm, FALSE),
      alkyl = replace_na(alkyl, FALSE),
      agps = replace_na(agps, FALSE)
    )

  list(tree = ladderize(main_tree), entity_df = entity_df)
}

build_main_plot = function(plot_tree, tree_df){
  reduced = build_main_tree(plot_tree, tree_df)
  main_tree = reduced$tree
  entity_df = reduced$entity_df %>%
    mutate(
      plasm = if_else(plasm, "plasm", ""),
      alkyl = if_else(alkyl, "alkyl", ""),
      agps = if_else(agps, "agps", "")
    ) %>%
    column_to_rownames("label")

  p = ggtree(main_tree, layout = "circular", size = 0.18, color = "grey15")
  p = gheatmap(
    p,
    entity_df[, c("plasm", "alkyl", "agps")],
    offset = 0.05,
    width = 0.11,
    colnames = FALSE,
    color = NA
  ) +
    scale_fill_manual(
      values = setNames(
        c("white", "#1b9e77", "#d95f02", "#7570b3"),
        c("", "plasm", "alkyl", "agps")
      ),
      breaks = c("plasm", "alkyl", "agps"),
      labels = c("plasmalogen", "monoalkyl", "AGPS"),
      drop = FALSE
    )

  label_df = p$data %>%
    filter(isTip) %>%
    left_join(reduced$entity_df, by = "label") %>%
    filter(display_label != "")

  for(i in seq_len(nrow(label_df))){
    p = p +
      geom_tiplab2(
        data = label_df[i, ],
        aes(label = display_label),
        size = 2.5,
        align = TRUE,
        linetype = 0,
        linesize = 0,
        offset = label_df$label_offset[[i]]
      )
  }

  p = p +
    theme(
      legend.position = c(0.14, 0.88),
      legend.title = element_blank(),
      legend.text = element_text(size = 6),
      legend.key.size = unit(3.2, "mm"),
      plot.margin = margin(5, 5, 5, 5)
    )

  list(plot = p, width = 110, height = 110)
}

tree_bundle = read_class_tree(tree_file, phylum_file, annot_file)
plot_bundle = if(identical(variant, "scratch")){
  build_scratch_plot(tree_bundle$tree, tree_bundle$annot)
} else {
  build_main_plot(tree_bundle$tree, tree_bundle$annot)
}

ggsave(file_out, plot_bundle$plot, width = plot_bundle$width, height = plot_bundle$height, units = "mm")
