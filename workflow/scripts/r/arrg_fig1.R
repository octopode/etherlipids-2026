## Fig. 1: overview of ether lipid diversity and evolution

library(httr)

source(here("workflow", "scripts", "r", "misc_helpers.R"))
source(here("workflow", "scripts", "r", "plot_helpers.R"))

file_pcpethers = here("data", "processed", "tidydata", "pcpethers.csv")

data_pcpethers = read_gsht(
  "1S234BTWGJsGyvl0IklfKaec4QsPbpTi9YwiO78Pal9w",
  file_pcpethers
) %>% 
  filter(use == TRUE)

data_pcpethers_long = data_pcpethers %>% 
  pivot_longer(
    cols = contains("G", ignore.case = FALSE),
    names_to = "class",
    values_to = "abund"
  ) %>% 
  dplyr::select(
    arbgp,
    phylum,
    species,
    tissue,
    ko,
    ref,
    class,
    abund
  ) %>% 
  separate(class, into = c("class", "bbone")) %>% 
  group_by(arbgp, ref, phylum, species, tissue, ko, class, bbone) %>% 
  # average replicates (samples)
  #group_by(bbone, .add = TRUE) %>% 
  summarise(abund = mean(abund)) %>% 
  mutate(
    bbone = bbone %>% factor(levels = names(chroma_bbone)),
    abund = abund/sum(abund)
  ) %>% 
  # arrange the samples in desc plasm order
  ungroup() %>% 
  arrange(
    arbgp,
    desc(class), # PE first
    desc(bbone), # APG first
    desc(abund), # high to low PE-APG
    #phylum,
    #species,
    #tissue,
    #desc(ko),
  ) %>% 
  # rearrange mouse KOs so they're in the same order as WT
  {bind_rows(
    {.} %>% filter(arbgp != "mouseko"),
    {.} %>% 
      {left_join(
        {.} %>% filter(arbgp == "mouse"),
        {.} %>% filter(arbgp == "mouseko"),
        by = join_by(phylum, species, tissue, ref, class, bbone),
        suffix = c("_sort", "")
      )}
  )} %>% 
  mutate(
    species_tissue_ko = str_glue("{species} {tissue} {ko}"),
    species_tissue_ko = species_tissue_ko %>% factor(levels = unique(.)),
    arbgp = arbgp %>% factor(
      levels = c(
        "cteno",
        "sponge",
        "bivalve",
        "arthro",
        "shark",
        "mouse",
        "human",
        "mouseko",
        "humanko"
      )
    ),
    class = class %>% factor(levels = c("PE", "PC"))
  )
  
  

data_pcpethers_long %>% 
  mutate(
    physp = paste(phylum, species)
  ) %>% 
  ggplot(
      aes(
      x = species_tissue_ko,
      y = abund,
      fill = bbone
    )
  ) +
  facet_grid(
    rows = vars(class),
    cols = vars(arbgp),
    scales = "free_x"
  ) +
  scale_fill_manual(values = chroma_bbone) +
  geom_col(
    color = "white",
    size = 0.1
  ) +
  theme_tiny() +
  theme(legend.position = "none")

file_out = smk_path(
  "output",
  "pdf",
  here("results", "figures", "main", "manuscript_Fig1_C_plasmalogen_bias.pdf")
)
dir.create(dirname(file_out), recursive = TRUE, showWarnings = FALSE)
ggsave(file_out, width = 90, height = 35, units = "mm")
