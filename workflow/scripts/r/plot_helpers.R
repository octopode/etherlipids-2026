library(ggplot2)
library(ggpubr)

smk_value = function(slot_name, name = NULL, default = NULL){
  if(!exists("snakemake")){
    return(default)
  }
  slot_vals = if(methods::is(snakemake, "Snakemake")){
    methods::slot(snakemake, slot_name)
  } else {
    snakemake[[slot_name]]
  }
  if(is.null(name)){
    if(length(slot_vals) == 0){
      return(default)
    }
    return(slot_vals[[1]])
  }
  if(is.null(names(slot_vals)) || !(name %in% names(slot_vals))){
    return(default)
  }
  slot_vals[[name]]
}

smk_path = function(slot_name, name = NULL, default = NULL){
  value = smk_value(slot_name, name = name, default = default)
  if(is.null(value) || length(value) == 0){
    return(default)
  }
  as.character(value[[1]])
}

guide_axis = function(..., cap = NULL){
  if("cap" %in% names(formals(ggplot2::guide_axis))){
    ggplot2::guide_axis(..., cap = cap)
  } else {
    ggplot2::guide_axis(...)
  }
}

# muted palette for lipid phases
# these are from calecopal: cal_palette("bigsur")[order(c(3,1,2))]
chroma_phase = c(
  hii = "#ECBD95", 
  qii = "#8AA789", # calecopal arbutus [3]
  la  = "#E4DECE",
  lb  = "#9BB1BB"
)

# for glycerol backbone types
## from cal_palette("figmtn")
#chroma_bbone = c(
#  DAG = "#E29244", 
#  AEG = "#FFAA00", 
#  DEG = "#D46F10", 
#  APG = "#4CA49E"
#)
# from wes_palette("Darjeeling1")
chroma_bbone = c(
  DAG = "#F2AD00", 
  AEG = "#F98400", 
  DEG = "#FF0000", 
  APG = "#00A08A"
)

# MD landmark palette
# from brewer.pal(10, "Paired")
chroma_lmark = c(
  PO4  = "#E6AB02",
  C31  = "#FF7F00",
  C21  = "#33A02C",
  lpln = "#1F78B4",
  npln = "#6A3D9A",
  mpln = "#E31A1C"
)

# compact theme following AAAS figure prep guidelines
theme_tiny = function(...){
  list(
    theme_pubr(base_size = 7, ...) +
      theme(
        # axis options
        axis.line  = element_line(linewidth = 0.25),
        axis.ticks = element_line(linewidth = 0.25),
        strip.background = element_rect(linewidth = 0),
        # bring the legend in tight
        legend.margin = margin(rep(0,4)),
        plot.margin = margin(c(0,2,0,2))
      ),
    # nice clean capped axes
    guides(
      x = guide_axis(cap = "both"), # Cap both ends
      y = guide_axis(cap = "both")
    )
  )
}
