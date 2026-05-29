library(here)
library(tidyverse)
library(httr)

gsht_cache_path = function(file){
  if(file.exists(file)){
    return(file)
  }
  here("data", "cache", "gsheets", basename(file))
}

read_gsht = function(gsht, file, ..., refresh = FALSE){
  cache_file = gsht_cache_path(file)
  dir.create(dirname(cache_file), recursive = TRUE, showWarnings = FALSE)

  if(refresh || !file.exists(cache_file)){
    url = str_glue("https://docs.google.com/spreadsheet/ccc?key={gsht}&output=csv")
    resp = httr::GET(url)
    httr::stop_for_status(resp)
    httr::content(resp, "raw") %>%
      write_file(cache_file)
  }

  cache_file %>%
    read_csv(...)
}
