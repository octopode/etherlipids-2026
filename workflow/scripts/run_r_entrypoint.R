library(here)

parse_env_group = function(prefix){
  vals = Sys.getenv()
  keys = names(vals)[startsWith(names(vals), prefix)]
  if(length(keys) == 0){
    return(list())
  }
  out = as.list(unname(vals[keys]))
  names(out) = sub(prefix, "", keys, fixed = TRUE)
  out
}

snakemake = list(
  input = parse_env_group("SMK_INPUT_"),
  output = parse_env_group("SMK_OUTPUT_"),
  params = parse_env_group("SMK_PARAM_"),
  log = unname(parse_env_group("SMK_LOG_"))
)

log_path = NULL
if(length(snakemake$log) > 0){
  log_path = as.character(snakemake$log[[1]])
}

if(!is.null(log_path) && nzchar(log_path)){
  dir.create(dirname(log_path), recursive = TRUE, showWarnings = FALSE)
  log_con = file(log_path, open = "wt")
  sink(log_con, type = "output")
  sink(log_con, type = "message")
  on.exit({
    sink(type = "message")
    sink(type = "output")
    close(log_con)
  }, add = TRUE)
}

source(here(as.character(snakemake$params[["entry_script"]])), local = environment())
