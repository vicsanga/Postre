deleteGeneratedTables <- function(suffix = NULL, folderPath = "www/tablesDownload"){
  if(is.null(suffix)){
    files <- list.files(folderPath,
                        pattern = "^table_(PatientsInfo|ResultsPerGene|ResultsPerSV)_[0-9]{14}_[A-Za-z0-9]{8}\\.txt$",
                        full.names = TRUE)
  }else{
    if(length(suffix) != 1L || is.na(suffix) ||
       !grepl("^_[0-9]{14}_[A-Za-z0-9]{8}$", suffix)){
      stop("Invalid generated table suffix.", call. = FALSE)
    }

    files <- file.path(folderPath,
                       paste0("table_", c("PatientsInfo", "ResultsPerGene", "ResultsPerSV"),
                              suffix, ".txt"))
    files <- files[file.exists(files)]
  }

  if(length(files) > 0L){
    removed <- file.remove(files)
    if(any(!removed)){
      warning("Could not remove generated tables: ",
              paste(basename(files[!removed]), collapse = ", "))
    }
  }

  invisible(files)
}
