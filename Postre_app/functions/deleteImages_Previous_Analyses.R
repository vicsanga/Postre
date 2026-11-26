###################################################
## Check and delete old report images
## UCSC_logo.png is kept as a sentinel file for deployment
###################################################

deleteImages_Previous_Analyses<-function(folderPath = "www/graphicalSummaries/",
                                         max_age_secs = getOption("postre.cleanup_max_age_secs", 3600)){
  files_paths<-list.files(path = folderPath,
                          pattern = "\\.png$",
                          full.names = TRUE)

  if(length(files_paths) == 0){
    return(invisible(character()))
  }

  files_paths<-files_paths[basename(files_paths) != "UCSC_logo.png"]

  if(length(files_paths) == 0){
    return(invisible(character()))
  }

  files_info<-file.info(files_paths)
  cutoff_time<-Sys.time() - max_age_secs
  files_to_delete<-rownames(files_info)[!is.na(files_info$mtime) &
                                          files_info$mtime < cutoff_time]

  if(length(files_to_delete) != 0){
    unlink(files_to_delete)
  }

  return(invisible(files_to_delete))
}

## Image names contain the prediction job ID, including its random suffix.
## Only remove images belonging to jobs recorded by the current Shiny session.
deleteImages_ForJobs<-function(jobIds, folderPath = "www/graphicalSummaries/"){
  if(length(jobIds) == 0L){
    return(invisible(character()))
  }

  files_paths<-list.files(path = folderPath,
                          pattern = "\\.png$",
                          full.names = TRUE)
  files_paths<-files_paths[basename(files_paths) != "UCSC_logo.png"]

  files_to_delete<-files_paths[vapply(basename(files_paths), function(fileName){
    any(vapply(jobIds, function(jobId){
      endsWith(fileName, paste0("_", jobId, ".png")) ||
        grepl(paste0("_", jobId, "_"), fileName, fixed = TRUE)
    }, logical(1)))
  }, logical(1))]

  if(length(files_to_delete) > 0L){
    unlink(files_to_delete)
  }

  invisible(files_to_delete)
}
