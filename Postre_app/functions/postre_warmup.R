#############################################################
## POSTRE warm-up
#############################################################

postre_warmup<-function(CommonDataList, minScore, highScore){
  
  warmupFlag<-tolower(Sys.getenv("POSTRE_WARMUP", unset = "true"))
  if(warmupFlag %in% c("false", "0", "no", "off")){
    message("POSTRE warm-up skipped because POSTRE_WARMUP=false")
    return(invisible(NULL))
  }
  
  warmupResult<-tryCatch({
    message("POSTRE warm-up started")
    startTime<-Sys.time()
    
    ##Default Single SV example used by the app interface.
    ##This warms the prediction path without creating graphical abstracts or reports.
    patientData<-data.frame(chr_Break1 = "chr6",
                            coord_Break1 = "10355280",
                            chr_Break2 = "chr6",
                            coord_Break2 = "99103873",
                            TypeSV = "Inversion",
                            Phenotype = "head_neck",
                            refGenome = "hg19",
                            runMode = "Standard",
                            genePhenoConsideration = "yes",
                            includeCellTypeAgnosticPred = "no",
                            userTADmap = "no",
                            stringsAsFactors = FALSE)

    ## The warm-up uses the same build-aware loader as real submissions. Its hg19
    ## genomic context becomes unreachable as soon as this function returns.
    PredictionData <- load_prediction_data(CommonDataList, patientData$refGenome)
    
    patientResults<-masterWrapperSinglePrediction(patientInfo = patientData,
                                                  minScore = minScore,
                                                  highScore = highScore,
                                                  runMode = "Standard",
                                                  user_tadMapInfo = list(),
                                                  PredictionData = PredictionData,
                                                  lazyReportSource = "warmup")
    
    elapsedSeconds<-round(as.numeric(difftime(Sys.time(),
                                              startTime,
                                              units = "secs")),
                          digits = 2)
    
    message("POSTRE warm-up completed. Status: ",
            patientResults$Status,
            ". Elapsed: ",
            elapsedSeconds,
            " seconds")
    
    invisible(patientResults)
  },error = function(err){
    message("POSTRE warm-up failed: ", conditionMessage(err))
    invisible(NULL)
  })
  
  return(warmupResult)
}
