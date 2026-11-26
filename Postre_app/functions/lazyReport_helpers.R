#############################################################
## Helpers for lazy cell type-specific report generation
#############################################################

lazyReport_escapeJS<-function(x){
  ##Escape the few characters that could break a single-quoted JS string
  x<-gsub(pattern = "\\\\", replacement = "\\\\\\\\", x = x)
  x<-gsub(pattern = "'", replacement = "\\\\'", x = x)
  return(x)
}

lazyReport_safeId<-function(x){
  ##HTML/JS ids are more robust when special characters are removed
  x<-gsub(pattern = "[^A-Za-z0-9_]", replacement = "", x = x)
  return(x)
}

get_reportUnits_fromSummaryMatrix<-function(patientResults, minRequiredScore){
  ##This reproduces the report-unit selection logic without generating any image.
  ##It allows Submit to stop after scoring + heatmap.
  targetMatrix<-patientResults$masterSummaryResultsMatrix
  
  if(is.character(targetMatrix)){
    return(character())
  }
  
  if("maxScore" %in% colnames(targetMatrix)){
    targetMatrix$maxScore<-NULL
  }
  
  reportUnits<-character()
  scoreColumns<-setdiff(colnames(targetMatrix), c("affected_gene","GeneImpact"))
  
  for(i in seq_len(nrow(targetMatrix))){
    gene<-targetMatrix[i,"affected_gene"]
    
    for(nameCol in scoreColumns){
      cellContent<-targetMatrix[i,nameCol]
      
      if(is.na(cellContent)){
        next
      }
      
      info_LOF<-unlist(strsplit(x = cellContent,
                                split = "--",
                                fixed = TRUE))[1]
      info_GOF<-unlist(strsplit(x = cellContent,
                                split = "--",
                                fixed = TRUE))[2]
      
      info_LOF_splitted<-unlist(strsplit(x = info_LOF,
                                         split = ";",
                                         fixed = TRUE))
      info_GOF_splitted<-unlist(strsplit(x = info_GOF,
                                         split = ";",
                                         fixed = TRUE))
      
      geneScore_LOF<-as.numeric(info_LOF_splitted[1])
      geneScore_GOF<-as.numeric(info_GOF_splitted[1])
      
      bothGeneScore<-c(geneScore_LOF,geneScore_GOF)
      names(bothGeneScore)<-c("LOF","GOF")
      
      targetMechs<-names(bothGeneScore)[bothGeneScore >= minRequiredScore]
      
      for(targetMech in targetMechs){
        reportUnits<-c(reportUnits,
                       paste(gene,
                             targetMech,
                             nameCol,
                             sep = "_"))
      }
    }
  }
  
  return(unique(reportUnits))
}

build_lazyReport_html<-function(patientResults, reportUnit, minRequiredScore){
  ##Build the same report block used previously, but only for the clicked cell.
  source("functions/body_report_GeneSummary.R")
  
  targetGene<-unlist(strsplit(x=reportUnit, split="_", fixed = TRUE))[1]
  
  JS_reportUnit<-paste0(reportUnit,
                        "_",
                        patientResults$patientInfo$Phenotype,
                        "_",
                        patientResults$job_UniCode)
  JS_reportUnit<-lazyReport_safeId(JS_reportUnit)
  
  startReportEntity<-paste0("<div id='",
                            JS_reportUnit,
                            "'>")
  
  titleReportUnit<-paste("<h1><button type='button' class='collapsibleReportSections' ",
                         "onclick='",
                         "myFunction_HideReport_",
                         JS_reportUnit,
                         "()'",
                         "><b>Report ",
                         reportUnit,
                         " ",
                         patientResults$patientInfo$Phenotype,
                         "</b>",
                         "</button></h1>",
                         sep="")
  
  report_body<-body_report_GeneSummary(patientResults = patientResults,
                                       reportUnit = reportUnit,
                                       minRequiredScore = minRequiredScore,
                                       targetGene = targetGene)
  
  functionsJS<-paste(
    "<script>",
    "function myFunction_HideReport_",
    JS_reportUnit,
    "() {
            var x = document.getElementById('",
    JS_reportUnit,
    "');
        x.style.display = 'none';
        }",
    "</script>",
    sep="",
    collapse = "")
  
  functionsJS<-gsub("[\r\n]", "", functionsJS)
  
  anchorSentence<-paste(
    "<a onclick='",
    "myFunction_HideReport_",
    JS_reportUnit,
    "()' ",
    "style='cursor:pointer;'> Hide results </a>",
    sep=""
  )
  
  lazyReport_html<-paste("<div class='reportSection'>",
                         startReportEntity,
                         titleReportUnit,
                         report_body,
                         anchorSentence,
                         "</div>",
                         functionsJS,
                         "</div>",
                         sep="",
                         collapse="")
  
  return(lazyReport_html)
}
