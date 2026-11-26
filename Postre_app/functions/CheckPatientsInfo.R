######################################################
## Validate structural-variant info
######################################################

checkPatientFeatures<-function(patientInfo){
  break1_coord<-as.integer(unlist(strsplit(patientInfo$coord_Break1,
                                           split = ",", fixed = TRUE)))[1]
  break2_coord<-as.integer(unlist(strsplit(patientInfo$coord_Break2,
                                           split = ",", fixed = TRUE)))[1]

  if(patientInfo$TypeSV %in% c("Inversion","Deletion","Duplication")){
    if(patientInfo$chr_Break1 != patientInfo$chr_Break2){
      stop("For an inversion, deletion or duplication both breakpoints must be on the same chromosome.")
    }
    if(break1_coord > break2_coord){
      stop("Breakpoint 1 must be smaller than breakpoint 2 for an SV occurring on one chromosome.")
    }
  }

  ##No changes applied to patientInfo under current version, only checking SV info
  return(patientInfo)
}
