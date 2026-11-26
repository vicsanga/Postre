##############################################################################
## This function and scripts centralizes the MAIN RESULTS section
## Function to Create the Master Heatmap
## A summary figure to illustrate graphically and simply the biggest changes
##############################################################################

##Required Function to plot number behind heatmap Table Generation
source(file = "functions/generic_html_table_Generation.R", local = TRUE)
source(file = "functions/pathogenicScore_tableHtmlGeneration.R", local = TRUE)
source(file = "functions/lazyReport_helpers.R", local = TRUE)

heatmap_summaryResults<-function(patientResults, minRequiredScore, highScore,
                                 lazyReportSource = "single_submission"){
  ##highScore deprecated, whtvr above the minRequiredScore gets top intensity color
  
  targetMatrix<-patientResults$masterSummaryResultsMatrix
  
  ##Changes implemented Feb 2025,
  #Legend addition
  pathoPredicted<-FALSE #Will change to True if one pathogenic event present
  
  ##Filter here per min pathogenic score, if considered
  
  ##MaxScore we are not going to use it after potentially filtering point
  targetMatrix$maxScore<-NULL
  
  
  ## Starting HTML
  header_html<-c("<!DOCTYPE html><html lang='en'><head><title>Single SV Submission Results Page</title><meta charset='UTF-8'></head>
                 <body><div class='wrapperMainSingleResults'>")##And we also start the main div wrapper for this page content
  
  ##
  ##Let's remove all line breaks, introduced from internet copypaste java & html code
  header_html<-gsub("[\r\n]", "", header_html)
  
  ##Adding Title
  header_html<-paste(header_html,"<div class='heatmapSection'>",
                     "<h1 id='mainResults'>Results Overview ",
                     patientResults$patientInfo$Phenotype,
                     "</h1>",
                     sep = "",
                     collapse = "")
  
  
  ##Defining cell colors
  #GOF, TOPGOF, LOF, TOPLOF, Default
  
  #col_header<-"#236fA7" ##applied on css, Main interface styling.html
  col_default<-"#d6d6d6"##app:"#C8C8C8"#"#a6a6a6"#grey
  # col_directImpact_NotPathogenic<-"#DCDCDC"
  
  col_lof<-"#ED645F"##app:"#d63f44"
  col_top_lof<-"#ED645F"##app:"#d63f44" 
  
  col_gof<-"#CAD83A"##app"#b2d235"
  col_top_gof<-"#CAD83A"##app:"#b2d235" 
  
  lazyReport_onclick<-function(reportUnit){
    onclick<-paste0("Shiny.setInputValue('lazy_report_click', {",
                    "reportUnit: '", lazyReport_escapeJS(reportUnit), "', ",
                    "job_UniCode: '", lazyReport_escapeJS(patientResults$job_UniCode), "', ",
                    "phenotype: '", lazyReport_escapeJS(patientResults$patientInfo$Phenotype), "', ",
                    "source: '", lazyReport_escapeJS(lazyReportSource), "', ",
                    "nonce: Math.random()",
                    "}, {priority: 'event'});")
    return(onclick)
  }

  ##############################################################
  ##ADDING LEGEND, to facilitate comprehension of results table
  #Incorporated in html in step where whole_html variable  is created
  ##ADJUST IN THE LEGEND PATHOGENIC THRESHOLD, IF CHANGED 
  table_legend<-"
  <br>
<table>
  <caption><span style='color: black;'><strong>Predictions table legend:</strong></span></caption>
  <tbody>
  <!-- adding empty row to homogenize format of the next rows -->
  <tr>      
      <td style='background-color: #FFFFFF; text-align: center; padding: 0px; border-bottom: 15px solid white; width: 50px; height: 0.1px; vertical-align: middle;'>   </td>
      <td style='padding: 0px; height: 0.1px; vertical-align: middle;'> </td>
  </tr>
    <tr>
      <td style='background-color: #d6d6d6; text-align: center; padding: 5px; border-bottom: 15px solid white; width: 50px; height: 50px; vertical-align: middle;'> - </td>
      <td style='padding: 5px; height: 50px; vertical-align: middle;'>
        <strong>NOT Pathogenic.</strong> If a grey rectangle with '-' appears, this indicates that the pathogenic score
        computed for the associated gene (row) and cell type (column) is below the
        pathogenic threshold (0.8). Thus, considered as NOT pathogenic.
      </td>
    </tr>
    <tr>
      <td style='background-color: #ED645F; text-align: center; padding: 5px; border-bottom: 15px solid white; width: 50px; height: 50px; vertical-align: middle;'>
        <span style='color: black;'>LOF</span>
      </td>
      <td style='padding: 5px; height: 50px; vertical-align: middle;'>
        <strong>LOF - Pathogenic.</strong> If a red rectangle with 'LOF' appears, this indicates that a pathogenic Loss
        Of Function has been predicted for the associated gene (row) and cell type (column).
        Click on the rectangle to know more.
      </td>
    </tr>
    <tr>
      <td style='background-color: #CAD83A; text-align: center; padding: 5px; border-bottom: 15px solid white; width: 50px; height: 50px; vertical-align: middle;'>
        <span style='color: black;'>GOF</span>
      </td>
      <td style='padding: 5px; height: 50px; vertical-align: middle;'>
        <strong>GOF - Pathogenic.</strong> If a green rectangle with 'GOF' appears, this indicates that a pathogenic
        Gain Of Function has been predicted for the associated gene (row) and cell type
        (column). Click on the rectangle to know more.
      </td>
    </tr>
  </tbody>
</table>
  <br>
  
  "
  ##END LEGEND CODE ADDITION
  ###########################
  
  
  #col_mix<-"#80dfff" ##In case there is a situation (as a result of the thresholds) where both scenarios are likely to occur with a high score
  ##Maybe more realistic for phase free, just in case, implement
  #col_top_mix<-"#00bfff" ##In case there is a situation (as a result of the thresholds) where both scenarios are likely to occur with a high score
  
  ### Creating Table HTML part
  #The previously specified format is linked to "heatmap" id, hence indicating that table belongs to this category
  table_content<-"<table id='heatmap'><tr>"
  #First, table header
  for(nameCol in colnames(targetMatrix)){
    
    ######################################
    ## Formatting properly table header
    ######################################
    
    ##Do not want to rename right now, in case we rerename afterwards..
    ##And this one is quite used in the app internal working to distinguish in ranking between using all genomic data or not
    if(nameCol=="CellTypeAgnostic"){
      table_content<-paste(table_content,
                           "<th>",
                           "Cell Type Agnostic",
                           "</th>",
                           sep = "",
                           collapse = "")
      
    }else if(nameCol=="affected_gene"){
      table_content<-paste(table_content,
                           "<th>",
                           "Gene",
                           "</th>",
                           sep = "",
                           collapse = "")
    }else if(nameCol=="GeneImpact"){
      table_content<-paste(table_content,
                           "<th>",
                           "Pathomechanism",
                           "</th>",
                           sep = "",
                           collapse = "")
    }else{
      table_content<-paste(table_content,
                           "<th>",
                           nameCol,
                           "</th>",
                           sep = "",
                           collapse = "") 
    }
  }
  table_content<-paste(table_content,
                       "</tr>",
                       sep="",
                       collapse = "")
  
  #Filling Main cells content
  for(gene in targetMatrix$affected_gene){
    
    
    geneImpact<-targetMatrix[gene,"GeneImpact"]
    
    ##Adding table row
    table_content<-paste(table_content,"<tr>",
                         sep="",
                         collapse = "")
    
    for(nameCol in colnames(targetMatrix)){
      
      if(nameCol=="affected_gene"){
        #Adding column in the row
        table_content<-paste(table_content,
                             "<td>",
                             "<em>",
                             gene,
                             "</em>",
                             sep="",
                             collapse = "")
        
      }else if(nameCol=="GeneImpact"){
        
          ########################################
          ## Formatting GeneImpact content column          
          ########################################
        
          preFormating_cellContent<-targetMatrix[gene,nameCol]
          
          #postFormating_cellContent
          if(preFormating_cellContent == "LongRange"){
             postFormating_cellContent<-"Long-Range"
            
          }else if(preFormating_cellContent == "Direct_geneTruncation"){
            postFormating_cellContent<-"Gene Truncation"
            
          }else if(preFormating_cellContent == "Direct_geneDeletion"){
            postFormating_cellContent<-"Gene Deletion"
            
          }else if(preFormating_cellContent == "LongRange_geneDuplication"){
            postFormating_cellContent<-"Gene Duplication and Long-Range"
            
          }else if(preFormating_cellContent == "Direct_geneDuplication"){
            postFormating_cellContent<-"Gene Duplication"
            
          }else if(preFormating_cellContent == "Direct_LongRange_geneDuplication"){
            postFormating_cellContent<-"Gene Duplication and Long-Range"
            
          }else{
            ##In case I'm forgetting to format some term
            postFormating_cellContent<-preFormating_cellContent
          }
          
          #Adding column in the row
          table_content<-paste(table_content,
                               "<td>",
                               postFormating_cellContent,
                               sep="",
                               collapse = "")
          
      }else{
        ##Up to this point we are left with the different phase data columns
        ##get TargetMatrix cell content, and retrieve score and type of Mechanism
        
        cellContent<-targetMatrix[gene,nameCol]
        ##Check that the cell content is not NA, if is like that 
        ##Set parameters to paint the cell grey
        if(is.na(cellContent)){
          ##Set everything to -1
          ##We track both LOF score and GOF score, since oct 2021 Modification
          # geneScore<-(-1)
          geneMechanism<-"notConsidered"
          
          geneScore_LOF<-(-1)
          geneScore_GOF<-(-1)
          bothGeneScore<-c(geneScore_LOF,geneScore_GOF)
          names(bothGeneScore)<-c("LOF","GOF")
          
        }else{
          ##so the cell content is not a NA

          # cellContent<-unlist(strsplit(x = cellContent,
          #                              split = ";",
          #                              fixed = TRUE))
          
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
          
          ##PILLAR SCORE PARA GOF Y PARA LOF
          ##AHORA TENEMOS DOBLE INFO EN ESTA CELDA QUE ANTES
          
          geneScore_LOF<-as.numeric(info_LOF_splitted[1])
          geneScore_GOF<-as.numeric(info_GOF_splitted[1])
          bothGeneScore<-c(geneScore_LOF,geneScore_GOF)
          names(bothGeneScore)<-c("LOF","GOF")
          ##geneMechanism<-cellContent[2]##Depende de situacion 
        }
        
        #####################################
        #Adding score pathogenic information
        #####################################
        
        ##Situation where pathogenic evidence for LOF OR GOF but NOT both
        if ( sum(bothGeneScore >= minRequiredScore) == 1 ){
          
          ################################################################################
          ##Hence gene presents a patogenic score higher or equal the minimum relevant
          ##So relevant cell
          ##And geneMechanism is GOF or LOF but not both
          ################################################################################
          
          pathoPredicted<-TRUE
          
          ##Get targetMechanism responsible of pathogenic score
          targetMech<-names(bothGeneScore)[bothGeneScore >= minRequiredScore]
          ##We are going to also add the pathogenicScore to the heatmap
          if(targetMech=="LOF"){
            scoreForCell<-geneScore_LOF
          }else if(targetMech=="GOF"){
            scoreForCell<-geneScore_GOF
          }
          
          ##Add to the relevant info vector
          ## RELEVANT MATCH is fundamental, used on many things downstream as id
          relevantMatch<-paste(gene,"_",targetMech,"_",nameCol,sep="")
          
          ##Preparing cell content
          ##It will be the geneMechanism as text, but linking the geneReport
          geneMechanism<-targetMech
          geneCellContent<-paste("<a href='javascript:void(0)' ",
                                 "onclick=\"",
                                 lazyReport_onclick(relevantMatch),
                                 "\" ",
                                 "style='color:#000000;'>",
                                 "<div style='height:100%; width:100%' title='Click for more details'>",##To make pointer sensitive to the whole cell ##To add mouseover text
                                 geneMechanism, ##LOF, GOF
                                 ": ", scoreForCell,##ADDING PATHOGENIC SCORE
                                 "</div>",
                                 "</a>",
                                 sep="",
                                 collapse = "")
          
          
          
          
          
          if(geneMechanism=="LOF"){
            
            table_content<-paste(table_content,
                                 "<td style='background-color:",
                                 col_top_lof,
                                 "'",
                                 ">",
                                 geneCellContent,##Cell Content
                                 sep="",
                                 collapse = "")
          }else if(geneMechanism=="GOF"){
            
            table_content<-paste(table_content,
                                 "<td style='background-color:",
                                 col_top_gof,
                                 "'",
                                 ">",
                                 geneCellContent,##Cell Content
                                 sep="",
                                 collapse = "")
          }
          
        }else if ( sum(bothGeneScore >= minRequiredScore) == 2 ){
          
          ###############################################################
          ##So, for this gene there is evidence for LOF AND GOF
          ##LOF because of loss of cognate enhancers
          ##GOF because of gain of multiple ectopic enhancers
          ################################################################
          pathoPredicted<-TRUE
          
          ##We have to split the heatmap cell in 2. To provide 2 links, one for GOF report, the other for LOF report
          
          ##Same procedure that at single pathomech level, but twice (just looped)
          ##Get targetMechanism responsible of pathogenic score
          ##In this case targetMechanism is both, GOF and LOF
          
          for(targetMech in c("LOF","GOF")){
            
            ##print(targetMech) ##Get targetMechanism responsible of pathogenic score
            
            ##We are going to also add the pathogenicScore to the heatmap
            if(targetMech=="LOF"){
              scoreForCell<-geneScore_LOF
            }else if(targetMech=="GOF"){
              scoreForCell<-geneScore_GOF
            }
            
            ##Add to the relevant info vector
            ## RELEVANT MATCH is fundamental, used on many things downstream as id
            relevantMatch<-paste(gene,"_",targetMech,"_",nameCol,sep="")
            
            #####################################################################
            ##Preparing cell content
            ##It will be the geneMechanism as text, but linking the geneReport
            geneMechanism<-targetMech
            geneCellContent<-paste("<a href='javascript:void(0)' ",
                                   "onclick=\"",
                                   lazyReport_onclick(relevantMatch),
                                   "\" ",
                                   "style='color:#000000;'>",
                                   "<div style='height:100%; width:100%' title='Click for more details'>",##To make pointer sensitive to the whole cell ##To add mouseover text
                                   geneMechanism, ##LOF, GOF
                                   ": ", scoreForCell,##ADDING PATHOGENIC SCORE
                                   "</div>",
                                   "</a>",
                                   sep="",
                                   collapse = "")
            
            
            ######################
            ## In the subtable, LOF is the first column and GOF the second one
            ## So in LOF add the start of the TABLE and in GOF the end of it
            ## based on: <td><table><tr><td>split 1</td><td>split 2</td></tr></table></td> 
            if(geneMechanism=="LOF"){
              
              table_content<-paste(table_content,
                                   ##Styling for the nestedHeatmap table provided in: MainInterfaceStyling.html
                                   ##Adjusting with an inline tag the td style to padding:0px for the cell that contains the nested table, so that the nestedtable can occupy the whole cell space
                                   "<td style='padding:0px;'><table id='nestedHeatmap'><tr>",##OPENING SUBTABLE TO SUBDIVIDE THE CELL
                                   "<td style='background-color:",##OPENING SPLIT1
                                   col_top_lof,
                                   "'",
                                   ">",
                                   geneCellContent,##Cell Content
                                   "</td>",##CLOSING SPLIT1
                                   sep="",
                                   collapse = "")
              
            }else if(geneMechanism=="GOF"){
              
              table_content<-paste(table_content,
                                   "<td style='background-color:",##OPENING SPLIT 2
                                   col_top_gof,
                                   "'",
                                   ">",
                                   geneCellContent,##Cell Content
                                   "</td>",##CLOSING SPLIT 2
                                   "</tr></table>",##CLOSING SUBTABLE (THE MAIN COLUMN IS CLOSED AT ANOTHER SCRIPT POINT)
                                   sep="",
                                   collapse = "")
            }
          }
        }else if( sum(bothGeneScore >= minRequiredScore) == 0 ){
          
          ##################################
          ##No evidence for GOF or LOF
          ##Standard grey cells
          ##We add a grey cell with no info
          #"--"
          ##################################
          
          table_content<-paste(table_content,
                               "<td style='background-color:",
                               col_default,
                               "'",
                               ">",
                               "-",##Cell Content
                               sep="",
                               collapse = "")
        }
  }
      
      ##########################
      #Ending column in the row
      table_content<-paste(table_content,"</td>",
                           sep="",
                           collapse = "")
    }
    
    ########################
    ##Ending table row
    table_content<-paste(table_content,"</tr>",
                         sep="",
                         collapse = "")
  }
  
  
  
  #####################################
  ## Closing table && heatmapSection
  
  tail_html<-'</table></div><br>' 
  
  ##METER TAMBIEN EL TEXTO DONDE DICE CLARAMENTE SI ALGUN PATHOGENIC EVENT HA SIDO PREDICHO
  # browser()
  ##Adding text prior to table legend giving a generic description of whether any pathogenic event identified or not
  overview_pathogenicity<-""
  if(pathoPredicted==TRUE){
    overview_pathogenicity<-paste0("<h3><strong>This structural variant is predicted to be pathogenic</strong> in relation with ", 
                                   patientResults$patientInfo$Phenotype,
                                   " abnormalities. You can find more information below in the predictions table.</h3>")
  }else{
    ##implies FALSE
    overview_pathogenicity<-paste0("<h3><strong>This structural variant is NOT predicted to be pathogenic</strong> in relation with ", 
                                   patientResults$patientInfo$Phenotype,
                                   " abnormalities.</h3>")
  }
  
  
  whole_html<-paste(header_html,
                    overview_pathogenicity,
                    table_legend,
                    table_content,
                    tail_html,
                    sep = "",
                    collapse = "")
 
  ###################################################
  ## Adding Table With Numeric Values Behind Heatmap
  ##################################################
  ##Required Function
  ##Keep comparing with table_html generation function 
  heatm_targetMatrix<-targetMatrix
  if("CellTypeAgnostic" %in% colnames(heatm_targetMatrix)){
    colnames(heatm_targetMatrix)[colnames(heatm_targetMatrix)=="CellTypeAgnostic"]<-"Cell Type Agnostic"  
  }
  
  if("affected_gene" %in% colnames(heatm_targetMatrix)){
    colnames(heatm_targetMatrix)[colnames(heatm_targetMatrix)=="affected_gene"]<-"Gene"  
  }
  heatm_targetMatrix$GeneImpact<-NULL
  
  
  ##  ###HERE IT GOES THE GENERATION OF THE NICE HTML TABLE
  ## JUST CHANGE THE FUNCTION GENERIC TABLE HTML GENERATION FOR PATHOGENICscoretableHTMLgeneration
  numbersHeat_html<-pathogenicScore_tableHtmlGeneration(patientResults = patientResults,
                                                        targetMatrix = heatm_targetMatrix)
  
  ##Adding heatmap numbers section
  ##Avoiding h123... tags wrapping button because was affecting JS associated functions response
  ##And not recommended to put them inside

  whole_html<-paste(whole_html,
                    "<div class='numbersHeatmap'>",
                    ##The first class,  collapsible_subsectionMainResults a secas, es para el estilo del boton, la segunda ,que integra el fenotipo para el responsiveness
                    "<button type='button' class='collapsible_subsectionMainResults collapsible_subsectionMainResults_",
                    patientResults$patientInfo$Phenotype,
                    "'>",
                    "<span style='font-size:22px'>Pathogenic Scores</span>",
                    "</button>",
                    "<div class='content_subsectionMainResults'>",
                    
                    ##First sentence to direct the reader to the userGuide if needed
                    "<p>To know more about the pathogenic score calculation and the meaning of the different subscores, please visit the ",
                    "'Pathogenic score calculation' section in the User Guide, or",
                    "<a href='PathogenicScoreCalculation.html' target='_blank'> open the explanation in a new tab </a>. ",
                    "</p>",
                    
                    ##Adding html table
                    numbersHeat_html,
                    "</div>",
                    "</div>",
                    "<br>",
                    sep="",
                    collapse="")

  javaScript_collapsible<-paste("<script>
    var coll = document.getElementsByClassName('collapsible_subsectionMainResults_",
    patientResults$patientInfo$Phenotype,
    "');
    var i;

    for (i = 0; i < coll.length; i++) {
    coll[i].addEventListener('click', function() {
    this.classList.toggle('active');
    var content = this.nextElementSibling;
    if (content.style.display === 'block') {
    content.style.display = 'none';
    } else {
    content.style.display = 'block';
    }
    });
    }
    </script>",
    sep="",
    collapse="")
  
  ##Let's remove all line breaks, introduced from internet copypaste java & html code
  javaScript_collapsible<-gsub("[\r\n]", "", javaScript_collapsible)
  
  ##Adding JavaScript collapsible info
  whole_html<-paste(whole_html,
                    javaScript_collapsible,
                    sep="",
                    collapse="")
  
  
  ###################################################
  ## Adding Patient Considered Information Section
  ###################################################

  matrixToPlot<-patientResults$patientInfo
  ##Deprecated:Remove for the plot not relevant Columns
  ##matrixToPlot$patientID<-NULL ## For now providing all input info
  
  #Generating html table
  patientInfo_html<-generic_table_html_generation(targetMatrix = matrixToPlot)
  
  ##I'm going to apply same style as for heatmap numbers collapsible sections, so we are going to repeat the button classes
  ##And so on because we want them to look the same
  
  ##Adding SV considered information
  whole_html<-paste(whole_html,
                    "<div class='numbersHeatmap'>",
                    ##The first class,  collapsible_subsectionMainResults a secas, es para el estilo del boton, la segunda ,que integra el fenotipo para el responsiveness
                    "<button type='button' class='collapsible_subsectionMainResults collapsible_subsectionMainResults_",
                    patientResults$patientInfo$Phenotype,
                    "'>",
                    "<span style='font-size:22px'>Prediction Considered Information</span>",
                    "</button>",
                    "<div class='content_subsectionMainResults'>",
                    patientInfo_html,
                    "</div>",
                    "</div>",
                    "<br>",
                    sep="",
                    collapse="")
  
  
  ##Adding Info for each of the cell types or tissues considered
  whole_html<-paste(whole_html,
                    "<div class='numbersHeatmap'>",
                    ##The first class,  collapsible_subsectionMainResults a secas, es para el estilo del boton, la segunda ,que integra el fenotipo para el responsiveness
                    "<button type='button' class='collapsible_subsectionMainResults collapsible_subsectionMainResults_",
                    patientResults$patientInfo$Phenotype,
                    "'>",
                    "<span style='font-size:22px'>Cell Types and Genomic data considered per Phenotype and Reference Genome</span>",
                    "</button>",
                    "<div class='content_subsectionMainResults'>",
                    "If you want to know more about the different cell types/tissues considered for each phenotype, check the 
                    <a href='Supplementary_Data_1.html' target='_blank'> Cell Types and Genomic data considered per Phenotype and Reference Genome </a>.",
                    "</div>",
                    "</div>",
                    "<br>",
                    sep="",
                    collapse="")
  ##
  ##Wrap up html
  whole_html<-paste(
    whole_html,
    "</div>",#closing wrapperMainSingleResults div
    "</body></html>",
    sep = "",
    collapse = ""
  )

  return(whole_html)
}







