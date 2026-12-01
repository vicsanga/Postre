########################################################
### POSTRE (Prediction of STRuctural variant Effects)
########################################################

library(shiny)
library(waiter)
library(shinybusy)
library(shinyjs)
library(shinyWidgets)
library(DT)
library(plotrix)##For enhancers, ellipse shape representation
library(shape)##For curve arrows representation
library(diagram)##For curve arrows representation

##To consider bioconductor repos
##To avoid this error: https://community.rstudio.com/t/deployment-error-unable-to-determine-the-location-for-some-packages/102312
# options(repos = BiocManager::repositories())
#options('repos')


###########################################################
###Setwd in the folder where all the app info is hosted (for local test usage)
# setwd("PathTo/Postre/Postre_app")

####################################
###Let's load required Functions
####################################
source("scripts_To_Load_Data/metaFunctionLoad.R")

## Only build-independent resources are retained for the life of the app.
## Gene annotation, centromeres and phenotype coordinate tracks are loaded for the
## selected build when a submission starts.
CommonDataList <- load_common_data()

##Scores For Considering Relevant result
##minRequired scores for heatmap coloring and geneReport generation
minScore<-0.8
highScore<-0.9

## Al reiniciar POSTRE, pueden quedar imágenes de sesiones anteriores con menos
## de una hora de antigüedad. La nueva sesión no conoce sus job IDs, por lo que
## su limpieza al hacer Submit no las borra. Se eliminarán cuando superen una
## hora y se ejecute el barrido: al arrancar o hacer Submit.
##Todo sea dicho durante una sesion cuando un mismo usuario hace submits las imagenes de submits previos ligados a esa sesion se van eliminado
tryCatch({
  deleteImages_Previous_Analyses()
},error = function(err){
  message("POSTRE image cleanup skipped: ", conditionMessage(err))
})

## Remove tables left by a previous app process. Active sessions are cleaned separately.
deleteGeneratedTables()

##Warm-up with the default example at process startup.
##If needed, it can be disabled with POSTRE_WARMUP=false.
postre_warmup(CommonDataList = CommonDataList,
              minScore = minScore,
              highScore = highScore)

###Meter como variables, todos los valores que  estan estaticos en el menu
relevantChr<-c(paste("chr",1:22,sep = ""), "chrX")##chrY excluded not all data available for chrY

includeHTML_silent<-function(path){
  suppressWarnings(includeHTML(path))
}

postre_web_mode <- tolower(Sys.getenv("POSTRE_WEB_MODE", "false")) %in% c("true", "1", "yes") ||
  file.exists(".postre_web_mode")

## Human inactivity timeout used by the browser when POSTRE runs inside ShinyProxy.
## The JavaScript integration is disabled automatically when there is no ShinyProxy parent.
postre_idle_timeout_ms <- 15 * 60 * 1000 # 15 min of inactivity will terminate the session

#To avoid navbar collapse in smaller screens
# https://stackoverflow.com/questions/21738417/bootstrap-remove-responsive-from-navbar
# navbar_js<-""

ui <-function(req){
  
  return(div(
    class="container",

    tags$head(
      tags$meta(
        name = "postre-idle-timeout-ms",
        content = format(postre_idle_timeout_ms, scientific = FALSE, trim = TRUE)
      ),
      tags$script(src = "postre-idle-timeout.js"),
      tags$style(HTML("
        .postre-loading-overlay {
          position: fixed;
          inset: 0;
          z-index: 99999;
          background: #ffffff;
          display: flex;
          align-items: center;
          justify-content: center;
          text-align: center;
          font-family: Arial, sans-serif;
          color: #1D3354;
        }

        .postre-loading-content {
          max-width: 520px;
          padding: 28px 34px;
        }

        .postre-loading-title {
          font-size: 28px;
          font-weight: 600;
          margin-bottom: 10px;
        }

        .postre-loading-text {
          font-size: 16px;
          line-height: 1.45;
          color: #333333;
        }

        .postre-loading-spinner {
          width: 36px;
          height: 36px;
          margin: 20px auto 0 auto;
          border: 4px solid #d9f2f3;
          border-top: 4px solid #1D3354;
          border-radius: 50%;
          animation: postre-loading-spin 1s linear infinite;
        }

        @keyframes postre-loading-spin {
          from { transform: rotate(0deg); }
          to { transform: rotate(360deg); }
        }
      ")),
      tags$script(HTML("
        function hidePostreLoadingOverlay() {
          var el = document.querySelector('.postre-loading-overlay');
          if (el) {
            el.style.opacity = '0';
            el.style.transition = 'opacity 250ms ease';
            setTimeout(function() {
              el.style.display = 'none';
            }, 250);
          }
        }

        window.addEventListener('load', function() {
          setTimeout(hidePostreLoadingOverlay, 500);
        });

        setTimeout(hidePostreLoadingOverlay, 12000);
      "))
    ),

    tags$div(
      class = "postre-loading-overlay",
      tags$div(
        class = "postre-loading-content",
        tags$div(class = "postre-loading-title", "Loading POSTRE"),
        tags$div(
          class = "postre-loading-text",
          "Preparing the interface. This may take a few seconds."
        ),
        tags$div(class = "postre-loading-spinner")
      )
    ),

    div(class="titleBrowser",
        titlePanel(title="POSTRE: Prediction Of STRuctural variant Effects")
    ),
    includeHTML_silent("html_scripts/MainInterfaceStyling.html"),
    
    ######################
    ## Here go the plots
    ######################
    div(class="mainPanel",
        
        navbarPage(title = "POSTRE",
                   id = "inTabset",
                   tabPanel(title = "Single SV Submission",
                            value = "SingleSubmissionTab",
                            icon=icon("dna"),
                            div(class="patientInputPanel",
                                includeHTML_silent("html_scripts/Single_SV_Submission_Interface.html"),
                                ######################
                                ## Patient Input Panel
                                ######################
                                div(class="sideBarClass",
                                    ##If I put here on the html, h2 tag it gets styled as the header, so style features 
                                    ##are connected
                                    div(class="formAndTitle_patientInput",
                                        ##Patient SV type
                                        HTML('<h2 id="titleSideBarPannel">Introduce Structural Variant and Phenotype</h2>'),
                                        div(class="patientFormulary",
                                            
                                            div(class="inp1",
                                                wellPanel(selectInput(inputId = "typeSV", label = "Type SV",
                                                                      choices = c("Deletion","Duplication","Inversion","Translocation"),
                                                                      selected = "Inversion"))
                                            ),
                                            div(class="inp2",
                                                ##Patient Phenotype
                                                wellPanel(           
                                                  checkboxGroupInput(inputId = "phenoPatient", label = "Phenotype",
                                                                     get_supported_phenotype_choices("hg38"),
                                                                     selected = "head_neck",
                                                                     inline = TRUE)
                                                )
                                            ),
                                            ##SV coordinates
                                            div(class="inp3",
                                                ###Breakpoint 1 
                                                wellPanel(
                                                  selectInput(inputId = "bp1_chr",
                                                              label = "Breakpoint 1 chromosome",
                                                              choices = relevantChr,
                                                              selected="chr6"),
                                                  
                                                  textInput(inputId = "bp1_coord",
                                                            label = "Breakpoint 1 coordinates",
                                                            value = "10355047")
                                                )),
                                            
                                            div(class="inp4",
                                                ###Breakpoint 2
                                                wellPanel(
                                                  selectInput(inputId = "bp2_chr",
                                                              label = "Breakpoint 2 chromosome",
                                                              choices = relevantChr,
                                                              selected = "chr6"),
                                                  
                                                  textInput(inputId = "bp2_coord",
                                                            label = "Breakpoint 2 coordinates",
                                                            value = "98655997")
                                                )),
                                            ##Specifying reference Genome
                                            div(class="inp5",
                                                wellPanel(
                                                  selectInput(
                                                    inputId = "refGenome_SingleSV_Subm",
                                                    label = HTML('Reference genome <sup style="color: #d00; font-size: .85em; font-weight: bold;">NEW</sup>'),
                                                    choices = names(genome_builds),
                                                    selected = "hg38"
                                                  )
                                                )
                                            ),
                                            
                                            #################################
                                            ##Adding Advanced Features Menu
                                            #################################
                                            
                                            div(class="inp6",
                                                wellPanel(HTML('
<div class="WrapperAdvancedFeatures">
<button class="collapsibleAdvancedFeatures" id="buttonSingleSubmAdvancedFeatures">Advanced Parameters [+]</button>
<div class="contentAdvancedFeatures">

<!-- Include cell type agnostic prediction (WORK IN PROGRESS, reason to hide it on html)-->
<div id="cellTypeAgnostic_singleSubm" style="display: none;" class="form-group shiny-input-radiogroup shiny-input-container shiny-input-container-inline" role="radiogroup" aria-labelledby="cellTypeAgnostic_singleSubm-label">
  <label class="control-label" id="cellTypeAgnostic_singleSubm-label" for="cellTypeAgnostic_singleSubm">Include cell type agnostic prediction <a href="CellTypeAgnosticPrediction_Expl.html" target="_blank"> (click here for +info) </a></label>
                                                                 <div class="shiny-options-group">
                                                                 <label class="radio-inline">
                                                                 <input type="radio" name="cellTypeAgnostic_singleSubm" value="no" checked="checked"/>
                                                                 <span>No (default)</span>
                                                                 </label>
                                                                 <label class="radio-inline">
                                                                 <input type="radio" name="cellTypeAgnostic_singleSubm" value="yes"/>
                                                                 <span>Yes</span>
                                                                 </label>
                                                                 </div>
                                                                 </div>
  <hr>                           
  <!-- Selecting Running Mode -->
  <div class="form-group shiny-input-container">
  <label class="control-label" id="runMode_single-label" for="runMode_single">Running mode</label>
  <div>
    <select id="runMode_single"><option value="Standard" selected>Standard</option>
<option value="High-Specificity">High-Specificity</option></select>
    <script type="application/json" data-for="runMode_single" data-nonempty="">{"plugins":["selectize-plugin-a11y"]}</script>
  </div>
</div>

<!-- Considering gene previous association with patient phenotype, yes or no?-->
<div id="phenoConsideration_singleSubm" class="form-group shiny-input-radiogroup shiny-input-container shiny-input-container-inline" role="radiogroup" aria-labelledby="phenoConsideration_singleSubm-label">
  <label class="control-label" id="phenoConsideration_singleSubm-label" for="phenoConsideration_singleSubm">Gene-PatientPheno: Require known association of the candidate genes with the patient phenotype for pathogenicity</label>
                                                                 <div class="shiny-options-group">
                                                                 <label class="radio-inline">
                                                                 <input type="radio" name="phenoConsideration_singleSubm" value="yes" checked="checked"/>
                                                                 <span>Yes (default)</span>
                                                                 </label>
                                                                 <label class="radio-inline">
                                                                 <input type="radio" name="phenoConsideration_singleSubm" value="no"/>
                                                                 <span>No</span>
                                                                 </label>
                                                                 </div>
                                                                 </div>
                            
<hr>                    

<div class="tadSubmissionManagement">

<!-- Uploading your own TAD map -->
<div class="TADSubmission">
  <div class="form-group shiny-input-container">
    <label class="control-label" id="TADsInfo_single-label" for="TADsInfo_single">Upload TAD map</label>
    <p>To learn more about the default TAD maps for each cell type/tissue, see <a href="Supplementary_Data_1.html" target="_blank">Cell Types and Genomic data considered per Phenotype and Reference Genome</a>.</p>
    <div class="input-group">
      <label class="input-group-btn input-group-prepend">
        <span class="btn btn-default btn-file">
          Browse...
          <input id="TADsInfo_single" name="TADsInfo_single" type="file" style="position: absolute !important; top: -99999px !important; left: -99999px !important;" accept="*"/>
        </span>
      </label>
      <input type="text" class="form-control" placeholder="No file selected" readonly="readonly"/>
    </div>
    <div id="TADsInfo_single_progress" class="progress active shiny-file-input-progress">
      <div class="progress-bar"></div>
    </div>
  </div>
</div>

<button id="resetTADmap_singleSVsubm" type="button" class="action-button resetTADmapSelection resetSubmTAD">Remove selected TAD map</button>

</div>

</div>
</div>

<script>
  /*Function to expand-hidde the collapsible menu of advanced features*/
  var coll = document.getElementsByClassName("collapsibleAdvancedFeatures");
var i;

for (i = 0; i < coll.length; i++) {
  coll[i].addEventListener("click", function() {
    this.classList.toggle("active");
    var content = this.nextElementSibling;
    if (content.style.maxHeight){
      content.style.maxHeight = null;
    } else {
      content.style.maxHeight = content.scrollHeight + "px";
    } 
  });
}


  /*Function to change advanced features text depending if it is expanded or hidden*/
  const btn = document.getElementById("buttonSingleSubmAdvancedFeatures");
  btn.addEventListener("click", ()=>{

    if(btn.innerText === "Advanced Parameters [+]"){
        btn.innerText = "Advanced Parameters [-]";
    }else{
        btn.innerText= "Advanced Parameters [+]";
    }
  });
</script>
'),
                                                )
                                            ),
                                            div(class="submission",
                                                #Send request
                                                actionButton(inputId = "click",
                                                             label = "Submit",
                                                             icon("paper-plane"),
                                                             style="color: #fff; background-color: #1D3354; border-color: #467599;")
                                            )
                                        )
                                    )
                                )
                            )
                   ),
                   
                   
                   
                   tabPanel(title = "Single SV Results",
                            value = "overview",
                            icon=icon("poll"),
                            div(class="heatmapPage",
                                tableOutput(outputId = "masterSummary_result")
                            ),
                            
                            ##TO AVOID OVERWRITTING THE PLOT VARIABLE:
                            ##I need to add another outputTable for the results derived of the UsrGuide_SingleSubmission section
                            ##If don't, and I try to put all results in masterSummary_result table, the tool does not work properly, 
                            ##Because one of the two reactive events stop working
                            
                            div(class="heatmapPage",
                                tableOutput(outputId = "masterSummary_result_usrGuide_SingleSubmission")
                            ),
                            
                            div(class="heatmapPage",
                                tableOutput(outputId = "masterSummary_result_explorePreviousPatient_SingleSubmission")
                            ),
                            if (!postre_web_mode) {
                              div(class="heatmapPage",
                                  tableOutput(outputId = "masterSummary_result_MultipleSVSubmission_SingleSubmission")
                              )
                            },

                            div(class="heatmapPage",
                                uiOutput(outputId = "lazyReport_result")
                            )
                   ),
                   if (postre_web_mode) {
                     tabPanel(title = "Multiple SV Submission",
                              value = "multiple_Submission",
                              icon=icon("dna"),
                              div(style = "max-width: 850px; margin: 70px auto; padding: 0 24px; font-size: 18px; line-height: 1.6;",
                                  p("To keep the online version of POSTRE responsive for Single SV submissions and reduce the risk of overloading the server, the Multiple SV Submission Mode has been disabled."),
                                  p(
                                    tags$b("If you would like to analyse multiple SVs at once"),
                                    ", for example hundreds or thousands of SVs, please ",
                                    tags$b("install POSTRE locally on your computer"),
                                    ". Installation instructions are available on ",
                                      tags$a(
                                       href = "https://github.com/vicsanga/Postre",
                                      target = "_blank",
                                      "POSTRE GitHub page"
                                      ),
                                      "."
                                    )
                              )
                     )
                   } else {
                   tabPanel(title = "Multiple SV Submission",
                            value = "multiple_Submission",
                            icon=icon("dna"),
                            div(class="patientInputPanel",
                                includeHTML_silent("html_scripts/Multiple_SV_Submission_Interface.html"),
                                ######################
                                ## Multiple SV Input Panel
                                ######################
                                div(class="sideBarClassMultiple",
                                    div(class="formAndTitle_patient_Multiple_Input",
 
                                        HTML('<h2 id="titleSideBarPannel">Upload Multiple Structural Variants with Phenotypes</h2>'),
                                        div(class="patientMultipleFormulary",
                                            
                                            div(class="multipleSubmission",
                                                wellPanel(fileInput(
                                                  inputId = "multipleFileInfo",
                                                  label="Select File",
                                                  multiple = FALSE,
                                                  accept = "*"
                                                ))
                                            ),

                                            ##Specifying reference Genome
                                            div(class="multipleSVRefGenome",
                                                wellPanel(
                                                  selectInput(
                                                    inputId = "refGenome_MultiSV_Subm",
                                                    label = HTML('Reference genome <sup style="color: #d00; font-size: .85em; font-weight: bold;">NEW</sup>'),
                                                    choices = names(genome_builds),
                                                    selected = "hg38"
                                                  )
                                                )
                                            ),
                                            
                                            #################################
                                            ##Adding Advanced Features Menu
                                            #################################
                                            div(class="multipleSVRunMode",
                                                
                                                wellPanel(HTML('
<div class="WrapperAdvancedFeatures">
<button class="collapsibleAdvancedFeaturesMultiple" id="buttonMultipleSubmAdvancedFeatures">Advanced Parameters [+]</button>
<div class="contentAdvancedFeatures">

<!-- Include cell type agnostic prediction (WORK IN PROGRESS, reason to hide it on html)-->
  <div id="cellTypeAgnostic_multipleSubm" style="display: none;" class="form-group shiny-input-radiogroup shiny-input-container shiny-input-container-inline" role="radiogroup" aria-labelledby="cellTypeAgnostic_multipleSubm-label">
    <label class="control-label" id="cellTypeAgnostic_multipleSubm-label" for="cellTypeAgnostic_multipleSubm">Include cell type agnostic prediction <a href="CellTypeAgnosticPrediction_Expl.html" target="_blank"> (click here for +info) </a></label>
      <div class="shiny-options-group">
        <label class="radio-inline">
          <input type="radio" name="cellTypeAgnostic_multipleSubm" value="no" checked="checked"/>
            <span>No (default)</span>
            </label>
            <label class="radio-inline">
              <input type="radio" name="cellTypeAgnostic_multipleSubm" value="yes"/>
                <span>Yes</span>
                </label>
                </div>
                </div>
  <hr> 
  <!-- Selecting Running Mode -->
  <div class="form-group shiny-input-container">
    <label class="control-label" id="runMode_Multiple-label" for="runMode_Multiple">Running mode</label>
    <div>
      <select id="runMode_Multiple"><option value="Standard" selected>Standard</option>
<option value="High-Specificity">High-Specificity</option></select>
      <script type="application/json" data-for="runMode_Multiple" data-nonempty="">{"plugins":["selectize-plugin-a11y"]}</script>
    </div>
  </div>

<!-- Considering gene previous association with patient phenotype, yes or no? -->
<div id="phenoConsideration_multipleSubm" class="form-group shiny-input-radiogroup shiny-input-container shiny-input-container-inline" role="radiogroup" aria-labelledby="phenoConsideration_multipleSubm-label">
  <label class="control-label" id="phenoConsideration_multipleSubm-label" for="phenoConsideration_multipleSubm">Gene-PatientPheno: Require known association of the candidate genes with the patient phenotype for pathogenicity</label>
                                                                 <div class="shiny-options-group">
                                                                 <label class="radio-inline">
                                                                 <input type="radio" name="phenoConsideration_multipleSubm" value="yes" checked="checked"/>
                                                                 <span>Yes</span>
                                                                 </label>
                                                                 <label class="radio-inline">
                                                                 <input type="radio" name="phenoConsideration_multipleSubm" value="no"/>
                                                                 <span>No</span>
                                                                 </label>
                                                                 </div>
                                                                 </div>
                                                                 
<hr>                    

<div class="tadSubmissionManagement">

<!-- Uploading your own TAD map -->
<div class="TADSubmission">
  <div class="form-group shiny-input-container">
    <label class="control-label" id="TADsInfo_multiple-label" for="TADsInfo_multiple">Upload TAD map</label>
    <p>To learn more about the default TAD maps for each cell type/tissue, see <a href="Supplementary_Data_1.html" target="_blank">Cell Types and Genomic data considered per Phenotype and Reference Genome</a>.</p>
    <div class="input-group">
      <label class="input-group-btn input-group-prepend">
        <span class="btn btn-default btn-file">
          Browse...
          <input id="TADsInfo_multiple" name="TADsInfo_multiple" type="file" style="position: absolute !important; top: -99999px !important; left: -99999px !important;" accept="*"/>
        </span>
      </label>
      <input type="text" class="form-control" placeholder="No file selected" readonly="readonly"/>
    </div>
    <div id="TADsInfo_multiple_progress" class="progress active shiny-file-input-progress">
      <div class="progress-bar"></div>
    </div>
  </div>
</div>

<button id="resetTADmap_multipleSVsubm" type="button" class="action-button resetTADmapSelection resetSubmTAD">Remove selected TAD map</button>

</div>
                                                                 
</div>
</div>

<script>
/*Function to expand-hidde the coll2apsible menu of advanced features*/
  var coll2 = document.getElementsByClassName("collapsibleAdvancedFeaturesMultiple");
  var i;
  
  for (i = 0; i < coll2.length; i++) {
    coll2[i].addEventListener("click", function() {
      this.classList.toggle("active");
      var content = this.nextElementSibling;
      if (content.style.maxHeight){
        content.style.maxHeight = null;
      } else {
        content.style.maxHeight = content.scrollHeight + "px";
      } 
    });
}


  /*Function to change advanced features text depending if it is expanded or hidden*/
  const btn2 = document.getElementById("buttonMultipleSubmAdvancedFeatures");
  btn2.addEventListener("click", ()=>{

    if(btn2.innerText === "Advanced Parameters [+]"){
        btn2.innerText = "Advanced Parameters [-]";
    }else{
        btn2.innerText= "Advanced Parameters [+]";
    }
  });
</script>
'),
                                                )
                          
                                            ),
                                            div(class="submission",
                                                id="multipleSubm",
                                                ##Send request
                                                actionButton(inputId = "clickMultiple",
                                                             label = "Submit",
                                                             icon("paper-plane"),
                                                             style="color: #fff; background-color: #1D3354; border-color: #467599;")
                                            )
                                        )
                                    )
                                    
                                    #######END MULTIP SUBMISSION
                                    
                                )
                            )
                   )
                   },
                   
                   if (postre_web_mode) {
                     tabPanel(title = "Multiple SV Results",
                              value = "multiple_overview",
                              icon=icon("poll"),
                              div(class="previousPatientsPage",
                                  tableOutput(outputId = "master_multipleStats")
                              )
                     )
                   } else {
                     tabPanel(title = "Multiple SV Results",
                              value = "multiple_overview",
                              icon=icon("poll"),
                              ##Same format that for Explore Previous Patients Section
                              div(class="previousPatientsPage",
                                  tableOutput(outputId = "master_multipleStats")
                              )
                     )
                   },
                   
                   tabPanel(title = "Explore Previous SVs",
                            icon=icon("search"),
                            div(class="previousPatientsPage",
                                includeHTML_silent("html_scripts/ExplorePreviousPatients.html")
                            )
                   ),
                   tabPanel(title = "User Guide",
                            value = "userGuide",
                            icon=icon("info-circle"),
                            div(class="userGuidePage",
                                includeHTML_silent("html_scripts/UserGuide_page.html")
                            )
                   )
        )
    ), 
    #####################
    ##Creating App Footer
    #####################
    ##On the included script, adjust also CSS elements styling
    includeHTML_silent("html_scripts/FooterWebPage.html"),
    ## Load some javascript shiny functionalities
    useShinyjs()
  ))
}

server <- function(input, output, session){
  sessionTables <- new.env(parent = emptyenv())
  sessionTables$suffix <- NULL
  sessionImages <- new.env(parent = emptyenv())
  sessionImages$jobIds <- character()
  sessionImages$activeSource <- NULL

  session$onSessionEnded(function(){
    if(!is.null(sessionTables$suffix)){
      deleteGeneratedTables(sessionTables$suffix)
    }
    deleteImages_ForJobs(sessionImages$jobIds)
  })
  
  ####################################################
  ##Defining initial behaviour when clicking buttons
  ####################################################
  
  ######################################################################
  ##Code to reset and capture the content of the TAD selected by user
  ######################################################################

  #####################################################
  ## For SingleSV submission, with code explanation
  #####################################################
  
  #Here we create an object that stores reactive values for user selected TAD map
  # It is similar to a list, but with special capabilities for reactive programming. 
  # When you read a value from it, the calling reactive expression takes a reactive dependency on that value, 
  # and when you write to it, it notifies any reactive functions that depend on that value.
  #It contains an element that we have named data, with initial value of NULL
  #The value can be accessed as rv_singleSVsubm$data or [['data']] in a reactive context
  # https://shiny.rstudio.com/reference/shiny/0.11/reactiveValues.html
  
  rv_singleSVsubm <- reactiveValues(data = NULL) ##To track the path for the USER selected TAD map

  ##Constantly monitoring the state of the input, if it changes, it also changes the value of the variable
  observe({
    req(input$TADsInfo_single)
    rv_singleSVsubm$data <- input$TADsInfo_single
  })
  
  #It triggers the action when the reset button is actioned
  #In this case if the rest button is actioned the info of the TADinput is erased
  observeEvent(input$resetTADmap_singleSVsubm, {
    reset('TADsInfo_single')##This does not delete the cached info (only the visual appearance) so we need the next step & the object created with reactiveValues
    rv_singleSVsubm$data <- NULL
  })
  
  #################################################
  ##For MultiSV submission advanced features menu
  #################################################
  rv_multiSVsubm <- reactiveValues(data = NULL) ##To track the path for the USER selected TAD map
  
  ##Constantly monitoring the state of the input, if it changes, it also changes the value of the variable
  observe({
    req(input$TADsInfo_multiple)
    rv_multiSVsubm$data <- input$TADsInfo_multiple
  })
  
  #It triggers the action when the reset button is actioned
  #In this case if the rest button is actioned the info of the TADinput is erased
  observeEvent(input$resetTADmap_multipleSVsubm, {
    reset('TADsInfo_multiple')##This does not delete the cached info (only the visual appearance) so we need the next step & the object created with reactiveValues
    rv_multiSVsubm$data <- NULL
  })
  
  
  #############################################################
  ##Object for submission from UserGuide, ExplorePreviousPat
  #############################################################
  # rv_userGuide <- reactiveValues(data = NULL) 
  # rv_explorePreviousPat <- reactiveValues(data = NULL) 
  rv_multiSVresults <- reactiveValues(data = NULL) ##This will capture the one of the last multiSVsubmission test this
  rv_lazyReport <- reactiveValues(cache = list(),
                                  currentHtml = NULL,
                                  currentKey = NULL) ##Session-specific lazy report cache

  reset_lazyReport_cache<-function(){
    rv_lazyReport$cache<-list()
    rv_lazyReport$currentHtml<-NULL
    rv_lazyReport$currentKey<-NULL

    runjs("
      var lazyReport = document.getElementById('lazyReport_result');
      if (lazyReport) {
        lazyReport.innerHTML = '';
      }
    ")
  }

  start_new_submission<-function(reportSource){
    deleteImages_ForJobs(sessionImages$jobIds)
    sessionImages$jobIds<-character()
    sessionImages$activeSource<-reportSource
    reset_lazyReport_cache()

    tryCatch({
      deleteImages_Previous_Analyses()
    },error = function(err){
      message("POSTRE image cleanup skipped: ", conditionMessage(err))
    })
  }

  # Los fenotipos y las coordenadas se actualizan al seleccionar otro build.
  observeEvent(input$refGenome_SingleSV_Subm, {
    refGenome <- input$refGenome_SingleSV_Subm
    choices <- get_supported_phenotype_choices(refGenome)

    ##Las proximas 3 lineas Sirven para decidir qué fenotipo queda seleccionado después de cambiar el build:
    #Conserva los fenotipos seleccionados actualmente que también estén disponibles en el nuevo build.
    selected <- intersect(input$phenoPatient, unname(choices))
    # Y Si ninguno está disponible, selecciona automáticamente el primer fenotipo permitido.
    if (length(selected) == 0L) selected <- unname(choices)[1]
    updateCheckboxGroupInput(session, "phenoPatient", choices = choices,
                             selected = selected, inline = TRUE)

    # Vaciar solo las coordenadas de ejemplo, conservando las introducidas por el usuario.
    # Es decir, si NO se han modificado las coord de ejemplo al cambiar refGenome se borran, pero si se han modificado se quedan las nuevas
    if (identical(input$bp1_coord, "10355047")) {
      updateTextInput(session, "bp1_coord", value = "")
    }
    if (identical(input$bp2_coord, "98655997")) {
      updateTextInput(session, "bp2_coord", value = "")
    }
  }, ignoreInit = TRUE)

  scroll_to_lazyReport<-function(){
    session$onFlushed(function(){
      runjs("
        setTimeout(function() {
          var target = document.querySelector('#lazyReport_result .reportSection') ||
                       document.getElementById('lazyReport_result');
          if (target) {
            target.scrollIntoView({block: 'start'});
          }
        }, 50);
      ")
    }, once = TRUE)
  }

  get_lazyReport_patientResults<-function(lazyReportSource, phenotype){
    ##Recover the current submitted result. We never rebuild reports from current inputs,
    ##because the user may have changed the form after Submit.
    patientResults_Master<-NULL

    if(lazyReportSource == "single_manual"){
      patientResults_Master<-tryCatch(patientResults(), error = function(err){NULL})
    }else if(lazyReportSource == "user_guide"){
      patientResults_Master<-tryCatch(patientResults_2(), error = function(err){NULL})
    }else if(lazyReportSource == "explore_previous"){
      patientResults_Master<-tryCatch(patientResults_3(), error = function(err){NULL})
    }else if(lazyReportSource == "multiple_single"){
      patientResults_Master<-tryCatch(patientResults_4(), error = function(err){NULL})
    }else{
      return(NULL)
    }

    if(is.null(patientResults_Master)){
      return(NULL)
    }

    ##Merged multi-phenotype results keep each phenotype result as a named list entry.
    if(phenotype %in% names(patientResults_Master)){
      if(is.list(patientResults_Master[[phenotype]]) &&
         is.null(patientResults_Master[[phenotype]]$patientInfo) == FALSE){
        return(patientResults_Master[[phenotype]])
      }
    }

    ##Single-phenotype results are returned directly.
    if(is.null(patientResults_Master$patientInfo) == FALSE){
      if(patientResults_Master$patientInfo$Phenotype == phenotype){
        return(patientResults_Master)
      }
    }

    return(NULL)
  }
  
  ######################################################################
  ######################################################################
  
  observeEvent(eventExpr = input$click, {
    start_new_submission("single_manual")

    updateTabsetPanel(session, 
                      inputId = "inTabset",
                      selected = "overview")
    
    runjs('
          document.getElementById("top").scrollIntoView();
          ')
    
    runjs(
      ##En la zona donde confluyen multiples plots hay que meter el remove, para que no se solapen funciones ocultas con mismos nombres
      # "for (let el of document.querySelectorAll('.wrapperMainSingleResults')) el.style.display = 'none';"
      "for (let el of document.querySelectorAll('.wrapperMainSingleResults')) el.remove();"
    )
    
    runjs("window.scrollTo(0, 0)")
    
  })
  
  
  observeEvent(eventExpr = input$click_SingleSubmissionUserGuide, {
    start_new_submission("user_guide")
    
    updateTabsetPanel(session, 
                      inputId = "inTabset",
                      selected = "overview")
    
    runjs('
          document.getElementById("top").scrollIntoView();
          ')
    
    runjs(
      ##En la zona donde confluyen multiples plots hay que meter el remove, para que no se solapen funciones ocultas con mismos nombres
      # "for (let el of document.querySelectorAll('.wrapperMainSingleResults')) el.style.display = 'none';"
      "for (let el of document.querySelectorAll('.wrapperMainSingleResults')) el.remove();"
    )
    
  })
  
  observeEvent(eventExpr = input$clickMultiple, {
    req(!postre_web_mode)
    start_new_submission(NULL)

    updateTabsetPanel(session, 
                      inputId = "inTabset",
                      selected = "multiple_overview")
    
    runjs('
          document.getElementById("top").scrollIntoView();
          ')
    
    ###Go to the top of the page
    runjs("window.scrollTo(0, 0)")
    
    runjs(
     "for (let el of document.querySelectorAll('.wrapperMultipleSVSubmission')) el.style.display = 'none';"
      )
  })
  
  observeEvent(eventExpr = input$click_AggregatedRes_ExplorePreviousPat, {
    start_new_submission("explore_previous")
    
    updateTabsetPanel(session, 
                      inputId = "inTabset",
                      selected = "overview")
    
    runjs('
          document.getElementById("top").scrollIntoView();
          ')

    runjs(
      ##En la zona donde confluyen multiples plots hay que meter el remove, para que no se solapen funciones ocultas con mismos nombres
      # "for (let el of document.querySelectorAll('.wrapperMainSingleResults')) el.style.display = 'none';"
      "for (let el of document.querySelectorAll('.wrapperMainSingleResults')) el.remove();"
    )
    
  })
  
  observeEvent(eventExpr = input$click_AggregatedRes_MultipleSVSubmission, {
    req(!postre_web_mode)

    start_new_submission("multiple_single")
    
    updateTabsetPanel(session, 
                      inputId = "inTabset",
                      selected = "overview")
    
    runjs('
          document.getElementById("top").scrollIntoView();
          ')
    
    runjs(
      ##En la zona donde confluyen multiples plots hay que meter el remove, para que no se solapen funciones ocultas con mismos nombres
      # "for (let el of document.querySelectorAll('.wrapperMainSingleResults')) el.style.display = 'none';"
      "for (let el of document.querySelectorAll('.wrapperMainSingleResults')) el.remove();"
      
    )
    
  })
  
  ############################################################
  ####To change from footer anchor or button click to userguide
  observeEvent(input$do, {
    updateTabsetPanel(session, 
                      inputId = "inTabset",
                      selected = "userGuide")
    runjs("window.scrollTo(0, 0)")
  })
  
  observeEvent(input$done, {
    updateTabsetPanel(session, 
                      inputId = "inTabset",
                      selected = "userGuide")
    runjs("window.scrollTo(0, 0)")
  })
  
  observeEvent(input$doneMultiple, {
    updateTabsetPanel(session, 
                      inputId = "inTabset",
                      selected = "userGuide")
    runjs("window.scrollTo(0, 0)")
  })
  
  
  ##To go to the singlePage from UserGuide
  observeEvent(input$goSinglePage, {
    updateTabsetPanel(session, 
                      inputId = "inTabset",
                      selected = "SingleSubmissionTab")
    runjs("window.scrollTo(0, 0)")
  })
  
  #######################################################
  ## Computing prediction for Single Condition Submission
  #######################################################

  patientResults<-eventReactive(input$click, {
    ###Adding-Initializing waiter
    show_modal_spinner(text = HTML("Running Prediction <br>
                                   Please be patient"),
                       color="#0066ff")
    
    ##Lazy reports generate images on demand. Do not delete the shared image folder here,
    ##otherwise one session could remove another user's report images.
    
    ##Creating Input Data Frame, to carry on prediction
    patientDataCols<-c("chr_Break1","coord_Break1","chr_Break2",
                       "coord_Break2","TypeSV",
                       "Phenotype","refGenome")
    patientData<-as.data.frame(matrix(data = 0, ncol = length(patientDataCols), nrow = 1))
    colnames(patientData)<-patientDataCols
    
    ###Filling Data with input info
    ###Ensure that everything is in character format (coord if considered numeric in initial step, then error jumps, due to strsplit)
    patientData$chr_Break1<-as.character(input$bp1_chr)
    patientData$coord_Break1<-as.character(input$bp1_coord)
    
    patientData$chr_Break2<-as.character(input$bp2_chr)
    patientData$coord_Break2<-as.character(input$bp2_coord)
    
    patientData$Phenotype<-as.character(paste(input$phenoPatient, collapse = ","))
    
    patientData$TypeSV<-as.character(input$typeSV)
    
    ##Capturing runMode
    runMode_single<-as.character(input$runMode_single)
    
    ##Adding RunMode to patient Prediction info
    patientData$runMode<-runMode_single
    
    ##Adding Consideration gene-Pheno to output
    patientData$genePhenoConsideration<-as.character(input$phenoConsideration_singleSubm)
    
    ##Adding whether CellTypeAgnostic Prediction is included or NOT
    patientData$includeCellTypeAgnosticPred<-as.character(input$cellTypeAgnostic_singleSubm)
    
    ##Build selected explicitly by the user. Coordinates are never lifted over at runtime.
    patientData$refGenome<-input$refGenome_SingleSV_Subm
    
    ##Default option for ownTAD, will be changed if user uploads a TAD map
    patientData$userTADmap<-"no"##Default option, used for UCSC warning, upload TAD coord
    user_tadMapInfo<-list()##It will be kept empty unless user provides its own TADmap
    
    ##Then maybe filter output of the patientData table
    ###############################
    ## Computing Prediction
    ###############################
    
    patientResults<-list() ##It will host multiplePhenotypes predictions at once
    
    
    userTadProcessed<-FALSE ##To track if own TAD has to be processed and doing it only once
    PredictionData<-NULL ##Loaded once for this submit and released with the reactive execution
    for(patientPhenotype in input$phenoPatient){
      
      patientResults_singlePhenoPrediction<-list()
      
      ##Assigning invidivual phenotype
      patientData$Phenotype<-patientPhenotype
      
      #############################
      ## Try to get the prediction
      
      #When want to see error mssg uncomment the following line
      #patientResults<-masterWrapperSinglePrediction(patientInfo = patientInfo , minScore = minScore, highScore = highScore)
      patientResults_singlePhenoPrediction<-tryCatch({
        assert_supported_phenotypes(patientData$refGenome, patientPhenotype)
        if(is.null(PredictionData)){
          PredictionData<-load_prediction_data(CommonDataList, patientData$refGenome)
        }
        
        ## Coordinates remain in the selected build; no runtime liftOver is performed.
        ##Check if user has selected its own TAD map for the analysis
        ##When TRUE is because NO TAD map selected
        ##For between TAD map generation the reference genome is taken into consideration for chr sizes
        
        if(is.null(rv_singleSVsubm$data) == FALSE){
          ##So, user selected TAD map
          ##Check that TADmap NOT already processed
          if(userTadProcessed == FALSE){
            
            ##So, not processed yet
            ##Do processing
            
            ##Reading TAD map in bed format
            
            ##Retrieving dataframe for processing
            userTADmapMetaData<-rv_singleSVsubm$data
            userTADmap<-read.delim(file = userTADmapMetaData$datapath,
                                  header = FALSE,
                                  sep="\t",
                                  stringsAsFactors = FALSE)
            
            if(ncol(userTADmap) < 3L){
              stop("The uploaded TAD map must contain at least three columns: chr, start and end.")
            }
            userTADmap<-userTADmap[, 1:3, drop=FALSE]
            colnames(userTADmap)<-c("chr","start","end")
            ##Filter for chromosomes of interest
            patientBreakpoints<-unique(c(patientData$chr_Break1, patientData$chr_Break2))
            
            ##We are not going to use info for other chr than the ones affected by the SV
            ##If it is Translocation will be 2 but if it is INV DEL DUP, it will only be one
            ##Thus to speed computations, skiping info of non required chromosomes
            
            userTADmap<-userTADmap[userTADmap$chr %in% patientBreakpoints,,drop=FALSE]
            if(nrow(userTADmap) == 0L){
              stop("The uploaded TAD map has no domains on the chromosomes affected by this SV.")
            }
            
            
            ##Getting between TAD map
            userBetweenTADmap<-getBetweenTADmap(
              TADmap=userTADmap,
              chromosomeSizes=PredictionData$chromosomeSizes,
              refGenome=patientData$refGenome
            )
          
            ##Capturing processed information  
            user_tadMapInfo$TAD_map<-userTADmap
            user_tadMapInfo$Between_TAD_map<-userBetweenTADmap
            
            ##Recording that TAD map has already been processed
            userTadProcessed<-TRUE
          }
          
          ##To track wether user_tadMapInfo must be used or not in downstream functions
          patientData$userTADmap<-"yes"

          
        }
       
        ##If there is an error the following instruction will not be terminated
        
        patientResults_singlePhenoPrediction<-masterWrapperSinglePrediction(patientInfo = patientData , minScore = minScore, 
                                                                            highScore = highScore, runMode = runMode_single,
                                                                            user_tadMapInfo = user_tadMapInfo,
                                                                            PredictionData = PredictionData,
                                                                            lazyReportSource = "single_manual")
        ##If there was no error patientResults_singlePhenoPrediction$Status == "OK" or "OK, but NO genes associated with SV"
      },error = function(err){
        patientResults_singlePhenoPrediction$Status<-"ERROR"
        patientResults_singlePhenoPrediction$errorMessage<-conditionMessage(err)
        return(patientResults_singlePhenoPrediction)
        
      })
      
      ############################################
      #If status error, generate the error html
      #We can be more specific in the future if we are interested
      ##If status = "OK, but NO genes associated with SV" generate HTML of NO genes found associated
      
      if(patientResults_singlePhenoPrediction$Status=="ERROR"){
        #generate Error html
        ##output html in object$errorReport
        patientResults_singlePhenoPrediction<-error_Report(patientResults = patientResults_singlePhenoPrediction)
        
      }else if(patientResults_singlePhenoPrediction$Status=="OK, but NO genes associated with SV"){
        ##For any of the dev stages of the phenotype, a gene was found.
        ##If a gene had been found for at least 1 devStage, there would appear a heatmap, but here makes no sense, nothing to sho
        ##Generate report No genes found html, located in object$statusReport
        ##output html in object$noGenesFoundReport
        patientResults_singlePhenoPrediction<-noGenesFound_Report(patientResults = patientResults_singlePhenoPrediction)
        
      }
      
      patientResults[[patientPhenotype]]<-patientResults_singlePhenoPrediction
      
    }
    
    ###Merge results from the different phenotypes to create the master Output HTML
    patientResults<-mergingMultiPhenoPredictions(patientResults = patientResults, selectedPheno = input$phenoPatient, allPostreAvailablePheno = get_supported_phenotypes(patientData$refGenome))
    patientResults$refGenome<-patientData$refGenome
 
    ##Stoping waiter
    remove_modal_spinner()
    return(patientResults)
  })
  
  #########################################################################
  ## Single SV submission From User Guide
  patientResults_2<-eventReactive(input$click_SingleSubmissionUserGuide, {
    ###Adding-Initializing waiter
    show_modal_spinner(text = HTML("Running Prediction <br>
                                   Please be patient"),
                       color="#0066ff")
    
    ##Lazy reports generate images on demand. Do not delete the shared image folder here,
    ##otherwise one session could remove another user's report images.
    
    load("data/builds/hg19/examples/usrGuide_SingleSubmTable.RData")
    targetPatient<-input$singlePatientId
    filt_positive<-subset(usrGuide_SingleSubmTable, patientID == targetPatient)
    filt_positive$refGenome<-"hg19"
    ##Creating Input Data Frame, to carry on prediction
    ##Changing patientID by SV_ID for the html table output.
    patientData<-filt_positive
    colnames(patientData)<-c("chr_Break1","coord_Break1","chr_Break2",
                             "coord_Break2","TypeSV",
                             "Phenotype","SV_ID","refGenome")
    
    ##Capturing runMode
    runMode_single<-"Standard"
    
    ##Adding RunMode to patient Prediction info
    patientData$runMode<-runMode_single
    
    ##Adding Consideration gene-Pheno to output
    patientData$genePhenoConsideration<-"yes"
    
    ##Regarding submission from UserGuide No Cell Type agnostic consideration for any of them
    patientData$includeCellTypeAgnosticPred<-"no"
    
    patientData$userTADmap<-"no" ##Default option, used for UCSC warning when yes, upload TAD coord
    user_tadMapInfo<-list() ##It will be kept empty when no user provided TAD
    
    
    ###############################
    ## Computing Prediction
    ###############################
    
    patientResults<-list()
    
    
    #############################
    ## Try to get the prediction
    patientInfo<-patientData
    #When want to see error mssg uncomment the following line
    #patientResults<-masterWrapperSinglePrediction(patientInfo = patientInfo , minScore = minScore, highScore = highScore)
    patientResults<-tryCatch({
      ##If there is an error the following instruction will not be terminated
      PredictionData<-load_prediction_data(CommonDataList, patientInfo$refGenome)
      
      patientResults<-masterWrapperSinglePrediction(patientInfo = patientInfo , minScore = minScore,
                                                    highScore = highScore, runMode = runMode_single,
                                                    user_tadMapInfo = user_tadMapInfo,
                                                    PredictionData = PredictionData,
                                                    lazyReportSource = "user_guide")
      ##If there was no error patientResults$Status == "OK" or "OK, but NO genes associated with SV"
    },error = function(err){
      patientResults$Status<-"ERROR"
      patientResults$errorMessage<-conditionMessage(err)
      return(patientResults)
      
    })
    
    ############################################
    #If status error, generate the error html
    #We can be more specific in the future if we are interested
    ##If status = "OK, but NO genes associated with SV" generate HTML of NO genes found associated
    
    if(patientResults$Status=="ERROR"){
      #generate Error html
      ##output html in object$errorReport
      patientResults<-error_Report(patientResults = patientResults)
      
    }else if(patientResults$Status=="OK, but NO genes associated with SV"){
      ##For any of the dev stages of the phenotype, a gene was found.
      ##If a gene had been found for at least 1 devStage, there would appear a heatmap, but here makes no sense, nothing to sho
      ##Generate report No genes found html, located in object$statusReport
      ##output html in object$noGenesFoundReport
      patientResults<-noGenesFound_Report(patientResults = patientResults)
      
    }
    
    ##Stoping waiter
    remove_modal_spinner()

    return(patientResults)
    
  })
  
  
  #####################################################################
  ## Single Submission from the Explore Previous Patients Section
  ##We need to use the AllPatientsData dataframe used to generate those results
  patientResults_3<-eventReactive(input$click_AggregatedRes_ExplorePreviousPat, {
    
    ###Adding-Initializing waiter
    show_modal_spinner(text = HTML("Running Prediction <br>
                                   Please be patient"),
                       color="#0066ff")
    
    ##Lazy reports generate images on demand. Do not delete the shared image folder here,
    ##otherwise one session could remove another user's report images.
    
    ###############################
    ## Computing Prediction
    ###############################
    patientResults<-list()
    
    #############################
    ## Try to get the prediction
    
    ##We have error handling at two levels, the intial one, or inside the patient, for a specific phenotype (second level error)
    patientResults<-tryCatch({
      ##If there is an error the following instruction will not be terminated
      load("data/builds/hg19/examples/AllPatientsInfo.RData")
      
      ##Preparing input
      ##Handling SVID
      ##Trimws to avoid problems with spaces before or after the word
      targetPatient<-trimws(input$aggregatedResults_svID_ExplorePreviousPat)
      
      ##Filtering database patients information
      filt_InfoDBsvs<-subset(AllPatientsInfo,patientID == targetPatient )

      ##Checking data is correct
      if(nrow(filt_InfoDBsvs)!=1){
        ##For any reason there is a repeated SVID or the SVid is wrongly introduced
        ##Rise error regarding wrong input.
        ##Did you properly introduce the SV ID? Did you properly select the phenotype for the SV ID? Check and re-submit
        stop("ERROR WRONG INPUT")
      }
      patientInfo<-filt_InfoDBsvs
      
      ##Capturing runMode
      ##Adding RunMode to patient Prediction info
      patientInfo$runMode<-"Standard"
      
      ##Adding Consideration gene-Pheno to output
      patientInfo$genePhenoConsideration<-"yes"
      
      patientInfo$includeCellTypeAgnosticPred<-"no"
      
      patientInfo$userTADmap<-"no" ##Default option, used for UCSC warning when yes, upload TAD coord
      user_tadMapInfo<-list() ##It will be kept empty when no user provided TAD
      
      
      ##Changing patientID by SV_ID for the html table output.
      colnames(patientInfo)[colnames(patientInfo)=="patientID"]<-"SV_ID"
      
      ##Iterating over each phenotype
      patientAllPheno<-unlist(strsplit(x = patientInfo$Phenotype, split = ",", fixed = TRUE))
      PredictionData<-load_prediction_data(CommonDataList, patientInfo$refGenome)
      
      for(patientPhenotype in patientAllPheno){
        patientResults_singlePhenoPrediction<-list()
        
        ##Check that pheno among the ones currently accepted by POSTRE
        if(patientPhenotype %in% get_supported_phenotypes(patientInfo$refGenome)){
          ##Do prediction
          ##Assigning invidivual phenotype
          patientInfo$Phenotype<-patientPhenotype
          
          ###Running prediction
          patientResults_singlePhenoPrediction<-tryCatch({
            ##If there is an error the following instruction will not be terminated
            patientResults_singlePhenoPrediction<-masterWrapperSinglePrediction(patientInfo = patientInfo , minScore = minScore, 
                                                                                highScore = highScore, runMode = patientInfo$runMode,
                                                                                user_tadMapInfo = user_tadMapInfo,
                                                                                PredictionData = PredictionData,
                                                                                lazyReportSource = "explore_previous")
            ##If there was no error patientResults_singlePhenoPrediction$Status == "OK" or "OK, but NO genes associated with SV"
          },error = function(err){
            patientResults_singlePhenoPrediction$Status<-"ERROR"
            patientResults_singlePhenoPrediction$errorMessage<-conditionMessage(err)
            return(patientResults_singlePhenoPrediction)
            
          })
          
          ############################################
          #If status error, generate the error html
          #We can be more specific in the future if we are interested
          ##If status = "OK, but NO genes associated with SV" generate HTML of NO genes found associated
          
          if(patientResults_singlePhenoPrediction$Status=="ERROR"){
            #generate Error html
            ##output html in object$errorReport
            patientResults_singlePhenoPrediction<-error_Report(patientResults = patientResults_singlePhenoPrediction)
            
          }else if(patientResults_singlePhenoPrediction$Status=="OK, but NO genes associated with SV"){
            ##For any of the dev stages of the phenotype, a gene was found.
            ##If a gene had been found for at least 1 devStage, there would appear a heatmap, but here makes no sense, nothing to sho
            ##Generate report No genes found html, located in object$statusReport
            ##output html in object$noGenesFoundReport
            patientResults_singlePhenoPrediction<-noGenesFound_Report(patientResults = patientResults_singlePhenoPrediction)
            
          }
          
          patientResults[[patientPhenotype]]<-patientResults_singlePhenoPrediction
          
        }
      }
      
      ###Merge results from the different phenotypes to create the master Output HTML
      patientResults<-mergingMultiPhenoPredictions(patientResults = patientResults, selectedPheno = patientAllPheno, allPostreAvailablePheno = get_supported_phenotypes(patientInfo$refGenome))
      
    },error = function(err){
      patientResults$Status<-"ERROR"
      patientResults$errorMessage<-conditionMessage(err)
      return(patientResults)
      
    })
    
    ############################################
    #If status error, generate the error html
    #We can be more specific in the future if we are interested
    ##If status = "OK, but NO genes associated with SV" generate HTML of NO genes found associated
    
    if(patientResults$Status=="ERROR"){
      #generate Error html
      ##output html in object$errorReport
      patientResults<-error_Report(patientResults = patientResults)
      
    }else if(patientResults$Status=="OK, but NO genes associated with SV"){
      ##For any of the dev stages of the phenotype, a gene was found.
      ##If a gene had been found for at least 1 devStage, there would appear a heatmap, but here makes no sense, nothing to sho
      ##Generate report No genes found html, located in object$statusReport
      ##output html in object$noGenesFoundReport
      patientResults<-noGenesFound_Report(patientResults = patientResults)
      
    }
    
    ##Stoping waiter
    remove_modal_spinner()
    return(patientResults)
  })
  
  #################################################################################################
  ## Submission of single SV from the Multiple SV Submission Results Section
  ## We need to use the Dataframe generated upon loading file to run Multiple Patients Submission
  ## And to extract the defined configuration (the one in the multiple patients df)
  
  patientResults_4<-eventReactive(input$click_AggregatedRes_MultipleSVSubmission, {
    req(!postre_web_mode)

    ###Adding-Initializing waiter
    show_modal_spinner(text = HTML("Running Prediction <br>
                                   Please be patient"),
                       color="#0066ff")
    
    ##Lazy reports generate images on demand. Do not delete the shared image folder here,
    ##otherwise one session could remove another user's report images.
    
    
    ###############################
    ## Computing Prediction
    ###############################
    patientResults<-list()
    
    #############################
    ## Try to get the prediction
    ##Check if the df "multiSV_uploadedFile_AllPatientsInfo" is available here
    #When want to see error mssg uncomment the following line
    ##DF with all SV uploaded, retrieving from the previously created object when handling Multiple SV Submission
    multiSV_uploadedFile_AllPatientsInfo<-multiple_patientResults()$patientsInfo
    user_tadMapInfo<-multiple_patientResults()$user_tadMapInfo
    resultRefGenome<-multiple_patientResults()$refGenome
    
    ##We have error handling at two levels, the intial one, or inside the patient, for a specific phenotype (second level error)
    patientResults<-tryCatch({
      ##If there is an error the following instruction will not be terminated
      
      ##Preparing input
      ##Handling SVID
      ##Trimws to avoid problems with spaces before or after the word
      targetPatient<-trimws(input$aggregatedResults_svID_MultipleSVSubmission)
      
      ##Filtering database patients information
      filt_InfoDBsvs<-subset(multiSV_uploadedFile_AllPatientsInfo,patientID == targetPatient )

      ##Checking data is correct
      if(nrow(filt_InfoDBsvs)!=1){
        ##Apparently the relation sv-pheno does not exist in the database, or for any reason there is a repeated SVID or the SVid is wrongly introduced
        ##Rise error regarding wrong input.
        ##Did you properly introduce the SV ID? Did you properly select the phenotype for the SV ID? Check and re-submit
        stop("ERRORR WRONG INPUT")
      }
      patientInfo<-filt_InfoDBsvs
      
      ###
      ##Running configuration as runMode etc is already recorded on the patient Info from the multipleSV submission
      ## eg in patientInfo$runMode or patientInfo$genePhenoConsideration
      ##The stored batch row retains the reference genome selected at submission.

      ##Changing patientID by SV_ID for the html table output.
      colnames(patientInfo)[colnames(patientInfo)=="patientID"]<-"SV_ID"
      
      ##Iterating over each phenotype
      patientAllPheno<-unlist(strsplit(x = patientInfo$Phenotype, split = ",", fixed = TRUE))
      PredictionData<-load_prediction_data(CommonDataList, patientInfo$refGenome)
      
      for(patientPhenotype in patientAllPheno){
        
        patientResults_singlePhenoPrediction<-list()
        
        ##Check that pheno among the ones currently accepted by POSTRE
        if(patientPhenotype %in% get_supported_phenotypes(patientInfo$refGenome)){
          ##Do prediction
          ##Assigning invidivual phenotype
          patientInfo$Phenotype<-patientPhenotype
          
          ###Running prediction
          patientResults_singlePhenoPrediction<-tryCatch({
            
            ##If there is an error the following instruction will not be terminated
            patientResults_singlePhenoPrediction<-masterWrapperSinglePrediction(patientInfo = patientInfo , minScore = minScore,
                                                                                highScore = highScore, runMode = patientInfo$runMode,
                                                                                user_tadMapInfo = user_tadMapInfo,
                                                                                PredictionData = PredictionData,
                                                                                lazyReportSource = "multiple_single")
            ##If there was no error patientResults_singlePhenoPrediction$Status == "OK" or "OK, but NO genes associated with SV"
          },error = function(err){
            patientResults_singlePhenoPrediction$Status<-"ERROR"
            patientResults_singlePhenoPrediction$errorMessage<-conditionMessage(err)
            return(patientResults_singlePhenoPrediction)
            
          })
          
          ############################################
          #If status error, generate the error html
          #We can be more specific in the future if we are interested
          ##If status = "OK, but NO genes associated with SV" generate HTML of NO genes found associated
          
          if(patientResults_singlePhenoPrediction$Status=="ERROR"){
            #generate Error html
            ##output html in object$errorReport
            patientResults_singlePhenoPrediction<-error_Report(patientResults = patientResults_singlePhenoPrediction)
            
          }else if(patientResults_singlePhenoPrediction$Status=="OK, but NO genes associated with SV"){
            ##For any of the dev stages of the phenotype, a gene was found.
            ##If a gene had been found for at least 1 devStage, there would appear a heatmap, but here makes no sense, nothing to sho
            ##Generate report No genes found html, located in object$statusReport
            ##output html in object$noGenesFoundReport
            patientResults_singlePhenoPrediction<-noGenesFound_Report(patientResults = patientResults_singlePhenoPrediction)
            
          }
          
          patientResults[[patientPhenotype]]<-patientResults_singlePhenoPrediction
        }
      }
      
      ###Merge results from the different phenotypes to create the master Output HTML
      patientResults<-mergingMultiPhenoPredictions(patientResults = patientResults, selectedPheno = patientAllPheno, allPostreAvailablePheno = get_supported_phenotypes(patientInfo$refGenome))
      
    },error = function(err){
      patientResults$Status<-"ERROR"
      patientResults$errorMessage<-conditionMessage(err)
      return(patientResults)
      
    })
    
    ############################################
    #If status error, generate the error html
    #We can be more specific in the future if we are interested
    ##If status = "OK, but NO genes associated with SV" generate HTML of NO genes found associated
    
    if(patientResults$Status=="ERROR"){
      #generate Error html
      ##output html in object$errorReport
      patientResults<-error_Report(patientResults = patientResults)
      
    }else if(patientResults$Status=="OK, but NO genes associated with SV"){
      ##For any of the dev stages of the phenotype, a gene was found.
      ##If a gene had been found for at least 1 devStage, there would appear a heatmap, but here makes no sense, nothing to sho
      ##Generate report No genes found html, located in object$statusReport
      ##output html in object$noGenesFoundReport
      patientResults<-noGenesFound_Report(patientResults = patientResults)
      
    }

    patientResults$refGenome<-resultRefGenome
    
    ##Stoping waiter
    remove_modal_spinner()
    return(patientResults)
  })
  
  ####################################################
  ## Lazy generation of cell type-specific reports
  ####################################################
  observeEvent(input$lazy_report_click, {
    lazyClick<-input$lazy_report_click

  # Ignorar el clic si faltan datos necesarios para identificar el informe
  # o si pertenece a una pantalla cuya predicción ya fue sustituida por un nuevo Submit en esta sesión.

    if(is.null(lazyClick$reportUnit) ||
       is.null(lazyClick$job_UniCode) ||
       is.null(lazyClick$phenotype) ||
       is.null(lazyClick$source) ||
       !identical(lazyClick$source, sessionImages$activeSource)){
      return(NULL)
    }

    targetPatientResults<-get_lazyReport_patientResults(lazyReportSource = lazyClick$source,
                                                        phenotype = lazyClick$phenotype)

    if(is.null(targetPatientResults)){
      return(NULL)
    }

    ##Reject stale clicks from an old heatmap if the user has already submitted a new prediction.
    if(is.null(targetPatientResults$job_UniCode) ||
       targetPatientResults$job_UniCode != lazyClick$job_UniCode){
      return(NULL)
    }

    if(is.null(targetPatientResults$genesConditions_ToReport) ||
       !(lazyClick$reportUnit %in% targetPatientResults$genesConditions_ToReport)){
      return(NULL)
    }

    ##Record ownership before plotting so partial images are also cleaned later.
    ## Guardar en esta sesión el ID de la predicción cuyo informe se va a generar.
    ## No se crea un ID nuevo: se añade el que ya contiene targetPatientResults.
    ## unique() evita duplicarlo si se abren varios informes de la misma predicción.
    ## La lista puede contener varios IDs si un envío produce resultados para
    ## distintos fenotipos. Se registra antes de generar las imágenes para que
    ## también puedan borrarse los archivos parciales si el informe falla.
    sessionImages$jobIds<-unique(c(sessionImages$jobIds,
                                   targetPatientResults$job_UniCode))

    cacheKey<-paste(lazyClick$source,
                    lazyClick$phenotype,
                    lazyClick$job_UniCode,
                    lazyClick$reportUnit,
                    sep = "__")

    cachedReports<-rv_lazyReport$cache
    if(is.null(cachedReports[[cacheKey]]) == FALSE){
      rv_lazyReport$currentHtml<-paste0(cachedReports[[cacheKey]],
                                        "<!--",
                                        lazyClick$nonce,
                                        "-->")
      rv_lazyReport$currentKey<-cacheKey
      scroll_to_lazyReport()
      return(NULL)
    }

    show_modal_spinner(text = HTML("Generating selected report <br>
                                   Please be patient"),
                       color="#0066ff")
    on.exit(remove_modal_spinner(), add = TRUE)

    lazyReport_html<-tryCatch({
      ##Generate only the package of images required by the clicked report unit.
      suppressWarnings(
        graphicalSummary_generation(patientResults = targetPatientResults,
                                    minPathogenicScore = minScore,
                                    reportUnit_filter = lazyClick$reportUnit)
      )

      plots_regulatoryEnvironmentChanges(patientResults = targetPatientResults,
                                         reportUnit_filter = lazyClick$reportUnit)

      plots_geneSusceptibility(patientResults = targetPatientResults,
                               reportUnit_filter = lazyClick$reportUnit)

      build_lazyReport_html(patientResults = targetPatientResults,
                            reportUnit = lazyClick$reportUnit,
                            minRequiredScore = minScore)
    },error = function(err){
      paste("<div class='reportSection'>",
            "<h2>Report generation error</h2>",
            "<p>An internal error occurred during the selected report generation.</p>",
            "</div>",
            sep = "")
    })

    cachedReports[[cacheKey]]<-lazyReport_html
    rv_lazyReport$cache<-cachedReports
    rv_lazyReport$currentHtml<-paste0(lazyReport_html,
                                      "<!--",
                                      lazyClick$nonce,
                                      "-->")
    rv_lazyReport$currentKey<-cacheKey
    scroll_to_lazyReport()
  })

  ####################################################
  ## Managing, creating Output for Single Submission
  ####################################################
  #If Not Error, Normal Output. So go checking if error
  ## Igual puedo mirar aqui que objeto tiene un contenido que pertoca
  
  ##MAIN RESULTS
  #We put it the last so that it is the first thing seen upon output rendered
  
  ##they are linked to their respective table output$respectiveTable TO AVOID OVERWRITTING THE PLOT VARIABLE

  #####################################################
  ##results coming from MAIN MENU, SINGLE SUBMISSION
  
  output$masterSummary_result<-renderUI({
    req(patientResults())#evita renderizar la salida antes de que esté disponible
    HTML(patientResults()$heatmapSummary)
  })
  
  ##############################################################
  ##results coming from USER GUIDE, SINGLE SUBMISSION SECTION
  
  output$masterSummary_result_usrGuide_SingleSubmission<-renderUI({
    req(patientResults_2())
    HTML(patientResults_2()$heatmapSummary)
  })
  
  ##############################################################
  ##results coming from Explore Previous Patient single submission section
  
  output$masterSummary_result_explorePreviousPatient_SingleSubmission<-renderUI({
    req(patientResults_3())
    HTML(patientResults_3()$heatmapSummary)
  })
  
  
  #########################################################################################
  ##results coming from Multiple SV Submission Window, from the single submission section
  
  output$masterSummary_result_MultipleSVSubmission_SingleSubmission<-renderUI({
    req(!postre_web_mode)
    req(patientResults_4())
    HTML(patientResults_4()$heatmapSummary)
  })

  output$lazyReport_result<-renderUI({
    if(is.null(rv_lazyReport$currentHtml)){
      return(NULL)
    }
    HTML(rv_lazyReport$currentHtml)
  })
  
  ############################################################
  ## Computing prediction for MULTIPLE SV Submission PAGE
  ############################################################
  multiple_patientResults<-eventReactive(input$clickMultiple, {
    req(!postre_web_mode)
    submittedRefGenome<-input$refGenome_MultiSV_Subm

    if(!is.null(sessionTables$suffix)){
      deleteGeneratedTables(sessionTables$suffix)
      sessionTables$suffix <- NULL
    }
    
    show_modal_spinner(text = HTML("Running Prediction <br>
                                   Please be patient"),
                       color="#0066ff")
    
    #########################################################################################
    ## During file loading we could get an error if file not selected or format not correct
    ## So start tracking error from here
    #########################################################################################
    multiple_patientResults<-list()
    multiple_patientResults<-tryCatch({    
      multipleTablesJob_UniCode<-paste0("_",
                                        format(Sys.time(), "%Y%m%d%H%M%S"),
                                        "_",
                                        paste(sample(c(letters, LETTERS, 0:9),
                                                     size = 8,
                                                     replace = TRUE),
                                              collapse = ""))
      sessionTables$suffix <- multipleTablesJob_UniCode

      ##Retrieving dataframe for processing
      multiMetaData<-input$multipleFileInfo
      multiData<-read.delim(file = multiMetaData$datapath,
                            header = FALSE,
                            sep="\t",
                            stringsAsFactors = FALSE)

      if(ncol(multiData) != 7L){
        stop("Each row describing an SV must have exactly seven columns.", call. = FALSE)
      }
      
      colnames(multiData)<-c("chr_Break1","coord_Break1","chr_Break2",
                             "coord_Break2","TypeSV","Phenotype","patientID") ##For internal usage, patientID, for frontEnd SV_ID. To clearly show that a patient can carry multiple SVs
      
      rownames(multiData)<-multiData$patientID
      
      ######################################################################################
      ##Ensuring data in proper character format, for the coordinates, needed in character
      ######################################################################################
      multiData$chr_Break1<-as.character(multiData$chr_Break1)
      multiData$coord_Break1<-as.character(multiData$coord_Break1)
      
      multiData$chr_Break2<-as.character(multiData$chr_Break2)
      multiData$coord_Break2<-as.character(multiData$coord_Break2)
      ##Capturing runMode
      runMode_Multiple<-as.character(input$runMode_Multiple)
      
      ##############################
      ## Multiple Patient Analysis
      ##############################
      multiSV_uploadedFile_AllPatientsInfo<-multiData
      
      ##Adding RunMode info
      multiSV_uploadedFile_AllPatientsInfo$runMode<-runMode_Multiple
      
      ##Adding Consideration gene-Pheno to output
      multiSV_uploadedFile_AllPatientsInfo$genePhenoConsideration<-as.character(input$phenoConsideration_multipleSubm)
      
      ##Adding Consideration on whether include CellTypeAgnostic prediction or not
      multiSV_uploadedFile_AllPatientsInfo$includeCellTypeAgnosticPred<-as.character(input$cellTypeAgnostic_multipleSubm)

      ## Normaliza los nombres de los fenotipos introducidos por el usuario al formato interno de POSTRE.
      multiSV_uploadedFile_AllPatientsInfo$Phenotype<-vapply(
        as.character(multiSV_uploadedFile_AllPatientsInfo$Phenotype),
        normalize_phenotype_field,
        character(1)
      )
      
      ##A batch has one explicit build; POSTRE does not lift coordinates at runtime.
      batchRefGenome<-submittedRefGenome
      multiSV_uploadedFile_AllPatientsInfo$refGenome<-batchRefGenome

      PredictionData<-load_prediction_data(CommonDataList, batchRefGenome)
      
      ##Default option for ownTAD, will be changed if user uploads a TAD map
      multiSV_uploadedFile_AllPatientsInfo$userTADmap<-"no"##Default option, used for UCSC warning, upload TAD coord
      user_tadMapInfo<-list()##It will be kept empty unless user provides its own TADmap
      
      ###############################
      ## Computing Prediction
      all_patientResults<-list()
      
      ###Adding Prediction Progress bar
      ##The class of the notifier is 'shiny-notification' important to relocate it with css
      withProgress(message = 'Working on Structural Variant Nr', value = 0, {
        
        # Number of times we'll go through the loop
        n <- nrow(multiSV_uploadedFile_AllPatientsInfo)##max Number. Required for visual progress bar to know proportional size of iterations
        
        ###Tracker variables
        nPatient<-0  ##Tracking Status
        cohortTractablePhenos<-character() ##To track patient provided phenotypes, only sections related to patient phenotypes will be shown. No sense on showing cardiovascular, if no cardiovascular.
        ##Phenos considered when we also have data form them (eg if patient limb but yet no limb data also not section)
        
        userTadProcessed<-FALSE ##To track if own TAD has to be processed and doing it only once 
        start.time<-Sys.time()
        for(patient in rownames(multiSV_uploadedFile_AllPatientsInfo)){
          
          nPatient<-nPatient+1
          # cat("n Structural Variant: ",nPatient,"\n") # No need for prints in the GUI, the progress is shown in the progressBar. In this way, the URL is kept in the terminal, and can be easily found by the user again in case the browser is closed
          
          # Increment the progress bar, and update the detail text.
          ##This line is specific for the shiny html progressbar, for local running makes no sense
          incProgress(1/n, detail = paste(" ", nPatient))
          
          ########################################
          ## Selecting Patient Info
          patientInfo<-multiSV_uploadedFile_AllPatientsInfo[patient,]
          
          
          all_patientPheno<-unlist(strsplit(x = patientInfo$Phenotype, split = ",", fixed = TRUE))
          
          for(pheno in all_patientPheno){
            
            ##If pheno among the ones considered in the app, run prediction
            if(pheno %in% get_supported_phenotypes(batchRefGenome)){
              ############################
              ## Carrying prediction #####
              ############################
              cohortTractablePhenos<-c(cohortTractablePhenos, pheno)##We track this phenotype, and we will provide information for it in the multi pat section
      
              patientResults<-list()
              
              patientResults<-tryCatch({
                
                ##Check if user has selected its own TAD map for the analysis
                ##When TRUE is because NO TAD map selected
                ##For between-TAD generation, chromosome sizes come from the selected build.
                
                if(is.null(rv_multiSVsubm$data) == FALSE){
                  
                  ##So, user selected TAD map
                  ##Check that TADmap NOT already processed
                  if(userTadProcessed == FALSE){
                    
                    ##So, not processed yet
                    ##Do processing
                    
                    ##Reading TAD map in bed format
                    ##Retrieving dataframe for processing
                    userTADmapMetaData<-rv_multiSVsubm$data
                    userTADmap<-read.delim(file = userTADmapMetaData$datapath,
                                           header = FALSE,
                                           sep="\t",
                                           stringsAsFactors = FALSE)
                    
                    if(ncol(userTADmap) < 3L){
                      stop("The uploaded TAD map must contain at least three columns: chr, start and end.")
                    }
                    userTADmap<-userTADmap[, 1:3, drop=FALSE]
                    colnames(userTADmap)<-c("chr","start","end")
                    ##Filter for chromosomes of interest
                    ## Consider all chr among all patients
                    patientBreakpoints<-unique(c(multiSV_uploadedFile_AllPatientsInfo$chr_Break1,
                                                 multiSV_uploadedFile_AllPatientsInfo$chr_Break2))
                    
                    ##Thus to speed computations, skiping info of non required chromosomes
                    
                    userTADmap<-userTADmap[userTADmap$chr %in% patientBreakpoints,,drop=FALSE]
                    if(nrow(userTADmap) == 0L){
                      stop("The uploaded TAD map has no domains on chromosomes represented in this batch.")
                    }
                    
                    ##Getting between TAD map
                    userBetweenTADmap<-getBetweenTADmap(
                      TADmap=userTADmap,
                      chromosomeSizes=PredictionData$chromosomeSizes,
                      refGenome=batchRefGenome
                    )
                    
                    ##Capturing processed information  
                    user_tadMapInfo$TAD_map<-userTADmap
                    user_tadMapInfo$Between_TAD_map<-userBetweenTADmap
                    
                    ##Recording that TAD map has already been processed
                    userTadProcessed<-TRUE
                  }
                  
                  ##To track whether user_tadMapInfo must be used or not in downstream functions
                  patientInfo$userTADmap<-"yes"
                  
                  ##Updating patientInfo with userTADmap "yes", so that it is clarified that the user tad map has been used for the prediction
                  multiSV_uploadedFile_AllPatientsInfo$userTADmap<-"yes" 
                }
                
                ##Working on each pheno separately, running prediction
                monoPheno_patientInfo<-patientInfo
                monoPheno_patientInfo$Phenotype<-pheno 
                
                ##If there is an error the following instruction will not be terminated
                ##In multiple screening we do not generate graphics,so only master_scoring_function used, and not the wrapper for graphics one
                patientResults<-master_scoring_function(patientInfo = monoPheno_patientInfo, runMode = runMode_Multiple, user_tadMapInfo=user_tadMapInfo, PredictionData = PredictionData)
                ##If there was no error patientResults$Status == "OK" or "OK, but NO genes associated with SV"
              },error = function(err){
                patientResults$Status<-"ERROR"
                patientResults$errorMessage<-conditionMessage(err)
                return(patientResults)
                
              })
              
              ################################################
              ## Storaging Results per Patient & Phenotype
              ################################################
              ##To avoid the object size to be unnecessary huge, only mantain strictly necessary info
              ##We can maybe even simplify this more by using the matrix behind heatmap
              ##but let's see for now how it goes
              patientResults$resultsPerPhase_secondaryInfo<-NULL
              patientResults$genomeBrowser_links<-NULL
              patientResults$allAffectedGenes_positionalInfo<-NULL
              patientResults$MasterEnh_map<-NULL
              patientResults$resultsPerPhase<-NULL
              
              all_patientResults[[patient]][[pheno]]<-patientResults 
            } 
            
          }
          
        }
        end.time<-Sys.time()
        time.taken <- end.time - start.time
        
        ###################################################
        ## Parsing Patient Results Once Prediction is done
        ###################################################
        cohortTractablePhenos<-unique(cohortTractablePhenos)##Phenos that have appeared on the patients, and that we can predict impact
        ##For the phenos that appear in the patients
        
        cohort_results<-cohortResults_Parser(minScore = minScore, all_patientResults = all_patientResults,
                                             consideredPheno = cohortTractablePhenos,
                                             discardRelevantByBrokenGene = FALSE,
                                             AllPatientsInfo = multiSV_uploadedFile_AllPatientsInfo)

        # browser() ##To store some table output
        # candidateGenesInfo<-cohort_results$candidateGenesInfo
        # And now save object
        
        #########################################
        ## Generating HTML from Parsed results
        #########################################
        
        multiple_patientResults$html_recurrency<-multipleStats_htmlGeneration(cohort_results = cohort_results, 
                                                                              consideredPheno = cohortTractablePhenos,
                                                                              ids_append=multipleTablesJob_UniCode,
                                                                              AllPatientsInfo = multiSV_uploadedFile_AllPatientsInfo,
                                                                              explPreviousPatSection = FALSE)
      })
      
      #############################################################################
      #############################################################################
      ##anyadir resultados de pacientes para los tests, para ver que el correo depende del input
      multiple_patientResults$patientSpecificResults<-all_patientResults
      
      ##Store the final results with patient coordinates in the selected build.
      multiple_patientResults$patientsInfo<-multiSV_uploadedFile_AllPatientsInfo
      
      ##If the code reaches this point, no global error, due to file format or anything arised
      multiple_patientResults$Status<-"OK"
      
      ##Adding the userTADinfo since it will be used in the MultiSVsubmission results page
      multiple_patientResults$user_tadMapInfo<-user_tadMapInfo
      
      ##Unique suffix used by the Multiple SV downloadable tables for this submit
      multiple_patientResults$tablesJob_UniCode<-multipleTablesJob_UniCode

      ##Lets assign to the variable associated with tryCatch (variable<-tryCatch) the content of interest: 
      ##In this case, the multiple_patientResults object
      ##We do that by just printing its content. However, for the error we need to return the object
      ## Ceck script testingTryCatch.R
      
      multiple_patientResults
      
    },error = function(err){
      ##A global error arised (not during the processing of a particular SV)
      if(!is.null(sessionTables$suffix)){
        deleteGeneratedTables(sessionTables$suffix)
        sessionTables$suffix <- NULL
      }
      multiple_patientResults$Status<-"ERROR"
      multiple_patientResults$errorMessage<-conditionMessage(err)
      multiple_patientResults<-error_Report_multiSVsubm(multiple_patientResults = multiple_patientResults)
      
      ##We need to return the error report
      return(multiple_patientResults)
    })

    multiple_patientResults$refGenome<-submittedRefGenome
    
    ##Stoping waiter AND Returning results
    remove_modal_spinner()
    return(multiple_patientResults)
    
  })
  
  
  #######################################################
  ## Managing, creating Output for Multiple Submission
  #######################################################
  
  output$master_multipleStats<-renderUI({
    req(!postre_web_mode)

    if(multiple_patientResults()$Status == "OK"){
      HTML(multiple_patientResults()$html_recurrency)
      
    }else if(multiple_patientResults()$Status == "ERROR"){
      HTML(multiple_patientResults()$errorReport)
    }
  })
  
  
}
shinyApp(ui = ui, server = server)
