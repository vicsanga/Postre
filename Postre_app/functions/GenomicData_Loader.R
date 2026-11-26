################################################################################
## Genomic data loader (build-aware compatibility interface)
################################################################################

#Returns the names of the different cell types/dev stages considered per phenotype (taking into account the refGenome)
retrieve_phenoPhasesList <- function(includesCellTypeAgnosticPred,
                                     refGenome = "hg19") {
  phenotype_ids <- get_supported_phenotypes(refGenome)
  ##postre_phenotypes se define en genomeBuildRegistry.R, que metaFunctionLoad.R carga antes que este script.
  pheno_Phases <- lapply(postre_phenotypes[phenotype_ids], `[[`, "phases")
  if (tolower(includesCellTypeAgnosticPred) == "yes") {
    pheno_Phases <- lapply(pheno_Phases, function(phases) {
      c(phases, "CellTypeAgnostic")
    })
  }
  pheno_Phases
}

## genomic_data_loader() devuelve directamente la lista generada por
## load_phenotype_data(), que contiene:
##
## - Master_GeneExpression
## - MasterEnh_map
## - Master_RegulatoryDomains
## - phasesVector
## - formatedPhenotype
## - genomeBrowser_links
##
## No necesita usar return() porque load_phenotype_data() es la última
## expresión evaluada por la función.
##
## En la versión anterior, un gran bloque if/else seleccionaba el fenotipo
## y cargaba directamente rutas específicas de hg19.
##
## En la versión actual, genomic_data_loader() delega la carga en
## load_phenotype_data(), que selecciona los recursos según el fenotipo
## y el build. La expresión génica se carga desde los datos comunes,
## mientras que los enhancers, los dominios regulatorios y los enlaces
## UCSC se cargan desde el build correspondiente.
##
## La lista conserva los seis elementos de la versión anterior.
##Nota extra: load_phenotype_data() está definida en Postre_app/functions/dataLoaders.R
##Y ese archivo se carga desde source(file = "functions/dataLoaders.R", local = TRUE) en Postre_app/scripts_To_Load_Data/metaFunctionLoad.R, antes de cargar GenomicData_Loader.R.
genomic_data_loader <- function(patientPheno, includeCellTypeAgnostic,
                                refGenome = "hg19") {
  load_phenotype_data(
    refGenome = refGenome,
    phenotype = patientPheno,
    includeCellTypeAgnostic = includeCellTypeAgnostic
  )
}
