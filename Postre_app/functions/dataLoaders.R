################################################################################
#### Build-aware POSTRE data loaders
################################################################################

load_common_data <- function() {
  load("data/common/general/cell_hi_scores.RData")
  load("data/common/general/cell_triploSens_scores.RData")
  load("data/common/general/clingen_hi_scores.RData")
  load("data/common/general/Huang_hi_scores.RData")
  load("data/common/general/nature_lof_scores.RData")
  load("data/common/general/RTS_PolyC_score.RData")
  load("data/common/general/TauExp_Scores.RData")

  load("data/common/general/gene_fenotipe_basedOn_hpoAndOmim.RData")
  humanBased_genePhenotype <- gene_fenotipe_table

  load("data/common/general/gene_fenotipe_basedOn_mgi_and_MP.RData")
  miceBased_genePhenotype <- gene_fenotipe_table

  list(
    cellInfo_hi = cellInfo_hi,
    cellInfo_triploSens = cellInfo_triploSens,
    clinGen_hiInfo = clinGen_hiInfo,
    huangScores = huangScores,
    humanBased_genePhenotype = humanBased_genePhenotype,
    miceBased_genePhenotype = miceBased_genePhenotype,
    nature_lof_scores = nature_lof_scores,
    rts_allGenes = rts_allGenes,
    tau_exp_scores = tau_exp_scores
  )
}

load_genome_data <- function(refGenome = "hg19") {
  load(file.path(
    "data", "builds", refGenome, "genome", "genesAnnotation.RData"
  ))
  load(file.path(
    "data", "builds", refGenome, "genome", "centromerePositions.RData"
  ))
  chromosomeSizes <- read.delim(
    file.path("data", "builds", refGenome, "genome", "chrom.sizes"),
    header = FALSE,
    stringsAsFactors = FALSE,
    sep = "\t"
  )
  colnames(chromosomeSizes) <- c("chr", "size")

  list(
    refGenome = refGenome,
    gtf_annotation = gtf_annotation,
    centromerePos = centromerePos,
    chromosomeSizes = chromosomeSizes
  )
}

load_prediction_data <- function(CommonDataList, refGenome = "hg19") {
  GenomeData <- load_genome_data(refGenome)
  c(
    CommonDataList,
    list(
      gtf_annotation = GenomeData$gtf_annotation,
      centromerePos = GenomeData$centromerePos,
      chromosomeSizes = GenomeData$chromosomeSizes,
      refGenome = GenomeData$refGenome
    )
  )
}

load_phenotype_data <- function(refGenome, phenotype,
                                includeCellTypeAgnostic = "no") {
  config <- get_phenotype_config(phenotype, refGenome)

  load(file.path(
    "data", "common", "phenotypes", config$id, "gene_expression.RData"
  ))
  load(file.path(
    "data", "builds", refGenome, "phenotypes", config$id,
    "Master_EnhMap.RData"
  ))
  load(file.path(
    "data", "builds", refGenome, "phenotypes", config$id,
    "Master_RegulatoryDomains.RData"
  ))

  phasesVector <- config$phases
  if (includeCellTypeAgnostic == "yes") {
    phasesVector <- c(phasesVector, "CellTypeAgnostic")
    names(Master_regulatoryDomains_list$TADs)[
      names(Master_regulatoryDomains_list$TADs) == "phaseFree"
    ] <- "CellTypeAgnostic"
    names(Master_regulatoryDomains_list$betweenTADs)[
      names(Master_regulatoryDomains_list$betweenTADs) == "phaseFree"
    ] <- "CellTypeAgnostic"
  }
  genomeBrowser_links <- data.frame(
    Phenotype = character(),
    Stage = character(),
    SessionId = character(),
    SessionLinkBaseName = character(),
    stringsAsFactors = FALSE
  )
  ucscLinksPath <- file.path(
    "data", "builds", refGenome, "phenotypes", config$id,
    "UCSC_links.tab"
  )
  if (file.exists(ucscLinksPath)) {
    genomeBrowser_links <- read.delim(
      ucscLinksPath,
      sep = "\t",
      header = FALSE,
      stringsAsFactors = FALSE
    )
    colnames(genomeBrowser_links) <- c(
      "Phenotype", "Stage", "SessionId", "SessionLinkBaseName"
    )
  }

  list(
    Master_GeneExpression = Master_GeneExpression,
    MasterEnh_map = MasterEnh_map,
    Master_RegulatoryDomains = Master_regulatoryDomains_list,
    phasesVector = phasesVector,
    formatedPhenotype = config$id,
    genomeBrowser_links = genomeBrowser_links
  )
}
