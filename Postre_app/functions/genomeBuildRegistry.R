################################################################################
## POSTRE genome-build and phenotype capability registry
################################################################################

#En genomeBuildRegistry.R en algun moment del upgrade, no sols nhi habran diferencies de fenotipos disponibles per genome build sino tambe de cell types, i.e. En hg38 hi han més subtipos... Per tant tindre que ajustar este còdig. 
#Tal vez hacer para que de manera autonoma el codigo detecte que esta disponible para cada genome build, de manera analoga a como hago en dataLoaders para decidir si el ucsc link está disponible o no
#Puedo tener un registro en un fichero txt con los phase names en el directorio de cada fenotipo y que cargue eso, o simplemente tener este script bien documentado y que actue de registro

postre_phenotypes <- list(
  #Los nombres de cada sublista son los formated phenotypes que se usan internamente, y el valor del label la etiqueta visible en el Single SV menu
  head_neck = list(
    label = "Head & Neck",
    phases = c("NeuralCrestEarly", "NeuralCrestLate", "PalateCS20")
  ),
  cardiovascular = list(
    label = "Cardiovascular",
    phases = c("day5", "day7", "day15", "day80")
  ),
  limbs = list(
    label = "Limbs",
    phases = c("EmbryonicLimb1", "EmbryonicLimb2")
  ),
  neurodevelopmental = list(
    label = "Neurodevelopmental",
    phases = c("PfcGw15", "PfcGw18")
  ),
  vision_eye = list(
    label = "Vision-Eye",
    phases = c("Retina", "RPE")
  ),
  liver_biliary_system = list(
    label = "Liver - Biliary System",
    phases = c("AdultLiver")
  ),
  pituitary = list(
    label = "Pituitary",
    phases = c("NormalPituitary", "NormalPituitary2")
  )
)

genome_builds <- list(
  hg19 = list(
    ucsc_db = "hg19",
    supported_phenotypes = names(postre_phenotypes)
  ),
  hg38 = list(
    ucsc_db = "hg38",
    supported_phenotypes =  names(postre_phenotypes)
  )
)

normalize_phenotype <- function(phenotype) {
  invalid <- setdiff(unique(phenotype), names(postre_phenotypes))
  if (length(invalid) > 0L) {
    stop(
      "Phenotype(s) not available: ", paste(invalid, collapse = ", "),
      ". Available phenotype IDs: ",
      paste(names(postre_phenotypes), collapse = ", "),
      call. = FALSE
    )
  }
  phenotype
}

normalize_phenotype_field <- function(phenotype_field) {
  if (length(phenotype_field) != 1L || is.na(phenotype_field) ||
      !nzchar(trimws(as.character(phenotype_field)))) {
    stop("Each structural variant must provide at least one phenotype.",
         call. = FALSE)
  }
  phenotypes <- strsplit(
    as.character(phenotype_field), split = ",", fixed = TRUE
  )[[1]]
  phenotypes <- normalize_phenotype(phenotypes)
  if (any(is.na(phenotypes)) || any(!nzchar(phenotypes))) {
    stop("Phenotype lists cannot contain empty values.", call. = FALSE)
  }
  paste(phenotypes, collapse = ",")
}

get_supported_phenotypes <- function(refGenome = "hg19") {
  genome_builds[[refGenome]]$supported_phenotypes
}

get_supported_phenotype_choices <- function(refGenome = "hg19") {
  # Obtiene los identificadores internos disponibles para el build, por ejemplo "head_neck".
  ids <- get_supported_phenotypes(refGenome)
  # Recupera la etiqueta visible de cada identificador, por ejemplo "Head & Neck".
  labels <- vapply(postre_phenotypes[ids], `[[`, character(1), "label")
  # Crea las opciones para Shiny: el usuario ve la etiqueta, pero el input devuelve el identificador interno.
  stats::setNames(ids, labels)
}

# normalize_phenotype() comprueba que sean IDs conocidos por POSTRE;
# assert_supported_phenotypes() comprueba además que estén disponibles para el build seleccionado.
assert_supported_phenotypes <- function(refGenome, phenotypes) {
  phenotypes <- normalize_phenotype(phenotypes)
  invalid <- setdiff(unique(phenotypes), get_supported_phenotypes(refGenome))
  if (length(invalid) > 0L) {
    stop(
      "Phenotype(s) not available for ", refGenome,
      ": ", paste(invalid, collapse = ", "), ". Available phenotypes: ",
      paste(get_supported_phenotypes(refGenome), collapse = ", "),
      call. = FALSE
    )
  }
  invisible(phenotypes)
}

get_phenotype_config <- function(phenotype, refGenome = "hg19") {
  phenotype <- normalize_phenotype(phenotype)[1]
  assert_supported_phenotypes(refGenome, phenotype)
  config <- postre_phenotypes[[phenotype]]
  if (is.null(config)) {
    stop("Unknown POSTRE phenotype: '", phenotype, "'.", call. = FALSE)
  }
  config$id <- phenotype ##This is what downstream is also referred to as formatedPhenotype 
  config
}
