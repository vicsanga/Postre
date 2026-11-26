###################################
## Error Report: Something failed
###################################

html_escape_postre <- function(text) {
  text <- gsub("&", "&amp;", text, fixed = TRUE)
  text <- gsub("<", "&lt;", text, fixed = TRUE)
  text <- gsub(">", "&gt;", text, fixed = TRUE)
  text <- gsub('"', "&quot;", text, fixed = TRUE)
  text
}

postre_public_error_message <- function(message) {
  if (is.null(message) || length(message) != 1L || is.na(message) ||
      !nzchar(message)) {
    return("")
  }

  #safe_patterns funciona como una lista permitida de errores controlados que se pueden mostrar al usuario.
  #Cada patrón identifica el comienzo de un mensaje esperado.
  safe_patterns <- c(
    "^Unsupported reference genome:",
    "^refGenome must identify",
    "^Phenotype\\(s\\) not available",
    "^Each structural variant must provide",
    "^Phenotype lists cannot contain",
    "^Breakpoint [12] ",
    "^For an inversion, deletion or duplication",
    "^Breakpoint 1 must be smaller",
    "^The uploaded TAD map",
    "^userTADmap ",
    "^Each row describing an SV must have exactly seven columns",
    "^A POSTRE cohort must contain exactly one reference genome"
  )

  #Lo siguiente comprueba si el mensaje coincide con alguno de los patrones:
  #Si coincide, se considera un error controlado y puede mostrarse
  #Si no coincide, devuelve "" y oculta el detalle técnico al usuario
  if (!any(vapply(safe_patterns, grepl, logical(1), x = message))) {
    return("")
  }
  #Lo siguiente hace que se "escapen" caracteres HTML para impedir que el texto del error sea interpretado como HTML.
  html_escape_postre(message)
}

error_Report<-function(patientResults){
  details <- ""
  public_message <- postre_public_error_message(patientResults$errorMessage)
  if (nzchar(public_message)) {
    details <- paste0(
      "<p style='font-size:18px'><b>Diagnostic:</b> ",
      public_message,
      "</p>"
    )
  }

  report <- paste0(
    "<html><body><div class='wrapperMainSingleResults'>",
    "<h1>Unable to terminate the prediction</h1>",
    "<p style='font-size:25px' align='justify'>A problem occurred while predicting the impact of the structural variant. Please check that the data provided is correct.</p>",
    details,
    "<p style='font-size:25px' align='justify'>Visit the User Guide if you have any doubt. If the problem persists, contact postre.radaiglesiaslab@gmail.com.</p>",
    "</div></body></html>"
  )

  patientResults$errorReport <- report
  patientResults$heatmapSummary <- report
  patientResults
}
