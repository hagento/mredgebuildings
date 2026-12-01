#' Read EIA floor space surveys
#'
#' Total floor space of the United States from the Commercial Buildings Energy
#' Consumption Survey (CBECS) and the Residential Energy Consumption Survey
#' (RECS) of the U.S. Energy Information Administration (EIA).
#'
#' Source files are named \code{<survey>_<year>_<table>}. The mapping
#' \code{tableMapping_EIA.csv} specifies where the national total is found in
#' each table.
#'
#' @source https://www.eia.gov/consumption/commercial/
#' @source https://www.eia.gov/consumption/residential/
#'
#' @returns MAgPIE object with total floor space in million m2
#'
#' @author Hagen Tockhorn
#'
#' @importFrom readxl read_excel
#' @importFrom madrat toolGetMapping
#' @importFrom dplyr %>% inner_join mutate select .data
#' @importFrom quitte as.quitte
#' @importFrom magclass as.magpie
#' @export

readEIA <- function() {

  # PARAMETERS -----------------------------------------------------------------

  surveyMap <- c(CBECS = "commercial",
                 RECS  = "residential")

  # conversion to million ft2
  unitFactor <- c("million ft2" = 1,
                  "billion ft2" = 1000)

  # <survey>_<year>_<table>.<extension>
  filePattern <- "^(CBECS|RECS)_(\\d{4})_(.+)\\.xlsx?$"

  # million ft2 -> million m2
  ft2ToM2 <- 0.09290304


  # FUNCTIONS ------------------------------------------------------------------

  # read total floor space from a survey table
  readTotal <- function(file, label, position) {
    pattern <- paste0("^(", label, ")[ .]*(\\d|$)")

    data <- read_excel(file, col_names = FALSE, col_types = "text", .name_repair = "minimal")
    row <- grep(pattern, trimws(data[[1]]), ignore.case = TRUE)[1]
    values <- unlist(data[row, -1])

    as.numeric(gsub(",", "", values[position]))
  }


  # READ-IN DATA ---------------------------------------------------------------

  tableMap <- toolGetMapping("tableMapping_EIA.csv",
                             type  = "sectoral",
                             where = "mredgebuildings")

  files <- list.files(pattern = filePattern)


  # PROCESS DATA ---------------------------------------------------------------

  data <- data.frame(file   = files,
                     survey = sub(filePattern, "\\1", files),
                     period = as.integer(sub(filePattern, "\\2", files)),
                     table  = sub(filePattern, "\\3", files)) %>%
    inner_join(tableMap, by = c("survey", "table"))

  data$value <- unlist(Map(readTotal, data$file, data$label, data$position))

  data %>%
    mutate(region   = "USA",
           variable = surveyMap[.data$survey],
           value    = .data$value * unitFactor[.data$unit] * ft2ToM2,
           unit     = "Mm2") %>%
    select("region", "period", "variable", "value") %>%
    as.quitte() %>%
    as.magpie()
}
