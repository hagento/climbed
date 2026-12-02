#' Initialize Degree Days Calculation
#'
#' Initiates the calculation of degree days for a single scenario, model, and time period.
#' The calculation is split into yearly periods to improve computational stability.
#' Years are processed in parallel (forked processes) if multiple CPUs are available,
#' see \code{\link{nParallelYears}}.
#'
#' @param fileMapping A named list containing file paths and metadata. Expected elements include:
#'   \describe{
#'     \item{tas}{Path to temperature data file.}
#'     \item{rsds}{Path to solar radiation data file (required if \code{bait} is TRUE).}
#'     \item{sfcwind}{Path to surface wind data file (required if \code{bait} is TRUE).}
#'     \item{huss}{Path to humidity data file (required if \code{bait} is TRUE).}
#'     \item{start}{Start year of the time period.}
#'     \item{end}{End year of the time period.}
#'     \item{rcp}{RCP scenario identifier.}
#'     \item{gcm}{GCM model identifier.}
#'   }
#' @param pop \code{character} filename of annual population data.
#' @param ssp \code{character} SSP scenario.
#' @param bait \code{logical} indicating whether to use raw temperature or BAIT as ambient temperature.
#' @param tLim \code{numeric} Temperature limits for degree day calculations.
#' @param hddcddFactor \code{data.frame} containing pre-computed degree days.
#' @param wBAIT \code{numeric} (Optional) Weights for BAIT adjustments. Default is \code{NULL}.
#' @param globalPars \code{logical} indicating whether to use global or gridded BAIT parameters.
#' @param noCC \code{logical} indicating whether to compute a no-climate-change scenario.
#'        If \code{TRUE}, the function will calculate degree days assuming constant climate conditions.
#'        Default is \code{FALSE}.
#' @param gridDataDir \code{character} (Optional) path to directory where grid data files will be stored
#'        when \code{noCC} is \code{TRUE}. Required when calculating no-climate-change scenarios.
#'        Default is \code{NULL}.
#' @param runTag \code{character} (Optional) A unique identifier tag for temporary files.
#' @param nParallel \code{integer} (Optional) number of years processed in parallel.
#'        If \code{NULL} (default), it is derived from the CPUs and memory allocated by SLURM.
#'
#' @returns \code{data.frame} containing annual degree days.
#'
#' @author Hagen Tockhorn
#'
#' @importFrom dplyr mutate
#' @importFrom magrittr %>%
#'
#' @export

initCalculation <- function(fileMapping,
                            pop,
                            ssp,
                            bait,
                            tLim,
                            hddcddFactor,
                            wBAIT = NULL,
                            globalPars = TRUE,
                            noCC = FALSE,
                            gridDataDir = NULL,
                            runTag = NULL,
                            nParallel = NULL) {

  # ensure parameters of type logical are correctly passed
  bait       <- as.logical(bait)
  globalPars <- as.logical(globalPars)
  noCC       <- as.logical(noCC)

  # extract filenames
  fileNames <- c("tas" = fileMapping[["tas"]],
                 "gcm" = fileMapping[["gcm"]])
  if (bait) {
    fileNames <- c(
      fileNames,
      "rsds" = fileMapping[["rsds"]],
      "sfc"  = fileMapping[["sfcwind"]],
      "huss" = fileMapping[["huss"]]
    )
  }

  # extract temporal interval
  yStart <- fileMapping[["start"]] %>% as.numeric()
  yEnd   <- fileMapping[["end"]] %>% as.numeric()

  # extract RCP scenario + model
  rcp   <- fileMapping[["rcp"]] %>% unique()
  model <- fileMapping[["gcm"]] %>% unique()


  # number of years processed in parallel
  years     <- seq(yStart, yEnd)
  nParallel <- nParallelYears(nParallel, nYears = length(years))

  # configure terra memory limits for parallel processes
  configureTerra(nParallel)


  # read country masks
  countries <- importData(subtype = "countrymasks-fractional_30arcmin.nc") %>%
    prepMask()

  # read in population data, fill years not covered (e.g. scenario years before 2022) with historical data
  pop <- importData(pop) %>%
    fillPopulation(years = years) %>%
    cellValues(countries)


  baitPars <- NULL

  if (isTRUE(bait)) {
    if (isFALSE(globalPars)) {
      # gridded bait regression parameters (loaded into memory to be shared by parallel processes)
      baitPars <- computeBAITpars() %>%
        terra::toMemory()
    } else {
      # load default global parameters
      paramsMap <- read.csv2(getSystemFile("extdata", "mappings", "cfacBAITpars.csv",
                                           package = "climbed"))

      baitPars <- setNames(lapply(paramsMap$value, function(x) eval(parse(text = x))),
                           paramsMap$variable)
    }
  }




  # loop over single years and compute annual degree days
  hddcdd <- parallel::mclapply(seq_along(years), function(i) {
    message("Initiating calculating degree days for the year: ", years[[i]])

    # add year tag
    fileNames <- lapply(fileNames, function(x) sub("\\.nc$", paste0("_", i, ".nc"), x))

    compStackHDDCDD(fileNames = fileNames,
                    tlim = tLim,
                    pop = pop,
                    countries = countries,
                    factors = hddcddFactor,
                    bait = bait,
                    wBAIT  = wBAIT,
                    baitPars = baitPars,
                    noCC = noCC,
                    gridDataDir = gridDataDir,
                    rcp = rcp,
                    runTag = runTag)
  }, mc.cores = nParallel, mc.preschedule = FALSE)

  # check for failed years (e.g. parallel process killed due to memory limits)
  failed <- !vapply(hddcdd, is.data.frame, logical(1))
  if (any(failed)) {
    stop("Degree day calculation failed for year(s): ", paste(years[failed], collapse = ", "))
  }

  hddcdd <- do.call("rbind", hddcdd) %>%
    mutate("model" = model,
           "ssp" = ssp,
           "rcp" = rcp)

  return(hddcdd)
}




#' Fill missing years of population data with historical population
#'
#' Adds layers of the historical population data (as defined in \code{populationMapping.csv})
#' for all requested years that are missing in the given (scenario) population data.
#' This is required if scenario climate data starts before the scenario population data
#' (e.g. ISIMIP4b SSP population starting in 2022 vs. ISIMIP3b climate projections starting in 2015).
#'
#' @param pop \code{SpatRaster} population data with layers named by year.
#' @param years \code{numeric} years that need to be covered by the population data.
#'
#' @returns \code{SpatRaster} population data with layers named by year, sorted by year.
#'
#' @author Hagen Tockhorn
#'
#' @importFrom terra subset
#' @importFrom dplyr filter pull .data
#' @importFrom utils read.csv2
#' @importFrom piamutils getSystemFile

fillPopulation <- function(pop, years) {
  missingYears <- setdiff(as.character(years), names(pop))

  if (length(missingYears) == 0) {
    return(pop)
  }

  popHist <- read.csv2(getSystemFile("extdata", "mappings", "populationMapping.csv", package = "climbed")) %>%
    filter(.data$scenario == "historical") %>%
    pull("file") %>%
    importData()

  fillYears <- intersect(missingYears, names(popHist))

  if (length(fillYears) == 0) {
    return(pop)
  }

  message("Population data for ", paste(fillYears, collapse = ", "),
          " taken from historical population data.")

  pop <- c(subset(popHist, fillYears), pop)
  pop <- subset(pop, order(as.numeric(names(pop))))

  return(pop)
}



#' Calculate Country-wise Population-weighted HDD/CDD Values
#'
#' This function computes population-weighted Heating Degree Days (HDD) and Cooling Degree Days (CDD)
#' for individual countries, based on raw ambient temperature or bias-adjusted internal temperature.
#' Calculations are performed using raster data for various climate variables and specified limit temperatures.
#'
#' For further processing, raster objects containing degree day data are written for ten-year intervals.
#'
#' @param fileNames \code{character} A named vector of file paths extracted from \code{fileMapping}. Elements include:
#'   \describe{
#'     \item{tas}{Temperature data file path.}
#'     \item{rsds}{(Optional) Solar radiation data file path (included if \code{bait} is \code{TRUE}).}
#'     \item{sfc}{(Optional) Surface wind data file path (included if \code{bait} is \code{TRUE}).}
#'     \item{huss}{(Optional) Humidity data file path (included if \code{bait} is \code{TRUE}).}
#'   }
#' @param tlim \code{list} named list of temperature limit sequences for \code{HDD} and \code{CDD}.
#' @param countries \code{list} region mask as returned by \code{\link{prepMask}}.
#' @param pop \code{matrix} (cell x year) of population data in the mask cells (see \code{\link{cellValues}}).
#' @param factors \code{data.frame} containing degree day values for the combinations of \code{temp} and \code{tlim}.
#' @param bait \code{logical}; if \code{TRUE}, BAIT is used as the ambient temperature instead of
#' near-surface temperature.
#' @param wBAIT (Optional) \code{list} named list containing weights for BAIT calculations.
#' @param baitPars (Optional) \code{terra::SpatRaster} object containing regression parameters
#' generated by \code{calcBAITpars}.
#' @param noCC \code{logical} indicating whether to compute a no-climate-change scenario.
#'        If \code{TRUE}, the function will calculate degree days assuming constant climate conditions.
#'        Default is \code{FALSE}.
#' @param gridDataDir \code{character} (Optional) path to directory where grid data files will be stored
#'        when \code{noCC} is \code{TRUE}. Required when calculating no-climate-change scenarios.
#'        Default is \code{NULL}.
#' @param rcp \code{character} RCP scenario
#' @param runTag \code{character} (Optional) A unique identifier tag for temporary files.
#'
#' @returns \code{data.frame} containing regional population-weighted annual degree days (HDD/CDD).
#'
#' @details
#' The function integrates various climate and population datasets to produce a regionalized summary of
#' HDD/CDD values. It supports optional adjustments based on additional climate variables and regression
#' parameters when using BAIT for internal temperature calculations.
#'
#' Degree days are calculated for the cells covered by the region mask only. All other
#' cells of the grid data written for the constant climate calculation are \code{NA}.
#'
#' @author Hagen Tockhorn
#'
#' @importFrom raster writeRaster
#' @importFrom stringr str_split
#' @importFrom terra writeCDF round
#' @importFrom madrat readSource
#' @importFrom dplyr mutate
#' @importFrom magrittr %>%

compStackHDDCDD <- function(fileNames, tlim, countries, pop, factors, bait,
                            wBAIT = NULL,
                            baitPars = NULL,
                            noCC = FALSE,
                            gridDataDir = NULL,
                            rcp,
                            runTag = NULL) {
  # read cellular temperature
  temp <- importData(subtype = fileNames[["tas"]])

  dates <- names(temp)

  # optional: transform raw temperature into BAIT
  if (isTRUE(bait)) {
    # note: easier to do in [C]
    tempCelsius <- temp - 273.15   # [C]

    # read and prepare bait input data
    baitInput <- prepBaitInput(fileNames) %>%
      checkDates(tempCelsius)

    # calculate bait
    tempBAIT <- compBAIT(baitInput, tempCelsius, weight = wBAIT, params = baitPars)   # [C]

    # convert back to [K]
    temp <- tempBAIT + 273.15   # [K]
  }

  # round and assign dates
  temp <- terra::round(temp, digits = 1)
  names(temp) <- dates

  # extract year (data covers a single year)
  year <- unique(substr(dates, 1, 4))

  # temperature of mask cells (cell x day)
  temp <- cellValues(temp, countries)

  # create an empty list to store all layers for the current year if noCC == TRUE
  yearlyRasterLayers <- list()

  # initialize empty data frame for hddcdd
  hddcdd <- data.frame()

  # first loop: type of degree day
  for (typeDD in c("HDD", "CDD")) {
    # second loop: threshold temperatures
    for (t in tlim[[typeDD]]) {
      # compute annual degree days
      annualDegreeDays <- compCellHDDCDD(temp, typeDD, t, factors)
      colnames(annualDegreeDays) <- year

      if (isTRUE(noCC)) {
        # create and set appropriate layer name
        layerName <- paste0(typeDD, "_", t)
        yearlyRasterLayers[[layerName]] <- annualDegreeDays
      }

      # aggregate and prepare data frame
      annualDegreeDaysAgg <- annualDegreeDays %>%
        aggCells(pop, countries) %>%
        mutate("variable" = typeDD,
               "tlim"     = t)    # [C]

      # Append to the main data frame
      hddcdd <- rbind(hddcdd, annualDegreeDaysAgg)
    }
  }


  # Save the combined layers
  if (isTRUE(noCC) && length(yearlyRasterLayers) > 0 && rcp == "historical") {
    # combine all layers into a single SpatRaster
    combinedYearRaster <- cellsToRaster(do.call(cbind, yearlyRasterLayers), countries)
    names(combinedYearRaster) <- names(yearlyRasterLayers)

    # Save the combined raster with a filename that includes the year and runTag
    outputFileName <- paste0(tolower(fileNames[["gcm"]]), "_", year, "_", runTag, ".tif")
    outputFilePath <- file.path(gridDataDir, outputFileName)

    # Skip if file already exists (likely from parallel job)
    if (!file.exists(outputFilePath)) {
      writeRaster(combinedYearRaster, outputFilePath, overwrite = FALSE)
    }
  }

  return(hddcdd)
}




#' Assign HDD/CDD values for given ambient/limit temperature
#'
#' Ambient temperatures are replaced by the corresponding pre-calculated degree day values
#' and summed up to annual degree days. As temperatures are rounded to 0.1K, they can be
#' matched directly with the temperature grid of \code{factors}. Temperatures outside this
#' grid remain unchanged.
#'
#' @param temp \code{matrix} (cell x day) containing temperature or BAIT values in [K]
#'   rounded to 0.1K.
#' @param typeDD \code{character} string specifying the type of degree day to calculate: \code{"HDD"} or \code{"CDD"}.
#' @param tlim \code{numeric} limit temperature used as a threshold for degree day calculations.
#' @param factors \code{data.frame} containing degree day values for the combinations of \code{temp} and \code{tlim}.
#'
#' @returns \code{matrix} (cell x 1) with annual HDD or CDD values [K.d/a]. Cells without any
#'   valid temperature are \code{NA}.
#'
#' @author Hagen Tockhorn

compCellHDDCDD <- function(temp, typeDD, tlim, factors) {
  factors <- factors[factors$typeDD == typeDD & factors$tLim == tlim, ]

  # swap ambient temperature values with corresponding DD values
  # (match temperatures as integers in [0.1K] to avoid machine precision errors)
  hddcdd <- factors[["factor"]][match(round(temp * 10), round(factors[["T_amb_K"]] * 10))]

  outsideGrid <- is.na(hddcdd)
  hddcdd[outsideGrid] <- temp[outsideGrid]
  dim(hddcdd) <- dim(temp)

  # aggregate to yearly HDD/CDD [K.d/a]
  annualHddcdd <- rowSums(hddcdd, na.rm = TRUE)
  annualHddcdd[rowSums(!is.na(hddcdd)) == 0] <- NA

  return(as.matrix(annualHddcdd))
}



#' Aggregate cellular HDD/CDD values to country-wide average (population-weighted)
#'
#' Regions with zero total population (e.g. uninhabited islands) are aggregated with
#' the mask fractions as weights (area-weighted mean) to avoid undefined values.
#'
#' @param data \code{matrix} (cell x year) containing HDD or CDD values of the mask cells.
#' @param weight \code{matrix} (cell x year) containing weights for aggregation (i.e. population).
#' @param mask \code{list} region mask as returned by \code{\link{prepMask}}.
#' @param noCC \code{logical} flag indicating whether the data represents a no-climate-change scenario.
#'        When TRUE, the data is treated as a constant value applied to all time periods in weight.
#'
#' @returns \code{data.frame} containing regionally averaged HDD or CDD values.
#'
#' @author Hagen Tockhorn

aggCells <- function(data, weight, mask, noCC = FALSE) {
  # Determine which years to process
  if (isTRUE(noCC)) {
    # For constant climate, use all years from weight
    yearsToProcess <- colnames(weight)
  } else {
    # For normal case, use matching years
    yearsData <- colnames(data)
    yearsWeight <- colnames(weight)

    if (!all(yearsData %in% yearsWeight)) {
      stop("Time periods of raster file and aggregation weights do not match.")
    }

    yearsToProcess <- yearsData
  }

  # Process each year
  hddcddAgg <- do.call("rbind", lapply(yearsToProcess, function(y) {
    # Get data for this year (either subset or use constant data)
    yearData <- if (noCC) data[, 1] else data[, y]
    yearWeight <- weight[, y]

    # Aggregate regional data
    regDataAgg <- regionSum(yearData * yearWeight, mask)
    regWeightAgg <- regionSum(yearWeight, mask)

    # Calculate weighted sum
    weightedAgg <- regDataAgg / regWeightAgg

    # Regions without population (e.g. uninhabited islands): use mask-weighted (area) mean instead
    noPop <- which(!(regWeightAgg > 0))
    if (length(noPop) > 0) {
      areaAgg <- regionSum(yearData, mask) / regionSum(!is.na(yearData), mask)
      weightedAgg[noPop] <- areaAgg[noPop]
    }

    # Create result data frame
    data.frame(
      "region" = mask$regions,
      "period" = y,
      "value" = round(weightedAgg, 3)
    )
  }))
  return(hddcddAgg)
}



#' Prepare region mask for cell-wise aggregation
#'
#' The fractional region mask is stored as a list of its non-zero entries, i.e. pairs of
#' cells and regions with the respective cell fraction. Only cells covered by any region
#' are considered in the degree day calculation.
#'
#' @param mask \code{terra::SpatRaster} object defining the regional aggregation boundaries
#'   (one layer per region).
#'
#' @returns \code{list} with
#'   \describe{
#'     \item{cells}{indices of raster cells covered by any region}
#'     \item{entries}{\code{data.frame} of non-zero mask entries with columns \code{cell}
#'       (row index in \code{cells}), \code{region} (region index) and \code{fraction}}
#'     \item{regions}{region names}
#'     \item{grid}{empty \code{SpatRaster} with the geometry of the mask}
#'   }
#'
#' @author Hagen Tockhorn
#'
#' @importFrom terra values rast

prepMask <- function(mask) {
  fractions <- terra::values(mask, mat = TRUE)
  fractions[is.na(fractions)] <- 0

  cells <- which(rowSums(fractions != 0) > 0)
  fractions <- fractions[cells, , drop = FALSE]

  entries <- which(fractions != 0, arr.ind = TRUE)

  return(list(cells   = cells,
              entries = data.frame(cell     = entries[, "row"],
                                   region   = entries[, "col"],
                                   fraction = fractions[entries]),
              regions = names(mask),
              grid    = rast(mask, nlyrs = 1)))
}



#' Mask-weighted regional sum of cell values
#'
#' @param x \code{numeric} vector of values of the mask cells.
#' @param mask \code{list} region mask as returned by \code{\link{prepMask}}.
#'
#' @returns \code{numeric} vector of regional sums (\code{NA} values are ignored).
#'
#' @author Hagen Tockhorn

regionSum <- function(x, mask) {
  e <- mask$entries
  regSum <- rowsum(e$fraction * x[e$cell], e$region, na.rm = TRUE)

  # regions without any cells sum up to zero
  out <- rep(0, length(mask$regions))
  out[as.integer(rownames(regSum))] <- regSum
  return(out)
}



#' Extract values of mask cells from a raster
#'
#' @param r \code{terra::SpatRaster} object.
#' @param mask \code{list} region mask as returned by \code{\link{prepMask}}.
#'
#' @returns \code{matrix} (cell x layer) with layer names as column names.
#'
#' @author Hagen Tockhorn
#'
#' @importFrom terra values

cellValues <- function(r, mask) {
  x <- terra::values(r, mat = TRUE)[mask$cells, , drop = FALSE]
  colnames(x) <- names(r)
  return(x)
}



#' Convert values of mask cells to a raster
#'
#' @param x \code{matrix} (cell x layer) of values of the mask cells.
#' @param mask \code{list} region mask as returned by \code{\link{prepMask}}.
#'
#' @returns \code{terra::SpatRaster} with one layer per column of \code{x}. Cells outside
#'   the mask are \code{NA}.
#'
#' @author Hagen Tockhorn
#'
#' @importFrom terra rast ncell values<-

cellsToRaster <- function(x, mask) {
  r <- rast(mask$grid, nlyrs = ncol(x))

  vals <- matrix(NA_real_, nrow = ncell(r), ncol = ncol(x))
  vals[mask$cells, ] <- x
  values(r) <- vals

  return(r)
}
