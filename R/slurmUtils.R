#' Create a Slurm Job for Running initCalculation or computeBAITpars
#'
#' @param subtype \code{character} Type of calculation: "initCalculation" or "computeBAITpars"
#' @param fileRow \code{data.frame} row containing file mapping details (required for initCalculation)
#' @param pop \code{SpatRaster} Population data to be passed to initCalculation (required for initCalculation)
#' @param ssp \code{character} Shared Socioeconomic Pathway scenario (required for initCalculation)
#' @param bait \code{logical} indicating whether to use BAIT calculation (required for initCalculation)
#' @param tLim \code{numeric} Temperature limits for degree day calculation (required for initCalculation)
#' @param hddcddFactor \code{data.frame} Heating/Cooling Degree Day factors (required for initCalculation)
#' @param wBAIT \code{numeric} Weights for BAIT calculation (required for initCalculation)
#' @param jobConfig \code{list} of Slurm job configuration parameters
#' @param outDir \code{character} Absolute path to the output directory, containing logs/ and tmp/
#' @param globalPars \code{logical} indicating whether to use global or gridded BAIT parameters
#' (required if \code{bait} is TRUE).
#' @param noCC \code{logical} indicating whether to compute a no-climate-change scenario.
#'        If \code{TRUE}, the function will calculate degree days assuming constant climate conditions.
#'        Default is \code{FALSE}.
#' @param packagePath \code{character} (Optional) Path to the package for development mode.
#' If provided, the SLURM jobs will use devtools::load_all() with this path.
#' If NULL (default), the installed climbed package will be loaded.
#' @param runTag A string specifying the unique batch tag for temporary files
#'
#' @returns \code{list} containing job details:
#'   - jobName: Name of the Slurm job
#'   - jobScript: Path to job script
#'   - outputFile: Path to output file (for initCalculation only)
#'   - slurmCommand: Slurm submission command
#'   - jobId: Slurm job ID
#'   - batchTag: Unique batch identifier
#'
#' @author Hagen Tockhorn
#'
#' @importFrom stringr str_extract
#' @importFrom piamutils getSystemFile
#' @importFrom terra writeCDF
#' @importFrom utils modifyList
#' @importFrom digest digest
#' @importFrom stats runif

createSlurm <- function(subtype,
                        fileRow = NULL,
                        pop = NULL,
                        ssp = NULL,
                        bait = NULL,
                        tLim = NULL,
                        hddcddFactor = NULL,
                        wBAIT = NULL,
                        jobConfig = list(),
                        outDir = "output",
                        globalPars = FALSE,
                        noCC = FALSE,
                        packagePath = NULL,
                        runTag = "") {

  # PARAMETERS -----------------------------------------------------------------

  # determine required memory based on subtype
  mem <- if (subtype == "computeBAITpars") {
    "200G"
  } else {
    ifelse(isTRUE(bait), ifelse(isTRUE(globalPars), "64G", "128G"), "32G")
  }

  # define default slurm job configuration
  defaultConfig <- list(
    logsDir      = file.path(outDir, "logs"),
    jobNamePrefix = if (subtype == "computeBAITpars") "computeBAITpars" else "hddcdd",
    nodes         = 1,
    ntasks        = 1,
    mem           = mem,
    partition     = "standard",
    qos           = "short",
    SLURMtmpDir   = "slurm_tmp"  # Default temporary directory for slurm jobs
  )

  # PROCESS DATA ---------------------------------------------------------------

  # match slurm job configs
  config <- modifyList(defaultConfig, jobConfig)

  # create basic directories
  tmpDir <- file.path(outDir, "tmp")
  dir.create(tmpDir, recursive = TRUE, showWarnings = FALSE)
  dir.create(config$logsDir, recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(tmpDir, config$SLURMtmpDir), recursive = TRUE, showWarnings = FALSE)

  # Create a unique tag with timestamp + hash
  batchTag <- paste0(
    format(Sys.time(), "%Y%m%d_%H%M%S"),
    "_",
    substr(digest::digest(runif(1)), 1, 6)  # 6-character hash
  )

  # initCalculation-specific setup
  if (subtype == "initCalculation") {
    # create directories
    dir.create(file.path(outDir, "hddcdd"), recursive = TRUE, showWarnings = FALSE)

    # create output directory for grid data in noCC-case
    if (isTRUE(noCC)) {
      gridDataDir <- file.path(outDir, "hddcddGrid")
      dir.create(gridDataDir, recursive = TRUE, showWarnings = FALSE)
    }

    # save files temporarily
    saveRDS(tLim, sprintf("%s/tLim_%s.rds", tmpDir, batchTag))
    saveRDS(hddcddFactor, sprintf("%s/hddcddFactor_%s.rds", tmpDir, batchTag))
    saveRDS(wBAIT, sprintf("%s/wBAIT_%s.rds", tmpDir, batchTag))

    # define output file and job name
    outputFile <- file.path(outDir, "hddcdd",
                            paste0("hddcdd_", fileRow$gcm, "_", ssp, "_", fileRow$rcp,
                                   "_", fileRow$start, "-", fileRow$end, "_", runTag, ".csv"))
    jobName <- paste0(config$jobNamePrefix, "_", fileRow$gcm, "_", fileRow$rcp,
                      "_", fileRow$start, "-", fileRow$end)
  } else {
    # computeBAITpars job name
    jobName <- paste0(config$jobNamePrefix, "_", batchTag)
  }

  # Create job script directory
  scriptDir <- file.path(config$SLURMtmpDir, "job_scripts")
  dir.create(scriptDir, recursive = TRUE, showWarnings = FALSE)

  # Create separate R script file
  rScriptPath <- file.path(scriptDir, paste0("r_script_", batchTag, ".R"))
  jobScript <- file.path(scriptDir, paste0("job_", batchTag, ".slurm"))

  # determine package loading approach
  if (!is.null(packagePath)) {
    # use provided package path with load_all
    packageLoadingCode <- sprintf("devtools::load_all(\"%s\")", packagePath)
  } else {
    # use standard library loading - assuming package is installed
    packageLoadingCode <- "library(climbed)"
  }

  # Write the R script file based on subtype
  if (subtype == "computeBAITpars") {
    rScriptContent <- c(
      "library(devtools)",
      packageLoadingCode,
      "",
      "computeBAITpars()"
    )
  } else {
    # initCalculation R script
    rScriptContent <- c(
      "library(devtools)",
      packageLoadingCode,
      "",
      sprintf("tLim <- readRDS('%s/tLim_%s.rds')", tmpDir, batchTag),
      sprintf("hddcddFactor <- readRDS('%s/hddcddFactor_%s.rds')", tmpDir, batchTag),
      sprintf("wBAIT <- readRDS('%s/wBAIT_%s.rds')", tmpDir, batchTag),
      "",
      sprintf("fileMapping <- data.frame(
        gcm = '%s',
        rcp = '%s',
        start = %s,
        end = %s,
        tas = '%s',
        rsds = '%s',
        sfcwind = '%s',
        huss = '%s',
        stringsAsFactors = FALSE)",
        fileRow$gcm, fileRow$rcp, fileRow$start, fileRow$end,
        fileRow$tas, fileRow$rsds, fileRow$sfcwind, fileRow$huss
      ),
      "",
      "result <- initCalculation(",
      "  fileMapping = fileMapping,",
      sprintf("  ssp = '%s',", ssp),
      sprintf("  bait = %s,", bait),
      "  tLim = tLim,",
      sprintf("  pop = '%s',", pop),
      "  hddcddFactor = hddcddFactor,",
      "  wBAIT = wBAIT,",
      sprintf("  globalPars = %s,", globalPars),
      sprintf("  noCC = %s,", noCC),
      if (exists("gridDataDir")) sprintf("  gridDataDir = '%s',", gridDataDir) else "  gridDataDir = NULL,",
      sprintf("  runTag = '%s'", runTag),
      ")",
      "",
      sprintf("write.csv(result, '%s', row.names = FALSE)", outputFile),
      "",
      "# Clean up all temporary files",
      sprintf("unlink(list.files('%s', pattern='%s', full.names=TRUE))", tmpDir, batchTag)
    )
  }

  writeLines(rScriptContent, rScriptPath)

  # Write the SLURM job script without using here-document
  writeLines(c(
    "#!/bin/bash",
    sprintf("#SBATCH --job-name=%s", jobName),
    sprintf("#SBATCH --output=%s/log-%%j.out", config$logsDir),
    sprintf("#SBATCH --error=%s/errlog-%%j.out", config$logsDir),
    sprintf("#SBATCH --nodes=%s", config$nodes),
    sprintf("#SBATCH --mem=%s", config$mem),
    sprintf("#SBATCH --ntasks=%s", config$ntasks),
    sprintf("#SBATCH --partition=%s", config$partition),
    sprintf("#SBATCH --qos=%s", config$qos),
    "",
    "source /p/system/modulefiles/defaults/piam/module_load_piam",
    "",
    # Execute the R script with Rscript instead of using here-document
    sprintf("Rscript %s", rScriptPath)
  ), jobScript)

  # submit slurm job
  slurmCommand <- sprintf("sbatch %s", jobScript)
  submissionResult <- system(slurmCommand, intern = TRUE)
  jobId <- str_extract(submissionResult, "\\d+")

  # return relevant job information
  result <- list(jobName = jobName,
                 jobScript = jobScript,
                 rScriptPath = rScriptPath,
                 slurmCommand = slurmCommand,
                 jobId = jobId,
                 batchTag = batchTag)

  # Add initCalculation-specific fields
  if (subtype == "initCalculation") {
    result$outputFile <- outputFile
    if (exists("gridDataDir")) result$gridDataDir <- gridDataDir
  }

  return(invisible(result))
}


#' Wait for SLURM Jobs to Complete
#'
#' Monitors the status of SLURM jobs and waits for their completion. The function
#' periodically checks the status of specified jobs using \code{sacct} and handles
#' different job states including failures, timeouts, and successful completions.
#'
#' @param jobIds A vector of SLURM job IDs to monitor. Can be numeric or character.
#' @param checkInterval Number of seconds to wait between status checks (default: 60).
#' @param maxWaitTime Maximum time in seconds to wait for job completion (default: 3600).
#'
#' @returns Returns TRUE if all jobs complete successfully. Stops with an error if:
#'   - Any job fails (FAILED, CANCELLED, TIMEOUT, OUT_OF_MEMORY, NODE_FAIL)
#'   - Maximum wait time is exceeded
#'
#' @importFrom utils read.table

waitForSlurm <- function(jobIds, checkInterval = 60, maxWaitTime = 3600) {
  startTime <- Sys.time()
  jobSet <- unique(as.character(jobIds))  # Remove duplicates
  message("Monitoring jobs: ", paste(jobSet, collapse = ", "))

  failedStates <- c("FAILED", "CANCELLED", "TIMEOUT", "OUT_OF_MEMORY",
                    "NODE_FAIL", "PREEMPTED", "DEADLINE", "BOOT_FAIL")

  while (difftime(Sys.time(), startTime, units = "secs") < maxWaitTime) {
    # query job states from accounting (parsable output to avoid truncated state names)
    sacctCmd <- sprintf("sacct -j %s -X -n -P -o jobid,state", paste(jobSet, collapse = ","))
    sacctOut <- suppressWarnings(system(sacctCmd, intern = TRUE, ignore.stderr = TRUE))

    if (length(sacctOut) > 0) {
      states <- do.call(rbind, strsplit(sacctOut, "|", fixed = TRUE))
      states <- setNames(sub(" .*", "", states[, 2]), states[, 1])   # e.g. "CANCELLED by 123" -> "CANCELLED"
      states <- states[names(states) %in% jobSet]

      # stop as soon as any job failed
      failed <- states[states %in% failedStates]
      if (length(failed) > 0) {
        stop("Jobs failed: ", paste0(names(failed), ": ", failed, collapse = ", "),
             "\nCheck the logs of these jobs in the logs directory of the output folder.")
      }

      if (all(jobSet %in% names(states)) && all(states[jobSet] == "COMPLETED")) {
        message("All jobs completed successfully")
        return(TRUE)
      }

      message(sprintf("Jobs completed: %d/%d, waiting...", sum(states == "COMPLETED"), length(jobSet)))
    } else {
      message("No job information found. Will retry.")
    }

    Sys.sleep(checkInterval)
  }

  stop("Maximum wait time exceeded")
}



#' Get Main Job ID
#' @returns Character string containing the main job ID or NULL if not in a Slurm job
getMainJobId <- function() {
  slurm_job_id <- Sys.getenv("SLURM_JOB_ID")
  if (slurm_job_id == "") return(NULL)
  return(slurm_job_id)
}



#' Determine Number of Years Processed in Parallel
#'
#' If not specified by the user, the number of parallel processes is limited by the
#' CPUs and memory allocated by SLURM. One year with BAIT requires about 26GB of memory,
#' \code{memPerYear} includes a safety margin.
#'
#' @param nParallel \code{integer} user-defined number or \code{NULL} (automatic).
#' @param nYears \code{integer} number of years to process.
#' @param maxParallel \code{integer} upper limit in automatic mode.
#' @param memPerYear \code{numeric} memory in GB reserved per parallel year in automatic mode.
#'
#' @returns \code{integer} number of parallel processes.

nParallelYears <- function(nParallel = NULL, nYears, maxParallel = 4, memPerYear = 50) {
  if (is.null(nParallel)) {
    cpus  <- getSlurmCpus()
    memGB <- getSlurmMemory()

    nParallel <- min(cpus,
                     if (is.na(memGB)) 1 else floor(memGB / memPerYear),
                     maxParallel)
  }

  return(max(1, min(nParallel, nYears)))
}



#' Configure Terra Memory Limits
#'
#' terra derives its memory limit from the RAM of the node, not from the SLURM allocation.
#' The memory allocated to the job is therefore split between the parallel processes.
#'
#' @param nParallel \code{integer} number of parallel processes.
#'
#' @importFrom terra terraOptions

configureTerra <- function(nParallel = 1) {
  memGB <- getSlurmMemory()

  if (is.na(memGB)) {
    terraOptions(memfrac = 0.8 / nParallel, tempdir = tempdir(), verbose = FALSE)
  } else {
    terraOptions(memmax = 0.6 * memGB / nParallel, tempdir = tempdir(), verbose = FALSE)
  }

  message("Terra configured for ", nParallel, " parallel process(es)")
}



#' Get Number of CPUs Allocated by SLURM
#' @returns \code{integer} number of CPUs (1 if not in a Slurm job)
getSlurmCpus <- function() {
  cpus <- Sys.getenv("SLURM_CPUS_PER_TASK", Sys.getenv("SLURM_CPUS_ON_NODE", "1"))
  return(as.integer(cpus))
}



#' Get Memory Allocated by SLURM
#' @returns \code{numeric} memory in GB (\code{NA} if not in a Slurm job)
getSlurmMemory <- function() {
  mem <- Sys.getenv("SLURM_MEM_PER_NODE")
  if (mem == "") return(NA)
  return(as.numeric(mem) / 1024)
}
