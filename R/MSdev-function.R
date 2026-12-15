


#' @title MSdev input and output
#' @description
#' Save \code{MSdev} with \code{qs2::qs_save()} / load with \code{qs2::qs_read()}.
#'
#' @describeIn MSdev_IO MSdev_save
#'
#' this function ....
#'
#' @param object MSdev
#'
#' @return MSdev
#' @export
#'
MSdev_save <- function(object,file = object@projectInfo$MSdevFile){

  MSdev <- object
  save.dir <- dirname(file)
  if (!dir.exists(save.dir)) {
    dir.create(save.dir,recursive = T)
  }
  MSdev@projectInfo$MSdevFile <- .msdev_path_prefix(file)
  if (!is.null(MSdev@projectInfo$paths)) {
    MSdev@projectInfo$paths["msdevFile"] <- .msdev_relative(
      MSdev@projectInfo$MSdevFile,
      MSdev@projectInfo$projectDir
    )
  }
  qs2::qs_save(MSdev, file = file)
  message_with_time("Saved: ", normalizePath(file, winslash = "/", mustWork = FALSE))
  invisible(MSdev)
}



#' @title Load an MSdev object from a file
#' @description Load an MSdev object from a file (tries \code{qs2::qs_read()},
#'   legacy \code{qs::qread()} if installed, \code{readRDS()}, then
#'   \code{load()}). Use \code{\link{.update_MSdev_object}} on objects saved
#'   with older MSdev versions.
#'
#'   If the saved \code{projectDir} is missing, and this file lives in a
#'   different directory, paths are rewritten with \code{\link{MSdev_relocate}}
#'   using that directory as the new \code{projectDir}. The file is not saved
#'   again. When the saved directory still exists, paths are left unchanged.
#' @describeIn MSdev_IO load
#' @param file_to_load file path
#' @return MSdev
#' @export
#'
MSdev_load <- function(file_to_load) {

  if (!file.exists(file_to_load)) {
    stop("File not found: ", file_to_load)
  }
  obj <- tryCatch(qs2::qs_read(file_to_load), error = function(e) NULL)
  if (is.null(obj) && requireNamespace("qs", quietly = TRUE)) {
    obj <- tryCatch(qs::qread(file_to_load), error = function(e) NULL)
  }
  if (is.null(obj)) {
    obj <- tryCatch(readRDS(file_to_load), error = function(e) NULL)
  }
  if (is.null(obj)) {
    env <- new.env(parent = emptyenv())
    load(file_to_load, envir = env)
    nm <- ls(env)
    if (length(nm) != 1L) {
      stop("Expected a single MSdev object in ", file_to_load)
    }
    obj <- get(nm[[1L]], envir = env)
  }
  if (!inherits(obj, "MSdev")) {
    stop("Loaded object is not of class MSdev")
  }
  .msdev_load_relocate(obj, file_to_load)
}


#' @title Update legacy MSdev object to current slot layout
#' @description Migrate \code{MSdev} objects saved with older package versions
#'   (e.g. missing \code{advancedAna} slot, \code{statData} attribute) to the
#'   current S4 definition.
#' @param object MSdev object
#' @return Updated MSdev object with all current slots populated
#' @keywords internal
.update_MSdev_object <- function(object) {

  if (!inherits(object, "MSdev")) {
    stop("object must inherit from class 'MSdev'")
  }

  .slot_or_null <- function(obj, name) {
    tryCatch(methods::slot(obj, name), error = function(e) NULL)
  }

  class_slots <- names(methods::getClass("MSdev")@slots)
  slots <- stats::setNames(vector("list", length(class_slots)), class_slots)
  for (nm in class_slots) {
    slots[[nm]] <- .slot_or_null(object, nm)
  }

  advanced_ana <- slots[["advancedAna"]]
  if (is.null(advanced_ana)) {
    advanced_ana <- list()
  }
  stat_data <- attr(object, "statData", exact = TRUE)
  if (!is.null(stat_data) && length(stat_data)) {
    for (nm in names(stat_data)) {
      if (is.null(advanced_ana[[nm]])) {
        advanced_ana[[nm]] <- stat_data[[nm]]
      }
    }
    message_with_time(
      "Migrated statData into advancedAna: ",
      paste(names(stat_data), collapse = ", ")
    )
  }
  slots[["advancedAna"]] <- advanced_ana

  if (is.null(slots[["processingInfo"]])) {
    slots[["processingInfo"]] <- list()
  }
  if (is.null(slots[["processingInfo"]][["readInRawData"]])) {
    slots[["processingInfo"]][["readInRawData"]] <- list(done = TRUE)
  }

  if (is.null(slots[["spectra"]])) {
    slots[["spectra"]] <- list()
  }
  if (is.null(slots[["annotation"]])) {
    slots[["annotation"]] <- list()
  }
  if (is.null(slots[["xcmsData"]])) {
    slots[["xcmsData"]] <- list()
  }
  ## Migrate short-lived Positive/Negative keys back to PositiveMS1/NegativeMS1
  xcms_data <- slots[["xcmsData"]]
  if (is.list(xcms_data)) {
    if (!is.null(xcms_data[["Positive"]]) && is.null(xcms_data[["PositiveMS1"]])) {
      xcms_data[["PositiveMS1"]] <- xcms_data[["Positive"]]
      xcms_data[["Positive"]] <- NULL
      message_with_time("Migrated xcmsData$Positive -> PositiveMS1")
    }
    if (!is.null(xcms_data[["Negative"]]) && is.null(xcms_data[["NegativeMS1"]])) {
      xcms_data[["NegativeMS1"]] <- xcms_data[["Negative"]]
      xcms_data[["Negative"]] <- NULL
      message_with_time("Migrated xcmsData$Negative -> NegativeMS1")
    }
    for (nm in c("PositiveMS1", "NegativeMS1")) {
      x <- xcms_data[[nm]]
      if (is.null(x) || identical(x, NA)) next
      sp <- tryCatch(ProtGenerics::spectra(x), error = function(e) NULL)
      if (!is.null(sp) && length(sp) && any(Spectra::msLevel(sp) != 1L)) {
        ## Must use filterMsLevel on the experiment (via filterSpectra), not
        ## spectra(x) <- filterMsLevel(sp): that breaks sample鈥搒pectrum links
        ## and later fails in xcms extractByIndex / filterFile.
        xcms_data[[nm]] <- ProtGenerics::filterMsLevel(x, 1L)
        message_with_time("Filtered ", nm, " spectra to MS1-only")
      }
    }
    slots[["xcmsData"]] <- xcms_data
  }
  if (is.null(slots[["experimentInfo"]])) {
    slots[["experimentInfo"]] <- methods::new("MS_Exp")
  }

  updated <- do.call(methods::new, c("MSdev", slots))
  if (!is.null(attr(updated, "statData", exact = TRUE))) {
    attr(updated, "statData") <- NULL
  }

  if (is.data.frame(updated@sampleInfo) && nrow(updated@sampleInfo) > 0L) {
    updated <- .updateProjectInfoFromSampleInfo(updated)
    needs_msinfo <- (!("manufacturer" %in% colnames(updated@sampleInfo))) ||
      any(is.na(updated@sampleInfo[["manufacturer"]]))
    if (isTRUE(needs_msinfo)) {
      updated <- MSdev_get_MSinfo(updated)
    }
  }

  message_with_time("MSdev object updated to current slot layout")
  updated
}

.updateProjectInfoFromSampleInfo <- function(object){

  object@sampleInfo -> sampleInfo

  if ("msLevels" %in% colnames(sampleInfo)) {
    if (!"xcmsProcessing" %in% colnames(sampleInfo) || any(is.na(sampleInfo$xcmsProcessing))) {
      sampleInfo <- sampleInfo %>%
        dplyr::mutate(
          xcmsProcessing = as.character(xcmsProcessing),
          msLevels = as.character(msLevels),
          xcmsProcessing = dplyr::case_when(
            !is.na(xcmsProcessing) & nzchar(xcmsProcessing) ~ xcmsProcessing,
            msLevels == "1" ~ "MS1",
            msLevels == "2" ~ "MS2",
            msLevels == "1;2" ~ "Both",
            TRUE ~ NA_character_
          )
        )
      object@sampleInfo <- sampleInfo
    }
  }

  if ("scanType"%in% colnames(sampleInfo)) {
    object@projectInfo$msAcquisition <- unique(sampleInfo$scanType)
  }
  if ("msLevels"%in% colnames(sampleInfo)) {
    object@projectInfo$msLevel <- unique(sampleInfo$msLevels)
  }
  # Normalize/split polarity strings like "1;0" so summaries don't drop them.
  if ("polarity" %in% colnames(sampleInfo)) {
    sampleInfo.polarity <- sampleInfo %>%
      dplyr::mutate(polarity = as.character(polarity)) %>%
      tidyr::separate_rows(polarity, sep = "\\s*;\\s*")
    object@projectInfo$polarity <- unique(sampleInfo.polarity$polarity)
  } else {
    sampleInfo.polarity <- sampleInfo
  }
  if ("manufacturer"%in% colnames(sampleInfo)) {
    object@projectInfo$msManufacturer <- unique(sampleInfo$manufacturer)
  }
  if ("model"%in% colnames(sampleInfo)) {
    object@projectInfo$msModel <- unique(sampleInfo$model)
  }
  object@projectInfo$sampleCount <- sampleInfo%>%
    dplyr::filter(sample.type=="Sample")%>%
    dplyr::pull(sample.name)%>%unique()%>%length()
  object@projectInfo$rawDataFileCount <- sum(!is.na(sampleInfo$raw.files))
  p.index <- c("-1"="Unknow","0"="Negative","1"="Positive")
  object@projectInfo$rawDatafiles <- table(
    p.index[sampleInfo.polarity$polarity],
    sampleInfo.polarity$sample.type
  )
  object
}



MSdev_get_MSinfo <- function(object){


  ### define acquire Type
  ### note, these model string are identified by mzR
  {
    HRMS <- c("Q Exactive Plus","TripleTOF 6600","Orbitrap IQ-X","Q Exactive",
              "Orbitrap Exploris 480","Orbitrap Astral",
              "Thermo Electron instrument model")
    TQMS <- c("TSQ Quantis")
    model.df <- data.frame(
      model = c(HRMS,TQMS),
      type = c( rep("HRMS",length(HRMS)),
                rep("TQMS",length(TQMS)))
    )

  }



  ### update SampleInfo
  si <- object@sampleInfo
  needs_msinfo <- (!("manufacturer" %in% colnames(si))) ||
    any(is.na(si[["manufacturer"]]))
  if (isTRUE(needs_msinfo)) {
    sampleInfo <- si %>%
      dplyr::mutate(get_MSinfo_mzR(msData.files),
                    msType = model.df$type[match(model,model.df$model)],
                    scanType = case_when(
                      msType == "TQMS" ~ "MRM",
                      msType == "HRMS" & msLevels == "1" ~ "FS",
                      msType == "HRMS" & msLevels == "2" ~ "MS2",
                      msType == "HRMS" & msLevels == "1;2" ~ "DDA",
                      TRUE ~ NA
                    ),
                    xcmsProcessing = case_when(
                      msType == "TQMS" ~ "MRM",
                      msLevels == "1" ~ "MS1",
                      msLevels == "2" ~ "MS2",
                      msLevels == "1;2" ~ "Both",
                      TRUE ~ NA
                    ))%>%
      dplyr::group_by(sample.name)%>%
      dplyr::mutate(polarity_paired = case_when(
        "0"%in%polarity&"1"%in%polarity~T,
        "0;1"%in% polarity~T,
        T~F
      ),
      .after = polarity)%>%
      dplyr::ungroup()
    sampleInfo -> object@sampleInfo

  }
  return(object)

}


#' @title Add new sample files to MSdev object
#' @description Add raw data files from a directory to the MSdev object, converting them as needed.
#' @describeIn MSdev_workflow add samples
#' @param object MSdev
#' @param raw.data.dir file path
#' @return MSdev
#' @export
MSdev_add_sample <- function(object,
                             raw.data.dir = object@projectInfo$rawDataDir){
  sample.info <- object@sampleInfo
  sample.info.new <- get_MS_sampleinfo(raw.data.dir,
                                       rawDataFormat = object@projectInfo$rawDataFormat,
                                       verbose = T)
  if (all(sample.info.new$raw.files %in% sample.info$raw.files)) {

    return(object)

  }
  sample.info.new <- sample.info.new%>%
    dplyr::filter(!raw.files%in% sample.info$raw.files)%>%
    dplyr::mutate(sample.name = case_when(
      sample.name %in% sample.info$sample.name ~
        paste0(sample.name,"_",1:n()+nrow(sample.info)),
      T~ sample.name
    ))
  message("Get ",nrow(sample.info.new)," samples")

  object@sampleInfo <- sample.info%>%
    bind_rows(sample.info.new)
  message("MSconvert ",nrow(sample.info.new)," samples...")
  object <- MSdev_msConvert(object)
  object <- .updateProjectInfoFromSampleInfo(object )
  show(object)
  object

}


#' @title Process MS data using xcms
#' @description Perform peak detection and grouping using xcms functions based on acquisition mode (FS/DDA/MRM).
#' @describeIn MSdev_workflow use xcms to Processing data
#' @param object MSdev
#' @param BPPARAM BiocParallel backend passed to xcms peak processing.
#' @param mergeNeighboringPeaks logical. Run
#'   \code{xcms::refineChromPeaks()} with \code{MergeNeighboringPeaksParam}
#'   after peak detection. Default \code{TRUE}.
#' @param ... additional arguments passed to \code{\link{xcmsProcessingMS1}}
#'   (for example \code{beta_cor_thresh}, \code{chromPeaks_fix_mz_ppm}).
#' @return MSdev
#' @export
MSdev_xcmsProcessing <- function(object,
                                 BPPARAM = BiocParallel::SnowParam(
                                   workers = max(1L, floor(parallel::detectCores() / 3)),
                                   progressbar = TRUE
                                 ),
                                 mergeNeighboringPeaks = TRUE,
                                 ...){

  MS.mode <- object@projectInfo$msAcquisition

  if ("FS" %in% MS.mode|"DDA" %in% MS.mode) {
    object <- MSdev_get_xcms(object)
    object <- xcmsProcessingMSdev.DDA(
      object,
      BPPARAM = BPPARAM,
      mergeNeighboringPeaks = mergeNeighboringPeaks,
      ...
    )
    object <- MSdev_assign_MS2(object)
    return(object)
  }

  if ("MRM" %in% MS.mode) {
    object <-  xcmsProcessingMSdev.MRM(object)
    return(object)
  }

  return(object)



}


.MSdev_has_stored_Spectra <- function(object) {
  sp <- object@spectra
  if (!is.list(sp)) return(FALSE)
  has_ms1 <- !is.null(sp$MS1_Spectra) && !identical(sp$MS1_Spectra, NA)
  has_ms2 <- !is.null(sp$MS2_Spectra) && !identical(sp$MS2_Spectra, NA)
  has_ms1 || has_ms2
}

.MSdev_has_ms1_xcms <- function(object) {
  if (!is.list(object@xcmsData)) return(FALSE)
  for (nm in c("PositiveMS1", "NegativeMS1")) {
    x <- object@xcmsData[[nm]]
    if (!is.null(x) && !identical(x, NA)) return(TRUE)
  }
  FALSE
}

#' Finalize MS1/MS2 Spectra copies into object@spectra (sp_id, metadata, onDiskData).
#' Does not modify xcmsData. sp.ms1 / sp.ms2 may be NULL or length-0.
#' @noRd
.MSdev_finalize_Spectra <- function(object, sp.ms1 = NULL, sp.ms2 = NULL) {
  sampleInfo <- object@sampleInfo
  if (is.null(object@spectra) || !is.list(object@spectra)) {
    object@spectra <- list()
  }

  if (!is.null(sp.ms1) && length(sp.ms1)) {
    sp.ms1$sp_id <- paste0("MS1_SP", num2str(seq_len(length(sp.ms1))))
    Spectra::spectraNames(sp.ms1) <- sp.ms1$sp_id
    if ("sample.source" %in% colnames(sampleInfo)) {
      sp.ms1$sample.source <- sampleInfo$sample.source[
        match(Biobase::sampleNames(sp.ms1), basename(sampleInfo$msData.files))
      ]
    }
    object@spectra$MS1_Spectra <- onDiskData(
      sp.ms1,
      path = paste0(object@projectInfo$projectDir, "/MS1_Spectra.rds")
    )
  }

  if (!is.null(sp.ms2) && length(sp.ms2)) {
    sp.ms2$sp_id <- paste0("MS2_SP", num2str(seq_len(length(sp.ms2))))
    ## Some importers/files (e.g. mzXML) do not provide `isolationWindowTargetMz`.
    ## Only fill `precursorMz` from it when it exists and contains usable values.
    precursor_now <- as.numeric(Spectra::precursorMz(sp.ms2))
    isolation_target <- tryCatch(
      as.numeric(sp.ms2$isolationWindowTargetMz),
      error = function(e) NULL
    )
    if (!is.null(isolation_target) &&
        length(isolation_target) == length(precursor_now) &&
        any(is.finite(isolation_target), na.rm = TRUE)) {
      ## Fill missing precursor values but preserve existing non-NA data.
      missing_prec <- !is.finite(precursor_now)
      precursor_now[missing_prec] <- isolation_target[missing_prec]
      sp.ms2$precursorMz <- precursor_now
    }
    Spectra::spectraNames(sp.ms2) <- sp.ms2$sp_id
    if ("isotope_tracer" %in% colnames(sampleInfo)) {
      sp.ms2$isotope_tracer <- sampleInfo$isotope_tracer[
        match(Biobase::sampleNames(sp.ms2), basename(sampleInfo$msData.files))
      ]
      sp.ms2$from_isotope_tracer <- !is.na(sp.ms2$isotope_tracer)
    }
    if ("sample.source" %in% colnames(sampleInfo)) {
      sp.ms2$sample.source <- sampleInfo$sample.source[
        match(Biobase::sampleNames(sp.ms2), basename(sampleInfo$msData.files))
      ]
    }
    object@spectra$MS2_Spectra <- onDiskData(
      sp.ms2,
      path = paste0(object@projectInfo$projectDir, "/MS2_Spectra.rds")
    )
  }

  object
}

#' @title Initialize xcms data from raw files
#' @description Read raw MS data files and create xcms experiments for both
#'   polarities, storing them in \code{object@xcmsData}. Also extracts and
#'   stores MS1 and MS2 spectra in \code{object@spectra}. The copy into
#'   \code{MsBackendMemory} uses \code{BiocParallel::SerialParam()} so peak
#'   matrices are not duplicated across workers.
#' @describeIn MSdev_workflow Initialize xcms data
#' @param object MSdev object
#' @return MSdev object with xcmsData and spectra populated
#' @export
MSdev_get_xcms <- function(object){

  if (.MSdev_has_ms1_xcms(object)) {
    if (!.MSdev_has_stored_Spectra(object)) {
      message(
        "xcms MS1 already present but @spectra is empty; ",
        "call MSdev_extract_Spectra() for a file-based fill, ",
        "or clear xcmsData and re-run MSdev_get_xcms / MSdev_xcmsProcessing"
      )
    }
    return(object)
  }

  message_with_time(" Importing files...")

  polarity.index <- c("0" = "Negative",
                      "1" = "Positive")
  ms1_list <- list()
  ms2_list <- list()
  for (i in c(0, 1)) {
    ## Import all polarity-matching files (including dual-polarity "0;1"),
    ## then keep polarity / MS1 via experiment-level filters (filterSpectra)
    ## so sample-spectrum links stay valid for later filterFile / [.
    sample.info.polarity <- object@sampleInfo %>%
      dplyr::filter(grepl(i, polarity))
    if (!nrow(sample.info.polarity)) {
      next
    }
    files <- sample.info.polarity$msData.files
    sd <- S4Vectors::DataFrame(sample.info.polarity, check.names = FALSE)
    file_bn <- basename(as.character(files))
    sn <- if ("sample.name" %in% colnames(sd)) {
      as.character(sd$sample.name)
    } else {
      file_bn
    }
    ## readMsExperiment requires rownames == basename(spectraFiles)
    sd$sampleNames <- sn
    rownames(sd) <- file_bn
    xcms.xcms <- MsExperiment::readMsExperiment(
      spectraFiles = files,
      sampleData = sd
    )
    xcms.xcms <- ProtGenerics::filterPolarity(xcms.xcms, i)

    ## Copy Spectra for @spectra (do not write filtered/backend-changed
    ## Spectra back into the experiment). Then MS1-only for xcmsData.
    ## SerialParam: setBackend otherwise uses MulticoreParam and copies
    ## every peak matrix in each worker before sending it back.
    sp <- ProtGenerics::spectra(xcms.xcms)
    if (length(sp)) {
      sp <- Spectra::setBackend(sp, Spectra::MsBackendMemory(),
                                BPPARAM = BiocParallel::SerialParam())
      sp1 <- Spectra::filterMsLevel(sp, 1L)
      sp2 <- Spectra::filterMsLevel(sp, 2L)
      if (length(sp1)) ms1_list[[length(ms1_list) + 1L]] <- sp1
      if (length(sp2)) ms2_list[[length(ms2_list) + 1L]] <- sp2
    }

    xcms.xcms <- ProtGenerics::filterMsLevel(xcms.xcms, 1L)
    polarity.tag <- paste0(polarity.index[as.character(i)], "MS1")
    object@xcmsData[[polarity.tag]] <- xcms.xcms
  }

  sp.ms1 <- if (length(ms1_list)) do.call(c, ms1_list) else NULL
  sp.ms2 <- if (length(ms2_list)) do.call(c, ms2_list) else NULL
  object <- .MSdev_finalize_Spectra(object, sp.ms1 = sp.ms1, sp.ms2 = sp.ms2)
  message_with_time(" Importing files Done...")
  return(object)
}

#' @title Process DDA data using xcms
#' @description Perform peak detection on DDA data using xcms, grouping features across samples.
#' @param object MSdev
#' @param BPPARAM BiocParallel backend passed to xcms peak processing.
#' @param ... additional arguments passed to \code{\link{xcmsProcessingMS1}}.
#' @return MSdev
#' @export
xcmsProcessingMSdev.DDA <- function(object,
                                    BPPARAM = BiocParallel::SnowParam(
                                      workers = max(1L, floor(parallel::detectCores() / 3)),
                                      progressbar = TRUE
                                    ),
                                    ...){

  xcms.param <- get_MSdev_param(object )
  sampleInfo <-dplyr::filter(object@sampleInfo,
                                xcmsProcessing %in% c("MS1","Both")
  )%>%
    dplyr::filter(!is.na(msData.files))

  polarity.index <- c("0" = "Negative",
                      "1"="Positive")
  for (i in c(0,1)) {
    sample.info.polarity <- sampleInfo%>%
      #dplyr::filter(polarity %in% c(i,-1,"0;1"))%>%
      dplyr::filter(grepl(i,polarity))
    polarity.tag <- paste0(polarity.index[as.character(i)], "MS1")
    if (!nrow(sample.info.polarity)) {
      xcms.xcms <-NA
      next
    }
    xcms_slot <- object@xcmsData[[polarity.tag]]
    if (is.null(xcms_slot) || identical(xcms_slot, NA)) next
    xcms.xcms <- xcms::filterFile(
      xcms_slot,
      which(Biobase::pData(xcms_slot)$sample.name%in% sample.info.polarity$sample.name)
    )

    xcms.xcms <-
      xcmsProcessingMS1(xcms.xcms = xcms.xcms,
                        ion_mode = i,
                        xcms_param  = xcms.param,
                        BPPARAM = BPPARAM,
                        ...
    )

    xcms.xcms <- xcms_get_feature_stat(xcms.xcms )
    xcms.xcms -> object@xcmsData[[polarity.tag]]



  }


  object




}


xcmsProcessingMSdev.MRM <- function(object){

  xcms.param <- get_MSdev_param(object )
  sampleInfoPos <-object@sampleInfo%>%
    dplyr::filter(!is.na(msData.file.positive))

  object@xcmsData$PositiveMS1  <- xcmsProcessingMRM(msDataFiles = sampleInfoPos$msData.file.positive,
                                                    peaksGroup =sampleInfoPos$sample.type,
                                                    centWaveParam = xcms.param$findpeak.param
  )

  Biobase::pData(object@xcmsData$PositiveMS1) <- cbind(Biobase::pData(object@xcmsData$PositiveMS1),
                                                       sampleInfoPos)



}

extractFeature <- function(object){

  object@xcmsData$positiveFeature <- as.data.frame(xcms::featureDefinitions(object@xcmsData$PositiveMS1))
  object@xcmsData$negativeFeature <- as.data.frame(xcms::featureDefinitions(object@xcmsData$NegativeMS1))
  object

}

get_MSdev_param <- function(object){


  if (!is.null(object@processingInfo$MSdevParam )) {
    return(object@processingInfo$MSdevParam )
  }

  if (object@experimentInfo@General$Name == "Metabolomics_YLF") {

    fpp <- xcms::MassifquantParam(ppm = 5,
                            peakwidth = c(5,60),
                            mzCenterFun  = "wMeanApex3",
                            snthresh = 3,
                            prefilter = c(3,100),
                            verboseColumns=T,
                            withWave = T)
    gpp <- xcms::PeakDensityParam("A",bw = 5,
                            minFraction = 0.3,binSize = 0.002)

    ### temp for Astral
    if ("Orbitrap Astral"  %in% object@projectInfo$msModel ) {

      fpp <- xcms::MassifquantParam(ppm = 5,
                              peakwidth = c(5,60),
                              mzCenterFun  = "wMeanApex3",
                              snthresh = 10,
                              prefilter = c(3,100),
                              verboseColumns=T,
                              withWave = T)
    }

    msdev.param <- list(findChromPeaks = fpp,
                        groupChromPeaks = gpp)
    return(msdev.param)
  }

  msdev.param <- get_MSdev_xcms_param_by_exp(object)
  return(msdev.param)



}


#' @describeIn MSdev_workflow set xcms parameters
#' @title Set xcms parameters for MSdev
#' @description Set custom xcms parameters for peak detection and grouping in an MSdev object.
#' These parameters will be used during xcms processing.
#'
#' @param object MSdev object
#' @param findChromPeaks xcms parameter object for peak detection.
#'   If `NULL` (default), uses the value from `get_MSdev_param(object)`.
#' @param groupChromPeaks xcms parameter object for peak grouping.
#'   If `NULL` (default), uses the value from `get_MSdev_param(object)`.
#'
#' @return MSdev object with updated parameters
#' @export
#'
#' @examples
#' \dontrun{
#' # Create a new MSdev object
#' msdev <- MSdev(rawDataDir = "path/to/raw/data")
#'
#' # Set custom CentWave parameters
#' cwp <- xcms::CentWaveParam(
#'   ppm = 10,
#'   peakwidth = c(5, 20),
#'   snthresh = 100,
#'   prefilter = c(3, 100)
#' )
#'
#' # Set custom grouping parameters
#' gpp <- xcms::PeakDensityParam(
#'   sampleGroups = "A",
#'   bw = 5,
#'   minFraction = 0.6,
#'   binSize = 0.015
#' )
#'
#' # Apply parameters to MSdev object
#' msdev <- MSdev_set_param(msdev, findChromPeaks = cwp, groupChromPeaks = gpp)
#' }
MSdev_set_param <- function(object,
                            findChromPeaks = NULL,
                            groupChromPeaks = NULL
                            ){

  default.param <- get_MSdev_param(object)
  if (is.null(findChromPeaks)) {
    findChromPeaks <- default.param$findChromPeaks
  }
  if (is.null(groupChromPeaks)) {
    groupChromPeaks <- default.param$groupChromPeaks
  }

  msdev.param <- list(findChromPeaks = findChromPeaks,
                      groupChromPeaks = groupChromPeaks)
  object@processingInfo$MSdevParam  <- msdev.param

  return(object)

}



get_MSdev_xcms_param_by_exp <- function(object){



  MS.mode <- object@projectInfo$msAcquisition
  MS.instru <-object@projectInfo$msModel
  MS.LC.rate <- object@experimentInfo@Chroma_gradient[[1]]$Flow_rate%>%mean
  MS.LC.time <- object@experimentInfo@Chroma_gradient[[1]]$time%>%max
  cwp <- xcms::CentWaveParam(fitgauss = F, verboseColumns = T, verboseBetaColumns = T)

  ### ppm
  cwp@ppm <- switch(MS.instru,
                    "Q Exactive Plus" = 10,
                    "TripleTOF 6600" = 25,
                    20)

  cwp@peakwidth <-switch(as.character(MS.LC.rate),
                         "0.5" = c(5,20),
                         "0.3" = c(15,200),
                         c(5,20))

  cwp@snthresh <- switch(MS.instru,
                         "Q Exactive Plus" = 100,
                         "SCIEX TripleTOF 6600" = 100,
                         "Thermo Quantis" = 0,
                         100)
  cwp@prefilter <- switch(MS.instru,
                          "Q Exactive Plus" = c(3,1000),
                          "SCIEX TripleTOF 6600" = c(3,100),
                          "Thermo Quantis" = c(3,100),
                          c(3,100))

  ### group peaks param
  {
    gpp <- xcms::PeakDensityParam(sampleGroups = "A",
                            bw = 5,
                            minFraction = 0.6,
                            binSize = 0.015)


  }

  msdev.param <- list(findChromPeaks = cwp,
                      groupChromPeaks = gpp)


  return(msdev.param)


}


#' @title extractSpectra_fullscan_DDA
#' @description extract all MS2 Spectra from `object@sampleInfo$msDataFile` which `sampleInfo$xcmsProcessing` %in% % c("Both","MS2"),
#' return store in `object@spectra$positiveMS2`
#' @param object a `MSdev` object
#'
#' @return  a `MSdev` object
#' @export
#'

extractSpectra_fullscan_DDA <- function(object){

  sampleInfo <- object@sampleInfo%>%
    dplyr::filter(xcmsProcessing %in% c("Both","MS2"))
  if (nrow(sampleInfo)==0) {
    spectra.pos <- Spectra::Spectra()
    spectra.neg <- Spectra::Spectra()
  } else {
    spectra.pos <- Spectra::Spectra(na.omit(sampleInfo$msData.file.positive),backend = Spectra::MsBackendDataFrame())%>%
      filterMsLevel(2)

    spectra.neg <- Spectra::Spectra(na.omit(sampleInfo$msData.file.negative),backend = Spectra::MsBackendDataFrame())%>%
      filterMsLevel(2)
  }


  object@spectra$positiveMS2 <- spectra.pos
  object@spectra$negativeMS2 <- spectra.neg
  return(object)

}




#' @title featureSpectra_fullscan_DDA
#' @description extrat spectra from `MSdev@spectra` according to mz and rt of feature,
#' extracted spectra store in `object@spectra$positiveFeatureMS2` and `object@spectra$negativeFeatureMS2`,
#' a list contain `Spectra` object of each feature, empty `Spectra` with precursorMz and rtime
#'
#' @param object a `MSdev` object
#'
#' @return a `MSdev` object
#'
#' @export
#'

featureSpectra_fullscan_DDA <- function(object){

  .matchSP <- function(x,spectras,
                       mz_ppm = 10,
                       rt_tol = 30){
    mz <- x$mzmed
    rt <- x$rtmed
    mzError <- abs((mz - spectras$precursorMz)/mz*1e6)
    rtError <- abs(rt- spectras$rtime)
    matchedspectras_id <- which(mzError < mz_ppm &rtError < rt_tol)
    if (length(matchedspectras_id)==0) {
      matchedspectras <- makeSpectra(mz,rt)
      matchedspectras$feature_id <- rownames(x)
      return(matchedspectras)
    }else{
      matchedspectras <- spectras[matchedspectras_id]
      matchedspectras$feature_id <- rownames(x)
      return(matchedspectras)
    }


  }

  object@spectra$positiveFeatureMS2 <- apply(xcms::featureDefinitions(object@xcmsData$PositiveMS1), 1, .matchSP , object@spectra$positiveMS2 )
  object@spectra$negativeFeatureMS2 <- apply(xcms::featureDefinitions(object@xcmsData$NegativeMS1), 1, .matchSP , object@spectra$negativeMS2 )


  object
}


annotateMSdev <- function(object){

  .annotateMSdev <- function(featureMS2 , candidate){

    BiocParallel::bplapply(1:length(featureMS2),function(i){
      annotateSpectraMSdb(featureMS2[[i]],candidate[[i]])
    },BPPARAM = BiocParallel::SerialParam(
      progressbar = T))
  }
  object@annotation$positiveAnnotation <- .annotateMSdev(featureMS2 = object@spectra$positiveFeatureMS2,
                                                         candidate = object@annotation$positiveCandidate)
  object@annotation$negativeAnnotation <- .annotateMSdev(featureMS2 = object@spectra$negativeFeatureMS2,
                                                         candidate = object@annotation$negativeCandidate)



  return(object)
}

dropSpectra <- function(object){

  object@spectra$positiveMS2 <- NULL
  object@spectra$negativeMS2 <- NULL
  object@annotation$positiveCandidate <- NULL
  object@annotation$negativeCandidate <- NULL
  return(object)
}



adjustFeatureByIS <-function(object,to.adjust = "featureRaw"){

  object <- findISMSdev(object,corr.thred = 0.3)
  features <- object@advancedAna[[to.adjust]]%>%
    dplyr::mutate(internal_standard =object@advancedAna$featureRaw$internal_standard[match(
      feature_id ,object@advancedAna$featureRaw$feature_id
    )],.before = qc_rsd )
  sample.info <- object@sampleInfo%>%
    dplyr::filter(xcmsProcessing%in% c("Both","MS1"),
                  sample.type!= "GQC")

  feature.matrix <- features%>%
    column_to_rownames("feature_id")%>%
    dplyr::select(sample.info$sample.name)

  {### pos

    is.norm <- feature.matrix[features%>%
                                dplyr::filter(ion_mode == "positive",
                                              !is.na(internal_standard))%>%
                                pull(feature_id),]%>%
      apply(1,function(x){x/mean(x,na.rm = T)})%>%
      apply(1,mean)
    feature.matrix.pos <- feature.matrix[features %>%
                                          dplyr::filter(ion_mode == "positive") %>%
                                          pull(feature_id), , drop = FALSE]
    feature.matrix.pos <- t(t(feature.matrix.pos) / is.norm)

    }
  {### neg

    is.norm <- feature.matrix[features%>%
                                dplyr::filter(ion_mode == "negative",
                                              !is.na(internal_standard))%>%
                                pull(feature_id),]%>%
      apply(1,function(x){x/mean(x,na.rm = T)})%>%
      apply(1,mean)
    feature.matrix.neg <- feature.matrix[features %>%
                                          dplyr::filter(ion_mode == "negative") %>%
                                          pull(feature_id), , drop = FALSE]
    feature.matrix.neg <- t(t(feature.matrix.neg) / is.norm)

  }
  feature.matrix <- rbind(feature.matrix.neg,feature.matrix.pos)[features$feature_id,sample.info$sample.name]
  features[,sample.info$sample.name] <- feature.matrix


  features -> object@advancedAna[["feature"]]

  return(object)





}

adjustFeatureByGQC <- function(msdev.object,to.adjust = "featureRaw"){

  sampleinfo <- msdev.object@sampleInfo%>%
    dplyr::filter(xcmsProcessing%in% c("Both","MS1") )
  GQC.sampleinfo <- msdev.object@sampleInfo%>%
    dplyr::filter(sample.type == "GQC")

  sample.matrix <- msdev.object@advancedAna[[to.adjust]]%>%
    column_to_rownames("feature_id")%>%
    dplyr::select(sampleinfo$sample.name)%>%t

  .adjust.fun <- function(x){
    fit.df <- data.frame(y =GQC.sampleinfo$QC.gradient.concentraion,
                         x = x[GQC.sampleinfo$sample.name])%>%
      dplyr::filter(!is.na(x))

    if (nrow(fit.df)<=1) {
      return(c(x, r2 = 0))

    }
    #fit <- lm(y~x , data = fit.df)
    fit <- e1071::svm(y~x , data = fit.df)
    fit.pred <- predict(fit,newdata = data.frame(x = x ))
    fit.pred <- fit.pred[names(x)]
    names(fit.pred) <- names(x)
    r2 <- cor(fit.df$y,predict(fit))^2
    return(c(fit.pred , r2 = r2))

  }



  adjusted.matrix  <- apply(sample.matrix,2, .adjust.fun)%>%t
  msdev.object@advancedAna[["feature"]] <- msdev.object@advancedAna[[to.adjust]]
  msdev.object@advancedAna[["feature"]][ ,sampleinfo$sample.name] <-adjusted.matrix[,sampleinfo$sample.name]
  msdev.object@advancedAna[["feature"]] <- msdev.object@advancedAna[["feature"]]%>%
    dplyr::mutate(gqc_r2 = adjusted.matrix[,"r2"],.before = qc_rsd)

  msdev.object
}

findFeature <- function(object,
                        exact_mass =100,
                        retention_time = 100,
                        ppm = 10,rt.err = 10, ion_mode = 1 ){

  ion_mz <- exact_mass+ifelse(ion_mode==1 , 1.007825,-1.007825)
  ion_mode_char <- ifelse(ion_mode==1 , "positive","negative")

  rt.err <- ifelse(is.na(retention_time),Inf, rt.err)
  retention_time <- ifelse(is.na(retention_time),0, retention_time)

  feature <- object@advancedAna$featureRaw
  feature_matched <- feature%>%
    dplyr::filter( ion_mode == ion_mode_char,
                   mz > ion_mz-ion_mz*ppm/1e6,
                   mz <  ion_mz+ion_mz*ppm/1e6)%>%
    dplyr::filter(rt > retention_time - rt.err,
                  rt < retention_time + rt.err)

  return(feature_matched)
}

#' @title Find internal standard features in MSdev
#' @description Find features of internal standards listed in `object@experimentInfo@Internal_Standard`
#' by `Exact_mass` and `Retention_time` (if provided).
#' Only `\[M+H\]` and `\[M-H\]` adducts are considered. Correlation and intensity will be plotted based on `object@advancedAna[["featureRaw"]]`.
#' A column "internal_standard" will be added to `object@advancedAna[["featureRaw"]]`
#'
#' @param object MSdev
#' @param corr.thred cor
#'
#' @return MSdev
#' @export
#'

findISMSdev <- function(object ,to.adjust = "featureRaw",corr.thred = 0.6){

  internal.standard <- object@experimentInfo@Internal_Standard%>%as.data.frame()
  feature <-  object@advancedAna[[to.adjust]]%>%
    dplyr::mutate( .before = qc_rsd,
                   internal_standard = NA)
  for (i in 1:nrow(internal.standard)) {
    ft.pos <- findFeature(object ,
                          exact_mass = internal.standard$Exact_mass[i],
                          retention_time = internal.standard$Retention_time[i]*60,
                          ppm = 10,rt.err = 10,ion_mode = 1)$feature_id

    ft.neg <- findFeature(object ,
                          exact_mass = internal.standard$Exact_mass[i],
                          retention_time = internal.standard$Retention_time[i]*60,
                          ppm = 10,rt.err = 10,ion_mode = 0)$feature_id

    feature <- feature%>%
      dplyr::mutate( .before = qc_rsd,
                     internal_standard = ifelse(feature_id %in% c(ft.pos,ft.neg),internal.standard$Compound_name[i],internal_standard))
  }



  feature.internal.standard <- feature %>%
    dplyr::filter(!is.na(internal_standard))

  { ### confirm by correlation

    sampleinfo <- object@sampleInfo%>%
      dplyr::filter(xcmsProcessing %in% c("Both","MS1"))%>%
      dplyr::filter(sample.type %in% c("QC","Sample","GQC"))

    feature.matrix <- feature.internal.standard%>%
      column_to_rownames("feature_id")%>%
      dplyr::select(sampleinfo$sample.name)%>%
      as.matrix()

    feature.matrix <- apply(feature.matrix,1,function(x){
      x[is.na(x)] <- min(x,na.rm = T)/10
      return(x)}
    )%>%t
    cor.matrix <- cor(t(feature.matrix))
    high.cor <-apply(cor.matrix, 1, mean)>corr.thred

    feature.internal.standard <- feature.internal.standard[high.cor,]
    feature.matrix <- feature.matrix[high.cor,]
    cor.matrix <- cor(t(feature.matrix))

    corrplot::corrplot(cor.matrix  ,is.corr = F,
                       tl.col = "black",
                       col = colorRampPalette(c("#0A3A70","white","#FF6666"))(100),
                       col.lim = c(min(cor.matrix),1))
    dir.create(paste0(object@projectInfo[["msDataDir"]],"/dataProcessing"))
    export::graph2pdf(file = paste0(object@projectInfo[["msDataDir"]],"/dataProcessing/Internal_Standard_Corr.pdf"),
                      width = nrow(cor.matrix)*0.7,height = nrow(cor.matrix)*0.7)
    openxlsx::write.xlsx(feature.internal.standard,
                         file = paste0(object@projectInfo[["msDataDir"]],"/dataProcessing/Internal_Standard.xlsx"))

    }
  feature <- feature%>%
    dplyr::mutate(internal_standard = ifelse(feature_id %in% feature.internal.standard$feature_id,
                                             internal_standard,NA))
  { # plot internal standard intensity
    p.list <- list()
    for (i in 1:nrow(feature.internal.standard)) {
      if (feature.internal.standard$ion_mode[i] == "positive") {
        plot_xcms_feature_intensity(object@xcmsData$PositiveMS1,
                                    sub(feature.internal.standard$feature_id[i],pattern = "_pos",replacement = ""))+
          labs(title =feature.internal.standard$feature_id[i] )->p
        p.list[[i]] <- p
      }else{
        plot_xcms_feature_intensity(object@xcmsData$NegativeMS1,
                                    sub(feature.internal.standard$feature_id[i],pattern = "_neg",replacement = ""))+
          labs(title =feature.internal.standard$feature_id[i] )->p
        p.list[[i]] <- p

      }


    }

    (ggplot()+theme_void())/p.list+plot_layout(guides = 'collect')->p.all
    export::graph2pdf(p.all,file = paste0(object@projectInfo[["msDataDir"]],"/dataProcessing/Internal_Standard_Intensity.pdf"),
                      width =5,height = 2*length(p.list))


    }

  object@advancedAna$featureRaw <-feature
  return(object)




}







#' @describeIn MSdev_workflow plot peak presence heatmap across samples
#' @title Plot peaks presence heatmap across samples
#' @description Plot a heatmap using ComplexHeatmap showing whether each feature's peak is detected (present) or not detected (absent) in each sample.
#' @param object MSdev object
#' @param target character. xcmsData element: "PositiveMS1" or "NegativeMS1" (shorthand: "pos"/"neg").
#' @param top_n integer. Maximum number of features to plot (default Inf). Features are sorted by detection rate.
#' @return ComplexHeatmap object
#' @export
#'

plot_MSdev_sample_peaks <- function(object, target = "PositiveMS1", top_n = Inf) {

  target <- switch(as.character(target),
    "pos" =, "Pos" =, "POS" =, "positive" =, "Positive" =, "PositiveMS1" = "PositiveMS1",
    "neg" =, "Neg" =, "NEG" =, "negative" =, "Negative" =, "NegativeMS1" = "NegativeMS1",
    stop("target must be 'PositiveMS1' or 'NegativeMS1' (shorthand: 'pos'/'neg')")
  )
  xcms.xcms <- object@xcmsData[[target]]
  if (is.null(xcms.xcms) || identical(xcms.xcms, NA)) {
    message("xcmsData$", target, " is NULL or NA")
    return(NULL)
  }

  fval <- xcms::featureValues(xcms.xcms, value = "maxo")
  sample.info <- Biobase::pData(xcms.xcms)

  presence <- !is.na(fval)
  detection_rate <- rowSums(presence) / ncol(presence)
  presence <- presence[order(detection_rate, decreasing = F), , drop = F]
  if (nrow(presence) > top_n) {
    presence <- presence[1:top_n, , drop = FALSE]
  }

  mat <- ifelse(presence, "Present", "Absent")
  col_fun <- c("Absent" = "white", "Present" = "black")

  n_features <- nrow(presence)
  n_samples <- ncol(presence)
  peak_count <- colSums(presence)

  top_anno <- ComplexHeatmap::HeatmapAnnotation(
    count = ComplexHeatmap::anno_text(
      as.character(peak_count),
      rot = 0,
      just = "center",
      gp = grid::gpar(fontsize = 5)
    ),
    show_annotation_name = TRUE,
    annotation_name_side = "left",
    annotation_name_gp = grid::gpar(fontsize = 7)
  )

  ha <- ComplexHeatmap::Heatmap(
    mat,
    name = "Peak",
    col = col_fun,
    top_annotation = top_anno,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    show_row_names = FALSE,
    column_names_rot = -45,
    column_names_gp = grid::gpar(fontsize = ifelse(n_samples > 30, 4, 6)),
    column_title = paste0("Peak presence - ", target, " (", n_features, " features x ", n_samples, " samples)"),
    column_title_gp = grid::gpar(fontsize = 10)
  )

  return(ha)
}


.msdev_polarity_from_feature_id <- function(feature_id) {
  fid <- as.character(feature_id)[[1L]]
  if (grepl("neg", fid, ignore.case = TRUE)) {
    return("Negative")
  }
  if (grepl("pos", fid, ignore.case = TRUE)) {
    return("Positive")
  }
  NA_character_
}

.msdev_xcms_feature_id <- function(feature_id) {
  sub("_(pos|neg)$", "", as.character(feature_id)[[1L]], ignore.case = TRUE)
}

.msdev_get_xcms <- function(object, polarity) {
  if (is.na(polarity) || !nzchar(polarity)) {
    return(NULL)
  }
  keys <- if (identical(polarity, "Positive")) {
    c("PositiveMS1", "Positive")
  } else {
    c("NegativeMS1", "Negative")
  }
  for (k in keys) {
    x <- object@xcmsData[[k]]
    if (!is.null(x) && !identical(x, NA)) {
      return(x)
    }
  }
  NULL
}

.msdev_resolve_export_feature_ids <- function(object, feature_id = NULL) {
  all_id <- .msdev_all_feature_ids(object)
  if (!length(all_id)) {
    stop("No feature IDs found in featureRaw, feature.se, or xcmsData")
  }
  if (is.null(feature_id)) {
    return(all_id)
  }
  feature_id <- unique(as.character(feature_id))
  missing_id <- setdiff(feature_id, all_id)
  if (length(missing_id)) {
    warning("Unknown feature_id skipped: ",
            paste(missing_id, collapse = ", "))
    feature_id <- intersect(feature_id, all_id)
  }
  feature_id
}

.msdev_export_dir <- function(object, out.dir, subdir) {
  if (is.null(out.dir) || !nzchar(out.dir)) {
    project_dir <- object@projectInfo$projectDir
    if (is.null(project_dir) || !nzchar(project_dir)) {
      stop("`out.dir` is missing and `object@projectInfo$projectDir` is empty")
    }
    out.dir <- file.path(project_dir, subdir)
  }
  dir.create(out.dir, recursive = TRUE, showWarnings = FALSE)
  normalizePath(out.dir, winslash = "/", mustWork = TRUE)
}

.msdev_all_feature_ids <- function(object) {
  fr <- object@advancedAna$featureRaw
  if (is.data.frame(fr) && nrow(fr) && "feature_id" %in% names(fr)) {
    ids <- unique(as.character(fr$feature_id))
    return(ids[!is.na(ids) & nzchar(ids)])
  }
  se <- object@advancedAna$feature.se
  if (!is.null(se) && inherits(se, "SummarizedExperiment") && nrow(se) > 0L) {
    rda <- SummarizedExperiment::rowData(se)
    ids <- if ("feature_id" %in% colnames(rda)) {
      as.character(rda$feature_id)
    } else {
      rownames(se)
    }
    ids <- unique(ids)
    return(ids[!is.na(ids) & nzchar(ids)])
  }
  ids <- character()
  for (pol in c("Positive", "Negative")) {
    x <- .msdev_get_xcms(object, pol)
    if (is.null(x) || !.xcms_has_features(x)) {
      next
    }
    fdf <- xcms::featureDefinitions(x)
    fid <- if ("feature_id" %in% colnames(fdf)) {
      as.character(fdf$feature_id)
    } else {
      rownames(fdf)
    }
    suffix <- if (identical(pol, "Positive")) "_pos" else "_neg"
    need <- !grepl("_(pos|neg)$", fid, ignore.case = TRUE)
    fid[need] <- paste0(fid[need], suffix)
    ids <- c(ids, fid)
  }
  unique(ids[!is.na(ids) & nzchar(ids)])
}

.msdev_ref_precursor_mz <- function(sp) {
  pmz <- suppressWarnings(as.numeric(.msdev_sp_var(sp, "precursorMz")))
  if (is.finite(pmz) && abs(pmz - 100) > 1e-3) {
    return(pmz)
  }
  em <- suppressWarnings(as.numeric(.msdev_sp_var(sp, "exactmass")))
  adduct <- as.character(.msdev_sp_var(sp, "adduct"))
  if (!is.finite(em)) {
    return(pmz)
  }
  delta <- if (grepl("M-H", adduct, fixed = TRUE) || grepl("[M-H]", adduct, fixed = TRUE)) {
    -1.007276466
  } else {
    1.007276466
  }
  em + delta
}

.msdev_sp_var <- function(sp, var) {
  if (is.null(sp) || !length(sp) || !var %in% Spectra::spectraVariables(sp)) {
    return(NA)
  }
  x <- sp[[var]]
  if (is.null(x) || !length(x)) {
    return(NA)
  }
  x[[1L]]
}

.msdev_get_legacy_annotation <- function(object, feature_id) {
  fr <- object@advancedAna$featureRaw
  if (!is.data.frame(fr) || !nrow(fr) || !"feature_id" %in% names(fr)) {
    return(NULL)
  }
  feature.data <- fr[as.character(fr$feature_id) == as.character(feature_id), , drop = FALSE]
  if (!nrow(feature.data) || is.null(feature.data$ion_mode)) {
    return(NULL)
  }
  ion <- as.character(feature.data$ion_mode[[1L]])
  ann <- object@annotation[[paste0(ion, "Annotation")]]
  xcms.ft <- object@xcmsData[[paste0(ion, "Feature")]]
  if (is.null(ann) || is.null(xcms.ft)) {
    return(NULL)
  }
  xcms_fid <- gsub("_|pos|neg", "", feature_id)
  idx <- which(rownames(xcms.ft) == xcms_fid)
  if (!length(idx)) {
    return(NULL)
  }
  list(feature.data = feature.data, annotation = ann[[idx[[1L]]]])
}

.msdev_match_ms2 <- function(sp, mz, rt, ppm = 20, rt.tol = 10) {
  if (is.null(sp) || !length(sp) || !is.finite(mz) || !is.finite(rt)) {
    return(NULL)
  }
  if (any(Spectra::msLevel(sp) != 2L)) {
    sp <- Spectra::filterMsLevel(sp, 2L)
  }
  if (!length(sp)) {
    return(NULL)
  }
  pmz <- sp$precursorMz
  prt <- sp$rtime
  hit <- abs(pmz - mz) / mz * 1e6 < ppm & abs(prt - rt) < rt.tol
  hit[is.na(hit)] <- FALSE
  if (!any(hit)) {
    return(NULL)
  }
  sp[which(hit)]
}

.msdev_get_exp_ms2 <- function(object, feature_id, ppm = 20, rt.tol = 10) {
  legacy <- .msdev_get_legacy_annotation(object, feature_id)
  if (!is.null(legacy) && !is.null(legacy$annotation$expSpec) &&
      length(legacy$annotation$expSpec)) {
    return(legacy$annotation$expSpec)
  }
  pol <- .msdev_polarity_from_feature_id(feature_id)
  xcms_fid <- .msdev_xcms_feature_id(feature_id)
  x <- .msdev_get_xcms(object, pol)
  if (is.null(x) || !.xcms_has_features(x)) {
    return(NULL)
  }
  fdf <- as.data.frame(xcms::featureDefinitions(x))
  if (!xcms_fid %in% rownames(fdf)) {
    return(NULL)
  }
  row <- fdf[xcms_fid, , drop = FALSE]
  pol_int <- if (identical(pol, "Positive")) 1L else 0L

  if ("ms2_id" %in% names(row) && length(unlist(row$ms2_id))) {
    sp.ms2 <- tryCatch(
      get_MSdev_Spectra(object, msLevel = 2L, polarity = pol_int),
      error = function(e) NULL
    )
    ids <- as.character(unlist(row$ms2_id))
    if (!is.null(sp.ms2) && length(sp.ms2) && length(ids)) {
      hit <- match(ids, Spectra::spectraNames(sp.ms2))
      if (all(is.na(hit)) && "sp_id" %in% Spectra::spectraVariables(sp.ms2)) {
        hit <- match(ids, as.character(sp.ms2$sp_id))
      }
      hit <- hit[!is.na(hit)]
      if (length(hit)) {
        return(sp.ms2[hit])
      }
    }
  }

  sp.xcms <- tryCatch(ProtGenerics::spectra(x), error = function(e) NULL)
  sp.hit <- .msdev_match_ms2(sp.xcms, row$mzmed, row$rtmed, ppm = ppm, rt.tol = rt.tol)
  if (!is.null(sp.hit) && length(sp.hit)) {
    return(sp.hit)
  }

  sp.ms2 <- tryCatch(
    get_MSdev_Spectra(object, msLevel = 2L, polarity = pol_int),
    error = function(e) NULL
  )
  .msdev_match_ms2(sp.ms2, row$mzmed, row$rtmed, ppm = ppm, rt.tol = rt.tol)
}

.msdev_open_cpdb <- function(object, cpdb = NULL, cpdb_path = NULL) {
  if (inherits(cpdb, "CompDb")) {
    return(cpdb)
  }
  cpdb_path <- .msdev_resolve_cpdb_path(object, cpdb_path)
  if (is.null(cpdb_path)) {
    return(NULL)
  }
  CompoundDb::CompDb(cpdb_path)
}

.msdev_ion_index_cache <- new.env(parent = emptyenv())

.msdev_cpdb_path_key <- function(cpdb) {
  tryCatch(as.character(cpdb@dbcon@dbname), error = function(e) "cpdb")
}

.msdev_get_ion_index <- function(cpdb, polarity) {
  pol <- as.integer(polarity)[[1L]]
  key <- paste(.msdev_cpdb_path_key(cpdb), pol, sep = "|")
  if (exists(key, envir = .msdev_ion_index_cache, inherits = FALSE)) {
    return(.msdev_ion_index_cache[[key]])
  }
  cols <- intersect(
    c("compound_id", "formula", "exactmass", "has_sp", "name"),
    CompoundDb::compoundVariables(cpdb, includeId = TRUE)
  )
  cpdbt <- as.data.frame(CompoundDb::compounds(cpdb, columns = cols))
  if ("has_sp" %in% names(cpdbt)) {
    cpdbt <- cpdbt[which(as.numeric(cpdbt$has_sp) > 0), , drop = FALSE]
  }
  if (!nrow(cpdbt) || !"exactmass" %in% names(cpdbt)) {
    .msdev_ion_index_cache[[key]] <- cpdbt
    return(cpdbt)
  }
  delta <- if (identical(pol, 1L)) 1.007276466 else -1.007276466
  cpdbt$ion_mz <- as.numeric(cpdbt$exactmass) + delta
  cpdbt$adduct <- if (identical(pol, 1L)) "[M+H]+" else "[M-H]-"
  cpdbt <- cpdbt[is.finite(cpdbt$ion_mz), , drop = FALSE]
  .msdev_ion_index_cache[[key]] <- cpdbt
  message_with_time("Indexed ", nrow(cpdbt), " CompDb ions for polarity ", pol)
  cpdbt
}

.msdev_spectra_by_compound_id <- function(cpdb, compound_id, polarity = NULL) {
  compound_id <- unique(as.character(compound_id))
  compound_id <- compound_id[!is.na(compound_id) & nzchar(compound_id)]
  if (!length(compound_id)) {
    return(NULL)
  }
  sp_list <- lapply(compound_id, function(id) {
    sp <- tryCatch(
      Spectra::Spectra(cpdb, filter = ~ compound_id == id),
      error = function(e) NULL
    )
    if (is.null(sp) || !length(sp)) {
      return(NULL)
    }
    tryCatch(
      Spectra::setBackend(
        sp,
        Spectra::MsBackendMemory(),
        BPPARAM = BiocParallel::SerialParam()
      ),
      error = function(e) sp
    )
  })
  sp_list <- sp_list[vapply(sp_list, function(x) !is.null(x) && length(x) > 0L, logical(1))]
  if (!length(sp_list)) {
    return(NULL)
  }
  sp <- if (length(sp_list) == 1L) sp_list[[1L]] else do.call(c, unname(sp_list))
  if (!is.null(polarity) && length(sp)) {
    pol_int <- as.integer(polarity)[[1L]]
    sp <- tryCatch(ProtGenerics::filterPolarity(sp, pol_int), error = function(e) sp)
  }
  if (!length(sp)) {
    return(NULL)
  }
  tryCatch(
    Spectra::setBackend(
      sp,
      Spectra::MsBackendMemory(),
      BPPARAM = BiocParallel::SerialParam()
    ),
    error = function(e) sp
  )
}

.msdev_get_ref_ms2 <- function(object, feature_id, cpdb = NULL, ppm = 20) {
  legacy <- .msdev_get_legacy_annotation(object, feature_id)
  if (!is.null(legacy) && !is.null(legacy$annotation$refSpec) &&
      length(legacy$annotation$refSpec)) {
    return(legacy$annotation$refSpec)
  }
  cpdb <- .msdev_open_cpdb(object, cpdb = cpdb)
  if (is.null(cpdb)) {
    return(NULL)
  }
  pol <- .msdev_polarity_from_feature_id(feature_id)
  xcms_fid <- .msdev_xcms_feature_id(feature_id)
  x <- .msdev_get_xcms(object, pol)
  if (is.null(x) || !.xcms_has_features(x)) {
    return(NULL)
  }
  fdf <- as.data.frame(xcms::featureDefinitions(x))
  if (!xcms_fid %in% rownames(fdf)) {
    return(NULL)
  }
  row <- fdf[xcms_fid, , drop = FALSE]
  pol_int <- if (identical(pol, "Positive")) 1L else 0L

  cids <- character()
  if ("compound_id" %in% names(row)) {
    cid <- as.character(row$compound_id[[1L]])
    if (length(cid) && !is.na(cid) && nzchar(cid)) {
      cids <- cid
    }
  }
  if (!length(cids) && "candidate.id" %in% names(row)) {
    cids <- as.character(unlist(row$candidate.id[[1L]]))
    cids <- cids[!is.na(cids) & nzchar(cids)]
  }
  if (!length(cids)) {
    mz <- as.numeric(row$mzmed)[[1L]]
    if (!is.finite(mz)) {
      return(NULL)
    }
    idx_tbl <- .msdev_get_ion_index(cpdb, pol_int)
    if (!nrow(idx_tbl) || !"ion_mz" %in% names(idx_tbl)) {
      return(NULL)
    }
    err <- abs(idx_tbl$ion_mz - mz) / mz * 1e6
    keep <- which(is.finite(err) & err < ppm)
    if (!length(keep)) {
      return(NULL)
    }
    keep <- keep[order(err[keep])]
    keep <- head(keep, 20L)
    cids <- unique(as.character(idx_tbl$compound_id[keep]))
  }
  .msdev_spectra_by_compound_id(cpdb, cids, polarity = pol_int)
}

.msdev_feature_plot_info <- function(object, feature_id) {
  info <- list(
    mz = NA, rt = NA, score = NA, name = NA, adduct = NA
  )
  legacy <- .msdev_get_legacy_annotation(object, feature_id)
  if (!is.null(legacy)) {
    fd <- legacy$feature.data
    for (nm in names(info)) {
      if (nm %in% names(fd) && length(fd[[nm]])) {
        info[[nm]] <- fd[[nm]][[1L]]
      }
    }
  }
  pol <- .msdev_polarity_from_feature_id(feature_id)
  x <- .msdev_get_xcms(object, pol)
  if (!is.null(x) && .xcms_has_features(x)) {
    fdf <- as.data.frame(xcms::featureDefinitions(x))
    xcms_fid <- .msdev_xcms_feature_id(feature_id)
    if (xcms_fid %in% rownames(fdf)) {
      row <- fdf[xcms_fid, , drop = FALSE]
      if (is.na(info$mz)) info$mz <- row$mzmed
      if (is.na(info$rt)) info$rt <- row$rtmed
      for (nm in c("score", "name", "adduct")) {
        if (is.na(info[[nm]]) && nm %in% names(row) && length(row[[nm]][[1L]])) {
          info[[nm]] <- row[[nm]][[1L]]
        }
      }
    }
  }
  info
}

.msdev_sp_memory <- function(sp) {
  if (is.null(sp) || !length(sp)) {
    return(sp)
  }
  tryCatch(
    Spectra::setBackend(
      sp,
      Spectra::MsBackendMemory(),
      BPPARAM = BiocParallel::SerialParam()
    ),
    error = function(e) sp
  )
}

.msdev_pick_one_ms2 <- function(sp) {
  if (is.null(sp) || length(sp) <= 1L) {
    return(sp)
  }
  npeaks <- lengths(Spectra::mz(sp))
  tic <- sp$totIonCurrent
  idx <- if (!is.null(tic) && any(is.finite(tic))) {
    which.max(tic)
  } else if (any(npeaks > 0L)) {
    which.max(npeaks)
  } else {
    1L
  }
  if (!length(idx) || is.na(idx)) {
    idx <- 1L
  }
  sp[as.integer(idx)]
}

.msdev_ms2_labels <- function(sp) {
  mz1 <- Spectra::mz(sp)[[1L]]
  int1 <- Spectra::intensity(sp)[[1L]]
  lbls <- round(mz1, digits = 4)
  lbls[int1 <= 15] <- ""
  lbls
}

#' @title Plot MS/MS spectrum for a feature
#' @description Plot experimental and reference MS/MS spectra for a given feature, with annotation details.
#'   Experimental MS2 is taken from legacy \code{annotation} when present, else
#'   from \code{ms2_id} / \code{MS2_Spectra}, else matched from xcms MS2 spectra.
#'   Reference MS2 is taken from legacy \code{refSpec} when present, else from
#'   CompDb spectra whose precursor m/z matches the feature (\code{compound_id}
#'   is preferred when annotated).
#' @param MSdev.obj MSdev object
#' @param feature.id Character string specifying the feature ID
#' @param cpdb Optional \code{CompDb} object. When \code{NULL}, opened from
#'   \code{projectInfo$CompoundDB_path}, \code{options(MSdev.compoundDb)}, or
#'   the \code{MSDEV_COMPOUNDDB} environment variable.
#' @return Invisible \code{TRUE} if a spectrum was plotted, \code{FALSE} otherwise.
#' @export
#'

plot_MSdev_feature_spectrum <- function(MSdev.obj, feature.id, cpdb = NULL) {
  stopifnot(inherits(MSdev.obj, "MSdev"))
  feature.id <- as.character(feature.id)[[1L]]
  sp.exp <- .msdev_get_exp_ms2(MSdev.obj, feature.id)
  sp.ref <- .msdev_get_ref_ms2(MSdev.obj, feature.id, cpdb = cpdb)
  info <- .msdev_feature_plot_info(MSdev.obj, feature.id)

  if (is.null(sp.exp) || !length(sp.exp)) {
    message("No experimental MS2 for ", feature.id)
    return(invisible(FALSE))
  }

  sp.exp <- .msdev_pick_one_ms2(.msdev_sp_memory(sp.exp))
  sp.exp <- sp.exp %>%
    normalizeSpectra() %>%
    Spectra::filterIntensity(intensity = c(0.05, Inf))
  sp.exp <- tryCatch(Spectra::applyProcessing(sp.exp), error = function(e) sp.exp)
  if (!length(sp.exp) || !length(Spectra::mz(sp.exp)[[1L]])) {
    message("No experimental MS2 peaks for ", feature.id)
    return(invisible(FALSE))
  }

  if (!is.null(sp.ref) && length(sp.ref)) {
    sp.ref <- .msdev_sp_memory(sp.ref)
    sp.ref <- sp.ref %>%
      normalizeSpectra() %>%
      Spectra::filterIntensity(intensity = c(0.05, Inf))
    sp.ref <- tryCatch(Spectra::applyProcessing(sp.ref), error = function(e) sp.ref)
    npeaks <- lengths(Spectra::mz(sp.ref))
    sp.ref <- sp.ref[which(npeaks > 0L)]
    if (!length(sp.ref)) {
      sp.ref <- NULL
    } else {
      sp.score <- Spectra::compareSpectra(sp.exp, sp.ref)
      if (is.matrix(sp.score)) {
        ij <- which(sp.score == max(sp.score, na.rm = TRUE), arr.ind = TRUE)[1, ]
        sp.exp <- sp.exp[ij[[1L]]]
        sp.ref <- sp.ref[ij[[2L]]]
        info$score <- sp.score[ij[[1L]], ij[[2L]]]
      } else {
        i <- which.max(sp.score)
        if (!length(i) || is.na(i)) {
          i <- 1L
        }
        sp.ref <- sp.ref[i]
        info$score <- sp.score[[i]]
      }
      if (is.na(info$name)) {
        info$name <- .msdev_sp_var(sp.ref, "name")
      }
      if (is.na(info$adduct)) {
        info$adduct <- .msdev_sp_var(sp.ref, "adduct")
      }
    }
  }

  if (is.null(sp.ref) || !length(sp.ref)) {
    text.to.show <- paste0(
      "Feature ID :", feature.id, "\n",
      "Exp Precursor mz :", .msdev_sp_var(sp.exp, "precursorMz"), "\n",
      "Exp Retention time :", .msdev_sp_var(sp.exp, "rtime"), "\n",
      "Score: ", info$score, "\n",
      "Compound: ", info$name, "\n",
      "Adduct: ", info$adduct
    )
    Spectra::plotSpectra(
      sp.exp,
      labels = .msdev_ms2_labels(sp.exp),
      main = text.to.show,
      adj = 0,
      cex.main = 1.5,
      cex.axis = 1,
      labelCex = 1
    )
  } else {
    text.to.show <- paste0(
      "Feature ID :", feature.id, "\n",
      "Exp Precursor mz :", info$mz, "\n",
      "Exp Retention time :", info$rt, "\n",
      "Score: ", info$score, "\n",
      "Compound: ", info$name, "\n",
      "Adduct: ", info$adduct, "\n",
      "Ref Precursor mz: ", .msdev_ref_precursor_mz(sp.ref), "\n",
      "Ref Retention time: ", .msdev_sp_var(sp.ref, "rtime"), "\n",
      "INCHIKEY: ", .msdev_sp_var(sp.ref, "inchikey"), "\n",
      "Reference Source: ", .msdev_sp_var(sp.ref, "database")
    )
    Spectra::plotSpectraMirror(
      sp.exp,
      sp.ref,
      ylab = "relative intensity",
      labels = list(.msdev_ms2_labels(sp.exp), .msdev_ms2_labels(sp.ref)),
      tolerance = 0.2,
      main = text.to.show,
      adj = 0,
      cex.main = 1.5,
      cex.axis = 1,
      labelCex = 1
    )
  }
  invisible(TRUE)
}


#' @title Export MS/MS spectrum for a feature
#' @description Export a PNG of the MS/MS spectrum for a given feature
#'   (experimental vs reference mirror when a reference spectrum is present).
#' @param MSdev.obj MSdev object
#' @param feature_id Character string specifying the feature ID
#' @param out.dir Output directory path
#' @param cpdb Optional \code{CompDb} used to fetch reference MS2 spectra.
#' @return NULL (writes files to disk)
#' @export
#'

export_MSdev_feature_MSMS <- function(MSdev.obj, feature_id, out.dir, cpdb = NULL) {
  dir.create(out.dir, recursive = TRUE, showWarnings = FALSE)
  feature_id <- as.character(feature_id)[[1L]]
  msms.file <- file.path(out.dir, paste0(feature_id, ".MSMS.png"))
  grDevices::png(msms.file, res = 100, width = 1000, height = 800)
  graphics::par(mar = c(2, 2, 17, 2))
  ok <- FALSE
  tryCatch(
    {
      ok <- isTRUE(plot_MSdev_feature_spectrum(MSdev.obj, feature_id, cpdb = cpdb))
    },
    error = function(e) {
      warning(feature_id, " MSMS: ", conditionMessage(e), call. = FALSE)
    }
  )
  grDevices::dev.off()
  if (!ok && file.exists(msms.file)) {
    unlink(msms.file)
  }
  invisible(NULL)
}

.msdev_eic_plot_sample_names <- function(xcms.xcms) {
  all.sample.names <- Biobase::sampleNames(xcms.xcms)
  xcms.sample.info <- as.data.frame(Biobase::pData(xcms.xcms), stringsAsFactors = FALSE)
  if (!"sampleNames" %in% colnames(xcms.sample.info)) {
    xcms.sample.info$sampleNames <- all.sample.names
  }
  rownames(xcms.sample.info) <- all.sample.names
  if (nrow(xcms.sample.info) > 5) {
    if ("group" %in% colnames(xcms.sample.info) && any(!is.na(xcms.sample.info$group))) {
      xcms.sample.info %>%
        dplyr::group_by(group) %>%
        dplyr::slice_sample(n = 1) %>%
        dplyr::pull(sampleNames)
    } else {
      xcms.sample.info$sampleNames[seq_len(5)]
    }
  } else {
    xcms.sample.info$sampleNames
  }
}

.msdev_chrom_row_index <- function(chroms, xcms_fid, feature_id) {
  rnm <- rownames(chroms)
  idx <- NA_integer_
  if (!is.null(rnm)) {
    idx <- match(xcms_fid, rnm)
    if (is.na(idx)) {
      idx <- match(feature_id, rnm)
    }
  }
  if (is.na(idx)) {
    fd <- tryCatch(
      as.data.frame(chroms@featureDefinitions),
      error = function(e) NULL
    )
    if (is.null(fd) || !nrow(fd)) {
      fd <- tryCatch(as.data.frame(MSnbase::fData(chroms)), error = function(e) NULL)
    }
    if (!is.null(fd) && "feature_id" %in% colnames(fd)) {
      idx <- match(xcms_fid, as.character(fd$feature_id))
      if (is.na(idx)) {
        idx <- match(feature_id, as.character(fd$feature_id))
      }
    }
  }
  idx
}

.msdev_chrom_pdata_names <- function(chroms, xcms.xcms) {
  pdata_names <- tryCatch(
    as.character(Biobase::pData(chroms)$sample.name),
    error = function(e) NULL
  )
  if (is.null(pdata_names) || !length(pdata_names)) {
    pdata_names <- tryCatch(
      as.character(Biobase::pData(xcms.xcms)$sample.name),
      error = function(e) NULL
    )
  }
  pdata_names
}

.msdev_eic_resolve_selected_sample <- function(xcms.xcms, selected_sample) {
  if (is.null(selected_sample)) {
    return(as.character(.msdev_eic_plot_sample_names(xcms.xcms)))
  }
  selected_sample
}

.msdev_eic_chrom_sample_cols <- function(chroms, xcms.xcms,
                                         selected_sample = NULL,
                                         xcms_fid = NULL) {
  n <- ncol(chroms)
  if (!n) {
    return(integer(0))
  }
  if (identical(selected_sample, "all")) {
    return(seq_len(n))
  }
  if (identical(selected_sample, "maxo")) {
    fv <- xcms::featureValues(xcms.xcms, missing = "rowmin_half")
    if (!is.null(xcms_fid) && xcms_fid %in% rownames(fv)) {
      orig_idx <- which.max(fv[xcms_fid, ])
    } else {
      orig_idx <- which.max(colMeans(fv, na.rm = TRUE))
    }
    selected_sample <- colnames(fv)[orig_idx]
  }
  want <- .msdev_eic_resolve_selected_sample(xcms.xcms, selected_sample)
  cn <- colnames(chroms)
  pdata_names <- .msdev_chrom_pdata_names(chroms, xcms.xcms)
  idx <- tryCatch(
    .resolve_selected_sample(want, cn, pdata_names),
    error = function(e) {
      if (is.null(cn)) {
        return(rep(NA_integer_, length(want)))
      }
      match(as.character(want), cn)
    }
  )
  if (anyNA(idx) && !is.null(pdata_names) && length(pdata_names)) {
    idx2 <- match(as.character(want), pdata_names)
    idx[is.na(idx)] <- idx2[is.na(idx)]
  }
  idx <- unique(as.integer(idx[!is.na(idx)]))
  if (!length(idx)) {
    seq_len(min(5L, n))
  } else {
    idx
  }
}

.msdev_feature_mz_rt_range <- function(xcms.xcms, xcms_fid) {
  fdef <- xcms::featureDefinitions(xcms.xcms)
  if ("feature_id" %in% colnames(fdef)) {
    ii <- match(xcms_fid, as.character(fdef$feature_id))
    if (is.na(ii)) {
      ii <- match(xcms_fid, rownames(fdef))
    }
  } else {
    ii <- match(xcms_fid, rownames(fdef))
  }
  mz.range <- c(NA_real_, NA_real_)
  rt.range <- c(NA_real_, NA_real_)
  if (is.na(ii)) {
    return(list(mz = mz.range, rt = rt.range))
  }
  row <- fdef[ii, , drop = FALSE]
  peak.idx <- row$peakidx[[1]]
  if (!is.null(peak.idx) && length(peak.idx)) {
    pks <- xcms::chromPeaks(xcms.xcms)[peak.idx, , drop = FALSE]
    mz.range <- c(min(pks[, "mzmin"], na.rm = TRUE), max(pks[, "mzmax"], na.rm = TRUE))
    rt.range <- c(min(pks[, "rtmin"], na.rm = TRUE), max(pks[, "rtmax"], na.rm = TRUE))
  } else {
    mz.range <- as.numeric(c(row$mzmin, row$mzmax))
    rt.range <- as.numeric(c(row$rtmin, row$rtmax))
  }
  list(mz = as.numeric(mz.range), rt = as.numeric(rt.range))
}

.plot_msdev_feature_eic <- function(chroms, feature_id, mz.range, rt.range) {
  df <- get_chroms_data(chroms)
  cn <- colnames(chroms)
  if (is.null(cn) || anyNA(cn)) {
    cn <- as.character(seq_len(ncol(chroms)))
  }
  df$group <- cn[df$col]
  ggplot2::ggplot(df) +
    ggplot2::geom_line(ggplot2::aes(x = rt, y = intensity, col = group)) +
    ggplot2::labs(
      col = "",
      x = "Retention time",
      y = "Intensity",
      title = feature_id,
      subtitle = paste0(
        "mz: ", round(mz.range[1], 4), " ~ ", round(mz.range[2], 4),
        "\nrt: ", round(rt.range[1], 2), " ~ ", round(rt.range[2], 2)
      )
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      text = ggplot2::element_text(size = 8),
      legend.position = "none"
    )
}

.export_MSdev_feature_chromatograph <- function(
    object,
    feature_id,
    out.dir,
    re_extract = FALSE,
    selected_sample = NULL,
    rt = c("expand", "identity", "all"),
    expandRt = 15,
    mz.expand = 0,
    expandMzppm = 2,
    aggregationFun = "max",
    attachPeaks = FALSE,
    BPPARAM = BiocParallel::SerialParam(progressbar = FALSE)) {
  dir.create(out.dir, recursive = TRUE, showWarnings = FALSE)
  feature_id <- as.character(feature_id)[[1L]]
  rt <- match.arg(rt)
  aggregationFun <- match.arg(aggregationFun, c("max", "sum"))
  pol <- .msdev_polarity_from_feature_id(feature_id)
  xcms.xcms <- .msdev_get_xcms(object, pol)
  if (is.null(xcms.xcms)) {
    warning(feature_id, ": no xcms object for chromatogram", call. = FALSE)
    return(invisible(NULL))
  }
  xcms_fid <- .msdev_xcms_feature_id(feature_id)
  pol_int <- if (identical(pol, "Positive")) 1L else 0L
  auto_sample <- is.null(selected_sample)
  sel <- .msdev_eic_resolve_selected_sample(xcms.xcms, selected_sample)

  chrom_one <- NULL
  if (!isTRUE(re_extract)) {
    stored <- tryCatch(
      get_MSdev_Chromatogram(object, polarity = pol_int),
      error = function(e) NULL
    )
    if (!is.null(stored) && (inherits(stored, "MChromatograms") ||
                             inherits(stored, "XChromatograms"))) {
      row_idx <- .msdev_chrom_row_index(stored, xcms_fid, feature_id)
      if (!is.na(row_idx)) {
        col_idx <- .msdev_eic_chrom_sample_cols(
          stored, xcms.xcms,
          selected_sample = selected_sample,
          xcms_fid = xcms_fid
        )
        chrom_one <- stored[row_idx, col_idx, drop = FALSE]
      }
    }
  }

  if (is.null(chrom_one) || !nrow(chrom_one) || !ncol(chrom_one)) {
    chrom_one <- tryCatch(
      get_xcms_feature_chromatogram(
        xcms.xcms,
        feature.id = xcms_fid,
        selected_sample = sel,
        rt = rt,
        expandRt = expandRt,
        mz.expand = mz.expand,
        expandMzppm = expandMzppm,
        aggregationFun = aggregationFun,
        attachPeaks = attachPeaks,
        BPPARAM = BPPARAM
      ),
      error = function(e) {
        if (!auto_sample) {
          stop(e)
        }
        get_xcms_feature_chromatogram(
          xcms.xcms,
          feature.id = xcms_fid,
          selected_sample = "maxo",
          rt = rt,
          expandRt = expandRt,
          mz.expand = mz.expand,
          expandMzppm = expandMzppm,
          aggregationFun = aggregationFun,
          attachPeaks = attachPeaks,
          BPPARAM = BPPARAM
        )
      }
    )
  }

  rng <- .msdev_feature_mz_rt_range(xcms.xcms, xcms_fid)
  gp <- .plot_msdev_feature_eic(chrom_one, feature_id, rng$mz, rng$rt)
  export::graph2png(
    gp,
    file = file.path(out.dir, paste0(feature_id, ".EIC.png"))
  )
  invisible(NULL)
}


#' @title Export MS/MS spectra for all features
#' @description Loop \code{\link{export_MSdev_feature_MSMS}} over features.
#'   Feature IDs are taken from \code{advancedAna$featureRaw}, else
#'   \code{feature.se}, else xcms \code{featureDefinitions} (\code{_pos}/
#'   \code{_neg} suffix). Writes \code{\{feature_id\}.MSMS.png} (experimental vs
#'   reference mirror when a reference spectrum is present). Failures on
#'   individual features are warned and skipped.
#' @param object MSdev object
#' @param out.dir Output directory. Default \code{object@projectInfo$projectDir/MSMS}.
#' @param feature_id Optional character vector of feature IDs. Default all
#'   features discovered as above.
#' @param cpdb_path Optional path to a CompoundDb SQLite file. When
#'   \code{NULL} or missing, resolved from \code{projectInfo$CompoundDB_path},
#'   \code{options(MSdev.compoundDb)}, then \code{MSDEV_COMPOUNDDB}.
#' @return Invisible character vector of feature IDs attempted.
#' @seealso \code{\link{export_MSdev_feature_MSMS}},
#'   \code{\link{plot_MSdev_feature_spectrum}},
#'   \code{\link{MSdev_export_feature_Chromatographs}}
#' @export
MSdev_export_feature_MSMS <- function(
    object,
    out.dir = file.path(object@projectInfo$projectDir, "MSMS"),
    feature_id = NULL,
    cpdb_path = object@projectInfo$CompoundDB_path) {
  stopifnot(inherits(object, "MSdev"))

  feature_id <- .msdev_resolve_export_feature_ids(object, feature_id)
  if (!length(feature_id)) {
    message("No features to export")
    return(invisible(character(0)))
  }
  out.dir <- .msdev_export_dir(object, out.dir, "MSMS")

  db_path <- .msdev_resolve_cpdb_path(object, cpdb_path)
  cpdb <- .msdev_open_cpdb(object, cpdb_path = db_path)
  if (is.null(cpdb)) {
    message(
      "No CompDb found (projectInfo$CompoundDB_path, options(MSdev.compoundDb), ",
      "or MSDEV_COMPOUNDDB); MSMS plots will show experimental spectra only"
    )
  } else {
    message_with_time("Using CompDb: ", db_path)
  }

  message_with_time("Exporting MSMS for ", length(feature_id),
                    " features to ", out.dir)
  pbar <- get_progress_bar(length(feature_id))
  for (fid in feature_id) {
    tryCatch(
      export_MSdev_feature_MSMS(object, fid, out.dir, cpdb = cpdb),
      error = function(e) {
        if (length(grDevices::dev.list())) {
          try(grDevices::dev.off(), silent = TRUE)
        }
        warning(fid, ": ", conditionMessage(e), call. = FALSE)
      }
    )
    pbar$tick()
  }
  message_with_time("MSMS export finished")
  invisible(feature_id)
}


#' @title Export feature EICs for all features
#' @description Write \code{\{feature_id\}.EIC.png} for each feature. Prefers
#'   stored chromatograms from \code{\link{get_MSdev_Chromatogram}} (after
#'   \code{\link{MSdev_get_feature_chrom}}); otherwise extracts with
#'   \code{\link{get_xcms_feature_chromatogram}} (not \code{xcms::chromatogram}).
#'   Set \code{re_extract = TRUE} to ignore stored chromatograms and extract
#'   with the arguments below. Feature IDs are resolved as in
#'   \code{\link{MSdev_export_feature_MSMS}}. Failures on individual features
#'   are warned and skipped.
#' @param object MSdev object
#' @param out.dir Output directory. Default \code{object@projectInfo$projectDir/EIC}.
#' @param feature_id Optional character vector of feature IDs. Default all
#'   features discovered as above.
#' @param re_extract logical(1). If \code{TRUE}, skip stored chromatograms and
#'   extract with \code{\link{get_xcms_feature_chromatogram}}. Default
#'   \code{FALSE}. Extract arguments (\code{rt}, \code{expandRt},
#'   \code{mz.expand}, \code{expandMzppm}, \code{aggregationFun}) apply only
#'   when extracting; they have no effect on already-stored chromatograms
#'   unless \code{re_extract = TRUE}.
#' @param selected_sample Sample selection, passed to
#'   \code{\link{get_xcms_feature_chromatogram}} and used to subset stored
#'   chromatogram columns. \code{NULL} (default) overlays one sample per
#'   group (or up to five samples). \code{"maxo"} uses the highest-intensity
#'   sample; \code{"all"} uses all samples; integer indices or sample name(s)
#'   select those samples.
#' @param rt one of \code{c("expand", "identity", "all")}. Passed to
#'   \code{\link{get_xcms_feature_chromatogram}} when extracting. Default
#'   \code{"expand"}.
#' @param expandRt seconds added each side when \code{rt = "expand"}. Default
#'   \code{15}.
#' @param mz.expand fraction of mz width to expand on each side. Default
#'   \code{0}.
#' @param expandMzppm extra m/z pad in ppm applied after \code{mz.expand}.
#'   Default \code{2}.
#' @param aggregationFun \code{"max"} or \code{"sum"}, passed to
#'   \code{\link{get_xcms_feature_chromatogram}}. Default \code{"max"}.
#' @param attachPeaks logical; attach feature chromPeaks when extracting.
#'   Default \code{FALSE}.
#' @param BPPARAM BiocParallel backend for extraction. Default
#'   \code{SerialParam(progressbar = FALSE)}.
#' @return Invisible character vector of feature IDs attempted.
#' @seealso \code{\link{MSdev_export_feature_MSMS}},
#'   \code{\link{get_xcms_feature_chromatogram}},
#'   \code{\link{get_MSdev_Chromatogram}}
#' @export
MSdev_export_feature_Chromatographs <- function(
    object,
    out.dir = file.path(object@projectInfo$projectDir, "EIC"),
    feature_id = NULL,
    re_extract = FALSE,
    selected_sample = NULL,
    rt = c("expand", "identity", "all"),
    expandRt = 15,
    mz.expand = 0,
    expandMzppm = 2,
    aggregationFun = "max",
    attachPeaks = FALSE,
    BPPARAM = BiocParallel::SerialParam(progressbar = FALSE)) {
  stopifnot(inherits(object, "MSdev"))
  rt <- match.arg(rt)
  aggregationFun <- match.arg(aggregationFun, c("max", "sum"))

  feature_id <- .msdev_resolve_export_feature_ids(object, feature_id)
  if (!length(feature_id)) {
    message("No features to export")
    return(invisible(character(0)))
  }
  out.dir <- .msdev_export_dir(object, out.dir, "EIC")

  message_with_time("Exporting EIC for ", length(feature_id),
                    " features to ", out.dir)
  pbar <- get_progress_bar(length(feature_id))
  for (fid in feature_id) {
    tryCatch(
      .export_MSdev_feature_chromatograph(
        object, fid, out.dir,
        re_extract = re_extract,
        selected_sample = selected_sample,
        rt = rt,
        expandRt = expandRt,
        mz.expand = mz.expand,
        expandMzppm = expandMzppm,
        aggregationFun = aggregationFun,
        attachPeaks = attachPeaks,
        BPPARAM = BPPARAM
      ),
      error = function(e) {
        warning(fid, ": ", conditionMessage(e), call. = FALSE)
      }
    )
    pbar$tick()
  }
  message_with_time("EIC export finished")
  invisible(feature_id)
}


#' @title Generate sample information table from raw data files
#' @description Read raw MS data files from a directory and generate a sample information data frame.
#' @param raw.data.dir Path to directory containing raw data files
#' @param rawDataFormat File extension of raw data files (default \code{".raw"};
#'   also \code{".mzXML"}, \code{".mzML"}, \code{".wiff"}, \code{".lcd"};
#'   matching is case-insensitive)
#' @param verbose Logical indicating whether to print messages
#' @return data.frame with sample information
#' @export
#'

get_MS_sampleinfo <- function(raw.data.dir,
                              rawDataFormat=".raw",
                              verbose=T){


  raw.files <- dir(path = raw.data.dir, full.names = TRUE, recursive = TRUE)
  raw.files <- raw.files[
    grepl(paste0("\\", rawDataFormat, "$"), raw.files, ignore.case = TRUE)
  ]
  raw.files <- normalizePath(raw.files, winslash = "/")
  if (length(raw.files) == 0) {
    stop("No ", rawDataFormat, " files exist", call. = FALSE)
  }

  ### generate sampleInfo
  {
    .select_char <- function(char_vector){
      if (all(is.na(char_vector))) {
        return(NA)
      }
      max(char_vector,na.rm = T)
    }
    sample.info <- data.frame(raw.files = raw.files)%>%
      #dplyr::filter(!grepl(pattern = "condition",x = raw.files))%>%
      dplyr::mutate(ms.labels = gsub(pattern = paste0(rawDataFormat,"$"),
                                     x = basename(raw.files),
                                     ignore.case = T,
                                     replacement = "") ,
                    ms.name = gsub(pattern = "[^0-9A-z]",
                                           x = ms.labels ,
                                           replacement = "_"),
                    polarity = case_when(grepl("pos",x= ms.name, ignore.case =T)~"1",
                                         grepl("neg",x= ms.name, ignore.case =T)~"0",
                                         T~"-1"))%>%
      dplyr::group_by(ms.name)%>%
      dplyr::mutate(raw.files = .select_char(raw.files))%>%
      dplyr::ungroup()%>%
      dplyr::distinct(ms.name,.keep_all = T)%>%
      dplyr::mutate(analysis.time = as.character(file.info(raw.files)$mtime))%>%
      dplyr::mutate(sample.labels = gsub(pattern = paste0("pos|neg|"),
                                         x = ms.labels,
                                         ignore.case = T,
                                         replacement = ""),
                    sample.labels = gsub(pattern = paste0("_$"),
                                         x = sample.labels,
                                         ignore.case = T,
                                         replacement = ""),
                    sample.name =  gsub(pattern = "[^0-9A-z]",
                                        x = sample.labels ,
                                        replacement = "_"),
                    sample.type = case_when(grepl(pattern = "QC",x = sample.labels,ignore.case = T)~ "QC",
                                            grepl(pattern = "blank|blk",x = sample.labels,ignore.case = T)~ "Blank",
                                            T~"Sample"),
                    .before = sample.labels)%>%
      dplyr::mutate(msData.files = case_when(
        is.na(raw.files) ~ raw.files,
        tolower(rawDataFormat) %in% c(".mzml", ".mzxml") ~ raw.files,
        TRUE ~ paste0(dirname(raw.files), "/msData/", ms.name)
      ))%>%
      dplyr::arrange(analysis.time)%>%
      dplyr::mutate(no = 1:nrow(.),
                    group = case_when(sample.type=="Sample"~gsub(
                      pattern = "[^A-Za-z]",
                      x= sample.labels,
                      replacement = ""
                    ),
                    T~sample.type),
                    sample.source = group,
                    weight = NA ,
                    xcmsProcessing = "Both",
                    isotope_tracer = NA)%>%
      dplyr::select(no,sample.name,sample.type,sample.labels,sample.source,
                    group, weight,
                    raw.files,
                    polarity,
                    analysis.time,
                    msData.files,
                    ms.name,
                    xcmsProcessing,
                    isotope_tracer)


  }

  if (verbose ) {
    message("Default sample group:")
    show(table(sample.info$group))
  }

  return(sample.info)


}




#' @title Group features across samples using xcms
#' @description Group detected features across samples based on retention time and intensity correlation.
#' @param object MSdev object
#' @param diffRt maximum retention time difference for grouping (seconds)
#' @param intCor minimum intensity correlation threshold
#' @param eicCor minimum EIC correlation threshold
#' @param ... additional arguments passed to xcms grouping functions
#' @return MSdev object with updated feature groups
#' @export
#'
MSdev_xcms_group_features <- function(object,
                                      diffRt = 5,
                                      intCor = 0.5,
                                      eicCor = 0.3,
                                      ...
                                      ){

  for (i in 0:1) {

    pol <- ifelse(i==0,"Negative","Positive")
    polarity.tag <- paste0(pol, "MS1")
    xcms.xcms <- object@xcmsData[[polarity.tag]]
    xcms.xcms <- xcms_get_feature_group(xcms.xcms,
                                        diffRt = diffRt,
                                        intCor = intCor,
                                        eicCor = eicCor,
                                        ...)
    xcms.xcms -> object@xcmsData[[polarity.tag]]


  }

  return(object)



}



#' @title Manually check and edit sample information using Excel
#' @description Open the sample information data frame in Excel for manual editing, then update the MSdev object.
#' @describeIn MSdev_workflow manually check sampleInfo using excel
#' @param object a MSdev object
#' @param interactive Logical; if TRUE (default) use interactive Excel editing. If FALSE,
#'   write `sample.info.xlsx` under `object@projectInfo$projectDir`, then ask the user to
#'   edit it and press ENTER to confirm (and read it back).
#' @return MSdev a MSdev object
#' @export
#'

MSdev_checkSampleInfo <- function(object, interactive = TRUE){

  sampleInfo <- object@sampleInfo%>%
    dplyr::group_by(polarity)%>%
    dplyr::mutate(sample.name = str_duplicate_suffix(sample.name))%>%
    dplyr::ungroup()
  if (isTRUE(interactive)) {
    sampleInfo <- edit_df_in_excel(sampleInfo, rowname = F)
    object@sampleInfo <- sampleInfo
    if (!rlang::is_empty(object@xcmsData)) {
      object <- MSdev_update_xcms_pdata(object)
    }
    object <- .updateProjectInfoFromSampleInfo(object)
  } else {
    sample_info_path <- file.path(object@projectInfo$projectDir, "sample.info.xlsx")
    if (!dir.exists(dirname(sample_info_path))) {
      dir.create(dirname(sample_info_path), recursive = TRUE, showWarnings = FALSE)
    }
    sample_info_path <- normalizePath(sample_info_path, winslash = "/", mustWork = FALSE)

    if (interactive()) {
      ## Terminal session — open Excel and wait for user
      openxlsx::write.xlsx(sampleInfo, file = sample_info_path, rowNames = FALSE)
      message("please edit ", sample_info_path, " and press ENTER to confirm")
      invisible(readline())
      object <- MSdev_import_sampleinfo(object, file = sample_info_path)
    } else {
      ## Notebook / non-interactive session — two-pass workflow
      if (file.exists(sample_info_path)) {
        ## Pass 2: file already exists, read it back
        object <- MSdev_import_sampleinfo(object, file = sample_info_path)
      } else {
        ## Pass 1: write the file and ask user to edit
        openxlsx::write.xlsx(sampleInfo, file = sample_info_path, rowNames = FALSE)
        message(
          "\n[MSdev_checkSampleInfo] wrote: ", sample_info_path,
          "\n  1. Open and edit the file in Excel",
          "\n  2. Re-run this same code chunk (or call MSdev_import_sampleinfo) to read it back"
        )
        return(object)
      }
    }
  }

  object
}


#' @title Import sample information from Excel
#' @description Read an edited sample-info Excel file into an MSdev object,
#'   then refresh project metadata and (when present) xcms \code{pData}.
#' @describeIn MSdev_workflow import sampleInfo from Excel
#' @param object MSdev object
#' @param file path to the Excel file. Default:
#'   \code{file.path(object@projectInfo$projectDir, "sample.info.xlsx")}.
#' @param sheet sheet name or index passed to \code{openxlsx::read.xlsx}
#'   (default \code{1}).
#' @return MSdev object with updated \code{sampleInfo}
#' @export
#'
MSdev_import_sampleinfo <- function(object,
                                    file = NULL,
                                    sheet = 1) {
  stopifnot(inherits(object, "MSdev"))

  if (is.null(file) || !nzchar(file)) {
    file <- file.path(object@projectInfo$projectDir, "sample.info.xlsx")
  }
  file <- normalizePath(file, winslash = "/", mustWork = FALSE)
  if (!file.exists(file)) {
    stop("Sample info file not found: ", file, call. = FALSE)
  }

  message("reading sample info: ", file)
  sampleInfo <- openxlsx::read.xlsx(file, sheet = sheet)
  if (!is.data.frame(sampleInfo) || nrow(sampleInfo) == 0L) {
    stop("No rows read from: ", file, call. = FALSE)
  }
  if (!"sample.name" %in% colnames(sampleInfo)) {
    stop("Imported sample info must contain a 'sample.name' column", call. = FALSE)
  }

  ## Excel often coerces character columns to logical/numeric when mostly empty.
  char_cols <- c(
    "sample.name", "sample.type", "sample.labels", "sample.source", "group",
    "raw.files", "polarity", "analysis.time", "msData.files", "ms.name",
    "xcmsProcessing", "isotope_tracer", "files", "ExpTime", "msLevels",
    "manufacturer", "model", "msType", "scanType"
  )
  for (col in intersect(char_cols, colnames(sampleInfo))) {
    sampleInfo[[col]] <- as.character(sampleInfo[[col]])
  }
  if ("no" %in% colnames(sampleInfo)) {
    sampleInfo$no <- as.integer(sampleInfo$no)
  }
  if ("weight" %in% colnames(sampleInfo)) {
    sampleInfo$weight <- suppressWarnings(as.numeric(sampleInfo$weight))
  }
  if ("polarity_paired" %in% colnames(sampleInfo)) {
    sampleInfo$polarity_paired <- as.logical(sampleInfo$polarity_paired)
  }

  object@sampleInfo <- sampleInfo
  ## Same post-import fill as MSdev_msConvert: derive MS metadata from
  ## mzData headers (msLevels, manufacturer, scanType, xcmsProcessing, …)
  ## then sync projectInfo.
  object <- MSdev_get_MSinfo(object)
  object <- .updateProjectInfoFromSampleInfo(object)
  if (!rlang::is_empty(object@xcmsData)) {
    object <- MSdev_update_xcms_pdata(object)
  }
  object
}




#' @title Convert raw data files to mzML format
#' @description Convert raw data files to mzML format using MSconvertR, updating sample information.
#' @describeIn MSdev_workflow convert raw files
#' @param object MSdev object
#' @param format.to target format (default "mzML")
#' @param BPPARAM BiocParallel backend passed to \code{MSconvertR::msConvert}.
#' @return MSdev object with converted files
#' @export

#'

MSdev_msConvert <- function(object,
                            format.to = "mzML",
                            BPPARAM = BiocParallel::SnowParam(
                              workers = max(1L, floor(parallel::detectCores() / 3)),
                              progressbar = TRUE
                            )) {

  ## Open-format inputs: use raw path as msData path; no MSconvert step.
  .need_msconvert <- function(raw.paths) {
    !grepl("\\.(mzml|mzxml)$", raw.paths, ignore.case = TRUE)
  }

  ### filter files
  {
    sample.info <- object@sampleInfo%>%
      dplyr::mutate(
        need_convert = .need_msconvert(raw.files),
        msData.files = dplyr::if_else(
          need_convert,
          paste0(dirname(raw.files), "/msData/", ms.name, ".", format.to),
          raw.files
        ),
        raw.exist = file.exists(raw.files),
        ms.exist = file.exists(msData.files))%>%
      dplyr::filter(raw.exist, need_convert, !ms.exist)
  }

  ### convert
  if (nrow(sample.info)) {
    withCallingHandlers(
      MSconvertR::msConvert(
        raw.files  = sample.info$raw.files,
        ms.data.names = sample.info$msData.files,
        format.to = format.to,
        BPPARAM = BPPARAM
      ),
      warning = function(w) {
        if (grepl("may not be available when loading", conditionMessage(w), fixed = TRUE)) {
          invokeRestart("muffleWarning")
        }
      }
    )
  }

  ### filter non converted
  {
    sample.info <- object@sampleInfo%>%
      dplyr::mutate(
        need_convert = .need_msconvert(raw.files),
        msData.files = dplyr::if_else(
          need_convert,
          paste0(dirname(raw.files), "/msData/", ms.name, ".", format.to),
          raw.files
        ),
        raw.exist = file.exists(raw.files),
        ms.exist = file.exists(msData.files))
    object@sampleInfo <- sample.info %>%
      dplyr::filter(raw.exist, !need_convert | ms.exist)

  }

  object <- MSdev_get_MSinfo(object)
  object <- .updateProjectInfoFromSampleInfo(object)

  ### return
  {
    object@processingInfo$rawDataConvert <- list(
      done = T,
      time = Sys.time(),
      rawFormat =object@projectInfo$rawDataFormat,
      msDataFormat = dplyr::if_else(
        tolower(object@projectInfo$rawDataFormat) %in% c(".mzml", ".mzxml"),
        object@projectInfo$rawDataFormat,
        ".mzML"
      )

    )
    MSdev_save(object )
    return(object)

  }
}



#' @title Extract and store MS1 and MS2 spectra from raw data files
#' @description File-based spectra importer for cases without (or after) xcms init.
#' Reads raw data files, splits by MS level, optionally evaluates noise/purity,
#' and stores on-disk data in \code{object@spectra}.
#'
#' File import uses \code{BiocParallel::SerialParam()}. \code{Spectra()} with
#' \code{MsBackendMemory} materializes every peak, and the default
#' \code{MulticoreParam} copies those peaks again in each worker before
#' sending them back to the main process.
#'
#' On the main FS/DDA path, prefer \code{\link{MSdev_xcmsProcessing}} /
#' \code{MSdev_get_xcms}, which copy Spectra from the freshly read
#' \code{MsExperiment} (filter / \code{setBackend} only; xcms data unchanged)
#' so files are not read twice. Use this function when xcms is absent, skipped,
#' or already locked (e.g. after \code{\link{MSdev_add_sample}}).
#'
#' Feature matching is not performed here; call
#' \code{\link{MSdev_assign_MS2}} after xcms feature definitions
#' exist (also done at the end of \code{MSdev_xcmsProcessing}).
#' @describeIn MSdev_workflow Extract all spectra, split to MS1 and MS2, store as onDiskData
#' @param object MSdev object
#' @param rt.tol unused; kept for backward compatibility. Matching is via
#'   \code{\link{MSdev_assign_MS2}}.
#' @param eval.noise logical, whether to evaluate noise in MS2 spectra
#' @param eval.ms1 logical, whether to evaluate purity using MS1 scans
#' @return MSdev object with spectra stored in \code{object@spectra}
#' @export
#'
MSdev_extract_Spectra <- function(object,
                                  rt.tol = 10,
                                  eval.noise = F,
                                  eval.ms1 = F){

  sampleInfo <- object@sampleInfo%>%
    dplyr::mutate(msData.files = normalizePath(msData.files))

  sp.ms1 <- NULL
  sp.ms2 <- NULL
  if (nrow(sampleInfo) > 0) {
    ## One process. Parallel setBackend copies each file's peaks in the
    ## worker and serializes that copy back; with a full cohort that
    ## multiplies the in-memory matrices and can block on the return pipe.
    sp <- Spectra::Spectra(na.omit(sampleInfo$msData.files),
                           backend = Spectra::MsBackendMemory(),
                           BPPARAM = BiocParallel::SerialParam())
    if (1L %in% Spectra::msLevel(sp)) {
      sp.ms1 <- Spectra::filterMsLevel(sp, 1L)
    }
    if (2L %in% Spectra::msLevel(sp)) {
      sp.ms2 <- Spectra::filterMsLevel(sp, 2L)
      if (isTRUE(eval.noise)) sp.ms2 <- Spectra_get_noise(sp.ms2)
      if (isTRUE(eval.ms1) && !is.null(sp.ms1) && length(sp.ms1)) {
        sp.ms2 <- Spectra_get_purity(sp.ms2, msLevel = 1, sp.ms1 = sp.ms1)
      }
    }
  }

  object <- .MSdev_finalize_Spectra(object, sp.ms1 = sp.ms1, sp.ms2 = sp.ms2)
  return(object)

}

#' Whether an xcms object supports and currently has feature definitions.
#' Plain MsExperiment has no hasFeatures method; only XcmsExperiment / XCMSnExp.
.xcms_has_features <- function(x) {
  !is.null(x) &&
    !identical(x, NA) &&
    (inherits(x, "XcmsExperiment") || inherits(x, "XCMSnExp")) &&
    isTRUE(xcms::hasFeatures(x))
}


#' @title Assign MS2 spectra to features based on precursor m/z and retention time
#' @description Match MS2 spectra in \code{object@spectra$MS2_Spectra} to xcms
#' features using precursor m/z and retention time tolerances. Stores character
#' \code{sp_id} vectors in \code{featureDefinitions$ms2_id} and writes
#' \code{feature_id} onto the MS2 spectra.
#' @details
#' Per polarity, matching is delegated to \code{get_Spectra_ms2_feature_id}:
#' \enumerate{
#'   \item Candidate pairs via \code{\link{match_mz_rt}} on feature
#'     \code{mzmed}/\code{rtmed} vs MS2 \code{precursorMz}/\code{rtime}
#'     (\code{ppm}, \code{rt.tol}).
#'   \item For each MS2, keep the feature with smallest RT error to
#'     \code{rtmed}, breaking ties by m/z error (not by m/z alone).
#' }
#' This is median-based matching, not \code{xcms::featureSpectra} peak-box
#' matching. Progress is reported as counts/percentages of MS2 assigned and
#' features with at least one MS2.
#' @describeIn MSdev_workflow assign MS2 spectra to features
#' @param object MSdev object
#' @param rt.tol retention time tolerance (seconds)
#' @param ppm m/z tolerance in parts per million
#' @return MSdev object with updated feature-spectra assignments
#' @seealso \code{get_Spectra_ms2_feature_id}, \code{\link{match_mz_rt}}
#' @export
#'
MSdev_assign_MS2 <- function(object,
                             rt.tol = 10,
                             ppm = 20){

  if (is.null(object@spectra$MS2_Spectra) || identical(object@spectra$MS2_Spectra, NA)) {
    message("no MS2 spectra, skip MSdev_assign_MS2")
    return(object)
  }

  MS2_Spectra <- onDiskData_retrieve(object@spectra$MS2_Spectra)
  MS2_Spectra$feature_id<-NA
  for (i in 0:1) {
    pol <- ifelse(i==0,"Negative","Positive")
    polarity.tag <- paste0(pol, "MS1")
    sp.ms2 <- MS2_Spectra%>%
      ProtGenerics::filterPolarity(i)
    if (length(sp.ms2)==0) next
    xcms.xcms <- object@xcmsData[[polarity.tag]]
    if (!.xcms_has_features(xcms.xcms)) {
      message("no features, skip MSdev_assign_MS2 for ", pol)
      next
    }
    xcms.fdf <- xcms::featureDefinitions(xcms.xcms) %>%
      as.data.frame()
    sp.ms2.data <- get_Spectra_ms2_feature_id(sp.ms2,
                                              xcms.fdf,
                                              ppm = ppm,
                                              rt.tol = rt.tol)


    ### update MS2_Spectra
    sp.ms2.total <-MS2_Spectra %>%
      Spectra::spectraData()%>%
      as.data.frame()%>%
      dplyr::mutate(feature_id= case_when(
        polarity==i ~ sp.ms2.data[sp_id,]$feature_id,
        T~feature_id
      ))
    Spectra::spectraData(MS2_Spectra ) <- S4Vectors::DataFrame(sp.ms2.total)

    ### update xcms featuredef
    xcms.fdf$ms2_id <- sapply(xcms.fdf$feature_id,
                              function(fid){
                                sp_id <- sp.ms2.data$sp_id[which(sp.ms2.data$feature_id==fid)]
                                return(sp_id)
                              }
    )
    xcms.xcms <- .xcms_featureDefinitions_replace(xcms.xcms, xcms.fdf)
    xcms.xcms -> object@xcmsData[[polarity.tag]]

    n_ms2_total <- nrow(sp.ms2.data)
    n_ms2_assigned <- sum(!is.na(sp.ms2.data$feature_id))
    n_feat_total <- nrow(xcms.fdf)
    n_feat_with_ms2 <- sum(lengths(xcms.fdf$ms2_id) > 0)
    pct_ms2 <- if (n_ms2_total > 0) round(100 * n_ms2_assigned / n_ms2_total) else 0
    pct_feat <- if (n_feat_total > 0) round(100 * n_feat_with_ms2 / n_feat_total) else 0
    message(
      pol, ": ",
      n_ms2_assigned, "/", n_ms2_total, " (", pct_ms2, "%) MS2 assigned, ",
      n_feat_with_ms2, "/", n_feat_total, " (", pct_feat, "%) features with MS2"
    )

  }
  object@spectra$MS2_Spectra <- onDiskData(MS2_Spectra,
                                           path = object@spectra$MS2_Spectra@path)

  return(object)


}

#' @title Annotate features using a compound database
#' @description Perform feature annotation using a CompoundDb database, including MS1 candidate search, MS2 scoring, and isotope pattern scoring.
#' MS2 spectra are taken from \code{object@spectra$MS2_Spectra} and selected via
#' character \code{featureDefinitions$ms2_id} (\code{sp_id} / spectraNames).
#' Writes into xcms \code{featureDefinitions} on \code{PositiveMS1} /
#' \code{NegativeMS1}. For spectra-derived precursor peaks (not xcms features),
#' see \code{\link{MSdev_annotation_MS2_Precursor}}.
#' @describeIn MSdev_workflow annotation
#' @param object MSdev object
#' @param cpdb_path path to a CompoundDb SQLite database. \code{NULL} resolves
#'   \code{projectInfo$CompoundDB_path}, then \code{options(MSdev.compoundDb)},
#'   then the \code{MSDEV_COMPOUNDDB} environment variable. The first path that
#'   exists is used.
#' @param calc_isopattern_score logical, whether to calculate isotope pattern scores
#' @param ppm m/z tolerance in parts per million
#' @param BPPARAM BiocParallel backend for MS2 scoring and, when
#'   \code{calc_isopattern_score} is \code{TRUE}, isotope-pattern scoring.
#'   Default is a \code{SnowParam} with \code{floor(detectCores() / 3)} workers.
#'   Positive and negative polarities are processed one after the other, each
#'   using this backend.
#' @param ... additional arguments passed to annotation functions
#' @return MSdev object with annotation results
#' @seealso \code{\link{MSdev_annotation_MS2_Precursor}}
#' @export
#'

MSdev_annotation <- function(object,
                             cpdb_path = NULL,
                             calc_isopattern_score = F,
                             ppm = 10,
                             BPPARAM = BiocParallel::SnowParam(
                               workers = max(1L, floor(parallel::detectCores() / 3)),
                               progressbar = TRUE
                             ),
                             ...){

  cpdb_path <- .msdev_require_cpdb_path(object, cpdb_path)
  cpdb <- CompoundDb::CompDb(cpdb_path)

  for (i in 0:1) {

    pol <- ifelse(i==0,"Negative","Positive")
    polarity.tag <- paste0(pol, "MS1")
    xcms.xcms <- object@xcmsData[[polarity.tag]]
    if (is.null(xcms.xcms)) next
    message_with_time("Find MS1 candidate...")
    xcms.xcms <- xcms_get_feature_ms1_candidate(xcms.xcms,
                                                cpdb,
                                                ...)
    message_with_time("Calculate MS2 score...")
    sp.ms2 <- onDiskData_retrieve(object@spectra$MS2_Spectra)
    xcms.xcms <- xcms_get_feature_ms2_score(xcms.xcms ,
                                            cpdb = cpdb,
                                            sp.ms2 = sp.ms2,
                                            ppm = ppm,
                                            BPPARAM = BPPARAM,
                                            ...)
    message_with_time("Calculate isopattern score...")
    xcms.xcms <- xcms_get_feature_isopattern_score(xcms.xcms,
                                                   ppm = 10,
                                                   calc_isopattern_score = calc_isopattern_score,
                                                   BPPARAM = BPPARAM )
    xcms.xcms <- xcms_get_feature_annotation(xcms.xcms,
                                             cpdb,
                                             ...)
    xcms.xcms -> object@xcmsData[[polarity.tag]]

  }

  object@projectInfo$CompoundDB_path <- cpdb_path
  return(object)


}


#' @title Annotate MS2 precursor peaks using a compound database
#' @description Annotate \code{object@advancedAna$MS2_Precursor} (from
#'   \code{\link{MSdev_get_peak_table_from_spectra}}) with CompDb MS1 candidates
#'   and MS2 spectral scores. Same CompDb engine as
#'   \code{\link{MSdev_annotation}}, but the targets are spectra-derived
#'   precursor peaks, not xcms MS1 features. Isotope-pattern scoring is skipped
#'   (no MS1 intensity matrix). Requires \code{ms2_id} on the peak table linking
#'   to \code{MS2_Spectra} \code{sp_id} / spectraNames.
#' @details
#' \code{MS2_Precursor} is not from xcms peak picking. It is built by grouping
#' MS2 spectra by precursor m/z (\code{ppm}) and RT gap (\code{rt_tol}) into
#' rows such as \code{MS2P000001}, each with \code{mzmed}/\code{rtmed} and
#' \code{ms2_id} pointing at those spectra.
#'
#' For each polarity the function:
#' \enumerate{
#'   \item matches precursor \code{mzmed} to CompDb adduct m/z
#'     (\code{fdf_get_ms1_candidate});
#'   \item scores experimental MS2 vs CompDb reference spectra
#'     (\code{fdf_get_ms2_score}, ndotproduct);
#'   \item sets \code{score.isopattern} to zeros (no MS1 intensity matrix);
#'   \item picks the best candidate with default weights
#'     \code{weight_mz = 0.2}, \code{weight_ms2 = 0.8},
#'     \code{weight_isopattern = 0}.
#' }
#'
#' Results (\code{compound_id}, \code{adduct}, \code{score}, CompDb
#' name/formula/smiles, \ldots) are written back to
#' \code{advancedAna$MS2_Precursor}. \code{projectInfo$CompoundDB_path} is also
#' set. If \code{MS2_Precursor} is missing, a message asks to run
#' \code{\link{MSdev_get_peak_table_from_spectra}} first and the object is
#' returned unchanged.
#'
#' Difference from \code{\link{MSdev_annotation}}:
#' \tabular{lll}{
#'   \tab \code{MSdev_annotation} \tab \code{MSdev_annotation_MS2_Precursor} \cr
#'   What \tab xcms MS1 features
#'     (\code{PositiveMS1} / \code{NegativeMS1}) \tab
#'     MS2 precursor groups (\code{advancedAna$MS2_Precursor}) \cr
#'   Written to \tab \code{featureDefinitions} on the xcms object \tab
#'     \code{advancedAna$MS2_Precursor} \cr
#'   MS2 link \tab \code{ms2_id} from \code{\link{MSdev_assign_MS2}} \tab
#'     \code{ms2_id} from grouping the MS2 spectra themselves \cr
#'   Isotope score \tab optional (\code{calc_isopattern_score}) \tab never \cr
#'   Default weights \tab mz 0.1 / MS2 0.7 / iso 0.2 \tab
#'     mz 0.2 / MS2 0.8 / iso 0 \cr
#'   Helpers \tab \code{xcms_get_feature_*} \tab \code{fdf_get_*}
#'     (same logic on a data.frame)
#' }
#' The two functions do not overwrite each other.
#' @param object MSdev object with \code{advancedAna$MS2_Precursor}
#' @param cpdb_path path to a CompoundDb SQLite database. \code{NULL} resolves
#'   \code{projectInfo$CompoundDB_path}, then \code{options(MSdev.compoundDb)},
#'   then the \code{MSDEV_COMPOUNDDB} environment variable. The first path that
#'   exists is used.
#' @param ppm m/z tolerance in parts per million for candidate matching
#' @param weight_mz weight for m/z error score (default \code{0.2})
#' @param weight_ms2 weight for MS2 similarity score (default \code{0.8})
#' @param BPPARAM BiocParallel backend for MS2 scoring. Default is a
#'   \code{SnowParam} with \code{floor(detectCores() / 3)} workers. Polarities
#'   are processed one after the other.
#' @param ... additional arguments passed to annotation helpers
#' @return MSdev object with annotated \code{advancedAna$MS2_Precursor}
#' @seealso \code{\link{MSdev_annotation}},
#'   \code{\link{MSdev_get_peak_table_from_spectra}}
#' @export
#'
MSdev_annotation_MS2_Precursor <- function(
    object,
    cpdb_path = NULL,
    ppm = 10,
    weight_mz = 0.2,
    weight_ms2 = 0.8,
    BPPARAM = BiocParallel::SnowParam(
      workers = max(1L, floor(parallel::detectCores() / 3)),
      progressbar = TRUE
    ),
    ...) {
  stopifnot(inherits(object, "MSdev"))

  peak_table <- object@advancedAna$MS2_Precursor
  if (is.null(peak_table) || !is.data.frame(peak_table) || !nrow(peak_table)) {
    message("no MS2_Precursor table; run MSdev_get_peak_table_from_spectra first")
    return(object)
  }
  if (!"ms2_id" %in% names(peak_table)) {
    stop("'advancedAna$MS2_Precursor' is missing ms2_id; ",
         "re-run MSdev_get_peak_table_from_spectra", call. = FALSE)
  }
  if (!"feature_id" %in% names(peak_table)) {
    peak_table$feature_id <- rownames(peak_table)
  }

  cpdb_path <- .msdev_require_cpdb_path(object, cpdb_path)
  cpdb <- CompoundDb::CompDb(cpdb_path)
  sp.ms2 <- get_MSdev_Spectra(object, msLevel = 2L)

  pols <- sort(unique(as.integer(peak_table$polarity)))
  pols <- pols[!is.na(pols)]
  if (!length(pols)) {
    message("MS2_Precursor has no polarity values; skip annotation")
    return(object)
  }

  annotated <- lapply(pols, function(pol) {
    fdf <- peak_table[as.integer(peak_table$polarity) == pol, , drop = FALSE]
    if (!nrow(fdf)) {
      return(fdf)
    }
    message_with_time("MS2_Precursor annotation polarity=", pol,
                      " (n=", nrow(fdf), ")")
    message_with_time("Find MS1 candidate...")
    fdf <- fdf_get_ms1_candidate(fdf, cpdb, polarity = pol, mz.ppm = ppm, ...)
    message_with_time("Calculate MS2 score...")
    fdf <- fdf_get_ms2_score(fdf, cpdb, sp.ms2 = sp.ms2, polarity = pol,
                             BPPARAM = BPPARAM, ...)
    fdf$score.isopattern <- lapply(fdf$candidate.id, function(x) rep(0, length(x)))
    message_with_time("Pick annotation (no isopattern)...")
    fdf <- fdf_get_feature_annotation(
      fdf,
      cpdb,
      weight_mz = weight_mz,
      weight_ms2 = weight_ms2,
      weight_isopattern = 0,
      ...
    )
    fdf
  })

  peak_table_out <- dplyr::bind_rows(annotated)
  if ("feature_id" %in% names(peak_table_out) && nrow(peak_table_out)) {
    rownames(peak_table_out) <- peak_table_out$feature_id
  }
  object@advancedAna$MS2_Precursor <- peak_table_out
  object@projectInfo$CompoundDB_path <- cpdb_path
  object
}


#'
#' @title Extract and format statistical data from processed MS features
#' @description Build \code{advancedAna$feature.se} via \code{\link{MSdev_get_Se}}, then
#'   retrieve compound information, filter based on scores, and optionally build
#'   candidate and metabolite SummarizedExperiment objects.
#' @describeIn MSdev_workflow extract statistical data
#' @param object MSdev object
#' @param keys character vector of compound database keys to retrieve (e.g., "name", "formula")
#' @param score_thresh minimum annotation score threshold
#' @param rt_bin retention time binning width (seconds)
#' @param polarity_paired logical, whether to pair positive and negative polarity features
#' @param candi logical, whether to include all candidates in output
#' @param metabolite logical, whether to filter for metabolite features only
#' @param ... additional arguments
#' @return MSdev object with advancedAna populated
#' @export
#'
MSdev_get_Stat <- function(object,
                           keys = c("name","formula",
                                    "kegg_id",
                                    "inchikey","lipidclass"),
                           score_thresh = 0.5,rt_bin = NA,
                           polarity_paired = T,
                           candi = F,
                           metabolite = T,...){

  object <- MSdev_get_Se(object,
                         polarity_paired = polarity_paired,
                         ...)
  feature.se <- object@advancedAna$feature.se

  ### formate
  {



    ### sort colname
    rda <- rowData(feature.se)%>%
      as.data.frame()%>%
      dplyr::select(any_of(
        c("feature_id","mzmed","rtmed","compound_id", "adduct","mz_ref","rt_ref","polarity",
          "pave_seed",  "pave_CN",   "pave_cor",
          "score","score.ms2","score.isopattern","qc_rsd","sample_rsd","peakMaxo",
          "candidate.id","candidate.adduct","candidate.mz",
          "candidate.score.ms2","candidate.score.isopattern")))

    ### retrieve data
    if (!is.null(rda$compound_id)) {
      cpdb <- CompoundDb::CompDb(.msdev_require_cpdb_path(object))
      db.info <- get_CompDb_info(compound_id = rda$compound_id,
                                 keys = keys,
                                 cpdb = cpdb)
      rda <- rda%>%
        dplyr::mutate(db.info,.after = rtmed,
                      #KEGG_get_cp_linked_gene(kegg_id)
        )
    }


    rowData(feature.se) <- rda%>%
      dplyr::select(-any_of(c("candidate.score.ms2","candidate.score.isopattern")))


    ### adjust
    feature.se <- se_adjuset_by_weight(feature.se)
    #feature.se <- DEP_impute_mean(feature.se)



    object@advancedAna$feature.se <- feature.se

  }


  ### all candidate
  if (candi) {
    {
      candi.rda <- rda%>%
        dplyr::mutate(candidate.n = sapply(candidate.id,length))
      has.candi.ms2 <- "candidate.score.ms2" %in% names(candi.rda)
      has.candi.iso <- "candidate.score.isopattern" %in% names(candi.rda)
      candi.rda.split <- candi.rda[rep(candi.rda$feature_id,candi.rda$candidate.n),]%>%
        dplyr::group_by(feature_id)%>%
        dplyr::mutate(temp_id = 1:n())%>%
        dplyr::rowwise()%>%
        dplyr::mutate(compound_id = candidate.id[[temp_id]],
                      adduct = candidate.adduct[[temp_id]],
                      mz_ref = candidate.mz[[temp_id]],
                      score.ms2 = if (has.candi.ms2) {
                        candidate.score.ms2[[temp_id]]
                      } else if ("score.ms2" %in% names(candi.rda)) {
                        score.ms2
                      } else {
                        NA_real_
                      },
                      score.isopattern = if (has.candi.iso) {
                        candidate.score.isopattern[[temp_id]]
                      } else if ("score.isopattern" %in% names(candi.rda)) {
                        score.isopattern
                      } else {
                        NA_real_
                      },
                      score = score.ms2)%>%
        dplyr::ungroup()%>%
        dplyr::select(-any_of(c("candidate.id","candidate.adduct","candidate.mz",
                                "candidate.score.ms2","candidate.score.isopattern",
                                "candidate.n","temp_id")))%>%
        dplyr::relocate(any_of(c("score","score.ms2","score.isopattern")),
                        .after = any_of("adduct"))
      cpdb <- CompoundDb::CompDb(.msdev_require_cpdb_path(object))
      db.info <- get_CompDb_info(compound_id = candi.rda.split$compound_id,
                                 keys = keys,
                                 cpdb = cpdb)
      candi.rda.split <- candi.rda.split%>%
        dplyr::mutate(db.info,.after = rtmed)
      candi.se <- feature.se[candi.rda.split$feature_id,]
      rowData(candi.se) <- candi.rda.split

    }

    object@advancedAna$candidate.se <- candi.se
  }



  ###  metabolite
  if(metabolite){
    ### select unique feature
    .uniqueFeatures <- function(score,intensity){
      score <- ifelse(score > 0.75 , 10,1)
      unique.score <- score*log10(intensity)
      unique.score
    }

    if (is.null(rda$score)) {
      rda$score <- 0
    }

    rda.filter <- rda%>%
      as.data.frame()%>%
      dplyr::filter(score >= score_thresh,
                    !is.na(compound_id))%>%
      dplyr::mutate( rt_bins = ceiling((rtmed)/rt_bin ),
                     temp_id = paste0( compound_id, "_", rt_bins )
                     )%>%
      dplyr::group_by(temp_id)%>%
      dplyr::slice_max(.uniqueFeatures(score,peakMaxo))%>%
      ungroup()


    metabolite.se <- feature.se[rownames(feature.se)%in%rda.filter$feature_id,]
    object@advancedAna$metabolite.se <- metabolite.se

  }



  object

}









#' @title Extract feature SummarizedExperiment from MSdev
#' @description Extract feature intensity data from xcms processing results,
#'   store as \code{advancedAna$feature.se}, without compound database lookup or
#'   metabolite/candidate filtering.
#' @describeIn MSdev_workflow extract feature SummarizedExperiment
#' @param object MSdev object
#' @param polarity_paired logical; if \code{TRUE}, retain only samples present in
#'   both polarities (column intersection). If \code{FALSE}, missing polarity
#'   objects are filled with an empty \code{SummarizedExperiment} and positive
#'   and negative feature sets are row-bound without requiring shared samples.
#' @param ... additional arguments passed to \code{\link{get_xcms_feature_se}}
#' @return MSdev object with \code{advancedAna$feature.se} populated.
#' @export
#'
MSdev_get_Se <- function(object,
                         polarity_paired = TRUE,
                         ...) {

  sample.info <- object@sampleInfo %>%
    dplyr::filter(polarity_paired | (!polarity_paired))
  col.order <- sample.info %>%
    dplyr::distinct(sample.name) %>%
    dplyr::pull(sample.name)
  pol.names <- c("Negative", "Positive")
  se <- stats::setNames(vector("list", length(pol.names)), pol.names)
  for (i in 0:1) {
    pol <- pol.names[i + 1L]
    xcms.xcms <- object@xcmsData[[paste0(pol, "MS1")]]
    if (is.null(xcms.xcms)) {
      se[[pol]] <- SummarizedExperiment::SummarizedExperiment()
      next
    }
    pol.se <- get_xcms_feature_se(xcms.xcms, ...)
    pol.cols <- intersect(col.order, colnames(pol.se))
    se[[pol]] <- if (length(pol.cols)) {
      pol.se[, pol.cols, drop = FALSE]
    } else {
      pol.se[, , drop = FALSE]
    }
    se[[pol]]$sampleNames <- NULL
    se[[pol]]$no <- NULL
    se[[pol]]$raw.files <- NULL
    se[[pol]]$polarity <- NULL
    se[[pol]]$analysis.time <- NULL
    se[[pol]]$msData.files <- NULL
    se[[pol]]$ms.name <- NULL
    se[[pol]]$files <- NULL
    se[[pol]]$ExpTime <- NULL
  }
  for (pol in pol.names) {
    if (is.null(se[[pol]])) {
      se[[pol]] <- SummarizedExperiment::SummarizedExperiment()
    }
  }
  feature.se <- if (isTRUE(polarity_paired)) {
    overlap <- do.call(intersect, unname(lapply(se, colnames)))
    do.call(rbind, lapply(se, function(s) {
      if (!length(overlap) || ncol(s) == 0L) {
        s
      } else {
        s[, overlap, drop = FALSE]
      }
    }))
  } else {
    do.call(rbind, se)
  }
  object@advancedAna$feature.se <- feature.se
  object
}


MSdev_update_xcms_pdata <- function(object,
                                    update_xcms = TRUE,
                                    XChromatograms = FALSE){


  sample_info <- object@sampleInfo
  for (i in 0:1) {
    pol <- ifelse(i==0,"Negative","Positive")
    ### polarity xcms (XcmsExperiment / XCMSnExp)
    if (isTRUE(update_xcms)) {
      xcms.xcms <- object@xcmsData[[paste0(pol, "MS1")]]
      if (is.null(xcms.xcms) || identical(xcms.xcms, NA)) next
      xcms.pdata <- Biobase::pData(xcms.xcms)%>%
        dplyr::mutate(sample_info[match(msData.files,
                                        sample_info$msData.files),  ])
      xcms.pdata -> Biobase::pData(xcms.xcms)
      xcms.xcms -> object@xcmsData[[paste0(pol, "MS1")]]
    }

    ###XChromatograms
    if(XChromatograms){
      xcms.chrom <- object@xcmsData[[paste0(pol,"_Chromatograms")]]
      if (is.null(xcms.chrom)) next
      xcms.chrom.data <- onDiskData_retrieve(xcms.chrom)
      xcms.pdata <- Biobase::pData(xcms.chrom.data)%>%
        dplyr::mutate(sample_info[match(msData.files,
                                        sample_info$msData.files),  ])
      xcms.pdata -> Biobase::pData(xcms.chrom.data)
      xcms.chrom <- onDiskData_update(xcms.chrom,xcms.chrom.data )
      xcms.chrom -> object@xcmsData[[paste0(pol,"_Chromatograms")]]
    }
  }

  return(object)


}






#' @title Retrieve spectra from MSdev object
#' @description Retrieve stored Spectra from \code{object@spectra} filtered by
#'   MS level and polarity. MS1 / MS2 are read from \code{MS1_Spectra} /
#'   \code{MS2_Spectra} (on-disk when applicable) and combined when both levels
#'   are requested.
#' @param object MSdev object
#' @param msLevel integer; MS level(s) to retrieve. Default \code{c(1, 2)}.
#' @param polarity integer; polarity/polarities to keep (\code{0} negative,
#'   \code{1} positive). Default \code{c(0, 1)}.
#' @return Spectra object
#' @export
#'
get_MSdev_Spectra <- function(object, msLevel = c(1, 2), polarity = c(0, 1)) {
  stopifnot(inherits(object, "MSdev"))
  msLevel <- as.integer(unique(msLevel))
  polarity <- as.integer(unique(polarity))
  if (!length(msLevel) || !all(msLevel %in% c(1L, 2L))) {
    stop("'msLevel' must be a subset of c(1, 2)")
  }
  if (!length(polarity) || !all(polarity %in% c(0L, 1L))) {
    stop("'polarity' must be a subset of c(0, 1)")
  }

  sp_list <- list()
  if (1L %in% msLevel && !is.null(object@spectra$MS1_Spectra)) {
    sp_list$MS1 <- onDiskData_retrieve(object@spectra$MS1_Spectra)
  }
  if (2L %in% msLevel && !is.null(object@spectra$MS2_Spectra)) {
    sp_list$MS2 <- onDiskData_retrieve(object@spectra$MS2_Spectra)
  }
  if (!length(sp_list)) {
    return(Spectra::Spectra())
  }

  sp <- if (length(sp_list) == 1L) {
    sp_list[[1L]]
  } else {
    do.call(c, unname(sp_list))
  }
  Spectra::filterPolarity(sp, polarity)
}


#' Consecutive RT-gap labels within an already m/z-grouped set
#' @keywords internal
.rt_gap_groups <- function(rt, rt_tol) {
  n <- length(rt)
  if (n == 0L) {
    return(integer(0))
  }
  if (n == 1L) {
    return(1L)
  }
  ord <- order(rt)
  gaps <- diff(rt[ord])
  split_id <- cumsum(c(0L, as.integer(gaps >= rt_tol))) + 1L
  out <- integer(n)
  out[ord] <- split_id
  out
}


#' @title Build MS2 precursor peak table from spectra
#' @description Construct an xcms \code{featureDefinitions}-style peak table from
#'   MS2 precursor m/z and retention time. Continuous MS2 spectra
#'   (\code{|delta rt| < rt_tol} and m/z within \code{ppm} after m/z grouping)
#'   are collapsed to one peak. Result is stored in
#'   \code{object@advancedAna$MS2_Precursor}.
#' @param object MSdev object with \code{MS2_Spectra}
#' @param rt_tol numeric; max RT gap (seconds) between consecutive MS2 in the
#'   same peak (default \code{10})
#' @param ppm numeric; m/z tolerance in ppm for grouping precursors (default
#'   \code{10})
#' @return MSdev object with \code{advancedAna$MS2_Precursor} set
#' @export
#'
MSdev_get_peak_table_from_spectra <- function(object,
                                              rt_tol = 5,
                                              ppm = 5) {
  stopifnot(inherits(object, "MSdev"))
  if (!is.numeric(rt_tol) || length(rt_tol) != 1L ||
      !is.finite(rt_tol) || rt_tol <= 0) {
    stop("'rt_tol' must be a single positive finite number.", call. = FALSE)
  }
  if (!is.numeric(ppm) || length(ppm) != 1L ||
      !is.finite(ppm) || ppm <= 0) {
    stop("'ppm' must be a single positive finite number.", call. = FALSE)
  }

  empty_fdf <- data.frame(
    feature_id = character(0),
    mzmed = numeric(0),
    mzmin = numeric(0),
    mzmax = numeric(0),
    rtmed = numeric(0),
    rtmin = numeric(0),
    rtmax = numeric(0),
    npeaks = integer(0),
    polarity = integer(0),
    stringsAsFactors = FALSE
  )
  empty_fdf$peakidx <- list()
  empty_fdf$ms2_id <- list()

  if (is.null(object@spectra$MS2_Spectra) ||
      identical(object@spectra$MS2_Spectra, NA)) {
    message("no MS2 spectra, skip MSdev_get_peak_table_from_spectra")
    object@advancedAna$MS2_Precursor <- empty_fdf
    return(object)
  }

  sp <- get_MSdev_Spectra(object, msLevel = 2L)
  if (!length(sp)) {
    message("no MS2 spectra, skip MSdev_get_peak_table_from_spectra")
    object@advancedAna$MS2_Precursor <- empty_fdf
    return(object)
  }

  sdat <- as.data.frame(Spectra::spectraData(sp), stringsAsFactors = FALSE)
  if (!"precursorMz" %in% names(sdat)) {
    sdat$precursorMz <- as.numeric(Spectra::precursorMz(sp))
  }
  if (!"rtime" %in% names(sdat)) {
    sdat$rtime <- as.numeric(Spectra::rtime(sp))
  }
  if (!"polarity" %in% names(sdat)) {
    sdat$polarity <- as.integer(Spectra::polarity(sp))
  }
  if (!"sp_id" %in% names(sdat)) {
    sn <- Spectra::spectraNames(sp)
    sdat$sp_id <- if (!is.null(sn) && length(sn)) {
      as.character(sn)
    } else {
      paste0("MS2_SP", seq_len(nrow(sdat)))
    }
  }

  sdat$precursorMz <- as.numeric(sdat$precursorMz)
  sdat$rtime <- as.numeric(sdat$rtime)
  sdat$polarity <- as.integer(sdat$polarity)
  sdat$sp_id <- as.character(sdat$sp_id)
  sdat$.idx <- seq_len(nrow(sdat))

  keep <- is.finite(sdat$precursorMz) & is.finite(sdat$rtime) &
    !is.na(sdat$polarity)
  sdat <- sdat[keep, , drop = FALSE]
  if (!nrow(sdat)) {
    object@advancedAna$MS2_Precursor <- empty_fdf
    return(object)
  }

  parts <- split(sdat, sdat$polarity)
  peak_list <- lapply(parts, function(df) {
    df$mz_group <- groupMz(df$precursorMz, ppm = ppm, return.type = "vector")
    mz_parts <- split(df, df$mz_group)
    rows <- lapply(mz_parts, function(g) {
      g$rt_group <- .rt_gap_groups(g$rtime, rt_tol)
      rt_parts <- split(g, g$rt_group)
      lapply(rt_parts, function(p) {
        tibble::tibble(
          mzmed = stats::median(p$precursorMz, na.rm = TRUE),
          mzmin = min(p$precursorMz, na.rm = TRUE),
          mzmax = max(p$precursorMz, na.rm = TRUE),
          rtmed = stats::median(p$rtime, na.rm = TRUE),
          rtmin = min(p$rtime, na.rm = TRUE),
          rtmax = max(p$rtime, na.rm = TRUE),
          npeaks = nrow(p),
          polarity = as.integer(p$polarity[[1L]]),
          peakidx = list(as.integer(p$.idx)),
          ms2_id = list(as.character(p$sp_id))
        )
      })
    })
    dplyr::bind_rows(unlist(rows, recursive = FALSE))
  })

  peak_table <- dplyr::bind_rows(peak_list)
  if (!nrow(peak_table)) {
    object@advancedAna$MS2_Precursor <- empty_fdf
    return(object)
  }

  peak_table <- peak_table %>%
    dplyr::arrange(polarity, rtmed, mzmed) %>%
    dplyr::mutate(
      feature_id = paste0("MS2P", sprintf("%06d", dplyr::row_number())),
      .before = mzmed
    ) %>%
    as.data.frame()
  rownames(peak_table) <- peak_table$feature_id

  ## Ensure ms2_id is always a character list (never NULL)
  peak_table$ms2_id <- lapply(peak_table$ms2_id, function(x) {
    if (is.null(x)) character(0) else as.character(x)
  })

  ## Write feature_id back onto MS2 spectra (overwrite for grouped sp_ids)
  MS2_Spectra <- onDiskData_retrieve(object@spectra$MS2_Spectra)
  sp_dat <- as.data.frame(Spectra::spectraData(MS2_Spectra),
                          stringsAsFactors = FALSE)
  if (!"sp_id" %in% names(sp_dat)) {
    sn <- Spectra::spectraNames(MS2_Spectra)
    sp_dat$sp_id <- if (!is.null(sn) && length(sn)) {
      as.character(sn)
    } else {
      paste0("MS2_SP", seq_len(nrow(sp_dat)))
    }
  }
  if (!"feature_id" %in% names(sp_dat)) {
    sp_dat$feature_id <- NA_character_
  }
  sp_to_fid <- unlist(
    Map(
      function(fid, ids) {
        ids <- as.character(ids)
        if (!length(ids)) {
          return(character(0))
        }
        stats::setNames(rep(as.character(fid), length(ids)), ids)
      },
      peak_table$feature_id,
      peak_table$ms2_id
    ),
    use.names = TRUE
  )
  hit <- which(as.character(sp_dat$sp_id) %in% names(sp_to_fid))
  if (length(hit)) {
    sp_dat$feature_id[hit] <- unname(sp_to_fid[as.character(sp_dat$sp_id)[hit]])
  }
  Spectra::spectraData(MS2_Spectra) <- S4Vectors::DataFrame(sp_dat)
  object@spectra$MS2_Spectra <- onDiskData(
    MS2_Spectra,
    path = object@spectra$MS2_Spectra@path
  )

  object@advancedAna$MS2_Precursor <- peak_table
  message_with_time(
    "MS2 precursor peaks: ", nrow(peak_table),
    " (rt_tol=", rt_tol, ", ppm=", ppm, ")"
  )
  object
}


#' @title Retrieve feature chromatograms from MSdev object
#' @description Retrieve stored feature chromatograms from
#'   \code{object@xcmsData$Positive_Chromatograms} /
#'   \code{$Negative_Chromatograms} (on-disk when applicable), filtered by
#'   polarity.
#' @param object MSdev object
#' @param polarity integer; polarity/polarities to retrieve (\code{0} negative,
#'   \code{1} positive). Default \code{c(0, 1)}. A single polarity returns the
#'   chromatogram object; multiple polarities return a named list
#'   (\code{Negative} / \code{Positive}).
#' @return Chromatograms object, or a named list when \code{length(polarity) > 1}
#' @export
#'
get_MSdev_Chromatogram <- function(object, polarity = c(0, 1)) {
  stopifnot(inherits(object, "MSdev"))
  polarity <- as.integer(unique(polarity))
  if (!length(polarity) || !all(polarity %in% c(0L, 1L))) {
    stop("'polarity' must be a subset of c(0, 1)")
  }

  polarity.index <- c("0" = "Negative", "1" = "Positive")
  out <- lapply(polarity, function(p) {
    pol <- unname(polarity.index[as.character(p)])
    chrom <- object@xcmsData[[paste0(pol, "_Chromatograms")]]
    if (is.null(chrom)) {
      return(NULL)
    }
    onDiskData_retrieve(chrom)
  })
  names(out) <- unname(polarity.index[as.character(polarity)])

  if (length(out) == 1L) {
    return(out[[1L]])
  }
  out
}


#' @title Build MS2 spectra target list (mz/rt windows)
#' @description
#' Extract MS2 spectra from \code{object@spectra$MS2_Spectra} and summarise them into a
#' target table with \code{mz}, \code{rt}, \code{rtmin}, \code{rtmax}. If spectra are
#' assigned to features (\code{feature_id}) and feature definitions contain MSIP
#' annotations (\code{compound_id}, \code{iso_form}), targets can be grouped at compound
#' or isotopologue level.
#' @param object MSdev object.
#' @param prefer character, either \code{"assigned_feature"} (default; only MS2 with
#'   non-missing \code{feature_id}) or \code{"all_ms2"}.
#' @param group_by character, grouping strategy. One of \code{"compound_iso"},
#'   \code{"compound"}, \code{"feature"}, \code{"none"}. When requested metadata are
#'   missing, it falls back to the next available level.
#' @param rt_expand numeric, seconds added to both sides of the final RT window.
#' @param mz_col candidate mz columns in spectraData; first match is used.
#'   Default prefers \code{isolationWindowTargetMz}, then \code{precursorMz}.
#' @param rt_col candidate RT columns in spectraData; first match is used.
#'   Default is \code{rtime} (Spectra / XcmsExperiment naming).
#' @return data.frame with columns \code{mz, rt, rtmin, rtmax} plus grouping columns
#'   when available.
#' @export
#'
get_MSdev_spectra_target_list <- function(object,
                                         prefer = c("assigned_feature", "all_ms2"),
                                         group_by = c("compound_iso", "compound", "feature", "none"),
                                         rt_expand = 0,
                                         mz_col = c("isolationWindowTargetMz", "precursorMz"),
                                         rt_col = c("rtime")) {
  prefer <- match.arg(prefer)
  group_by <- match.arg(group_by)

  sp <- get_MSdev_Spectra(object, msLevel = 2L)
  if (length(sp) == 0) {
    return(data.frame(mz = numeric(0), rt = numeric(0),
                      rtmin = numeric(0), rtmax = numeric(0),
                      stringsAsFactors = FALSE))
  }

  sdat <- as.data.frame(Spectra::spectraData(sp), stringsAsFactors = FALSE)

  mz_use <- mz_col[mz_col %in% colnames(sdat)][1]
  rt_use <- rt_col[rt_col %in% colnames(sdat)][1]
  if (is.na(mz_use) || is.na(rt_use)) {
    stop("MS2 spectraData missing mz/rt columns. Available columns: ",
         paste(colnames(sdat), collapse = ", "))
  }

  sdat$mz <- suppressWarnings(as.numeric(sdat[[mz_use]]))
  sdat$rt <- suppressWarnings(as.numeric(sdat[[rt_use]]))
  sdat <- sdat[is.finite(sdat$mz) & is.finite(sdat$rt), , drop = FALSE]
  if (!nrow(sdat)) {
    return(data.frame(mz = numeric(0), rt = numeric(0),
                      rtmin = numeric(0), rtmax = numeric(0),
                      stringsAsFactors = FALSE))
  }

  if (prefer == "assigned_feature") {
    if ("feature_id" %in% colnames(sdat)) {
      sdat <- sdat[!is.na(sdat$feature_id) & nzchar(as.character(sdat$feature_id)), , drop = FALSE]
    } else {
      sdat <- sdat[0, , drop = FALSE]
    }
  }
  if (!nrow(sdat)) {
    return(data.frame(mz = numeric(0), rt = numeric(0),
                      rtmin = numeric(0), rtmax = numeric(0),
                      stringsAsFactors = FALSE))
  }

  # ---- attach featureDefinitions columns when possible ----
  .get_fdf_all <- function(object) {
    out <- list()
    for (i in 0:1) {
      pol <- ifelse(i == 0, "Negative", "Positive")
      x <- object@xcmsData[[paste0(pol, "MS1")]]
      if (!.xcms_has_features(x)) next
      fdf <- as.data.frame(xcms::featureDefinitions(x), stringsAsFactors = FALSE)
      if (!("feature_id" %in% colnames(fdf))) fdf$feature_id <- rownames(fdf)
      fdf$polarity_label <- pol
      out[[pol]] <- fdf
    }
    if (!length(out)) return(data.frame())
    do.call(rbind, out)
  }

  fdf_all <- .get_fdf_all(object)
  if (nrow(fdf_all) && ("feature_id" %in% colnames(sdat))) {
    want <- c("feature_id", "compound_id", "name", "iso_form", "iso_count", "iso_seed",
              "rtmin", "rtmax", "rtmed", "mzmed", "polarity", "adduct", "polarity_label")
    keep <- intersect(want, colnames(fdf_all))
    fdf2 <- fdf_all[, keep, drop = FALSE]

    idx <- match(as.character(sdat$feature_id), as.character(fdf2$feature_id))
    hit <- which(!is.na(idx))
    for (cn in setdiff(colnames(fdf2), "feature_id")) {
      if (!cn %in% colnames(sdat)) sdat[[cn]] <- NA
      if (length(hit)) sdat[hit, cn] <- fdf2[[cn]][idx[hit]]
    }
  }

  # ---- choose grouping key with fallback ----
  has_feature <- "feature_id" %in% colnames(sdat) &&
    any(!is.na(sdat$feature_id) & nzchar(as.character(sdat$feature_id)))
  has_compound <- "compound_id" %in% colnames(sdat) &&
    any(!is.na(sdat$compound_id) & nzchar(as.character(sdat$compound_id)))
  has_isoform <- "iso_form" %in% colnames(sdat) &&
    any(!is.na(sdat$iso_form) & nzchar(as.character(sdat$iso_form)))

  grp_key <- NULL
  if (group_by == "compound_iso" && has_compound && has_isoform) {
    grp_key <- paste0(sdat$compound_id, "||", sdat$iso_form)
  } else if (group_by %in% c("compound_iso", "compound") && has_compound) {
    grp_key <- as.character(sdat$compound_id)
  } else if (group_by %in% c("compound_iso", "compound", "feature") && has_feature) {
    grp_key <- as.character(sdat$feature_id)
  } else {
    grp_key <- rep("all", nrow(sdat))
  }

  # ---- summarise into targets ----
  sp_list <- split(sdat, grp_key)
  out_list <- lapply(sp_list, function(df) {
    mz <- stats::median(df$mz, na.rm = TRUE)
    rt <- stats::median(df$rt, na.rm = TRUE)

    # Prefer fdf windows if present; else derive from MS2 RT spread
    use_fdf_rt <- all(c("rtmin", "rtmax") %in% colnames(df)) &&
      any(is.finite(df$rtmin)) && any(is.finite(df$rtmax))
    if (isTRUE(use_fdf_rt)) {
      rtmin <- min(df$rtmin, na.rm = TRUE)
      rtmax <- max(df$rtmax, na.rm = TRUE)
    } else {
      rtmin <- min(df$rt, na.rm = TRUE)
      rtmax <- max(df$rt, na.rm = TRUE)
    }
    rtmin <- rtmin - rt_expand
    rtmax <- rtmax + rt_expand

    data.frame(mz = mz, rt = rt, rtmin = rtmin, rtmax = rtmax,
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, out_list)
  rownames(out) <- NULL

  # expose grouping columns when available (best-effort; one value per group)
  .pull1 <- function(x) {
    x <- x[!is.na(x) & nzchar(as.character(x))]
    if (!length(x)) NA
    else as.character(x[[1]])
  }
  if (length(sp_list)) {
    if ("feature_id" %in% colnames(sdat)) out$feature_id <- vapply(sp_list, function(df) .pull1(df$feature_id), character(1))
    if ("compound_id" %in% colnames(sdat)) out$compound_id <- vapply(sp_list, function(df) .pull1(df$compound_id), character(1))
    if ("name" %in% colnames(sdat)) out$name <- vapply(sp_list, function(df) .pull1(df$name), character(1))
    if ("iso_form" %in% colnames(sdat)) out$iso_form <- vapply(sp_list, function(df) .pull1(df$iso_form), character(1))
    if ("adduct" %in% colnames(sdat)) out$adduct <- vapply(sp_list, function(df) .pull1(df$adduct), character(1))
    if ("polarity_label" %in% colnames(sdat)) out$polarity <- vapply(sp_list, function(df) .pull1(df$polarity_label), character(1))
  }

  out
}


#' @title Extract chromatograms for features
#' @description Extract chromatograms for specified features from xcms data
#'   via \code{\link{get_xcms_feature_chromatogram}} (full RT, all samples),
#'   storing them as on-disk data.
#' @param object MSdev object
#' @param BPPARAM BiocParallel backend for parallel processing
#' @param feature.list optional list of feature IDs with names "Positive" and "Negative"
#' @param expandMzppm numeric(1). Passed to
#'   \code{\link{get_xcms_feature_chromatogram}}: extra m/z pad in ppm
#'   (\code{mzmin * (1 - ppm/1e6)}, \code{mzmax * (1 + ppm/1e6)}).
#'   Default \code{2}.
#' @return MSdev object with chromatograms stored
#' @export
#'
MSdev_get_feature_chrom <- function(object,BPPARAM =  SnowParam(
  workers  = max(1L, floor(parallel::detectCores() / 2)),
  progressbar = T),feature.list = NULL, expandMzppm = 2){

  for (i in 0:1) {
    pol <- ifelse(i==0,"Negative","Positive")
    xcms.xcms <- object@xcmsData[[paste0(pol, "MS1")]]
    if (is.null(xcms.xcms) || identical(xcms.xcms, NA)) {
      message("Skip ", pol, " (no MS1 xcms data)")
      next
    }
    if (is.null(feature.list[[pol]])) {
      fid = xcms::featureDefinitions(xcms.xcms)$feature_id
    }else{
      fid = feature.list[[pol]]
    }
    message("Extract ", length(fid) , " features ",pol)
    xcms.chrom <- get_xcms_feature_chromatogram(
      xcms.xcms,
      feature.id = fid,
      selected_sample = "all",
      rt = "all",
      expandMzppm = expandMzppm,
      aggregationFun = "max",
      attachPeaks = TRUE,
      BPPARAM = BPPARAM
    )
    xcms.chrom <- onDiskData(xcms.chrom,
                             path = paste0(object@projectInfo$projectDir,"/",pol,"_Chromatograms.rds"))
    #featureValues( xcms.chrom ,value = "maxo")
    #rownames(xcms.chrom) <- fid
    object@xcmsData[[paste0(pol,"_Chromatograms")]] <- xcms.chrom
  }

  return(object)

}



get_MSdev_isotopologues_data <- function(object){


 data.list <- list()

 na.unique <- function(x){
   unique(na.omit(x))
 }
  for (i in 0:1) {
    pol <- ifelse(i==0,"Negative","Positive")
    xcms.xcms <- object@xcmsData[[paste0(pol, "MS1")]]

    xcms.fdf.iso <- xcms::featureDefinitions(xcms.xcms) %>%
      as.data.frame()%>%
      dplyr::mutate(is_seed = feature_id %in% iso_seed)%>%
      dplyr::filter(!is.na(iso_seed))

    xcms.fdf.iso[!xcms.fdf.iso$is_seed,
                 c("compound_id","name","adduct","score",
                   "mz_ref","rt_ref","formula","smiles")] <- NA

    xcms.fdf.iso <- xcms.fdf.iso%>%
      dplyr::group_by(iso_seed)%>%
      dplyr::mutate(
        is_isotopologues = !is.na(iso_seed) & any(!is.na(compound_id)),
        formula_max_iso_count = MSCC::get_formula_ele_count(formula))%>%
      dplyr::mutate(
        formula_max_iso_count = na.unique(formula_max_iso_count),
        iso_seed = case_when(iso_count > formula_max_iso_count~ NA,
                             T~iso_seed),
        iso_count = case_when(iso_count > formula_max_iso_count~ NA,
                              T~iso_count))%>%
      dplyr::ungroup()%>%
      dplyr::group_by(iso_seed)%>%
      dplyr::mutate(
        compound_id = na.unique(compound_id),
        name = na.unique(name),
        adduct = na.unique(adduct),
        formula = na.unique(formula),
        smiles = na.unique(smiles))%>%
      dplyr::filter(!is.na(compound_id))

    natural_prob <- mapply(iso_count = xcms.fdf.iso$iso_count,
           C_count = xcms.fdf.iso$formula_max_iso_count,
           FUN = iso_prob)
    xcms.fdf.iso$natural_prob <- natural_prob

    iso.fraction <- get_xcms_iso_fraction(xcms.xcms)
    iso.fraction <- iso.fraction[xcms.fdf.iso$feature_id,]

    val <- xcms::featureValues(xcms.xcms)[xcms.fdf.iso$feature_id,]
    colnames(val) <- paste0("int_",pData(xcms.xcms)$sample.name)

    frac <- iso.fraction
    colnames(frac) <- paste0("fraction_",pData(xcms.xcms)$sample.name)

    adj <- iso.fraction - natural_prob
    adj[adj<0] <- 0
    colnames(adj) <- paste0("fraction_adjusted_",pData(xcms.xcms)$sample.name)

    data <- cbind(xcms.fdf.iso,val,frac,adj)
    data.list[[pol]] <- data

  }

  do.call(rbind,data.list)



}


count_MSdev_peaks <- function(object){

  xcms <- object@xcmsData$NegativeMS1
  pks <- table(xcms::chromPeaks(xcms)[, "sample"])
  names(pks) <- pData(xcms)[,1]
  print(pks)


  xcms <- object@xcmsData$PositiveMS1
  pks <- table(xcms::chromPeaks(xcms)[, "sample"])
  names(pks) <- pData(xcms)[,1]
  print(pks)
}


#' @title MS instrument description from an MSdev object
#' @description Returns manufacturer and model from `projectInfo`, with
#'   placeholder values replaced by readable defaults when unknown.
#' @param object An \code{MSdev} object.
#' @return Character string `"<manufacturer> <model>"`.
#' @export
get_MSdev_instrument <- function(object){

  manufacturer <- object@projectInfo$msManufacturer
  manufacturer <- ifelse(manufacturer == "instrument model","Unknow manufacturer",manufacturer)
  model <- object@projectInfo$msModel
  model <- ifelse(model == "Applied Biosystems instrument model",
                         "Unknow model",model)

  paste(manufacturer,model)


}


MSdev_get_feature_wmean <- function(object){

  for (i.pol in 0:1) {
    pol <- ifelse(i.pol==0,"Negative","Positive")
    polarity.tag <- paste0(pol, "MS1")
    xcms.xcms <- object@xcmsData[[polarity.tag]]
    xcms.xcms <- xcms_get_feature_wmean(xcms.xcms)
    xcms.xcms -> object@xcmsData[[polarity.tag]]
  }

  return(object)
}


#' @title Compute MS1 feature purity for both polarities
#' @description Per-polarity wrapper around \code{\link{xcms_get_feature_purity}}.
#'   For each available MS1 \code{XcmsExperiment} (\code{PositiveMS1} /
#'   \code{NegativeMS1}), computes the feature-by-sample purity matrix and stores
#'   it as assay \code{"purity_matrix"} in \code{qdata}.
#'
#'   Skips a polarity when \code{purity_matrix} already exists unless
#'   \code{force = TRUE}. Failures are caught per polarity so one missing
#'   xcms slot does not abort the other.
#' @param object MSdev object
#' @param ppm numeric, ppm tolerance for m/z window. Default 10.
#' @param isolation_half_window numeric, half isolation window (m/z). Default 0.2.
#' @param force logical; if \code{FALSE} (default), skip a polarity when
#'   \code{purity_matrix} already exists in qdata. If \code{TRUE}, recompute.
#' @param drop_blank logical; retained for API compatibility (unused; blanks
#'   are not stripped from qdata).
#' @param ... ignored (retained for API compatibility).
#' @return MSdev object with updated MS1 xcms \code{qdata} assays.
#' @seealso \code{\link{xcms_get_feature_purity}}
#' @export
MSdev_get_feature_purity <- function(object,
                                     ppm = 10,
                                     isolation_half_window = 0.2,
                                     force = FALSE,
                                     drop_blank = TRUE,
                                     ...) {
  stopifnot(inherits(object, "MSdev"))
  message_with_time("MSdev_get_feature_purity: start")
  if (length(list(...))) {
    cli::cli_alert_info(
      "MSdev_get_feature_purity: extra arguments in ... are ignored (qdata API)."
    )
  }
  invisible(drop_blank)

  for (pol in c("Negative", "Positive")) {
    polarity.tag <- paste0(pol, "MS1")
    xcms.xcms <- object@xcmsData[[polarity.tag]]
    if (is.null(xcms.xcms) || identical(xcms.xcms, NA)) {
      cli::cli_alert_warning(
        "MSdev_get_feature_purity: {.field {polarity.tag}} is missing; skipped."
      )
      next
    }

    if (!isTRUE(force) && .msdev_has_purity_matrix(xcms.xcms)) {
      cli::cli_alert_info(
        "MSdev_get_feature_purity: {.field {pol}} purity_matrix already in qdata; skipped (use force = TRUE to recompute)."
      )
      next
    }

    message_with_time("MSdev_get_feature_purity [", pol, "]: calculate purity_matrix")
    xcms.xcms <- tryCatch(
      xcms_get_feature_purity(
        xcms.xcms,
        ppm = ppm,
        isolation_half_window = isolation_half_window
      ),
      error = function(e) {
        cli::cli_alert_warning(
          "MSdev_get_feature_purity [{pol}]: xcms_get_feature_purity() failed: {conditionMessage(e)}"
        )
        NULL
      }
    )
    if (is.null(xcms.xcms)) next

    object@xcmsData[[polarity.tag]] <- xcms.xcms
    mat <- .msdev_get_purity_matrix(xcms.xcms)
    if (!is.null(mat)) {
      message_with_time(
        "MSdev_get_feature_purity [", pol, "]: stored purity_matrix ",
        nrow(mat), " features x ", ncol(mat), " samples in qdata"
      )
    } else {
      cli::cli_alert_warning(
        "MSdev_get_feature_purity: {.field {pol}} purity_matrix unavailable after compute."
      )
    }
  }

  message_with_time("MSdev_get_feature_purity: done")
  object
}


#' Read feature purity matrix from XcmsExperiment qdata
#' @keywords internal
.msdev_get_purity_matrix <- function(xcms) {
  se <- tryCatch(MsExperiment::qdata(xcms), error = function(e) NULL)
  if (is.null(se)) return(NULL)
  an <- tryCatch(
    SummarizedExperiment::assayNames(se),
    error = function(e) character(0)
  )
  if (!"purity_matrix" %in% an) return(NULL)
  mat <- tryCatch(
    SummarizedExperiment::assay(se, "purity_matrix"),
    error = function(e) NULL
  )
  if (is.null(mat)) return(NULL)
  as.matrix(mat)
}


#' Whether qdata already has a non-empty purity_matrix assay
#' @keywords internal
.msdev_has_purity_matrix <- function(xcms) {
  mat <- .msdev_get_purity_matrix(xcms)
  !is.null(mat) && is.matrix(mat) && nrow(mat) > 0 && ncol(mat) > 0
}
