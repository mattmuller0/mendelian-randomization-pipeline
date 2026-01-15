#' GWAS-VCF Reader Module
#'
#' Functions for reading and parsing GWAS summary statistics from VCF format.
#' Uses the gwasvcf package from MRCIEU for standardized GWAS-VCF handling.

suppressPackageStartupMessages({
  library(data.table)
  library(gwasvcf)
  library(VariantAnnotation)
})

#' Read GWAS summary statistics from VCF file
#'
#' Parses a GWAS-VCF file and extracts key fields into a data.table
#' compatible with TwoSampleMR format.
#'
#' @param vcf_path Character. Path to GWAS-VCF file (.vcf.gz)
#' @param trait_name Character. Name of the trait for labeling
#' @param type Character. "exposure" or "outcome"
#' @return data.table with standardized GWAS columns
#' @export
read_gwas_vcf <- function(vcf_path, trait_name = NULL, type = "exposure") {

  # Validate file exists
  if (!file.exists(vcf_path)) {
    stop("GWAS-VCF file not found: ", vcf_path)
  }

  # Check for tabix index
  tbi_path <- paste0(vcf_path, ".tbi")
  if (!file.exists(tbi_path)) {
    stop("Tabix index not found: ", tbi_path,
         "\nPlease create index with: tabix -p vcf ", vcf_path)
  }

  # Read VCF file
  vcf <- tryCatch(
    gwasvcf::query_gwas(vcf_path),
    error = function(e) {
      stop("Failed to read GWAS-VCF: ", conditionMessage(e))
    }
  )

  # Extract and convert to data.table
  gwas_dt <- vcf_to_datatable(vcf, trait_name, type)

  return(gwas_dt)
}

#' Convert VCF object to data.table
#'
#' @param vcf VCF object from VariantAnnotation
#' @param trait_name Character. Trait name for labeling
#' @param type Character. "exposure" or "outcome"
#' @return data.table with GWAS data
vcf_to_datatable <- function(vcf, trait_name = NULL, type = "exposure") {

  # Extract fixed fields
  fixed_data <- as.data.frame(SummarizedExperiment::rowRanges(vcf))

  # Extract INFO fields
  info_data <- as.data.frame(VariantAnnotation::info(vcf))

  # Build base data.table
  dt <- data.table(
    SNP = names(SummarizedExperiment::rowRanges(vcf)),
    chr = as.character(fixed_data$seqnames),
    pos = fixed_data$start,
    ref = as.character(fixed_data$REF),
    alt = sapply(fixed_data$ALT, function(x) as.character(x)[1])
  )

  # Extract effect size (ES or BETA)
  if ("ES" %in% names(info_data)) {
    dt$beta <- as.numeric(info_data$ES)
  } else if ("BETA" %in% names(info_data)) {
    dt$beta <- as.numeric(info_data$BETA)
  } else {
    stop("VCF missing effect size field (ES or BETA)")
  }

  # Extract standard error (SE)
  if ("SE" %in% names(info_data)) {
    dt$se <- as.numeric(info_data$SE)
  } else {
    stop("VCF missing standard error field (SE)")
  }

  # Extract p-value (LP = -log10(p) or P)
  if ("LP" %in% names(info_data)) {
    dt$pval <- 10^(-as.numeric(info_data$LP))
  } else if ("P" %in% names(info_data)) {
    dt$pval <- as.numeric(info_data$P)
  } else {
    stop("VCF missing p-value field (LP or P)")
  }

  # Extract allele frequency (AF, EAF, or MAF)
  if ("AF" %in% names(info_data)) {
    dt$eaf <- as.numeric(info_data$AF)
  } else if ("EAF" %in% names(info_data)) {
    dt$eaf <- as.numeric(info_data$EAF)
  } else if ("MAF" %in% names(info_data)) {
    dt$eaf <- as.numeric(info_data$MAF)
  } else {
    # EAF not always required, set to NA
    dt$eaf <- NA_real_
  }

  # Extract sample size (SS or N)
  if ("SS" %in% names(info_data)) {
    dt$samplesize <- as.integer(info_data$SS)
  } else if ("N" %in% names(info_data)) {
    dt$samplesize <- as.integer(info_data$N)
  } else {
    dt$samplesize <- NA_integer_
  }

  # Add trait information
  if (is.null(trait_name)) {
    trait_name <- "Unknown"
  }

  # Format for TwoSampleMR compatibility
  if (type == "exposure") {
    dt[, `:=`(
      exposure = trait_name,
      id.exposure = trait_name,
      effect_allele.exposure = alt,
      other_allele.exposure = ref,
      beta.exposure = beta,
      se.exposure = se,
      pval.exposure = pval,
      eaf.exposure = eaf,
      samplesize.exposure = samplesize
    )]
  } else {
    dt[, `:=`(
      outcome = trait_name,
      id.outcome = trait_name,
      effect_allele.outcome = alt,
      other_allele.outcome = ref,
      beta.outcome = beta,
      se.outcome = se,
      pval.outcome = pval,
      eaf.outcome = eaf,
      samplesize.outcome = samplesize
    )]
  }

  # Normalize chromosome names (remove 'chr' prefix)
  dt[, chr := gsub("^chr", "", chr, ignore.case = TRUE)]

  return(dt)
}

#' Read GWAS-VCF with region filtering
#'
#' Read only variants within specified genomic regions.
#'
#' @param vcf_path Character. Path to GWAS-VCF file
#' @param regions GRanges or character. Regions to extract
#' @param trait_name Character. Trait name
#' @param type Character. "exposure" or "outcome"
#' @return data.table with GWAS data for regions
#' @export
read_gwas_vcf_regions <- function(vcf_path, regions, trait_name = NULL,
                                  type = "exposure") {

  if (!file.exists(vcf_path)) {
    stop("GWAS-VCF file not found: ", vcf_path)
  }

  # Query specific regions
  vcf <- tryCatch(
    gwasvcf::query_gwas(vcf_path, chrompos = regions),
    error = function(e) {
      stop("Failed to query GWAS-VCF regions: ", conditionMessage(e))
    }
  )

  if (length(vcf) == 0) {
    warning("No variants found in specified regions")
    return(data.table())
  }

  vcf_to_datatable(vcf, trait_name, type)
}

#' Extract specific SNPs from GWAS-VCF
#'
#' @param vcf_path Character. Path to GWAS-VCF file
#' @param snp_ids Character vector. rsIDs to extract
#' @param trait_name Character. Trait name
#' @param type Character. "exposure" or "outcome"
#' @return data.table with GWAS data for specified SNPs
#' @export
read_gwas_vcf_snps <- function(vcf_path, snp_ids, trait_name = NULL,
                               type = "exposure") {

  if (!file.exists(vcf_path)) {
    stop("GWAS-VCF file not found: ", vcf_path)
  }

  # Query specific SNPs by rsID
  vcf <- tryCatch(
    gwasvcf::query_gwas(vcf_path, rsid = snp_ids),
    error = function(e) {
      stop("Failed to query GWAS-VCF SNPs: ", conditionMessage(e))
    }
  )

  if (length(vcf) == 0) {
    warning("No variants found matching specified rsIDs")
    return(data.table())
  }

  vcf_to_datatable(vcf, trait_name, type)
}

#' Get VCF header information
#'
#' Extract metadata from GWAS-VCF header.
#'
#' @param vcf_path Character. Path to GWAS-VCF file
#' @return List with header metadata
#' @export
get_vcf_info <- function(vcf_path) {

  if (!file.exists(vcf_path)) {
    stop("GWAS-VCF file not found: ", vcf_path)
  }

  # Read just the header
  hdr <- VariantAnnotation::scanVcfHeader(vcf_path)

  # Extract relevant metadata
  meta <- VariantAnnotation::meta(hdr)
  info_fields <- VariantAnnotation::info(hdr)

  list(
    samples = VariantAnnotation::samples(hdr),
    info_fields = rownames(info_fields),
    n_variants = NA,  # Would need to count
    metadata = meta
  )
}

#' Check if VCF has required fields for MR analysis
#'
#' @param vcf_path Character. Path to GWAS-VCF file
#' @return Logical. TRUE if all required fields present
#' @export
check_vcf_fields <- function(vcf_path) {

  required_fields <- c("ES", "SE")  # Minimum required
  optional_fields <- c("LP", "P", "AF", "EAF", "SS", "N")

  info <- get_vcf_info(vcf_path)

  # Check required fields
  has_effect <- "ES" %in% info$info_fields || "BETA" %in% info$info_fields
  has_se <- "SE" %in% info$info_fields
  has_pval <- "LP" %in% info$info_fields || "P" %in% info$info_fields

  if (!has_effect) {
    warning("VCF missing effect size field (ES or BETA)")
    return(FALSE)
  }

  if (!has_se) {
    warning("VCF missing standard error field (SE)")
    return(FALSE)
  }

  if (!has_pval) {
    warning("VCF missing p-value field (LP or P)")
    return(FALSE)
  }

  TRUE
}
