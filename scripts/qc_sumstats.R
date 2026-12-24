#!/usr/bin/env Rscript
# Clean GWAS summary statistics and align them to a reference panel.
# Usage: qc_sumstats.R <gwas.tsv> <reference.tsv> <output prefix>
#
# GWAS columns:      chromosome base_pair_location effect_allele other_allele beta
#                    standard_error effect_allele_frequency p_value [info]
# Reference columns: chromosome base_pair_location ref alt
# Both files must use the same genome build. This script does not lift over.
suppressPackageStartupMessages(library(data.table))

complement <- function(x) chartr("ACGT", "TGCA", x)

qc_sumstats <- function(gwas, reference, min_maf = 0.01, min_info = 0.3,
                        max_abs_beta = 3, max_palindromic_maf = 0.4) {
  need <- c("chromosome", "base_pair_location", "effect_allele", "other_allele", "beta",
            "standard_error", "effect_allele_frequency", "p_value")
  absent <- setdiff(need, names(gwas))
  if (length(absent)) stop("Missing GWAS columns: ", paste(absent, collapse = ", "))
  d <- copy(as.data.table(gwas))
  r <- unique(copy(as.data.table(reference))[, .(chromosome = as.character(chromosome),
    base_pair_location = as.integer(base_pair_location), ref = toupper(ref), alt = toupper(alt))])
  log <- data.table(step = "input", removed = 0L, remaining = nrow(d))
  keep <- function(step, ok) {
    ok <- ok & !is.na(ok)
    log <<- rbind(log, data.table(step = step, removed = sum(!ok), remaining = sum(ok)))
    d <<- d[ok]
  }
  d[, `:=`(chromosome = sub("^chr", "", as.character(chromosome), ignore.case = TRUE),
           base_pair_location = as.integer(base_pair_location),
           effect_allele = toupper(effect_allele), other_allele = toupper(other_allele))]
  keep("autosomes", d$chromosome %in% as.character(1:22))
  bases <- c("A", "C", "G", "T")
  keep("single-base alleles", d$effect_allele %in% bases & d$other_allele %in% bases &
         d$effect_allele != d$other_allele)
  keep("complete values", is.finite(d$beta) & is.finite(d$standard_error) & d$standard_error > 0 &
         is.finite(d$effect_allele_frequency))
  keep("valid P value", d$p_value > 0 & d$p_value <= 1)
  keep("effect size", abs(d$beta) <= max_abs_beta)
  if ("info" %in% names(d)) keep("imputation quality", is.na(d$info) | d$info >= min_info)
  maf <- pmin(d$effect_allele_frequency, 1 - d$effect_allele_frequency)
  keep("minor allele frequency", maf >= min_maf)
  palindromic <- d$other_allele == complement(d$effect_allele)
  maf <- pmin(d$effect_allele_frequency, 1 - d$effect_allele_frequency)
  keep("ambiguous palindromic", !(palindromic & maf > max_palindromic_maf))

  # Match each variant to the reference as written, swapped, or on the other strand.
  # Palindromic variants can't show a strand flip, so they match as written or swapped.
  d[, row := .I]
  m <- merge(d, r, by = c("chromosome", "base_pair_location"), allow.cartesian = TRUE)
  m[, palindromic := other_allele == complement(effect_allele)]
  m[, match := fcase(
    effect_allele == alt & other_allele == ref, "same",
    effect_allele == ref & other_allele == alt, "swapped",
    !palindromic & complement(effect_allele) == alt & complement(other_allele) == ref, "strand",
    !palindromic & complement(effect_allele) == ref & complement(other_allele) == alt, "strand and swapped",
    default = NA_character_)]
  m <- m[!is.na(match)]
  log <- rbind(log, data.table(step = "found in reference", removed = nrow(d) - uniqueN(m$row),
                               remaining = uniqueN(m$row)))
  m[match %in% c("swapped", "strand and swapped"),
    `:=`(beta = -beta, effect_allele_frequency = 1 - effect_allele_frequency)]
  m[, `:=`(effect_allele = alt, other_allele = ref)]

  # Keep the smallest P value when a variant appears more than once.
  before <- nrow(m)
  setorder(m, chromosome, base_pair_location, effect_allele, other_allele, p_value)
  m <- unique(m, by = c("chromosome", "base_pair_location", "effect_allele", "other_allele"))
  log <- rbind(log, data.table(step = "duplicates", removed = before - nrow(m), remaining = nrow(m)))
  m[, variant_id := paste(paste0("chr", chromosome), base_pair_location, ref, alt, sep = ":")]
  alignment <- m[, .N, by = match]
  m[, c("row", "ref", "alt", "palindromic", "match") := NULL]
  m <- m[order(as.integer(chromosome), base_pair_location)]
  list(data = m[], log = log, alignment = alignment)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 3L) stop("Usage: qc_sumstats.R <gwas.tsv> <reference.tsv> <output prefix>")
  result <- qc_sumstats(fread(args[1]), fread(args[2]))
  fwrite(result$data, paste0(args[3], ".clean.tsv.gz"), sep = "\t")
  fwrite(result$log, paste0(args[3], ".qc_log.tsv"), sep = "\t")
  print(result$log); print(result$alignment)
}
