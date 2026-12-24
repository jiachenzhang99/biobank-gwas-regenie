# One planted problem per row. Run from the repository root: Rscript tests/test_qc_sumstats.R
suppressPackageStartupMessages(library(data.table))
source("scripts/qc_sumstats.R")
row <- function(chr, bp, a1, a2, b, eaf = 0.3, p = 0.01, info = 1, se = 0.05)
  data.table(chromosome = chr, base_pair_location = bp, effect_allele = a1, other_allele = a2, beta = b,
             standard_error = se, effect_allele_frequency = eaf, p_value = p, info = info)
gwas <- rbind(
  row("1", 100, "g", "a", 0.10),              # kept, already aligned
  row("chr1", 200, "A", "G", 0.20),           # kept, swapped
  row("1", 300, "C", "T", 0.30),              # kept, other strand
  row("1", 400, "T", "C", 0.40),              # kept, other strand and swapped
  row("2", 100, "A", "T", 0.15, eaf = 0.2),   # kept, palindromic with a clear frequency
  row("2", 200, "A", "T", 0.15, eaf = 0.45),  # ambiguous palindromic
  row("X", 100, "A", "G", 0.1), row("2", 300, "AT", "A", 0.1),
  row("2", 400, "A", "G", 0.1, se = 0), row("2", 500, "A", "G", 0.1, p = 0),
  row("2", 600, "A", "G", 3.5), row("2", 700, "A", "G", 0.1, info = 0.2),
  row("2", 800, "A", "G", 0.1, eaf = 0.995), row("2", 900, "A", "G", 0.1),
  row("3", 100, "G", "A", 0.1, p = 0.5), row("3", 100, "A", "G", -0.2, p = 0.001))
reference <- data.table(chromosome = c(1, 1, 1, 1, 2, 2, 3), ref = c("A", "A", "A", "A", "T", "T", "A"),
                        base_pair_location = c(100, 200, 300, 400, 100, 200, 100),
                        alt = c("G", "G", "G", "G", "A", "A", "G"))
reference <- rbind(reference, data.table(chromosome = 2, ref = "C", base_pair_location = 900, alt = "T"))
out <- qc_sumstats(gwas, reference)
# A/G at chr2:900 against a C/T reference is a valid strand flip: A pairs with T, G pairs with C.
stopifnot(
  identical(out$data$variant_id, c("chr1:100:A:G", "chr1:200:A:G", "chr1:300:A:G", "chr1:400:A:G",
                                   "chr2:100:T:A", "chr2:900:C:T", "chr3:100:A:G")),
  isTRUE(all.equal(out$data$beta, c(0.10, -0.20, 0.30, -0.40, 0.15, 0.10, 0.20))),
  isTRUE(all.equal(out$data$effect_allele_frequency[2], 0.7)),
  identical(out$log[step != "input" & step != "found in reference", removed], c(1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L)),
  tail(out$log$remaining, 1) == 7L)
cat("Summary-statistic QC: all checks passed\n")
