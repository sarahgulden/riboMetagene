# Toy annotation as in the mapping tests:
#  t_plus : + strand, exons 100-199 and 500-549 (100 nt before the second exon)
#  t_minus: - strand, exons 900-999 and 300-349 (its 5' end is position 999)
site_exons <- GenomicRanges::GRangesList(
  t_plus  = GenomicRanges::GRanges("chr1", IRanges::IRanges(c(100, 500), c(199, 549)), strand = "+"),
  t_minus = GenomicRanges::GRanges("chr1", IRanges::IRanges(c(900, 300), c(999, 349)), strand = "-")
)
site_tx <- data.frame(transcript_id = c("t_plus", "t_minus"),
                      utr5_len = c(20L, 50L), cds_len = c(90L, 60L), utr3_len = c(40L, 40L))
site_annot <- list(exons_tx = site_exons, tx_info = site_tx)

toy_sites <- data.frame(
  site_id = paste0("s", 1:7),
  chr     = c("chr1", "chr1", "chr1", "chr1", "chr1", "chrUn", "chr1"),
  pos     = c(520, 100, 980, 320, 520, 50, 129),
  strand  = c("+", "+", "-", "-", "-", "+", "+"),
  gene    = paste0("g", 1:7),
  stringsAsFactors = FALSE
)

map_sites_quiet <- function(...) {
  out <- NULL
  invisible(utils::capture.output(out <- map_sites_to_transcripts(...)))
  out
}

test_that("sites are converted correctly on both strands, across an intron", {
  res <- map_sites_quiet(toy_sites, site_annot)
  pos <- stats::setNames(res$tx_pos, res$site_id)
  expect_equal(pos[["s1"]], 121)     # 100 nt of exon 1 + position 21 in exon 2
  expect_equal(pos[["s2"]], 1)       # first nucleotide of the transcript
  expect_equal(pos[["s3"]], 20)      # 999 is position 1, so 980 is position 20
  expect_equal(pos[["s4"]], 130)
  expect_equal(pos[["s7"]], 30)
})

test_that("wrong strand and unknown sequences are not mapped, other columns are kept", {
  res <- map_sites_quiet(toy_sites, site_annot)
  expect_false(any(c("s5", "s6") %in% res$site_id))    # s5: wrong strand, s6: chrUn
  expect_equal(res$gene[res$site_id == "s1"], "g1")
})

test_that("the messages say how many sites were mapped", {
  expect_output(map_sites_to_transcripts(toy_sites, site_annot), "Skipping 1 sites")
  expect_output(map_sites_to_transcripts(toy_sites, site_annot), "Mapped 5 of 7 sites")
})

test_that("region, position in the CDS and frame are added", {
  res <- map_sites_quiet(toy_sites, site_annot)
  s7 <- res[res$site_id == "s7", ]                 # tx_pos 30, 5' UTR is 20 nt long
  expect_equal(s7$cds_pos, 10)
  expect_equal(s7$region, "CDS")
  expect_equal(s7$frame, 0)                        # (10 - 1) %% 3
  expect_equal(res$region[res$site_id == "s2"], "5UTR")
  expect_equal(res$region[res$site_id == "s1"], "3UTR")    # 121 > 20 + 90
})

test_that("a site in two selected transcripts gets one row for each", {
  dup_annot <- list(
    exons_tx = c(site_exons, GenomicRanges::GRangesList(t_dup = site_exons[["t_plus"]])),
    tx_info  = rbind(site_tx, data.frame(transcript_id = "t_dup", utr5_len = 20L,
                                         cds_len = 90L, utr3_len = 40L))
  )
  res <- map_sites_quiet(toy_sites, dup_annot)
  expect_equal(sum(res$site_id == "s2"), 2)
  expect_output(map_sites_to_transcripts(toy_sites, dup_annot), "more than one selected transcript")
})

test_that("a GRanges can be used as input", {
  gr <- GenomicRanges::GRanges(c("chr1", "chr1"), IRanges::IRanges(c(520, 100), width = 1),
                               strand = c("+", "+"), site_id = c("a", "b"))
  res <- map_sites_quiet(gr, site_annot)
  expect_equal(sort(res$tx_pos), c(1, 121))
})

test_that("no known chromosome gives an error", {
  bad <- toy_sites
  bad$chr <- "chrX"
  expect_error(map_sites_quiet(bad, site_annot), "None of the chromosome names")
})

test_that("wrong column names give an error that says which names are expected", {
  renamed <- data.frame(site_id = "a", seqname = "chr1", position = 520, strand = "+",
                        stringsAsFactors = FALSE)
  expect_error(map_sites_quiet(renamed, site_annot), "needs the columns chr")
  expect_error(map_sites_quiet(renamed, site_annot), "Missing: chr, pos")
  expect_error(map_sites_quiet(renamed, site_annot), "Found: site_id, seqname, position, strand")
})

test_that("the annotation has to be the whole list", {
  expect_error(map_sites_quiet(toy_sites, site_exons), "prepare_annotation")
})
