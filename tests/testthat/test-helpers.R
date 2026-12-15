# -- minimap2_align.R

test_that("check_status_code passes on 0 and errors on a non-zero status", {
  expect_no_error(FLAMES:::check_status_code(0, "some command"))
  expect_error(
    suppressWarnings(FLAMES:::check_status_code(1, "some command", "MyProc")),
    "status code 1"
  )
})

read_junction_bed <- function(bed) {
  utils::read.table(bed, sep = "\t", comment.char = "#",
    col.names = c("chr", "start", "end", "name", "score", "strand"),
    colClasses = c("character", "integer", "integer", "character", "integer", "character"))
}

test_that("gff2bed writes one BED6 line per unique intron from a GTF", {
  out <- file.path(withr::local_tempdir(), "out.bed")
  gff <- system.file("extdata", "rps24.gtf.gz", package = "FLAMES")
  expect_equal(FLAMES:::gff2bed(gff, out), 12)
  expect_true(FLAMES:::is_flames_junction_bed(out))
  bed <- read_junction_bed(out)
  expect_equal(nrow(bed), 12)
  expect_equal(nrow(unique(bed)), 12)
  expect_true(all(bed$strand == "+"))
  # same introns as `paftools.js gff2bed -j` (minimap2 2.31) on this GTF
  expect_setequal(
    paste(bed$start, bed$end),
    c("59 1050", "325 1050", "491 1050", "762 1050", "1116 1207", "1417 2683",
      "2794 2917", "2794 3352", "2794 4730", "2794 5075", "3370 4730", "4750 5075")
  )
})

test_that("gff2bed handles NCBI-style GFF3 (Parent only, multi-parent, repeated IDs, no strand)", {
  dir <- withr::local_tempdir()
  gff <- file.path(dir, "anno.gff3")
  writeLines(c(
    "##gff-version 3",
    # tx1 (+): three exons; the last one is shared with tx2 via two parents
    "chr1\tt\texon\t101\t200\t.\t+\t.\tParent=tx1",
    "chr1\tt\texon\t301\t400\t.\t+\t.\tParent=tx1",
    "chr1\tt\texon\t501\t600\t.\t+\t.\tParent=tx1,tx2",
    "chr1\tt\texon\t451\t460\t.\t+\t.\tParent=tx2",
    # the same transcript ID on two contigs (e.g. PAR copies) must not be merged
    "chr1\tt\texon\t1001\t1100\t.\t-\t.\tParent=tx3",
    "chr1\tt\texon\t1201\t1300\t.\t-\t.\tParent=tx3",
    "chrY\tt\texon\t51\t60\t.\t-\t.\tParent=tx3",
    "chrY\tt\texon\t81\t90\t.\t-\t.\tParent=tx3",
    # skipped: no strand, and no parent
    "chr1\tt\texon\t2001\t2100\t.\t.\t.\tParent=tx4",
    "chr1\tt\texon\t2201\t2300\t.\t.\t.\tParent=tx4",
    "chr1\tt\texon\t3001\t3100\t.\t+\t.\tID=orphan",
    # non-exon features are ignored
    "chr1\tt\tgene\t101\t600\t.\t+\t.\tID=g1"
  ), gff)
  out <- file.path(dir, "out.bed")
  expect_warning(n <- FLAMES:::gff2bed(gff, out), "3 exon\\(s\\)")
  expect_equal(n, 5)
  bed <- read_junction_bed(out)
  expect_setequal(
    paste(bed$chr, bed$start, bed$end, bed$strand),
    c("chr1 200 300 +", "chr1 400 500 +", "chr1 460 500 +",
      "chr1 1100 1200 -", "chrY 60 80 -")
  )
})

test_that("is_flames_junction_bed rejects BED files from older FLAMES versions", {
  old <- file.path(withr::local_tempdir(), "reference.bed")
  writeLines("chr14\t0\t5170\t.\t0\t+", old)
  expect_false(FLAMES:::is_flames_junction_bed(old))
  expect_false(FLAMES:::is_flames_junction_bed(file.path(dirname(old), "missing.bed")))
})

test_that("plot_flagstat returns a ggplot", {
  fs <- data.frame(total = 10, mapped = 8, primary = 8, secondary = 0)
  expect_s3_class(FLAMES:::plot_flagstat(fs), "ggplot")
})

test_that("get_flagstat parses flag summary via Rsamtools when samtools is absent", {
  bam <- local_bam()
  df <- FLAMES:::get_flagstat(bam, NA)
  expect_true(is.data.frame(df))
  expect_true(all(c("total", "mapped", "primary", "secondary") %in% names(df)))
  expect_equal(df[["total"]], 4)   # local_bam() writes 4 reads
  expect_equal(df[["mapped"]], 4)  # all mapped (flag 0)
})

# -- quantification.R

test_that("run_oarfish returns the output stem on success and stops on failure", {
  bam <- local_bam()
  dir <- withr::local_tempdir()
  # `echo` exits 0: success; `false` exits 1: stop
  out <- FLAMES:::run_oarfish(bam, dir, oarfish_bin = "echo",
                              single_cell = TRUE, additional_args = character(0))
  expect_equal(out, file.path(dir, "oarfish"))
  expect_error(
    FLAMES:::run_oarfish(bam, dir, oarfish_bin = "false", additional_args = character(0)),
    "error running oarfish"
  )
})

test_that("quantify_gene validates BAM inputs before any python call", {
  gtf <- system.file("extdata", "rps24.gtf.gz", package = "FLAMES")
  dir <- withr::local_tempdir()
  expect_error(
    FLAMES:::quantify_gene(gtf, dir, in_bam = file.path(dir, "nope.bam")),
    "missing"
  )
  bam1 <- local_bam(); bam2 <- local_bam()
  expect_error(
    FLAMES:::quantify_gene(gtf, dir, pipeline = "sc_single_sample", in_bam = c(bam1, bam2)),
    "Incorrect number"
  )
})

test_that("quantify_transcript_flames stops when no realignment bam is present", {
  gtf <- system.file("extdata", "rps24.gtf.gz", package = "FLAMES")
  dir <- withr::local_tempdir() # no *realign2transcript.bam
  expect_error(
    FLAMES:::quantify_transcript_flames(gtf, dir, config = list(), pipeline = "sc_single_sample"),
    "Incorrect number of realignment"
  )
})

# -- find_isoform.R

test_that("find_isoform_flames stops when the bam index is missing", {
  expect_error(
    FLAMES:::find_isoform_flames("ann.gtf", "genome.fa", "/nonexistent/x.bam", "outdir", list()),
    "Cannot find corresponding"
  )
})
