library(IsoformSwitchAnalyzeR)
suppressPackageStartupMessages(library(magrittr))

parse_kv_args <- function(args) {
  out <- list()
  i <- 1
  while (i <= length(args)) {
    a <- args[[i]]
    if (startsWith(a, "--")) {
      a <- substring(a, 3)
    }
    if (grepl("=", a, fixed = TRUE)) {
      kv <- strsplit(a, "=", fixed = TRUE)[[1]]
      out[[kv[[1]]]] <- kv[[2]]
      i <- i + 1
      next
    }
    if (i < length(args) && !startsWith(args[[i + 1]], "-")) {
      out[[a]] <- args[[i + 1]]
      i <- i + 2
      next
    }
    out[[a]] <- "TRUE"
    i <- i + 1
  }
  out
}

args <- commandArgs(trailingOnly = TRUE)
argmap <- parse_kv_args(args)
get_arg <- function(key, default = NULL) {
  if (!is.null(argmap[[key]])) argmap[[key]] else default
}

data_dir <- get_arg("data_dir", Sys.getenv("ISOFLOW_DATA_DIR", Sys.getenv("STTABS_DATA_DIR", "testdata")))
quant_dir <- get_arg("quant_dir", file.path(data_dir, "quant"))
intermediate_dir <- get_arg("intermediate_dir", file.path(data_dir, "intermediate"))
results_dir <- get_arg("results_dir", file.path(data_dir, "results"))

read_length <- as.integer(get_arg("readLength", get_arg("readlen", "150")))
gtf_path <- get_arg("gtf", file.path(intermediate_dir, "merged_compared.annotated.gtf"))
fasta_path <- get_arg("fasta", file.path(intermediate_dir, "transcripts.fasta"))

parent_20 <- get_arg("parent_20", file.path(quant_dir, "pct_20"))
parent_2 <- get_arg("parent_2", file.path(quant_dir, "pct_2"))
out_20 <- get_arg("out_20", file.path(results_dir, "pct_20_result"))
out_2 <- get_arg("out_2", file.path(results_dir, "pct_2_result"))

design_path <- get_arg("design", "")
if (nzchar(design_path)) {
  pdata <- as.data.frame(data.table::fread(design_path))
  if (!all(c("sampleID", "condition") %in% colnames(pdata))) {
    stop("design must contain columns: sampleID, condition")
  }
} else {
  pdata <- data.frame(
    sampleID = paste0("SRR83975", c(59:74), "_mouse"),
    condition = c(rep("20pct_control", 4),
                  rep("20pct_mct4ko", 4),
                  rep("2pct_control", 4),
                  rep("2pct_mct4ko", 4))
  )
}

genome_pkg <- get_arg("genome_pkg", "BSgenome.Mmusculus.UCSC.mm39")
genome_obj <- get_arg("genome_obj", genome_pkg)
if (!requireNamespace(genome_pkg, quietly = TRUE)) {
  stop("BSgenome package not installed: ", genome_pkg)
}
genome_object <- getExportedValue(genome_pkg, genome_obj)

stringr_quant20 <- IsoformSwitchAnalyzeR::importIsoformExpression(
  parentDir = parent_20,
  readLength = read_length,
  showProgress = T
) %>%
  {
    temp <- .
    myDesign <- data.frame(
      sampleID = colnames(temp$abundance)[-1]
    ) %>%
      dplyr::left_join(.,
                       pdata,
                       by = "sampleID")
    aSwitchList <- importRdata(
      isoformCountMatrix = temp$counts,
      isoformRepExpression = temp$abundance,
      designMatrix = myDesign,
      isoformExonAnnoation = gtf_path,
      isoformNtFasta = fasta_path,
      fixStringTieAnnotationProblem = TRUE,
      showProgress = T,
      addAnnotatedORFs = T,
      quiet = F
    )
    aSwitchList
  } %>%
  IsoformSwitchAnalyzeR::analyzeORF(
    genomeObject = genome_object
  ) %>%
  IsoformSwitchAnalyzeR::preFilter() %>%
  IsoformSwitchAnalyzeR::isoformSwitchAnalysisPart1(
      switchAnalyzeRlist = .,
      genomeObject = genome_object,
      pathToGTF = gtf_path,
      pathToOutput = out_20,
      outputSequences = T, # change to TRUE whan analyzing your own data
      prepareForWebServers = T # change to TRUE if you will use webservers for external sequence analysis
    )


stringr_quant2 <- IsoformSwitchAnalyzeR::importIsoformExpression(
    parentDir = parent_2,
    readLength = read_length,
    showProgress = T
  ) %>%
    {
      temp <- .
      myDesign <- data.frame(
        sampleID = colnames(temp$abundance)[-1]
      ) %>%
        dplyr::left_join(., pdata, by = "sampleID")
      aSwitchList <- importRdata(
        isoformCountMatrix = temp$counts,
        isoformRepExpression = temp$abundance,
        designMatrix = myDesign,
        isoformExonAnnoation = gtf_path,
        isoformNtFasta = fasta_path,
        fixStringTieAnnotationProblem = TRUE,
        showProgress = T,
        addAnnotatedORFs = T,
        quiet = F
      )
      aSwitchList
    } %>%
    IsoformSwitchAnalyzeR::analyzeORF(
      genomeObject = genome_object
    ) %>%
    IsoformSwitchAnalyzeR::preFilter() %>%
    IsoformSwitchAnalyzeR::isoformSwitchAnalysisPart1(
      switchAnalyzeRlist = .,
      genomeObject = genome_object,
      pathToGTF = gtf_path,
      pathToOutput = out_2,
      outputSequences = T, # change to TRUE whan analyzing your own data
      prepareForWebServers = T # change to TRUE if you will use webservers for external sequence analysis
    )
save.image(file = file.path(results_dir, "isoform_analysis.part1.RData"))
stringr_quant2 <- stringr_quant2 %>%
  IsoformSwitchAnalyzeR::analyzeDeepTMHMM(
    switchAnalyzeRlist = .,
    pathToDeepTMHMMresultFile = file.path(out_2, "biolib_results/TMRs.gff3")
  ) %>%
  IsoformSwitchAnalyzeR::isoformSwitchAnalysisPart2(
    switchAnalyzeRlist = .,
    n = 50, # if plotting was enabled, it would only output the top 10 switches
    removeNoncodinORFs = TRUE,
    pathToCPC2resultFile = file.path(out_2, "result_cpc2.txt"),
    pathToPFAMresultFile = file.path(out_2, "pfam_result.txt"),
    pathToIUPred2AresultFile = file.path(out_2, "iupred2a.result"),
    pathToSignalPresultFile = file.path(out_2, "output_protein_type.txt"),
    outputPlots = F, # keeps the function from outputting the plots from this example
    pathToOutput = out_2
  )

stringr_quant20 <- stringr_quant20 %>%
  IsoformSwitchAnalyzeR::analyzeDeepTMHMM(
    switchAnalyzeRlist = .,
    pathToDeepTMHMMresultFile = file.path(out_20, "biolib_results/TMRs.gff3")
  ) %>%
  IsoformSwitchAnalyzeR::isoformSwitchAnalysisPart2(
    switchAnalyzeRlist = .,
    n = 50, # if plotting was enabled, it would only output the top 10 switches
    removeNoncodinORFs = TRUE,
    pathToCPC2resultFile = file.path(out_20, "result_cpc2.txt"),
    pathToPFAMresultFile = file.path(out_20, "pfam_result.txt"),
    pathToIUPred2AresultFile = file.path(out_20, "iupred2a.result"),
    pathToSignalPresultFile = file.path(out_20, "output_protein_type.txt"),
    outputPlots = F, # keeps the function from outputting the plots from this example
    pathToOutput = out_20
  )

save.image(file = file.path(results_dir, "isoform_analysis.part2.RData"))

IsoformSwitchAnalyzeR::extractSwitchSummary(
  stringr_quant20,
  filterForConsequences = TRUE
)

IsoformSwitchAnalyzeR::extractSwitchSummary(
  stringr_quant2,
  filterForConsequences = TRUE
)

ref_gtf <- data.table::fread(gtf_path) %>%
  dplyr::mutate(
    gene_id = stringr::str_match(V9, 'gene_id \"(.*?)\"')[, 2],
    gene_name = stringr::str_match(V9, 'gene_name \"(.*?)\"')[, 2]
  ) %>%
  dplyr::select(all_of(c("gene_id", "gene_name"))) %>%
  dplyr::filter(!is.na(gene_name)) %>%
  dplyr::count(gene_id, gene_name, sort = TRUE) %>%
  dplyr::group_by(gene_id) %>%
  dplyr::slice_max(n, n = 1, with_ties = FALSE) %>%
  dplyr::ungroup() %>%
  dplyr::select(gene_id, gene_name)

isform_quant2 <- IsoformSwitchAnalyzeR::extractTopSwitches(
    stringr_quant2,
    filterForConsequences = TRUE,
    n = 50,
    inEachComparison = TRUE
  ) %>%
  dplyr::select(-gene_name) %>%
  dplyr::left_join(.,ref_gtf,by = "gene_id")

isform_quant20 <- IsoformSwitchAnalyzeR::extractTopSwitches(
    stringr_quant20,
    filterForConsequences = TRUE,
    n = 30,
    inEachComparison = TRUE
  ) %>%
    dplyr::select(-gene_name) %>%
    dplyr::left_join(.,ref_gtf,by = "gene_id")

# plosts
library(ggplot2)
quant20_vecano <- ggplot(
  data = stringr_quant20$isoformFeatures,
  aes(x = dIF, y = -log10(isoform_switch_q_value))
) +
  geom_point(
    aes(color = abs(dIF) > 0.1 & isoform_switch_q_value < 0.05), # default cutoff
    size = 1
  ) +
  geom_hline(yintercept = -log10(0.05), linetype = 'dashed') + # default cutoff
  geom_vline(xintercept = c(-0.1, 0.1), linetype = 'dashed') + # default cutoff
  facet_wrap(~condition_2) +
  #facet_grid(condition_1 ~ condition_2) + # alternative to facet_wrap if you have overlapping conditions
  scale_color_manual('Signficant\nIsoform Switch', values = c('black', 'red')) +
  labs(x = 'dIF', y = '-Log10 ( Isoform Switch Q Value )') +
  theme_bw()

quant2_vecano <- ggplot(
  data = stringr_quant2$isoformFeatures,
  aes(x = dIF, y = -log10(isoform_switch_q_value))
) +
  geom_point(
    aes(color = abs(dIF) > 0.1 & isoform_switch_q_value < 0.05), # default cutoff
    size = 1
  ) +
  geom_hline(yintercept = -log10(0.05), linetype = 'dashed') + # default cutoff
  geom_vline(xintercept = c(-0.1, 0.1), linetype = 'dashed') + # default cutoff
  facet_wrap(~condition_2) +
  #facet_grid(condition_1 ~ condition_2) + # alternative to facet_wrap if you have overlapping conditions
  scale_color_manual('Signficant\nIsoform Switch', values = c('black', 'red')) +
  labs(x = 'dIF', y = '-Log10 ( Isoform Switch Q Value )') +
  theme_bw()
