package main

import (
	"bufio"
	"encoding/csv"
	"errors"
	"flag"
	"fmt"
	"io"
	"os"
	"os/exec"
	"path/filepath"
	"sort"
	"strings"
)

func main() {
	if len(os.Args) < 2 {
		usage()
		os.Exit(2)
	}

	switch os.Args[1] {
	case "help", "-h", "--help":
		usage()
	case "run":
		runPipeline(os.Args[2:])
	case "inspect":
		runInspect(os.Args[2:])
	case "merge":
		runMerge(os.Args[2:])
	case "compare":
		runCompare(os.Args[2:])
	case "fasta":
		runFasta(os.Args[2:])
	case "quant":
		runQuant(os.Args[2:])
	case "init":
		runInit(os.Args[2:])
	case "make-r":
		runMakeR(os.Args[2:])
	case "run-r":
		runRunR(os.Args[2:])
	default:
		fmt.Fprintf(os.Stderr, "unknown subcommand: %q\n\n", os.Args[1])
		usage()
		os.Exit(2)
	}
}

func usage() {
	fmt.Println(`isoflow: wrap and validate StringTie → IsoformSwitchAnalyzeR inputs

Usage:
  isoflow <command> [flags]

Commands:
  run       End-to-end pipeline from BAMs to IsoformSwitchAnalyzeR inputs
  inspect   Validate GTF/ctab consistency for IsoformSwitchAnalyzeR
  merge     Run stringtie --merge on a mergelist
  compare   Run gffcompare to annotate a merged GTF
  fasta     Run gffread to extract transcript FASTA from a GTF
  quant     Run stringtie -e -B quantification for multiple BAMs
  init      Create a design TSV skeleton from parentDirs
  make-r    Generate an IsoformSwitchAnalyzeR Rscript template
  run-r     Run an Rscript (typically the generated template)

Examples (this repo layout):
  isoflow inspect --merged testdata/intermediate/CopyOfmerged_clean.gtf --compared testdata/intermediate/merged_compared.annotated.gtf --parents testdata/quant/pct_20,testdata/quant/pct_2
  isoflow init --parents testdata/quant/pct_20,testdata/quant/pct_2 --out design.tsv
  isoflow make-r --design design.tsv --gtf testdata/intermediate/merged_compared.annotated.gtf --fasta testdata/intermediate/transcripts.fasta --set testdata/quant/pct_20:testdata/results/pct_20_result --set testdata/quant/pct_2:testdata/results/pct_2_result --out isoform_analysis.generated.R

End-to-end example (from BAMs):
  isoflow run --samples samples.tsv --outdir out --ref-gtf gencode.gtf --genome mm39.fa --readlen 150 --threads 20

Note:
  External tools must be installed for merge/compare/fasta/quant: stringtie, gffcompare, gffread, Rscript.`)
}

// -------------------------
// Common helpers
// -------------------------

func must(err error) {
	if err != nil {
		fmt.Fprintln(os.Stderr, "error:", err)
		os.Exit(1)
	}
}

func runCmd(dryRun bool, name string, args ...string) error {
	if dryRun {
		fmt.Println(shellQuote(name, args...))
		return nil
	}
	cmd := exec.Command(name, args...)
	cmd.Stdout = os.Stdout
	cmd.Stderr = os.Stderr
	cmd.Stdin = os.Stdin
	return cmd.Run()
}

func shellQuote(name string, args ...string) string {
	var b strings.Builder
	b.WriteString(quoteArg(name))
	for _, a := range args {
		b.WriteByte(' ')
		b.WriteString(quoteArg(a))
	}
	return b.String()
}

func quoteArg(s string) string {
	if s == "" {
		return "''"
	}
	if strings.IndexFunc(s, func(r rune) bool {
		return r == ' ' || r == '\t' || r == '\n' || r == '\'' || r == '"' || r == '$' || r == '&' || r == ';' || r == '(' || r == ')' || r == '|' || r == '<' || r == '>'
	}) == -1 {
		return s
	}
	return "'" + strings.ReplaceAll(s, "'", `'"'"'`) + "'"
}

func splitCommaList(s string) []string {
	var out []string
	for _, part := range strings.Split(s, ",") {
		part = strings.TrimSpace(part)
		if part != "" {
			out = append(out, part)
		}
	}
	return out
}

func fileExists(path string) bool {
	_, err := os.Stat(path)
	return err == nil
}

func ensureDir(path string) error {
	return os.MkdirAll(path, 0o775)
}

// readTranscriptIDs returns transcript_ids for feature == "transcript".
func readTranscriptIDs(gtfPath string) (map[string]struct{}, int, error) {
	f, err := os.Open(gtfPath)
	if err != nil {
		return nil, 0, err
	}
	defer f.Close()

	ids := make(map[string]struct{}, 1024)
	sc := bufio.NewScanner(f)
	buf := make([]byte, 0, 1024*1024)
	sc.Buffer(buf, 10*1024*1024)

	nTx := 0
	for sc.Scan() {
		line := sc.Text()
		if line == "" || line[0] == '#' {
			continue
		}
		parts := strings.SplitN(line, "\t", 9)
		if len(parts) < 9 {
			continue
		}
		if parts[2] != "transcript" {
			continue
		}
		nTx++
		if tid, ok := extractAttr(parts[8], `transcript_id "`); ok {
			ids[tid] = struct{}{}
		}
	}
	if err := sc.Err(); err != nil {
		return nil, 0, err
	}
	return ids, nTx, nil
}

func extractAttr(attrs string, key string) (string, bool) {
	// key must include the opening quote, e.g. `transcript_id "`
	i := strings.Index(attrs, key)
	if i < 0 {
		return "", false
	}
	start := i + len(key)
	end := strings.IndexByte(attrs[start:], '"')
	if end < 0 {
		return "", false
	}
	return attrs[start : start+end], true
}

// sampleCTabHasKnownTranscripts checks up to maxRows ctab lines against known transcript IDs.
func sampleCTabHasKnownTranscripts(ctabPath string, known map[string]struct{}, maxRows int) (checked int, missing []string, err error) {
	f, err := os.Open(ctabPath)
	if err != nil {
		return 0, nil, err
	}
	defer f.Close()

	r := csv.NewReader(f)
	r.Comma = '\t'
	r.FieldsPerRecord = -1

	header, err := r.Read()
	if err != nil {
		return 0, nil, err
	}
	tNameIdx := -1
	for i, h := range header {
		if h == "t_name" {
			tNameIdx = i
			break
		}
	}
	if tNameIdx < 0 {
		return 0, nil, fmt.Errorf("%s: missing t_name column", ctabPath)
	}

	for {
		if maxRows > 0 && checked >= maxRows {
			break
		}
		rec, err := r.Read()
		if errors.Is(err, io.EOF) {
			break
		}
		if err != nil {
			return checked, missing, err
		}
		if tNameIdx >= len(rec) {
			continue
		}
		checked++
		tid := rec[tNameIdx]
		if tid == "" {
			continue
		}
		if _, ok := known[tid]; !ok {
			missing = append(missing, tid)
			if len(missing) >= 10 {
				break
			}
		}
	}
	return checked, missing, nil
}

func listSampleDirs(parentDir string) ([]string, error) {
	entries, err := os.ReadDir(parentDir)
	if err != nil {
		return nil, err
	}
	var out []string
	for _, e := range entries {
		if !e.IsDir() {
			continue
		}
		name := e.Name()
		if strings.HasPrefix(name, ".") {
			continue
		}
		out = append(out, filepath.Join(parentDir, name))
	}
	sort.Strings(out)
	return out, nil
}

func readFirstLines(path string, n int) ([]string, error) {
	f, err := os.Open(path)
	if err != nil {
		return nil, err
	}
	defer f.Close()
	sc := bufio.NewScanner(f)
	lines := make([]string, 0, n)
	for sc.Scan() {
		lines = append(lines, sc.Text())
		if len(lines) >= n {
			break
		}
	}
	return lines, sc.Err()
}

// -------------------------
// inspect
// -------------------------

func runInspect(args []string) {
	fs := flag.NewFlagSet("inspect", flag.ExitOnError)
	merged := fs.String("merged", "testdata/intermediate/CopyOfmerged_clean.gtf", "Merged GTF (from stringtie --merge)")
	compared := fs.String("compared", "testdata/intermediate/merged_compared.annotated.gtf", "Compared/annotated GTF (e.g. gffcompare *.annotated.gtf)")
	parents := fs.String("parents", "testdata/quant/pct_20,testdata/quant/pct_2", "Comma-separated parentDirs containing per-sample StringTie Ballgown outputs")
	ctabMax := fs.Int("ctab_max", 5000, "Max t_data.ctab rows to validate per sample (0 = all)")
	fs.Parse(args)

	if !fileExists(*merged) {
		must(fmt.Errorf("--merged not found: %s", *merged))
	}
	if !fileExists(*compared) {
		must(fmt.Errorf("--compared not found: %s", *compared))
	}

	fmt.Printf("reading transcript_id sets...\n")
	mergedIDs, mergedTx, err := readTranscriptIDs(*merged)
	must(err)
	compIDs, compTx, err := readTranscriptIDs(*compared)
	must(err)

	fmt.Printf("merged transcripts:   %d (%s)\n", mergedTx, *merged)
	fmt.Printf("compared transcripts: %d (%s)\n", compTx, *compared)

	onlyMerged, onlyComp := diffKeys(mergedIDs, compIDs)
	if len(onlyMerged) == 0 && len(onlyComp) == 0 {
		fmt.Println("OK: transcript_id sets match (merged == compared)")
	} else {
		fmt.Printf("WARN: transcript_id mismatch: merged-only=%d compared-only=%d\n", len(onlyMerged), len(onlyComp))
		printSome("merged-only", onlyMerged, 10)
		printSome("compared-only", onlyComp, 10)
	}

	parentList := splitCommaList(*parents)
	for _, parent := range parentList {
		fmt.Printf("\nparentDir: %s\n", parent)
		sampleDirs, err := listSampleDirs(parent)
		if err != nil {
			fmt.Printf("  ERROR: %v\n", err)
			continue
		}
		if len(sampleDirs) == 0 {
			fmt.Println("  WARN: no sample directories found")
			continue
		}
		fmt.Printf("  samples: %d\n", len(sampleDirs))

		for _, sd := range sampleDirs {
			sampleID := filepath.Base(sd)
			ctab := filepath.Join(sd, "t_data.ctab")
			gtf := filepath.Join(sd, sampleID+"_st.gtf")

			if !fileExists(ctab) {
				fmt.Printf("  FAIL %s: missing %s\n", sampleID, ctab)
				continue
			}

			checked, missing, err := sampleCTabHasKnownTranscripts(ctab, compIDs, *ctabMax)
			if err != nil {
				fmt.Printf("  FAIL %s: %v\n", sampleID, err)
				continue
			}
			if len(missing) > 0 {
				fmt.Printf("  WARN %s: %d/%d transcripts not in compared GTF (examples: %s)\n", sampleID, len(missing), checked, strings.Join(missing, ", "))
			}

			if fileExists(gtf) {
				lines, err := readFirstLines(gtf, 2)
				if err != nil {
					fmt.Printf("  WARN %s: could not read %s: %v\n", sampleID, gtf, err)
					continue
				}
				if len(lines) >= 1 && strings.HasPrefix(lines[0], "#") {
					if !strings.Contains(lines[0], " -e ") || !strings.Contains(lines[0], " -B ") || !strings.Contains(lines[0], " -G ") {
						fmt.Printf("  WARN %s: %s header does not look like -e -B -G quant run\n", sampleID, gtf)
					}
				}
			} else {
				fmt.Printf("  WARN %s: missing %s (expected per-sample StringTie GTF)\n", sampleID, gtf)
			}
		}
	}
}

func diffKeys(a, b map[string]struct{}) (onlyA, onlyB []string) {
	for k := range a {
		if _, ok := b[k]; !ok {
			onlyA = append(onlyA, k)
		}
	}
	for k := range b {
		if _, ok := a[k]; !ok {
			onlyB = append(onlyB, k)
		}
	}
	sort.Strings(onlyA)
	sort.Strings(onlyB)
	return onlyA, onlyB
}

func printSome(label string, vals []string, max int) {
	if len(vals) == 0 {
		return
	}
	if len(vals) > max {
		vals = vals[:max]
	}
	fmt.Printf("  %s: %s\n", label, strings.Join(vals, ", "))
}

// -------------------------
// merge / compare / fasta
// -------------------------

func runMerge(args []string) {
	fs := flag.NewFlagSet("merge", flag.ExitOnError)
	mergelist := fs.String("mergelist", "", "Path to mergelist.txt (one assembled GTF per line)")
	ref := fs.String("ref", "", "Reference annotation GTF for -G (optional)")
	out := fs.String("out", "merged_clean.gtf", "Output merged GTF")
	threads := fs.Int("threads", 8, "Threads for StringTie")
	dryRun := fs.Bool("dry-run", false, "Print command without executing")
	fs.Parse(args)

	if *mergelist == "" {
		must(fmt.Errorf("--mergelist is required"))
	}
	if !fileExists(*mergelist) {
		must(fmt.Errorf("--mergelist not found: %s", *mergelist))
	}

	cmdArgs := []string{"--merge", "-p", fmt.Sprint(*threads), "-o", *out}
	if *ref != "" {
		cmdArgs = append(cmdArgs, "-G", *ref)
	}
	cmdArgs = append(cmdArgs, *mergelist)
	must(runCmd(*dryRun, "stringtie", cmdArgs...))
}

func runCompare(args []string) {
	fs := flag.NewFlagSet("compare", flag.ExitOnError)
	ref := fs.String("ref", "", "Reference annotation GTF for -r (required)")
	in := fs.String("in", "", "Merged GTF to compare (required)")
	prefix := fs.String("prefix", "merged_compared", "gffcompare output prefix")
	dryRun := fs.Bool("dry-run", false, "Print command without executing")
	fs.Parse(args)

	if *ref == "" || *in == "" {
		must(fmt.Errorf("--ref and --in are required"))
	}
	must(runCmd(*dryRun, "gffcompare", "-r", *ref, "-o", *prefix, *in))
}

func runFasta(args []string) {
	fs := flag.NewFlagSet("fasta", flag.ExitOnError)
	gtf := fs.String("gtf", "", "GTF to extract from (required)")
	genome := fs.String("genome", "", "Genome FASTA for -g (required)")
	out := fs.String("out", "transcripts.fasta", "Output transcript FASTA")
	dryRun := fs.Bool("dry-run", false, "Print command without executing")
	fs.Parse(args)

	if *gtf == "" || *genome == "" {
		must(fmt.Errorf("--gtf and --genome are required"))
	}
	must(runCmd(*dryRun, "gffread", "-w", *out, "-g", *genome, *gtf))
}

// -------------------------
// quant
// -------------------------

func runQuant(args []string) {
	fs := flag.NewFlagSet("quant", flag.ExitOnError)
	bams := fs.String("bams", "", "TSV with sampleID<TAB>bamPath (required)")
	merged := fs.String("merged", "", "Merged GTF for -G (required)")
	outDir := fs.String("outdir", "", "Parent output directory (required)")
	threads := fs.Int("threads", 8, "Threads for StringTie")
	dryRun := fs.Bool("dry-run", false, "Print commands without executing")
	fs.Parse(args)

	if *bams == "" || *merged == "" || *outDir == "" {
		must(fmt.Errorf("--bams, --merged, and --outdir are required"))
	}
	if !fileExists(*bams) {
		must(fmt.Errorf("--bams not found: %s", *bams))
	}
	if !fileExists(*merged) {
		must(fmt.Errorf("--merged not found: %s", *merged))
	}

	samples, err := readSampleBams(*bams)
	must(err)
	if len(samples) == 0 {
		must(fmt.Errorf("no samples found in %s", *bams))
	}

	for _, s := range samples {
		sampleDir := filepath.Join(*outDir, s.SampleID)
		outGTF := filepath.Join(sampleDir, s.SampleID+"_st.gtf")
		must(os.MkdirAll(sampleDir, 0o775))

		// Ballgown outputs will appear under sampleDir when -B is provided.
		cmdArgs := []string{
			s.BamPath,
			"-p", fmt.Sprint(*threads),
			"-e", "-B",
			"-G", *merged,
			"-o", outGTF,
		}
		must(runCmd(*dryRun, "stringtie", cmdArgs...))
	}
}

type sampleBam struct {
	SampleID string
	BamPath  string
}

func readSampleBams(path string) ([]sampleBam, error) {
	f, err := os.Open(path)
	if err != nil {
		return nil, err
	}
	defer f.Close()
	sc := bufio.NewScanner(f)
	var out []sampleBam
	ln := 0
	for sc.Scan() {
		ln++
		line := strings.TrimSpace(sc.Text())
		if line == "" || strings.HasPrefix(line, "#") {
			continue
		}
		parts := strings.Split(line, "\t")
		if len(parts) < 2 {
			return nil, fmt.Errorf("%s:%d: expected sampleID<TAB>bamPath", path, ln)
		}
		out = append(out, sampleBam{SampleID: strings.TrimSpace(parts[0]), BamPath: strings.TrimSpace(parts[1])})
	}
	return out, sc.Err()
}

// -------------------------
// init + make-r + run-r
// -------------------------

func runInit(args []string) {
	fs := flag.NewFlagSet("init", flag.ExitOnError)
	parents := fs.String("parents", "testdata/quant/pct_20,testdata/quant/pct_2", "Comma-separated parentDirs containing per-sample outputs")
	out := fs.String("out", "design.tsv", "Output design TSV (sampleID<TAB>condition)")
	fs.Parse(args)

	parentList := splitCommaList(*parents)
	if len(parentList) == 0 {
		must(fmt.Errorf("--parents cannot be empty"))
	}

	sampleSet := make(map[string]struct{})
	for _, parent := range parentList {
		sampleDirs, err := listSampleDirs(parent)
		if err != nil {
			returnErr(err)
		}
		for _, sd := range sampleDirs {
			sampleSet[filepath.Base(sd)] = struct{}{}
		}
	}
	var samples []string
	for s := range sampleSet {
		samples = append(samples, s)
	}
	sort.Strings(samples)

	f, err := os.Create(*out)
	must(err)
	defer f.Close()
	w := bufio.NewWriter(f)
	defer w.Flush()

	fmt.Fprintln(w, "sampleID\tcondition")
	for _, s := range samples {
		fmt.Fprintf(w, "%s\t\n", s)
	}
	fmt.Printf("wrote %s (%d samples)\n", *out, len(samples))
}

func runMakeR(args []string) {
	fs := flag.NewFlagSet("make-r", flag.ExitOnError)
	design := fs.String("design", "design.tsv", "Design TSV with sampleID and condition columns")
	gtf := fs.String("gtf", "testdata/intermediate/merged_compared.annotated.gtf", "Isoform exon annotation GTF")
	fasta := fs.String("fasta", "testdata/intermediate/transcripts.fasta", "Transcript nucleotide FASTA")
	readLen := fs.Int("readlen", 150, "Read length used for quantification")
	genomePkg := fs.String("genome", "BSgenome.Mmusculus.UCSC.mm39", "BSgenome package name (used by analyzeORF)")
	sets := multiFlag{}
	fs.Var(&sets, "set", "Analysis set as parentDir:outDir (repeatable), e.g. --set pct_20:pct_20_result")
	out := fs.String("out", "isoform_analysis.generated.R", "Output R script path")
	fs.Parse(args)

	if len(sets) == 0 {
		sets = append(sets, "testdata/quant/pct_20:testdata/results/pct_20_result", "testdata/quant/pct_2:testdata/results/pct_2_result")
	}

	var parsed []analysisSet
	for _, s := range sets {
		p := strings.SplitN(s, ":", 2)
		if len(p) != 2 || strings.TrimSpace(p[0]) == "" || strings.TrimSpace(p[1]) == "" {
			must(fmt.Errorf("invalid --set %q, expected parentDir:outDir", s))
		}
		parsed = append(parsed, analysisSet{Parent: p[0], Out: p[1]})
	}

	content := renderRTemplate(*design, *gtf, *fasta, *readLen, *genomePkg, parsed)
	must(os.WriteFile(*out, []byte(content), 0o664))
	fmt.Printf("wrote %s\n", *out)
}

type multiFlag []string

func (m *multiFlag) String() string { return strings.Join(*m, ",") }
func (m *multiFlag) Set(v string) error {
	*m = append(*m, v)
	return nil
}

type analysisSet struct {
	Parent string
	Out    string
}

func renderRTemplate(designPath, gtfPath, fastaPath string, readLen int, genomePkg string, sets []analysisSet) string {
	var b strings.Builder
	b.WriteString(`library(IsoformSwitchAnalyzeR)
library(dplyr)
library(stringr)
library(data.table)

args <- commandArgs(trailingOnly = TRUE)
argmap <- list()
for (a in args) {
  if (grepl("=", a, fixed = TRUE)) {
    kv <- strsplit(a, "=", fixed = TRUE)[[1]]
    argmap[[kv[1]]] <- kv[2]
  }
}

design_path <- if (!is.null(argmap[["design"]])) argmap[["design"]] else ` + rQuote(designPath) + `
gtf_path <- if (!is.null(argmap[["gtf"]])) argmap[["gtf"]] else ` + rQuote(gtfPath) + `
fasta_path <- if (!is.null(argmap[["fasta"]])) argmap[["fasta"]] else ` + rQuote(fastaPath) + `
read_len <- if (!is.null(argmap[["readlen"]])) as.integer(argmap[["readlen"]]) else ` + fmt.Sprint(readLen) + `
genome_pkg <- if (!is.null(argmap[["genome"]])) argmap[["genome"]] else ` + rQuote(genomePkg) + `

design <- data.table::fread(design_path) %>% as.data.frame()
if (!all(c("sampleID","condition") %in% colnames(design))) {
  stop("design.tsv must have columns: sampleID, condition")
}

run_one <- function(parent_dir, out_dir) {
  message("Importing: ", parent_dir)
  imp <- IsoformSwitchAnalyzeR::importIsoformExpression(
    parentDir = parent_dir,
    readLength = read_len,
    showProgress = TRUE
  )

  myDesign <- data.frame(sampleID = colnames(imp$abundance)[-1]) %>%
    dplyr::left_join(design, by = "sampleID")
  if (any(is.na(myDesign$condition))) {
    stop("Design file has missing condition for samples: ", paste(myDesign$sampleID[is.na(myDesign$condition)], collapse = ", "))
  }

  sw <- importRdata(
    isoformCountMatrix = imp$counts,
    isoformRepExpression = imp$abundance,
    designMatrix = myDesign,
    isoformExonAnnoation = gtf_path,
    isoformNtFasta = fasta_path,
    fixStringTieAnnotationProblem = TRUE,
    addAnnotatedORFs = TRUE,
    showProgress = TRUE,
    quiet = FALSE
  ) %>%
    IsoformSwitchAnalyzeR::analyzeORF(genomeObject = getExportedValue(genome_pkg, genome_pkg)) %>%
    IsoformSwitchAnalyzeR::preFilter() %>%
    IsoformSwitchAnalyzeR::isoformSwitchAnalysisPart1(
      genomeObject = getExportedValue(genome_pkg, genome_pkg),
      pathToGTF = gtf_path,
      pathToOutput = out_dir,
      outputSequences = TRUE,
      prepareForWebServers = TRUE
    )

  saveRDS(sw, file = file.path(out_dir, "switchAnalyzeRlist.part1.rds"))
  sw
}
`)
	for _, s := range sets {
		b.WriteString("\n")
		b.WriteString("sw_")
		b.WriteString(sanitizeRName(filepath.Base(s.Parent)))
		b.WriteString(" <- run_one(")
		b.WriteString(rQuote(s.Parent))
		b.WriteString(", ")
		b.WriteString(rQuote(s.Out))
		b.WriteString(")\n")
	}

	b.WriteString(`
message("Done.")
`)
	return b.String()
}

func rQuote(s string) string {
	// single-quote R string; escape embedded single quotes
	return "'" + strings.ReplaceAll(s, "'", "\\'") + "'"
}

func sanitizeRName(s string) string {
	s = strings.Map(func(r rune) rune {
		if (r >= 'a' && r <= 'z') || (r >= 'A' && r <= 'Z') || (r >= '0' && r <= '9') {
			return r
		}
		return '_'
	}, s)
	if s == "" {
		return "x"
	}
	if s[0] >= '0' && s[0] <= '9' {
		return "x_" + s
	}
	return s
}

func runRunR(args []string) {
	fs := flag.NewFlagSet("run-r", flag.ExitOnError)
	script := fs.String("script", "isoform_analysis.R", "R script to run")
	dryRun := fs.Bool("dry-run", false, "Print command without executing")
	pass := multiFlag{}
	fs.Var(&pass, "arg", "Argument to pass to Rscript (repeatable), e.g. --arg design=design.tsv")
	fs.Parse(args)

	if *script == "" {
		must(fmt.Errorf("--script is required"))
	}
	if !fileExists(*script) {
		must(fmt.Errorf("script not found: %s", *script))
	}

	cmdArgs := []string{*script}
	cmdArgs = append(cmdArgs, pass...)
	must(runCmd(*dryRun, "Rscript", cmdArgs...))
}

func returnErr(err error) {
	fmt.Fprintln(os.Stderr, "error:", err)
	os.Exit(1)
}

// -------------------------
// run: end-to-end from BAMs
// -------------------------

type sampleRow struct {
	SampleID  string
	BamPath   string
	Condition string
	Line      int
}

func runPipeline(args []string) {
	fs := flag.NewFlagSet("run", flag.ExitOnError)
	samplesPath := fs.String("samples", "", "Input TSV with BAM path and optional condition (1–3 cols; header supported)")
	outDir := fs.String("outdir", "out", "Output directory root")
	refGTF := fs.String("ref-gtf", "", "Reference annotation GTF (used for guided assembly and gffcompare -r)")
	genomeFA := fs.String("genome", "", "Genome FASTA (for gffread -g)")
	readLen := fs.Int("readlen", 150, "Read length for IsoformSwitchAnalyzeR import")
	threads := fs.Int("threads", 8, "Threads for StringTie")
	dryRun := fs.Bool("dry-run", false, "Print commands without executing")
	emitDesign := fs.Bool("emit-design", true, "Write design.tsv (sampleID/condition) for downstream R scripts")
	emitManifest := fs.Bool("emit-manifest", true, "Write part1_inputs.tsv manifest for downstream R scripts")
	emitR := fs.Bool("emit-r", false, "Generate an IsoformSwitchAnalyzeR Part1 R script template (optional)")
	runR := fs.Bool("run-r", false, "Run generated R script (implies --emit-r; requires R + packages installed)")
	genomePkg := fs.String("genome-pkg", "BSgenome.Mmusculus.UCSC.mm39", "BSgenome package/object name for analyzeORF (only used with --emit-r/--run-r)")
	fs.Parse(args)

	if *samplesPath == "" || *refGTF == "" || *genomeFA == "" {
		must(fmt.Errorf("--samples, --ref-gtf, and --genome are required"))
	}
	if !fileExists(*samplesPath) {
		must(fmt.Errorf("--samples not found: %s", *samplesPath))
	}
	if !fileExists(*refGTF) {
		must(fmt.Errorf("--ref-gtf not found: %s", *refGTF))
	}
	if !fileExists(*genomeFA) {
		must(fmt.Errorf("--genome not found: %s", *genomeFA))
	}

	samples, warnings, err := readSamplesTSV(*samplesPath)
	must(err)
	if len(samples) == 0 {
		must(fmt.Errorf("no samples found in %s", *samplesPath))
	}
	for _, w := range warnings {
		fmt.Fprintln(os.Stderr, "WARN:", w)
	}
	if hasNACondition(samples) {
		fmt.Fprintln(os.Stderr, "WARN: condition missing for one or more samples; filled with NA. IsoformSwitchAnalyzeR Part1 requires valid conditions to run comparisons.")
	}
	if lvl, n := conditionLevels(samples); n <= 1 {
		if n == 0 {
			fmt.Fprintln(os.Stderr, "WARN: condition has 0 non-NA levels; IsoformSwitchAnalyzeR Part1 cannot run comparisons without at least 2 conditions.")
		} else {
			fmt.Fprintf(os.Stderr, "WARN: condition has only 1 non-NA level (%s); IsoformSwitchAnalyzeR Part1 cannot run comparisons without at least 2 conditions.\n", lvl)
		}
	}

	assembledDir := filepath.Join(*outDir, "assembled")
	quantDir := filepath.Join(*outDir, "quant")
	part1Out := filepath.Join(*outDir, "isoformswitch_part1")
	must(ensureDir(assembledDir))
	must(ensureDir(quantDir))
	must(ensureDir(part1Out))

	mergedClean := filepath.Join(*outDir, "merged_clean.gtf")
	mergedPrefix := filepath.Join(*outDir, "merged_compared")
	mergedCompared := mergedPrefix + ".annotated.gtf"
	transcriptsFA := filepath.Join(*outDir, "transcripts.fasta")
	mergelist := filepath.Join(*outDir, "mergelist.txt")

	// 1) Assemble per-sample GTFs (no -e) for merging
	var assembledPaths []string
	for _, s := range samples {
		outGTF := filepath.Join(assembledDir, s.SampleID+".gtf")
		assembledPaths = append(assembledPaths, outGTF)
		must(runCmd(*dryRun, "stringtie",
			s.BamPath,
			"-p", fmt.Sprint(*threads),
			"-G", *refGTF,
			"-o", outGTF,
		))
	}

	// Write mergelist
	if *dryRun {
		fmt.Println("# write", mergelist)
	} else {
		must(os.WriteFile(mergelist, []byte(strings.Join(assembledPaths, "\n")+"\n"), 0o664))
	}

	// 2) Merge
	must(runCmd(*dryRun, "stringtie",
		"--merge",
		"-p", fmt.Sprint(*threads),
		"-G", *refGTF,
		"-o", mergedClean,
		mergelist,
	))

	// 3) gffcompare annotation
	must(runCmd(*dryRun, "gffcompare",
		"-r", *refGTF,
		"-o", mergedPrefix,
		mergedClean,
	))
	if *dryRun {
		fmt.Println("# expect", mergedCompared)
	}

	// 4) transcript FASTA
	must(runCmd(*dryRun, "gffread",
		"-w", transcriptsFA,
		"-g", *genomeFA,
		mergedCompared,
	))

	// 5) Quantification against merged transcriptome (-e -B)
	for _, s := range samples {
		sDir := filepath.Join(quantDir, s.SampleID)
		must(ensureDir(sDir))
		outGTF := filepath.Join(sDir, s.SampleID+"_st.gtf")
		must(runCmd(*dryRun, "stringtie",
			s.BamPath,
			"-p", fmt.Sprint(*threads),
			"-e", "-B",
			"-G", mergedClean,
			"-o", outGTF,
		))
	}

	if !*emitDesign && !*emitManifest && !*emitR && !*runR {
		return
	}

	// 6) design.tsv + R script for Part1
	designTSV := filepath.Join(*outDir, "design.tsv")
	if *emitDesign || *emitR || *runR {
		must(writeDesign(designTSV, samples, *dryRun))
	}

	if *emitManifest {
		manifest := filepath.Join(*outDir, "part1_inputs.tsv")
		must(writeManifest(manifest, quantDir, mergedCompared, transcriptsFA, designTSV, *readLen, *dryRun))
	}

	if *runR {
		*emitR = true
	}
	if *emitR {
		rScript := filepath.Join(*outDir, "isoform_analysis.part1.R")
		must(writeRPart1(rScript, designTSV, mergedCompared, transcriptsFA, quantDir, part1Out, *readLen, *genomePkg, *dryRun))
		if *runR {
			must(runCmd(*dryRun, "Rscript", rScript,
				"design="+designTSV,
				"gtf="+mergedCompared,
				"fasta="+transcriptsFA,
				"readlen="+fmt.Sprint(*readLen),
				"genome="+*genomePkg,
			))
		}
	}
}

func hasNACondition(samples []sampleRow) bool {
	for _, s := range samples {
		if strings.EqualFold(strings.TrimSpace(s.Condition), "NA") {
			return true
		}
	}
	return false
}

func conditionLevels(samples []sampleRow) (singleLevel string, n int) {
	levels := make(map[string]struct{})
	for _, s := range samples {
		c := strings.TrimSpace(s.Condition)
		if c == "" || strings.EqualFold(c, "NA") {
			continue
		}
		levels[c] = struct{}{}
	}
	if len(levels) == 1 {
		for k := range levels {
			return k, 1
		}
	}
	return "", len(levels)
}

func readSamplesTSV(path string) ([]sampleRow, []string, error) {
	f, err := os.Open(path)
	if err != nil {
		return nil, nil, err
	}
	defer f.Close()

	type lineRec struct {
		lineNo int
		fields []string
	}

	var recs []lineRec
	sc := bufio.NewScanner(f)
	for lineNo := 1; sc.Scan(); lineNo++ {
		line := strings.TrimSpace(sc.Text())
		if line == "" || strings.HasPrefix(line, "#") {
			continue
		}
		fields := strings.Split(line, "\t")
		recs = append(recs, lineRec{lineNo: lineNo, fields: fields})
	}
	if err := sc.Err(); err != nil {
		return nil, nil, err
	}
	if len(recs) == 0 {
		return nil, nil, nil
	}

	first := recs[0].fields
	lower := make([]string, len(first))
	for i, v := range first {
		lower[i] = strings.ToLower(strings.TrimSpace(v))
	}

	hasHeader := false
	for _, v := range lower {
		if v == "bam" || v == "bam_path" || v == "bampath" || v == "condition" || v == "sampleid" || v == "sample_id" {
			hasHeader = true
			break
		}
	}

	var warnings []string
	conditionColumnMissing := false

	var idxSample, idxBam, idxCond int
	idxSample, idxBam, idxCond = -1, -1, -1
	startIdx := 0

	if hasHeader {
		startIdx = 1
		for i, v := range lower {
			switch v {
			case "sampleid", "sample_id":
				idxSample = i
			case "bam", "bam_path", "bampath":
				idxBam = i
			case "condition":
				idxCond = i
			}
		}
		if idxBam < 0 {
			return nil, nil, fmt.Errorf("%s:%d: header must include a bam column", path, recs[0].lineNo)
		}
		if idxCond < 0 {
			conditionColumnMissing = true
			warnings = append(warnings, fmt.Sprintf("%s:%d: condition column not found; filling condition=NA for all samples", path, recs[0].lineNo))
		}
	} else {
		// positional columns:
		// 1 col: bam (condition=NA)
		// 2 cols: bam, condition
		// 3+ cols: sampleID, bam, condition
		if len(first) == 1 {
			idxBam, idxCond = 0, -1
			conditionColumnMissing = true
			warnings = append(warnings, fmt.Sprintf("%s:%d: condition column not provided; filling condition=NA for all samples", path, recs[0].lineNo))
		} else if len(first) == 2 {
			idxBam, idxCond = 0, 1
		} else {
			idxSample, idxBam, idxCond = 0, 1, 2
		}
	}

	get := func(fields []string, i int) string {
		if i < 0 || i >= len(fields) {
			return ""
		}
		return strings.TrimSpace(fields[i])
	}

	var out []sampleRow
	seen := make(map[string]struct{})
	for _, rec := range recs[startIdx:] {
		bam := get(rec.fields, idxBam)
		if bam == "" {
			return nil, nil, fmt.Errorf("%s:%d: bam is required", path, rec.lineNo)
		}
		cond := get(rec.fields, idxCond)
		if strings.TrimSpace(cond) == "" {
			cond = "NA"
			if !conditionColumnMissing {
				warnings = append(warnings, fmt.Sprintf("%s:%d: missing condition; filled NA", path, rec.lineNo))
			}
		}
		sid := get(rec.fields, idxSample)
		if sid == "" {
			sid = deriveSampleID(bam)
		}
		if sid == "" {
			return nil, nil, fmt.Errorf("%s:%d: could not derive sampleID from bam %q", path, rec.lineNo, bam)
		}
		if _, ok := seen[sid]; ok {
			return nil, nil, fmt.Errorf("%s:%d: duplicate sampleID %q", path, rec.lineNo, sid)
		}
		seen[sid] = struct{}{}
		out = append(out, sampleRow{SampleID: sid, BamPath: bam, Condition: cond, Line: rec.lineNo})
	}

	sort.Slice(out, func(i, j int) bool { return out[i].SampleID < out[j].SampleID })
	return out, warnings, nil
}

func deriveSampleID(bamPath string) string {
	base := filepath.Base(bamPath)
	if strings.HasSuffix(strings.ToLower(base), ".bam") {
		base = base[:len(base)-4]
	}
	base = strings.TrimSpace(base)
	base = strings.Map(func(r rune) rune {
		if (r >= 'a' && r <= 'z') || (r >= 'A' && r <= 'Z') || (r >= '0' && r <= '9') || r == '_' || r == '-' || r == '.' {
			return r
		}
		return '_'
	}, base)
	return base
}

func writeDesign(path string, samples []sampleRow, dryRun bool) error {
	if dryRun {
		fmt.Println("# write", path)
		return nil
	}
	f, err := os.Create(path)
	if err != nil {
		return err
	}
	defer f.Close()

	w := bufio.NewWriter(f)
	defer w.Flush()
	fmt.Fprintln(w, "sampleID\tcondition")
	for _, s := range samples {
		cond := strings.TrimSpace(s.Condition)
		if cond == "" {
			cond = "NA"
		}
		fmt.Fprintf(w, "%s\t%s\n", s.SampleID, cond)
	}
	return nil
}

func writeRPart1(path, designTSV, gtfPath, fastaPath, parentDir, outDir string, readLen int, genomePkg string, dryRun bool) error {
	if dryRun {
		fmt.Println("# write", path)
		return nil
	}
	sets := []analysisSet{{Parent: parentDir, Out: outDir}}
	content := renderRTemplate(designTSV, gtfPath, fastaPath, readLen, genomePkg, sets)
	return os.WriteFile(path, []byte(content), 0o664)
}

func writeManifest(path, quantDir, gtfPath, fastaPath, designPath string, readLen int, dryRun bool) error {
	if dryRun {
		fmt.Println("# write", path)
		return nil
	}
	f, err := os.Create(path)
	if err != nil {
		return err
	}
	defer f.Close()

	w := bufio.NewWriter(f)
	defer w.Flush()

	fmt.Fprintln(w, "key\tvalue")
	fmt.Fprintf(w, "quant_parentDir\t%s\n", quantDir)
	fmt.Fprintf(w, "isoformExonAnnotation\t%s\n", gtfPath)
	fmt.Fprintf(w, "isoformNtFasta\t%s\n", fastaPath)
	fmt.Fprintf(w, "design\t%s\n", designPath)
	fmt.Fprintf(w, "readLength\t%d\n", readLen)
	return nil
}
