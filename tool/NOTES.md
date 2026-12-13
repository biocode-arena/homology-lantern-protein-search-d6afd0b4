# Lantern Protein Search 0.1.0

## Algorithm

Lantern Protein Search is an original C++17 CPU implementation. It reads protein FASTA directly and builds all search data during the invocation. It uses neither a prebuilt database nor an external search executable. All model estimates are constructed from the input sequences. Development labels are used only by the separate supplied scorer.

### Alignment and profiles

Initial queries use BLOSUM62, with a first gap-residue cost of 11 and an extension cost of 1. Scores are stored in half-unit increments. Affine-gap local Smith–Waterman uses independent target sequences as SIMD lanes: 32 signed 16-bit lanes on AVX-512BW, 16 on AVX2, or an eight-lane portable fallback. AVX-512VBMI, when available at build time, accelerates substitution-table lookups. Targets are packed by length. Saturated final scores are recomputed with scalar 32-bit dynamic programming. For exhaustive scans and null calibration, an unsigned-byte kernel doubles the lane count. Every score reaching its 223-half-unit limit is recomputed with the word kernel, so this stage preserves exact alignment scores. Scalar affine-gap traceback supplies query-anchored multiple alignments. It first tries bands of half-width 24 and 64 around a best ungapped diagonal; a band is accepted only when it recovers the known unrestricted optimum. Otherwise unrestricted traceback is used.

Up to four database-profile refinements follow the initial scan in both search modes. Profile construction admits strong hits, excludes the query itself and nearly identical sequences, requires aligned residue-pair coverage of at least 35% of the query and 50% of the shorter sequence, and retains at most 128 nonredundant rows including the query. Position-based Henikoff weights reduce sequence redundancy. Weighted residue frequencies are mixed with BLOSUM-derived substitution probabilities. The observed-frequency weight is `0.5 * (mean(exp(column entropy)) - 1)` and the pseudocount weight is 2. Position-specific log-odds scores use the standard amino-acid background and are quantized to half units. Unchanged profiles stop iterating.

Profile membership requires corrected score at least 80. Above ten million database residues, a database-size-dependent approximate E-value threshold of 0.01 can make this stricter. In streaming searches, a bounded bank retains representatives across eight score ranges so that near-identical high-scoring proteins do not occupy every profile slot. Profile tracebacks exceeding twelve million cells are skipped.

### Small libraries and self-searches

The in-memory mode requires a FASTA file no larger than 16 MB, at most 300 million query-target pairs, and an estimated initial DP workload no larger than 20 trillion cells. Ordinary small query sets evaluate every query-target pair with gapped dynamic programming, including weak pairs that have no seed.

Self-searches with at least 1,000 queries use a hybrid path when the queries cover at least 90% of database identifiers. It uses six spaced masks, one context agreement, ungapped cutoff 40, and the band filter. A query with no nonself hit scoring at least 80 receives an exhaustive initial rescue. Later passes also nominate pairs through previously observed alignment links: up to 512 links scoring at least 70 are retained per query, and up to 32 neighbors scoring at least 80 can nominate their own links scoring at least 75. These nominations receive exact gapped scoring without requiring a fresh seed. Early passes use a deterministic 1,024-target calibration sample. When the last refinement is reached, the still-active profiles receive an exhaustive scan and full-distribution calibration. This retains most of the measured exhaustive sensitivity at substantially lower runtime; it does not guarantee identical hits.

When queries cover at least 90% of database identifiers, the reverse profile-to-sequence scores are already available. After converting both directions to the same target-length reference, ranking uses 75% of the larger score plus 25% of the smaller score.

Self-searches also use a bounded, one-step intermediate-match refinement. Up to 32 intermediate proteins must have reciprocal mean score at least 80 and length between 0.4 and 2.5 times the query length. Both links of a path must meet the score threshold. The weaker link minus 15 proposes a new score; an increase is capped at 35, and the direct query-target score must be at least 35. This is a ranking heuristic over alignment evidence, not a family-label lookup. It is not iterated as graph propagation. The cap was needed to avoid excessive confidence in indirect matches.

### Streaming search

Large databases are streamed in blocks of about four million residues. When there are 500–10,000 input queries and their squared total residue count is at most ten trillion, two preliminary query-against-query passes build starting profiles from strong alignments. These use the same weighting and reverse-match admission checks. They do not require target annotations or external sequences. An initial bounded reservoir sample of 1,024 sequences supplies null-score calibration and the exact database size. Sampled proteins longer than 2,048 residues contribute a sequence window.

The query-side index uses six spaced masks, each selecting six positions, over the 13 groups `A`, `KR`, `NQ`, `DE`, `C`, `G`, `H`, `IV`, `LM`, `FY`, `P`, `ST`, `W`. The masks are:

```
0,1,2,3,4,5
0,1,3,4,6,7
0,2,4,5,7,9
0,1,3,6,8,10
0,2,3,5,8,9
0,3,4,6,7,10
```

For each selected position, the best alternative group can generate a one-position neighbor when its substitution score is positive and within five raw units of the primary group in streaming mode (three in the hybrid self-search). Profile queries use their highest-scoring groups. Seeds with fewer than three distinct groups are omitted. A bucket with more than 4,000 postings is skipped. A packed context check requires an additional reduced-alphabet agreement outside the seed positions.

Surviving seeds undergo an anchored ungapped extension with X-drop 14. The default ungapped threshold grows with the database search space: 45% of the raw score corresponding to the reporting threshold, clamped to 26–48. A diagonal cache avoids repeated extensions, and each query-target candidate retains its strongest ungapped anchor.

A band of half-width 40 provides a gapped threshold filter. Byte SIMD lanes are sufficient here: the threshold is kept below the saturation boundary, so saturation cannot reject a passing alignment. Final selected pairs receive 16-bit gapped alignment. Proteins longer than `max(2048, 4 * query_length)` are aligned in a window around the strongest seed, with margin `max(128, query_length/2)`.

Streaming search has a time budget of 6,600 seconds for databases below ten million sequences and 80,000 seconds for larger databases. The clock is checked at block boundaries, including during the initial scan. An observed-pass forecast can also skip another refinement. Hits from completed blocks remain available; an initial scan can therefore be partial when its budget expires. The exact whole-database residue count is still used for E-values. The margin reserves time for output, but this is not a hard preemptive guarantee: the initial count/sample pass, query bootstrap, or one unusually expensive block can overrun an external limit.

### Ranking and output

A logarithmic target-length correction refers scores to a target of length 180. Robust quartiles and the median of the score distribution estimate a Gumbel scale and location, with shrinkage toward the reference scale. Small exhaustive searches use the full score distribution; hybrid passes use their sample until the final exhaustive pass; streaming searches use the reservoir sample.

An unusually strong alignment of the reversed initial query provides an additional penalty. Only the excess above an approximate pairwise reverse E-value of 0.01 is subtracted. Long reverse comparisons use overlapping windows. This suppresses some repeat/composition matches and reversed homologs; it does not classify targets from their names or metadata.

The final ranking score `S` is converted as follows:

```
bitscore = (0.267*S - log(0.041)) / log(2)
evalue   = query_length * database_residues * 2**(-bitscore)
```

These E-values are approximate, particularly after profile calibration, reciprocal scoring, or intermediate-match refinement. They are not exact statistical probabilities for the combined method. The default reporting threshold is E <= 1. Streaming results use a bounded minimum heap with an identifier lookup, updating existing hits in place and discarding weaker arrivals once 4,000 hits are retained. Hash collisions are resolved by exact identifier comparison. This avoids re-sorting a full retained list after every target block. Final results are sorted by decreasing score, with identifier order breaking ties; query blocks are contiguous, pairs are unique, and each query has at most 4,000 hits. If every hit is removed, one explicitly unthresholded alignment is reported to keep the required output nonempty.

Everything runs on the CPU. OpenMP respects the requested thread count, and nested active teams are disabled. No GPU code or GPU dependency is present.

## Workflow

`run.sh <queries.faa> <db.faa> <out.tsv> <threads>` is the entry point. `build.sh` compiles the sources to `lantern` in the tool's own directory. `run.sh` can also invoke the build if the binary is absent. The benchmark can copy this directory and build it offline.

Actual source files:

- `search.cpp`: FASTA reading, encodings, BLOSUM62 data, configuration, dispatch, and four-column TSV output.
- `align.h`: target packing, signed 16-bit alignment, portable fallback, scalar traceback, and initial profiles.
- `band.h`: saturating-byte gapped threshold kernel.
- `exact.h`: full byte-lane scoring with word-lane and scalar overflow recomputation.
- `hits.h`: bounded minimum heap and exact identifier lookup for streaming results.
- `seed.h`: reduced-alphabet index, spaced seeds, neighbor words, context and ungapped filters, band selection, and long-target windows.
- `profile.h`: nonredundant alignment selection, sequence weights, pseudocounts, and position-specific scores.
- `workflow.h`: search modes, calibration, profile iteration, bounded member banks, reciprocal/intermediate ranking, reverse penalties, and reporting budgets.
- `matrices.h`: published BLOSUM45 and BLOSUM50 data used by optional development configurations; BLOSUM62 is the default.
- `tool.json`: software identity and the CPU/protein execution profile.

Inputs are the two named FASTA files; the output has exactly `query`, `target`, `evalue`, `bitscore`, with no header. The first whitespace-delimited FASTA header token is the identifier. Lowercase residues are accepted. B/Z/J are mapped to N/Q/L, U/O to C/K, and other letters to an unknown residue. Unique FASTA identifiers are expected.

### Development commands

All commands below were run from the writable `work/` directory. Temporary outputs, diagnostics, experiment drivers, and validation executables were kept outside `search/`. Historical commands refer to the source checkpoint at the time of that experiment; later source changes can alter their output.

The task and scorer were inspected with:

```sh
cat ../TASK.md
cat ../score.py
```

The initial build and exhaustive baseline were run with:

```sh
search/build.sh
/usr/bin/time -v search/run.sh ../dev/mini/queries.faa ../dev/mini/db.faa baseline.tsv 8 > baseline.stdout 2> baseline.log
```

The supplied scorer was called as a module, for example:

```sh
python - <<'PY'
import runpy, json
from pathlib import Path
score = runpy.run_path('../score.py')['score_run']
dev = Path('../dev/mini')
r = score(dev, Path('baseline.tsv'), dev, 1.60)
print(json.dumps(r, indent=2))
Path('baseline.score.json').write_text(json.dumps(r, indent=2))
PY
```

Subsequent reported runs used this same `score_run` function, substituting the output filename. The experiment drivers invoked the exact argument vector

```
search/run.sh ../dev/mini/queries.faa ../dev/mini/db.faa NAME.tsv 8
```

with the `LANTERN_` environment overrides listed in Development results. The driver commands were:

```sh
python experiments.py > experiments.log 2>&1
python experiments.py >> experiments.log 2>&1
python experiments2.py > experiments2.log 2>&1
python experiments3.py > experiments3.log 2>&1
python seedexperiments.py > seedexperiments.log 2>&1
python matrixexperiments.py > matrixexperiments.log 2>&1
python output_experiments.py > output_experiments.log
python reciprocal_analysis.py > reciprocal_analysis.log
python streaming_experiments.py > streaming_experiments.log 2>&1
python alphabet_experiments.py > alphabet_experiments.log 2>&1
```

The first `experiments.py` invocation stopped after three completed experiments because the Python driver passed a duplicate keyword. The driver was corrected and resumed; this was not a tool search failure.

A larger query-index check used the first 6,400 complete records of the supplied database as queries:

```sh
python - <<'PY'
from pathlib import Path
p = Path('../dev/mini/db.faa').read_text().split('>')[1:]
Path('queries6400.faa').write_text(''.join('>'+x for x in p[:6400]))
PY
LANTERN_STREAM=1 LANTERN_ROUNDS=0 LANTERN_UNGAPPED=32 LANTERN_EVALUE=10 /usr/bin/time -v search/run.sh queries6400.faa ../dev/mini/db.faa scale6400.tsv 8 > scale6400.stdout 2> scale6400.log
```

The supplied database was also used as both query and target input, with a diagnostic score matrix written outside the tool directory:

```sh
LANTERN_ROUNDS=4 LANTERN_ANCHOR=0 LANTERN_NORMALIZE=1 LANTERN_EVALUE=10 LANTERN_DUMP_MATRIX=allaa.matrix /usr/bin/time -v search/run.sh ../dev/mini/db.faa ../dev/mini/db.faa allaa.tsv 8 > allaa.stdout 2> allaa.log
```

Reciprocal and intermediate-score experiments used only that computed matrix and the supplied sequences. For example:

```sh
g++ -O3 -std=c++17 -march=native -fopenmp graph_analysis.cpp -o graph_analysis
./graph_analysis allaa.matrix ../dev/mini/db.faa ../dev/mini/queries.faa gc25.tsv 15 90 32 1 25
```

The final five numerical arguments of this analysis program specify path penalty, minimum link score, number of intermediates, support count, and boost cap after the output path. This is an offline development analysis command, not a dependency of `run.sh`.

Kernel and traceback checks used only sequences sampled from the supplied FASTA files:

```sh
g++ -O3 -std=c++17 -march=native -fopenmp validate.cpp -o validate
./validate ../dev/mini/queries.faa ../dev/mini/db.faa
g++ -O3 -std=c++17 -mavx2 -fopenmp validate.cpp -o validate_avx2
./validate_avx2 ../dev/mini/queries.faa ../dev/mini/db.faa
g++ -O3 -std=c++17 -fopenmp validate.cpp -o validate_scalar
./validate_scalar ../dev/mini/queries.faa ../dev/mini/db.faa
```

Current pipeline and chunk-boundary checks:

```sh
/usr/bin/time -v search/run.sh ../dev/mini/queries.faa ../dev/mini/db.faa candidate_default.tsv 8 > candidate_default.stdout 2> candidate_default.log
LANTERN_STREAM=1 LANTERN_CHUNK=150000 /usr/bin/time -v search/run.sh ../dev/mini/queries.faa ../dev/mini/db.faa chunked.tsv 8 > chunked.stdout 2> chunked.log
LANTERN_STREAM=1 /usr/bin/time -v search/run.sh ../dev/mini/queries.faa ../dev/mini/db.faa stream_final.tsv 8 > stream_final.stdout 2> stream_final.log
LANTERN_STREAM=1 LANTERN_ROUNDS=0 LANTERN_LONG=256 /usr/bin/time -v search/run.sh ../dev/mini/queries.faa ../dev/mini/db.faa windows.tsv 8 > windows.stdout 2> windows.log
LANTERN_STREAM=1 LANTERN_ROUNDS=0 LANTERN_UNGAPPED=40 LANTERN_NORMALIZE=0 /usr/bin/time -v search/run.sh queries6400.faa ../dev/mini/db.faa candidate_scale.tsv 8 > candidate_scale.stdout 2> candidate_scale.log
```

Additional measured checkpoint commands were:

```sh
LANTERN_FAST=1 LANTERN_DUMP_MATRIX=fastaa.matrix /usr/bin/time -v search/run.sh ../dev/mini/db.faa ../dev/mini/db.faa fastaa.tsv 8 > fastaa.stdout 2> fastaa.log
/usr/bin/time -v search/run.sh ../dev/mini/queries.faa ../dev/mini/db.faa byte_exact.tsv 8 > byte_exact.stdout 2> byte_exact.log
cmp candidate_default.tsv byte_exact.tsv
python quick_quality.py > quick_quality.log 2>&1
python coverage_experiments.py > coverage_experiments.log 2>&1
LANTERN_FAST=1 LANTERN_CONTEXT=1 LANTERN_UNGAPPED=40 LANTERN_DENSE_RESCUE=1 LANTERN_DUMP_MATRIX=fast40.matrix /usr/bin/time -v search/run.sh ../dev/mini/db.faa ../dev/mini/db.faa fast40.tsv 8 > fast40.stdout 2> fast40.log
/usr/bin/time -v search/run.sh ../dev/mini/queries.faa ../dev/mini/db.faa fasttrace.tsv 8 > fasttrace.stdout 2> fasttrace.log
cmp coverage0.tsv fasttrace.tsv
python boot6400_experiments.py > boot6400_experiments.log 2>&1
python reversal_audit.py > reversal_audit.log 2>&1
python trials_experiments.py > trials_experiments.log 2>&1
/usr/bin/time -v search/run.sh ../dev/mini/db.faa ../dev/mini/db.faa exact_final.tsv 8 > exact_final.stdout 2> exact_final.log
LANTERN_FAST=1 LANTERN_CONTEXT=1 LANTERN_UNGAPPED=40 LANTERN_DENSE_RESCUE=1 LANTERN_FAST_FINAL=1 /usr/bin/time -v search/run.sh ../dev/mini/db.faa ../dev/mini/db.faa hybrid_final.tsv 8 > hybrid_final.stdout 2> hybrid_final.log
python score_all.py fastaa
python score_all.py fast40 > fast40.score.stdout
python score_all.py exact_final > exact_final.score.stdout
python score_all.py hybrid_final > hybrid_final.score.stdout
python ancestral_experiments.py > ancestral_experiments.log 2>&1
LANTERN_STREAM=1 LANTERN_ROUNDS=3 LANTERN_SEEDLOSS=10 /usr/bin/time -v search/run.sh ../dev/mini/queries.faa ../dev/mini/db.faa loss10.tsv 8 > loss10.stdout 2> loss10.log
LANTERN_STREAM=1 LANTERN_ROUNDS=4 LANTERN_SEEDLOSS=10 /usr/bin/time -v search/run.sh ../dev/mini/queries.faa ../dev/mini/db.faa loss10r4.tsv 8 > loss10r4.stdout 2> loss10r4.log
LANTERN_STREAM=1 LANTERN_BOOTSTRAP=2 LANTERN_ROUNDS=3 LANTERN_SEEDLOSS=10 /usr/bin/time -v search/run.sh queries6400.faa ../dev/mini/db.faa boot6400_loss10.tsv 8 > boot6400_loss10.stdout 2> boot6400_loss10.log
LANTERN_STREAM=1 LANTERN_BOOTSTRAP=2 LANTERN_ROUNDS=4 LANTERN_SEEDLOSS=10 /usr/bin/time -v search/run.sh queries6400.faa ../dev/mini/db.faa boot6400_loss10r4.tsv 8 > boot6400_loss10r4.stdout 2> boot6400_loss10r4.log
```

The temporary scoring driver for all-against-all outputs called `score_run(Path('aa_dev'), output, Path('../dev/mini'), wall_seconds)`, where `aa_dev/queries.faa` and `aa_dev/db.faa` were copies of the supplied database. It also extracted rows belonging to the original 200 query identifiers and scored them against the unmodified mini set. The 6,400-query check analogously used `q6400_dev/queries.faa` containing the first 6,400 supplied database records, with the supplied database and truth unchanged.

The graph-only and initial-score-cap analyses used:

```sh
g++ -O3 -std=c++17 -march=native -fopenmp graph2_analysis.cpp -o graph2_analysis
./graph2_analysis fast40.matrix ../dev/mini/db.faa ../dev/mini/db.faa gall80c35.tsv 15 80 32 1 35
./graph2_analysis fast40.matrix ../dev/mini/db.faa ../dev/mini/db.faa gall80c25.tsv 15 80 32 1 25
g++ -O3 -std=c++17 -march=native -fopenmp gain_analysis.cpp -o gain_analysis
./gain_analysis ../dev/mini/queries.faa ../dev/mini/db.faa exact_final.tsv gain_exact
./gain_analysis ../dev/mini/queries.faa ../dev/mini/db.faa fast40.tsv gain_fast
```

The graph grid repeated the same command on `../dev/mini/queries.faa` with minimum link scores 80, 90, 100 and caps 15, 25, 35. The cap analysis wrote outputs for gains 25, 50, 75, 100, 150, 200. These temporary analysis programs and diagnostic matrices are not runtime dependencies and are not part of the submission.

The final source-copy and verification runs used these commands (all result files remained outside `search/`):

```sh
/usr/bin/time -v fresh_search/build.sh > release_build.stdout 2> release_build.log
/usr/bin/time -v fresh_search/run.sh ../dev/mini/queries.faa ../dev/mini/db.faa release_mini.tsv 8 > release_mini.stdout 2> release_mini.log
LANTERN_STREAM=1 /usr/bin/time -v fresh_search/run.sh ../dev/mini/queries.faa ../dev/mini/db.faa release_stream.tsv 8 > release_stream.stdout 2> release_stream.log
/usr/bin/time -v fresh_search/run.sh ../dev/mini/db.faa ../dev/mini/db.faa release_all.tsv 8 > release_all.stdout 2> release_all.log
python score_all.py release_all > release_all.score.stdout
LANTERN_STREAM=1 /usr/bin/time -v fresh_search/run.sh queries6400.faa ../dev/mini/db.faa release_boot6400.tsv 8 > release_boot6400.stdout 2> release_boot6400.log
python release_check.py > release_validation.log
cmp final_mini.tsv release_mini.tsv
cmp final_stream.tsv release_stream.tsv
cmp final_all.tsv release_all.tsv
cmp final_boot6400.tsv release_boot6400.tsv
LANTERN_STREAM=1 LANTERN_CHUNK=150000 fresh_search/run.sh ../dev/mini/queries.faa ../dev/mini/db.faa release_chunked.tsv 8 > release_chunked.stdout 2> release_chunked.log
cmp release_stream.tsv release_chunked.tsv
LANTERN_STREAM=1 LANTERN_CHUNK=150000 LANTERN_SECONDS=0.3 fresh_search/run.sh ../dev/mini/queries.faa ../dev/mini/db.faa release_deadline.tsv 8 > release_deadline.stdout 2> release_deadline.log
LANTERN_STREAM=1 LANTERN_SECONDS=0.001 fresh_search/run.sh ../dev/mini/queries.faa ../dev/mini/db.faa release_empty.tsv 8 > release_empty.stdout 2> release_empty.log
LANTERN_STREAM=1 LANTERN_CHUNK=150000 LANTERN_NORMALIZE=0 LANTERN_ROUNDS=0 fresh_search/run.sh report_budget_q.faa report_budget_db.faa release_budget.tsv 8 > release_budget.stdout 2> release_budget.log
cmp old_stream_budget.tsv release_budget.tsv
g++ -O3 -std=c++17 -mavx2 -mavx512f -mavx512bw -mno-avx512vbmi -fopenmp validate.cpp -o validate_avx512_base
./validate_avx512_base ../dev/mini/queries.faa ../dev/mini/db.faa
g++ -O1 -g -std=c++17 -march=native -fopenmp -fsanitize=address,undefined -fno-omit-frame-pointer validate.cpp -o validate_sanitized
./validate_sanitized ../dev/mini/queries.faa ../dev/mini/db.faa
g++ -O2 -std=c++17 -march=native -fopenmp -fsanitize=address,undefined -fno-omit-frame-pointer heap_check.cpp -o heap_check
./heap_check
```

The source-only copy was made with `shutil.copy2` over the files in `search/`, excluding `lantern`; `build.sh` then generated a new executable within that copy. `release_check.py` called the supplied `score_run` function for each output and independently checked finite values, block contiguity, uniqueness, ordering, and reporting limits. The header-padding and reporting-budget inputs were temporary derivatives of supplied sequences, not additional biological datasets.

## References

The implementation was written for this task. No search-program or alignment-library implementation was called, linked, vendored, or copied. References supplied algorithms and scoring concepts; published substitution matrices are scientific data.

- Smith TF, Waterman MS (1981), *Identification of common molecular subsequences*, J Mol Biol 147:195–197. https://doi.org/10.1016/0022-2836(81)90087-5
- Gotoh O (1982), *An improved algorithm for matching biological sequences*, J Mol Biol 162:705–708. https://pubmed.ncbi.nlm.nih.gov/7166760/
- Henikoff S, Henikoff JG (1992), *Amino acid substitution matrices from protein blocks*. https://doi.org/10.1073/pnas.89.22.10915
- Henikoff S, Henikoff JG (1994), *Position-based sequence weights*. https://pubmed.ncbi.nlm.nih.gov/7966282/
- Karlin S, Altschul SF (1990), local similarity-score statistics; and the NCBI explanatory pages: https://blast.ncbi.nlm.nih.gov/tutorial/Altschul-1.html and https://www.ncbi.nlm.nih.gov/blast/html/sub_matrix.html
- Schäffer et al. (2001), composition-aware profile-search scoring. https://compbio.berkeley.edu/class/c246/Reading/schaffer-2001-nar.pdf
- Rognes T (2011), inter-sequence SIMD alignment. https://doi.org/10.1186/1471-2105-12-221
- Ye et al. (2011), reduced protein alphabets for seeding. https://pmc.ncbi.nlm.nih.gov/articles/PMC3113943/
- BLOSUM45/50 matrix data were retrieved during development from https://ftp.ncbi.nih.gov/blast/matrices/BLOSUM45 and https://ftp.ncbi.nih.gov/blast/matrices/BLOSUM50 . These data are included; no network access is needed at build or run time.

The capped intermediate-match ranking rule and the particular parameter combination are heuristics tested here, not a claimed statistical theorem.

## Development results

The supplied mini data contain 200 queries, 15,177 target records, and 2,805,012 target residues. Measurements used eight CPU threads on the development Intel Xeon Gold 6330 environment. Repeated input reads could benefit from the filesystem cache. Wall times include FASTA parsing, index construction when applicable, search, and output; compilation was outside the timed command. No GPU was used.

### Selected configuration measurements

| Input/search mode | Family AUC1 | Superfamily AUC1 | Fold AUC1 | FDR sensitivity | Probe fraction | Wall seconds | Peak RSS, KiB |
|---|---:|---:|---:|---:|---:|---:|---:|
| Original 200-query mini, default exhaustive | 0.608279 | 0.410580 | 0.273235 | 0.473217 | 0.16 | 4.20 | 38,876 |
| Original mini, forced streaming | 0.540837 | 0.358849 | 0.241503 | 0.427937 | 0.12 | 1.84 | 340,996 |
| Supplied database against itself, default hybrid | 0.654475 | 0.465497 | 0.324600 | 0.500101 | 0.92 | 117.03 | 2,352,140 |
| First 6,400 supplied targets as queries, streaming | 0.556955 | 0.374208 | 0.258652 | 0.481996 | 0.84 | 57.56 | 1,082,944 |

These four runs passed the supplied scorer plus independent checks for finite scores, contiguous query blocks, uniqueness, non-increasing bitscores, and the 4,000-hit limit. Their hit counts were 4,443, 3,223, 478,158, and 136,573; their maximum per-query counts were 234, 211, 372, and 231.

Extracting the original 200 queries from the complete self-search gave family AUC1 0.656226, superfamily AUC1 0.452489, fold AUC1 0.308577, FDR sensitivity 0.477952, and probe fraction 0.14. This uses additional query profiles and reciprocal evidence, so it is a different input from the standalone 200-query search.

### Source-only rebuild and verification

The selected-configuration table reports the final clean-copy runs. The tool sources were copied to a separate directory with the compiled executable excluded. Building that copy took **15.96 seconds** with **395,288 KiB** peak RSS. All four resulting TSV files were byte-identical to the corresponding development checkpoints. The submission itself contains no prebuilt executable.

Additional checks passed:

- One-thread and eight-thread small-search output was identical.
- Streaming with 150,000-residue blocks produced the same output as the default block size. Automatic streaming dispatch was also exercised by padding only the supplied database's header comments beyond the file-size threshold; identifiers and sequences were unchanged, and output matched forced streaming.
- Native AVX-512/VBMI, AVX-512BW without VBMI, and AVX2 each passed 2,420 alignment/traceback/threshold cases. The portable path passed 2,340 cases. AddressSanitizer and UndefinedBehaviorSanitizer passed the native checks.
- The bounded heap matched a separate full-sort/deduplication reference on **7,786,550 shuffled updates** derived from recorded mini outputs, with replicated identifiers to exceed the budget. This covered 200 queries, including 196 with more than 4,000 distinct candidates, under both sanitizers.
- A reporting-budget check used 4,005 copies of the first supplied query sequence under distinct target identifiers, with normalization and profile refinement disabled. Both search paths returned exactly 4,000 distinct, sorted hits. The heap's streaming output was byte-identical to the previous streaming collector. Comparing exhaustive and streaming modes showed a one-millionth-bit rounding difference from their score-storage precision, with identical target selections.
- Artificial streaming budgets of 0.3 and 0.001 seconds returned valid, nonempty TSV output. The shorter budget exercised the unthresholded fallback. These are exit-behavior checks, not representative sensitivity or performance runs.

The heap avoids repeated whole-list sorting by construction. Its effect on real million-target end-to-end runtime was not measured because those databases were not supplied.

### Main checkpoints

| Checkpoint | Family AUC1 | Superfamily AUC1 | Fold AUC1 | 1% FDR sensitivity | Probe fraction | Wall seconds |
|---|---:|---:|---:|---:|---:|---:|
| Initial exhaustive byte-SW, raw scores | 0.461339 | 0.297737 | 0.189524 | 0.225806 | 0.96 | 1.60 |
| Two profile refinements, early scoring | 0.552279 | 0.368437 | 0.237519 | 0.364901 | 1.00 | 5.29 |
| Four refinements, calibrated scores, E <= 10 | 0.610429 | 0.413286 | 0.274463 | 0.473217 | 0.38 | 7.97 |
| Earlier small-library checkpoint, E <= 1 and reverse guard | 0.608279 | 0.410580 | 0.273235 | 0.473217 | 0.16 | 7.65 |
| Earlier forced streaming checkpoint | 0.525149 | 0.348119 | 0.232155 | 0.406629 | 0.12 | 2.07 |

The current small-library run passed the supplied integrity scorer. A later exact byte-lane scan reproduced its TSV byte for byte in 4.64 seconds; adding certified banded traceback again reproduced the TSV in 3.99 seconds. The expanded native validation covered 2,420 score, traceback, and band-threshold cases, including high-scoring self comparisons that force byte overflow recomputation. A forced streaming run with 150,000-residue blocks produced exactly the same output bytes as the ordinary block size. The native and AVX2 builds each passed 2,420 scalar/SIMD, traceback-rescoring, and band-threshold checks. The portable build passed 2,340 scalar/SIMD and traceback checks; its byte-specific checks do not apply.

### All-against-all and ranking analyses

The development all-against-all run used the supplied 15,177 targets as queries as well. The forward-profile checkpoint completed in **555.23 seconds**, with **4,046,544 KiB** peak RSS. This included writing an 879 MiB diagnostic matrix. It preceded the final reciprocal/intermediate ranking stage.

The following analyses extracted the original 200 queries from that computed matrix. Their times are postprocessing times, not complete search times:

| Ranking analysis, E <= 10 | Family AUC1 | 1% FDR sensitivity |
|---|---:|---:|
| Forward profiles | 0.610429 | 0.473217 |
| Mean of reciprocal directions | 0.614556 | 0.466706 |
| 75% maximum + 25% minimum | 0.625383 | 0.464339 |
| Unbounded one-intermediate boost | 0.658929 | 0.242675 |
| Boost capped at 15 | 0.652711 | 0.471441 |
| Boost capped at 25 | 0.660860 | 0.471441 |
| Boost capped at 40 | 0.661900 | 0.464635 |

The capped-25 analysis took 0.448 seconds after loading the already computed matrix. These postprocessing numbers are not end-to-end search speeds. Later complete measurements appear below.

The later complete exhaustive implementation, including reverse penalties and reciprocal/intermediate ranking (minimum link 90, cap 25), took **269.26 seconds** and **2,118,276 KiB** RSS. It scored **0.655893** family AUC1 over all 15,177 queries, **0.408623** FDR sensitivity, and **0.658573** family AUC1 on the original 200 queries. A hybrid checkpoint with a final exhaustive pass and the same graph settings took **115.20 seconds** and **2,353,664 KiB** RSS, with all-query family AUC1 **0.649334**, FDR sensitivity **0.499486**, and original-200 family AUC1 **0.652016**. This comparison motivated the hybrid default for larger self-searches.

A further graph-only analysis on the stored strict-seed matrix used minimum link score 80 and boost cap 35. Its all-query family AUC1 was 0.652402 versus 0.647547 for the previous minimum 90/cap 25, with essentially unchanged FDR sensitivity (0.498760 versus 0.498809). The selected-configuration table above checks the complete combination, rather than treating this postprocessing experiment as a search runtime.

### Additional development checks

A faster self-search checkpoint used seeded passes, sampling for calibration, an exact initial rescue for queries with fewer than two strong neighbors, and alignment-link nominations in later passes. It completed the supplied 15,177-by-15,177 search in 229.11 seconds (3,133,484 KiB peak RSS). Family AUC1 was 0.650722 across the 15,177 input queries; the original 200-query subset scored 0.651894. A stricter seed setting (context agreement 1, ungapped cutoff 40, exact rescue below one strong neighbor) took 136.05 seconds (2,391,176 KiB peak RSS), with all-query family AUC1 0.647547, FDR sensitivity 0.498809, and original-200 family AUC1 0.648426. These checkpoints preceded the final traceback optimization.

The 6,400-query bootstrap experiment used the first 6,400 supplied database records as queries, with the unchanged supplied database as targets, forced through streaming mode:

| Query-profile passes | Database refinements | Family AUC1 | FDR sensitivity | Seconds |
|---:|---:|---:|---:|---:|
| 0 | 0 | 0.403857 | 0.243965 | 7.947 |
| 1 | 0 | 0.468315 | 0.340028 | 21.785 |
| 0 | 3 | 0.529598 | 0.432544 | 26.543 |
| 1 | 3 | 0.540015 | 0.453626 | 40.167 |
| 2 | 3 | 0.545079 | 0.465850 | 50.277 |
| 2, broader seed neighborhood | 3 | 0.552587 | 0.472274 | 52.23 |
| 2, broader seed neighborhood | 4 | 0.556955 | 0.481996 | 61.43 |

With the broader seed neighborhood and four database refinements, the original 200-query streaming check scored family AUC1 0.540837, FDR sensitivity 0.427937, and probe fraction 0.12 in 2.08 seconds. Its peak RSS was 302,852 KiB. Adding original-query words alongside enriched-profile words did not improve that check and remains disabled. Requiring two context agreements reduced family AUC1 to 0.508486.

A separate reversal audit was derived solely from the supplied inputs: each supplied target was copied once in reverse residue order under a new identifier and marked as a decoy in a temporary, local truth table. The original 200 queries and original real-target family denominators were retained. This is a constructed development stress test, not a hidden benchmark measurement. With reverse-penalty weights 0, 1, and 2, family AUC1 was respectively 0.603348, 0.603424, and 0.602502; FDR sensitivity was 0.441255, 0.451909, and 0.459012. Reported reversed-target hits fell from 272 to 238 to 235. Wall times were 7.165, 6.766, and 6.893 seconds. Weight 1 remains the default.

Query-coverage penalties of 5, 10, 20, and 40 times the log inverse aligned fraction decreased mini family AUC1 to 0.603608, 0.592154, 0.585058, and 0.572952. They remain disabled. Penalizing later profile trials also reduced AUC1: coefficients 0.5, 1, 2, and 4 gave 0.608007, 0.607425, 0.604771, and 0.593305. That option remains disabled. A separate postprocessing experiment capped final scores relative to the initial sequence score; caps of 25–200 did not improve the original-200 family AUC1 and were not added to the runtime tool. Applying the reverse penalty to small-search profile admission gave 0.607907 and was also left disabled.

### Other measured tradeoffs

Environment overrides below used the `LANTERN_` prefix. These are historical checkpoints, not assertions that every combination has the same result in the final version.

| Output prefix | Overrides / change | Family AUC1 | Wall seconds |
|---|---|---:|---:|
| comp | composition rescaling alone | 0.456189 | 1.545 |
| complen | composition rescaling plus target length | 0.471535 | 1.451 |
| inc60 | ROUNDS=2, LENGTH=1, INCLUDE=60 | 0.544085 | 6.076 |
| inc70 | ROUNDS=2, LENGTH=1, INCLUDE=70 | 0.557937 | 5.387 |
| inc90 | ROUNDS=2, LENGTH=1, INCLUDE=90 | 0.543362 | 5.185 |
| rev05 | ROUNDS=2, LENGTH=1, REVERSE=0.5 | 0.544914 | 9.704 |
| alpha05 | ROUNDS=2, LENGTH=1, ALPHA=0.5 | 0.565594 | 5.268 |
| combo3 | ROUNDS=3, LENGTH=1, GO=11, ALPHA=0.5 | 0.596263 | 7.081 |
| round6 | ROUNDS=6, LENGTH=1, GO=11, ALPHA=0.5 | 0.597377 | 12.251 |
| b50 | MATRIX=50, ROUNDS=3 | 0.592111 | 6.578 |
| b45 | MATRIX=45, ROUNDS=3 | 0.567138 | 6.079 |
| b62a0n4 | ROUNDS=4, ANCHOR=0, NORMALIZE=1 | 0.610429 | 7.969 |
| streamnorm6 | STREAM=1, ROUNDS=3, ANCHOR=0, NORMALIZE=1, EVALUE=10, SEEDS=6, CONTEXT=0, SEEDCUT=6, UNGAPPED=26 | 0.542822 | 2.664 |
| streamweak | same, SEEDCUT=0, UNGAPPED=20, BANDCUT=35 | 0.555052 | 3.533 |

Reducing output from E <= 10 to E <= 1 on the calibrated forward checkpoint changed family AUC1 from 0.610429 to 0.608279 and probe fraction from 0.38 to 0.18. An excess-only reverse penalty preserved that checkpoint's family AUC1 at E <= 10; subtracting the entire reverse score had reduced accuracy in earlier trials.

The 6,400-query index checks used only a subset of the supplied database, not a large target collection. An early one-pass streaming check took 6.96 seconds and 407,224 KiB RSS. A byte-band optimized check with the same context-filter setting took 4.37 seconds. The later six-mask check with ungapped threshold 40 took 3.81 seconds and 672,328 KiB RSS, with 428,992 candidate pairs. These configurations have different filters; their times alone do not establish equivalent sensitivity.

## Limits

- Only CPU protein searches are supported. No nucleotide, translated, read-technology, or GPU profile is claimed.
- The 6.7-million- and 30-million-target datasets were not available and were not measured. Development index checks cannot establish their runtime, peak memory, sensitivity, or probe behavior. The block-boundary budget reduces timeout risk and can return a partial initial scan; the preliminary stages and an individual block are not preempted.
- No reference-program comparison was measured: the competing tools were unavailable and were not installed or called. No claim of beating their actual benchmark results is made.
- Seeding, high-frequency-word suppression, bands, long-protein windows, member-bank limits, and profile inclusion can miss remote homologs. The exhaustive path avoids seed misses but costs more CPU time.
- Iterated profiles and intermediate matches can propagate a mistaken alignment. Reverse penalties and capped boosts mitigate some errors, not all. Parameters were explored on a single supplied development collection; generalization is unmeasured.
- Calibration assumes that most sampled targets are unrelated to a query. The final E-values remain heuristic, especially for compositionally unusual proteins and indirect matches. A non-significant fallback hit is possible when no hit passes reporting.
- Very long alignments, heavily repeated sequences, large insertions, and unusual residue alphabets are not extensively characterized. The long-window branch was exercised with a lowered threshold on supplied sequences; biological accuracy on genuinely giant proteins was not measured because such inputs were not supplied.
- Numerical equivalence was checked for AVX-512, AVX2, and the portable path on this host. Portable/other-CPU end-to-end performance and evaluation-host behavior were not measured because only this development host was available.
- Output is limited to 4,000 hits per query. Additional true homologs beyond this budget cannot be reported.
