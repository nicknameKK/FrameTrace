# FrameTrace 2.1.0 CLI reference

FrameTrace audits local sequence evidence for a specified transcript. It reads an assembly, annotations or candidate records, and existing read alignments. It writes reports into new directories and leaves the assembly unchanged. A call alone cannot establish loss of gene function.

[Installation and walkthrough in Chinese](USER_GUIDE.zh-CN.md) · [scan](#scan) · [audit](#audit) · [benchmark](#benchmark) · [Exit status](#exit-status)

## Install and check

Use Python 3.11 or newer in an isolated environment. The required runtime dependency is `pysam>=0.22`. With a local wheel, run the following from its directory.

```sh
python -m pip install ./frametrace-2.1.0-py3-none-any.whl
```

For a clean source install, unpack the source archive, change into the directory containing `pyproject.toml`, `src/` and `config/`, and run the following instead.

```sh
python -m pip install .
```

Translation table 1 is built in. For other NCBI tables, install `"biopython>=1.80"` in the environment or use `python -m pip install ".[genetic-codes]"` from source.

`frametrace --version` prints `FrameTrace 2.1.0`. The equivalent module entry point is `python -m frametrace`. Use `--help` at the top level or after a subcommand. The three subcommands are `scan`, `audit` and `benchmark`.

## Example and common behavior

In the source distribution, `python examples/smoke.py demo-run` generates a small synthetic example and runs all three steps. Start with a new directory. The commands below replay its inputs under `replay/` so the original reports remain available for comparison.

```sh
frametrace scan --fasta demo-run/assembly.fa --gff demo-run/annotation.gff3 --out-dir replay/scan
frametrace audit --fasta demo-run/assembly.fa --candidates replay/scan/candidates.tsv --bam hifi=demo-run/hifi.bam --out-dir replay/audit
frametrace benchmark --truth demo-run/truth.tsv --predictions replay/audit/audit.tsv --out-dir replay/benchmark
```

- Every subcommand requires `--out-dir DIR`. The final directory must be absent, even if empty. Missing parent directories are created. Use a fresh path for every attempt.
- Both `scan` and `audit` require `--fasta FILE` and an existing nonempty index. The default index path appends `.fai` to the FASTA filename. `--fasta-index FILE` overrides that path.
- Read TSV files with a tab-delimited CSV reader. Text is UTF-8. Keep empty fields, especially `alt`. JSON objects in TSV fields may use CSV quoting.
- Completed runs include `INPUT_MANIFEST.tsv` with roles, absolute paths, byte sizes and SHA-256 digests, `PARAMETERS.json` with software versions and run settings, `run.log` and `SHA256SUMS.txt`. The checksum list covers the other files in that output directory. Review paths before sharing. Hashing includes the input BAMs.

## scan

```text
frametrace scan --fasta FILE --gff FILE --out-dir DIR
                [--fasta-index FILE] [--translation-table INTEGER]
```

|Option|Behavior|
|---|---|
|`--gff FILE`|Required. Nine-column GFF3, plain text or a filename ending in `.gz`. Parsing stops at `##FASTA`.|
|`--translation-table INTEGER`|Default 1. A consistent transcript or CDS `transl_table` or `translation_table` attribute takes precedence. Conflicting tables cause an error.|

Use 1-based inclusive GFF3 coordinates. Set unique `ID` values on `mRNA` or `transcript` features and link CDS segments by `Parent`. Preserve strand and CDS phase. A separate downstream `stop_codon` can identify a terminal stop beyond the CDS. A phase mismatch or non-triplet length alone cannot localize an exact frameshift.

For miniprot projections, retain the `##PAF` line associated with each miniprot transcript, including its protein CIGAR (`cg`) and substitution information (`cs`). FrameTrace consumes the projection file. It does not run miniprot. A `1F` or `2F` event proposes deletion of the extra genomic bases. A `1G` or `2G` event needs an observed insertion of two or one bases, respectively, at a compatible breakpoint that restores the expected amino acid. An invalid projection is recorded for review. Summary counts alone cannot supply an exact event location.

**Outputs.** `candidates.tsv` contains localized events, sorted by contig, start and ID. `scan_unlocalized.tsv` and `scan_unlocalized.json` retain unresolved records with `reason_code`, including `splice_junction_codon`, `phase_does_not_localize_event` and `invalid_miniprot_projection`. Review both sets even if the candidate table has only its header.

### Candidate TSV

`audit` accepts a scanner output file directly or an independently prepared table. The first seven fields below are required by name.

|Field|Contract|
|---|---|
|`id`|Unique, nonempty string. Preserve it exactly through scoring. The scanner builds `chrom:start+1:kind:transcript` using a 1-based display position.|
|`chrom`|Contig name present in the FASTA and every supplied BAM.|
|`start`|Nonnegative, **0-based** forward-reference position. The reference interval is `[start, start + len(ref))`.|
|`ref`|Forward-reference sequence matching that interval. An empty interval denotes a pure insertion site.|
|`alt`|Proposed restoring sequence on the forward strand. A literal `.` means unspecified. An empty field means deletion. A specified ALT must differ from REF and contain only A, C, G or T after uppercasing.|
|`kind`|`ptc` for a premature stop or `frameshift`. For an explicit frameshift ALT the length difference must be nonzero modulo three.|
|`transcript`|Nonempty transcript identifier.|
|`strand`|Optional `+` or `-`. Missing or empty defaults to `+`. Keep REF and ALT in forward genomic orientation on both strands.|
|`metadata`|Optional JSON object. Missing or empty defaults to `{}`. Preserve translation, localization and projection fields from the scanner.|

The example's plus-strand CDS spans GFF3 bases 92–109. The internal `TAG` at bases 101–103 occupies `[100,103)`. The first eight fields are shown here.

```tsv
id	chrom	start	ref	alt	kind	transcript	strand
ptc:101:ptc:t	ptc	100	TAG	.	ptc	t	+
```

Reads support `TCG`. The minimal allele key `ptc:101:A>C` uses the **0-based** changed position 101, the second base of the codon. The 101 in the candidate ID is the **1-based** first base. Use the table fields for coordinates.

For a contiguous PTC with unspecified ALT, a restoring codon must differ at one base, translate to a sense residue and satisfy any specific expected amino acid. A tied strongest restoration has no unique winner. A generic frameshift with unspecified ALT cannot infer a restoration without valid G projection context. Explicit short frameshift feature records may carry `assembly_lof_validated=false`. Such records remain ineligible for LOF and rescue votes until the underlying hypothesis is independently established. Supply a documented transcript-specific hypothesis when preparing candidates yourself.

## audit

In the development source, `audit` keeps the candidate list in memory and writes each result to TSV and JSON in input order. It checks every BAM against the reference and reuses a computed reference M5 digest across BAMs in that run. The parent directory needs room for the full report set. The final directory appears after all reports and checksums have been written.

```text
frametrace audit --fasta FILE --candidates TSV --bam PLATFORM=FILE --out-dir DIR
                 [--bam PLATFORM=FILE ...] [--fasta-index FILE]
                 [--baseline-depth PLATFORM=DEPTH ...] [--config TOML]
```

|Option|Behavior|
|---|---|
|`--candidates TSV`|Required. See [Candidate TSV](#candidate-tsv).|
|`--bam PLATFORM=FILE`|Required at least once. Each platform name is allowed once. Reusing the same file for two platforms fails validation.|
|`--baseline-depth PLATFORM=DEPTH`|Optional, repeat once per supplied platform. Values must be positive and finite. Use comparable single-copy depth from the same reference and read pool, for example `hifi=42.5`. Omission disables the depth-ratio check for that platform.|
|`--config TOML`|Optional complete replacement configuration. The default lookup checks the source tree's `config/defaults.toml` then `share/frametrace/defaults.toml` under the active Python prefix. Copy the full file before changing it. The program records the configuration and its digest.|

### Alignment requirements

Use coordinate-sorted BAMs aligned to the same assembly from the same sample. Provide BAI or CSI indexes named `sample.bam.bai`, `sample.bai`, `sample.bam.csi` or `sample.csi`. All listed sequence lengths must match the FASTA. Illumina inputs require the complete sequence dictionary and a coordinate sort declaration. Long-read inputs must cover every candidate contig in their dictionary. Supplied `@SQ M5` values are checked across Illumina sequences and on long-read candidate contigs. Verify reference identity and sample provenance independently.

|Platform|Role and competition evidence|
|---|---|
|`hifi`|HiFi genomic DNA. A polishing-error call requires a HiFi restoration vote.|
|`ont`|Nanopore genomic DNA. Can contribute a DNA genotype or corroborate HiFi restoration.|
|`illumina_wgs`|Genomic fragments. Each evaluated primary mate needs observable competition evidence. Comparable `AS/XS` takes precedence. Otherwise the code uses `s1/s2` or scored secondary alignments. With no comparable scores and no XS, a nonempty `XA` list counts as competition. Missing evidence raises an error.|
|`illumina_rnaseq`|Auxiliary expression evidence. Use distinct read groups and library IDs. A unique vote requires `NH=1`. Alignments skipping the window are excluded. RNA alone yields an unresolved call. Lack of expression or discordance cannot reverse a supported DNA LOF or heterozygous call.|

Keep secondary alignments and scoring tags. For minimap2, retain `--secondary=yes` and positive `-N`. `--eqx` is useful, and CIGAR `M` is supported. Recorded disabling of secondary alignments can trigger rejection. For long reads, `s2/s1` or secondary-to-primary `AS` ratios of at least 0.95 establish competition. If neither is observable, inspect `competition_unobservable`. A missing signal cannot establish unique mapping.

DNA fragments are grouped by QNAME, RNA by library and QNAME. Keep names unique between distinct molecules. Overlapping mates contribute at most one vote. At least one qualified mate must span the full window. A contradictory partial mate can make a fragment noisy.

### Default decision checks

Counts are per platform. Strand pairs are ordered forward, reverse. `called_depth = lof + rescue + other` and `raw_anchored_depth = called_depth + noisy`. The number of raw molecules used for mapping checks is measured before these anchor and allele filters.

|Check|Default behavior|
|---|---|
|Mapping|Minimum MAPQ 30. MAPQ 255 is unknown except for RNA with `NH=1`. With at least 10 raw molecules, low or unknown MAPQ fraction ≥30% or competing fraction ≥20% flags ambiguity. A raw-to-baseline ratio ≥1.80 independently flags elevated depth.|
|Window|Each flank spans 10 bp. Per-flank edit budgets are 1 for HiFi and Illumina, 3 for ONT. Core and adjacent 2 bp require Q5 on long reads and Q10 on Illumina. An N in the core or within the 20 bp gap context can block classification.|
|Depth and noise|Each participating DNA platform needs ≥20 called molecules with ≥5 per strand. The noise fraction among anchored molecules is capped at 10% for HiFi and Illumina and 30% for ONT. Restoration checks also apply to supplied RNA.|
|LOF and heterozygosity|LOF requires ≥90% overall and ≥80% per strand. Heterozygosity requires both alleles at 25–75%, ≥90% combined, ≥6 votes each and ≥2 each per strand, two-sided Fisher p ≥0.01 and strand allele-fraction difference ≤0.25.|
|Restoration|HiFi and Illumina require ≥95% overall and ≥90% per strand, or 90% and 85% in homopolymers. ONT requires 85% and 80%, or 75% and 70% in homopolymers, LOF fraction ≤10%, and a rescue margin ≥0.50 over the strongest alternative.|
|Bilateral LOF veto|Blocks an error call on HiFi or Illumina with ≥3 LOF votes, ≥1 per strand and ≥5% of calls. ONT requires ≥4, ≥2 per strand and ≥10%.|
|HiFi confidence bounds|For a polishing error, the one-sided exact 95% LOF upper bound among called molecules must be ≤10%. Even zero LOF votes need 29 calls. The bound for all non-restorations among anchored molecules, including noise, must be ≤15% or ≤20% in a homopolymer.|
|HiFi alone|Polishing errors additionally require ≥35 calls. Single-platform error calls in homopolymers (length ≥5) are disabled by default. The 35-call gate does not govern LOF or heterozygous calls.|

With HiFi and ONT, `thresholds.ont_long_hp_policy` defaults to `require_agreement`. The experimental `conflict_veto_only` setting can waive an inconclusive ONT vote from homopolymer length 5. Depth, noise, explicit conflict and veto checks remain active. The separate `thresholds.single_platform_hifi_allow_homopolymer` option defaults to `false`. Record any deviations when comparing runs.

### Three safeguards in 2.1

1. **Exact local haplotypes.** Each distinct ambiguous window sequence is checked separately, including smaller clusters. Inspect `local_exact_veto` and `local_exact_hits`.
2. **Shared flanking indels.** Independent sequence differences can split the first set of clusters. The program also tests each insertion or deletion after left normalization within its flank. Inspect `local_event_veto` and `local_event_hits`. One molecule may support several events. Never sum counts across event signatures.
3. **Anchor geometry.** Let `spanning = qualified_non_competing - non_spanning`. The edit rate is `anchor_edit_failed / spanning`. The structural rate is `(anchor_edit_failed + anchor_residual + non_spanning_clipped) / (spanning + non_spanning_clipped)`. Either rate above 25% blocks an error call. An undefined rate is `null`. Ordinary short ends do not dilute either rate.

For either recurrence test, HiFi and Illumina require ≥3 molecules, ≥1 per strand and ≥5% of calls, or ≥15% of all calls on one strand. ONT requires ≥4, ≥2 per strand and ≥15%, or ≥25% of all calls on one strand. The denominator is all called molecules in the corresponding window. Recurrence indicates ambiguity. It does not establish an independent biological haplotype.

For reduced miniprot G windows, review `details.original_windows` as well as `details.platforms`. Blocking signals from the original window remain active. Raw evidence is available in `platform_evidence`, including `original_window` where applicable.

### Audit results

`audit.tsv` and `audit.json` contain one record per candidate. Alongside the input fields, inspect `label`, `reason_code`, `subtype`, `homopolymer_length`, `details` and `platform_evidence`. `details.policy_block` can distinguish a policy threshold such as `SINGLE_PLATFORM_HIFI_MIN_DEPTH` from other causes of `LOW_EFFECTIVE_DEPTH`.

|Label|Meaning|
|---|---|
|`CONFIRMED_TRUE_LOF`|DNA supports the assembly's disruptive allele for this transcript.|
|`HETEROZYGOUS_LOF`|DNA supports balanced disruptive and restoring alleles.|
|`ASSEMBLY_POLISHING_ERROR`|The checks support an exact restoration. Review before any downstream editing.|
|`PLATFORM_DISCORDANT_UNRESOLVED`|Abstention due to conflicting calls or alleles.|
|`AMBIGUOUS_PARALOG_OR_MAPPING`|Abstention due to mapping or depth ambiguity.|
|`INSUFFICIENT_EVIDENCE_UNRESOLVED`|Abstention due to insufficient, noisy or locally ambiguous evidence, or a policy block.|

## benchmark

```text
frametrace benchmark --truth TSV --predictions TSV --out-dir DIR [--allow-scan-misses]
```

`--truth` requires `id` and `expected_label`. Leave the label empty for unknown truth. `--predictions` requires `id` and a nonempty `label`. Optional `reason_code` is retained. Use the six labels above. Each file requires unique, nonempty IDs. Matching is by exact ID only. Establish equivalent sites and independent truth before scoring.

```tsv
id	expected_label
ptc:101:ptc:t	ASSEMBLY_POLISHING_ERROR
```

- `site_scores.tsv` covers the union of IDs with `AGREE`, `DISAGREE`, `MISSING_PREDICTION` or `UNKNOWN_TRUTH`. An absent prediction takes precedence. Predictions without a known truth label count as unknown truth.
- `confusion.tsv` covers labeled truth rows, including missing predictions. The flag `--allow-scan-misses` changes exit status only. Missing predictions stay in the report.
- `metrics.json` reports numerators, denominators, rates and two-sided Wilson 95% intervals. A zero denominator yields `null` for both rate and interval.

|Metric|Numerator / denominator|
|---|---|
|`false_error_rate`|Predicted polishing errors among truth rows labeled `CONFIRMED_TRUE_LOF` or `HETEROZYGOUS_LOF` / all such rows, including abstentions and misses|
|`false_error_rate_by_truth`|The same calculation separately for each LOF label|
|`assembly_error_recall`|Correct polishing-error calls / all polishing-error truth rows|
|`abstention_rate`|The three abstention labels / all emitted predictions, including unknown truth|
|`abstention_rate_by_truth`|Abstentions / emitted predictions within each known truth label|

Interpret FER with `missing_predictions`, abstention rates, and the number and independence of truth sites. The scorer operates on rows and cannot certify truth, resolve linked transcripts or establish independence. For the example, recall is 1/1 and the FER denominator is zero. The synthetic run measures pipeline behavior. Real-world FER requires independently established LOF truth.

## Exit status

|Code|Meaning|
|---|---|
|`0`|Normal completion, help or version display. Successful processing can include no candidates, unresolved predictions or label disagreements.|
|`2`|Argument error, pre-existing output directory, or a handled input, configuration or I/O error. Check standard error. A failed attempt may leave partial files.|
|`2` after scoring|At least one truth ID lacks a prediction. The reports have already been written. Use `--allow-scan-misses` for planned end-to-end evaluation where missing predictions are expected. In that case the completed evaluation returns `0`.|

Treat any other nonzero status as a failed execution and inspect the diagnostic output before using the files.
