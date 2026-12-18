# FrameTrace 2.1.0

A read-only command-line auditor for suspected coding frameshifts and premature stops in genome assemblies. FrameTrace compares molecule-level DNA support, coding-frame recovery and local homopolymers. Every supplied candidate gets one of six decisions, including explicit abstentions. Input sequences are never polished or rewritten.

[中文使用指南](docs/USER_GUIDE.zh-CN.md) · [CLI reference](docs/CLI_REFERENCE.md) · [Validation and limits](VALIDATION.md) · [Changelog](https://github.com/nicknameKK/FrameTrace/blob/main/CHANGELOG.md)

## Install

Clone the repository and enter the project directory before installing. A wheel and a source archive are also available on the [v2.1.0 release page](https://github.com/nicknameKK/FrameTrace/releases/tag/v2.1.0).

```sh
git clone https://github.com/nicknameKK/FrameTrace.git
cd FrameTrace
```

Use Linux and a dedicated Python 3.11+ environment. The runtime dependency is pysam ≥0.22. Biopython is optional for nonstandard genetic codes. The example uses synthetic reads only and needs no external aligner.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install .
frametrace --version
python examples/smoke.py demo-run
```

For the prebuilt wheel use `python -m pip install frametrace-2.1.0-py3-none-any.whl` in that environment. The smoke script is in the source distribution. It creates a small assembly, a GFF3 annotation and an indexed HiFi BAM, then runs all three commands. The expected synthetic call is `ASSEMBLY_POLISHING_ERROR`. The example contains no validated biological loss of function. The false-error rate is unavailable until independent natural loss-of-function controls have been evaluated.

## Audit your candidates

```sh
frametrace scan --fasta assembly.fa --gff projection.gff3 --out-dir run/scan
frametrace audit --fasta assembly.fa --candidates run/scan/candidates.tsv \
  --bam hifi=sample.bam --out-dir run/audit
frametrace benchmark --truth truth.tsv --predictions run/audit/audit.tsv \
  --out-dir run/score
```

Each output directory must be new. Use coordinate-sorted, indexed alignments on the full reference. Keep competing alignments and score tags. For a single-copy depth check, supply a separately estimated raw molecule baseline with `--baseline-depth hifi=DEPTH`. See the reference for other platforms, candidate coordinates, score denominators and optional scan-miss handling. The auditor reads the complete inputs for provenance hashes, so plan for sequential I/O on large files.

## Interpret a result

| Decision | Interpretation |
|---|---|
| `CONFIRMED_TRUE_LOF` | Reads support the specified disruptive sequence |
| `HETEROZYGOUS_LOF` | Reads support both disruptive and restoring alleles |
| `ASSEMBLY_POLISHING_ERROR` | Evidence passes the configured restoration and safety criteria |
| `PLATFORM_DISCORDANT_UNRESOLVED` | Platforms disagree |
| `AMBIGUOUS_PARALOG_OR_MAPPING` | Mapping or copy number complicates the call |
| `INSUFFICIENT_EVIDENCE_UNRESOLVED` | Evidence or policy does not permit adjudication |

Inspect the reason codes, raw and callable depth, strand counts and allele details before interpreting a call. A supported coding disruption does not establish a gene's functional phenotype. A withheld call or a scan miss does not establish an intact gene.

## License

[MIT](LICENSE) · Copyright (c) 2026 KAI XIA
