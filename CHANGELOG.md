# Changelog

## Unreleased

### 2026-12-18

- Stream audit results to TSV and JSON in candidate order. Publish the output directory only after closing the inputs and writing all reports and checksums.
- Compute a reference sequence's M5 digest once per audit and check each BAM against it. Use bounded file buffers on shared storage.
- Allow `--help` and `--version` without pysam. Analysis commands report a missing dependency before starting.

All 72 unit tests passed on Linux. The synthetic BAM example produced six audit files identical to those from 2.1.0, including the checksum manifest.

## [2.1.0](https://github.com/nicknameKK/FrameTrace/releases/tag/v2.1.0)

See the [validation notes](VALIDATION.md) for the published benchmarks and their limitations.
