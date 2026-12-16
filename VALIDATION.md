# Validation scope

The source release pins the seven Python modules and default configuration in `benchmarks/tier1/phase21.sha256`. The release tooling, documentation and isolated installation checks live outside that scientific core.

## Reproduce the tests

From an extracted source tree, activate a virtual environment with the package installed and run the following commands. Use an empty output path each time.

```sh
python -m unittest discover -s tests -v
python examples/smoke.py demo-run
python tests/synthetic_run.py synthetic
python tests/phase2_cli_run.py orthogonal
```

For an additional projection integration test install miniprot 0.18-r281 separately and run `python tests/miniprot_real.py projection "$(command -v miniprot)" --homopolymer-g`. The fixtures are synthetic. Some test names identify the patterns that motivated a regression. No study reads are packaged.

## Verify the release

From the source directory on Linux, run `sha256sum -c benchmarks/tier1/phase21.sha256` to check the eight scientific files. The default configuration and the seven modules are identical to the frozen 2.1.0 implementation. The public regression tests use descriptive names for synthetic scenarios.

To build both distribution formats from a clean checkout with Python 3.11+, run the following in a dedicated virtual environment.

```sh
python -m pip install build "setuptools>=77.0.3" wheel
python build_dist.py
```

The build script verifies the MIT license and the frozen files, then compares two builds from separate directories in the same environment. Checksums for the resulting archives appear in `dist/SHA256SUMS.txt`.

## Scope of the claims

- Tests check fixed decision rules, reporting, rejected inputs, mapping and local haplotype ambiguity, platform-specific evidence and predicted coding consequences.
- Independent discovery and validation molecules do not eliminate systematic errors shared by a sequencing platform. Do not treat a single-platform provisional candidate, a synthetic mixture, or a readout used for selecting the truth set as independently verified natural loss of function.
- The real-data false-error rate for this release is **unavailable** until an independently confirmed set of biological loss-of-function events is evaluated. A synthetic zero-error count cannot establish zero risk.
- A benchmark against independently prepared truth must account for missing predictions, abstentions and decisions separately. Report the number of truth events, scoreable predictions, decisions and errors. A missing denominator is unavailable.
- No human diagnostic or automatic genome-editing use is claimed. Inspect gene models, alternative transcripts, synteny, local haplotypes, copy number and competing mappings independently.

## Sharing and reproduction

A successful CLI run emits parameters, an input manifest, a run log and SHA-256 checksums. Output manifests and aligner headers may contain local paths and identifiers. Review them before sharing. Keep the original checksums with the archived run and describe any redaction of public copies.
