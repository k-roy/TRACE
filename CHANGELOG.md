# Changelog

All notable changes to TRACE will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- `CITATION.cff`, so the repository carries machine-readable citation metadata. Its `version` and
  `commit` fields name the tagged commit `v8-nns-remap-20261031` (`4279260`) used for the published
  whole-genome-sequencing analyses, not the `v0.7.0` release commit. No DOI is asserted, because none
  exists yet.
- README, *Citation*: a *Which version you have, and which version produced the published figures*
  section. `4279260` is a strict ancestor of `v0.7.0`, and `trace_crispr/wgs/` is the identical git
  tree object at both commits, so a `v0.7.0` install carries the analysis code unchanged. The section
  also records that the in-tree `__version__` at `4279260` reads a stale `0.6.3`, and that `v0.7.0`
  raised the Python floor to `>=3.10`.

Documentation only. No module, test or packaging behaviour changes.

## [0.7.0] - 2026-11-05

First release carrying the WGS modules (`trace_crispr.wgs`: bc1_consensus, sv_plasmid, donor_outcome, reconcile, local realignment, target-level calls) that magestic's `[wgs]` extra calls. Python 3.9 is dropped (`requires-python >=3.10`); 0.6.3 on PyPI predates all of this.

### Added

- **WGS editing-outcome backend (`trace_crispr.wgs`)** — extends TRACE from
  amplicon data to whole-genome sequencing of pooled MAGESTIC libraries, ported
  from Shengdi Li's MAGESTIC-SCORE pipeline with bit-for-bit parity tests against
  the reference outputs:
  - `donor_outcome` — four-Levenshtein bucketing of donor-window variants into
    designed / synthetic-error / spontaneous, aggregated to a per-sample editing
    outcome.
  - `sv_plasmid` — donor-template / plasmid / chimeric read filtering and
    structural-variant detection on a combined (genome + plasmid + integrated-
    plasmid) reference: `clean_donor_reads` writes the per-sample fragment-count
    table and a cleaned BAM; `detect_plasmid_integration` counts reads spanning
    the genome↔integration junctions; `one_read_inside_large_deletion` flags
    mate-geometry large deletions. The donor-read filter (`--dup-mode parity`)
    reproduces the reference pipeline's fragment counts exactly.

## [0.6.3] - 2026-03-20

### Fixed

- **DONOR_CAPTURE misclassification bug**: Fixed critical bug where designed insertion-based HDR edits were incorrectly classified as DONOR_CAPTURE. The `detect_donor_capture()` function now builds the expected donor signature and distinguishes between:
  - Expected HDR insertions (part of the designed edit) -> classified as HDR
  - Extra donor sequence beyond the design -> classified as DONOR_CAPTURE

  This fix is essential for datasets with insertion-based HDR edits (e.g., EMX1 retron editing). Previously, reads with the correct designed insertion were being flagged as donor capture instead of HDR, leading to artificially low HDR rates and inflated donor capture rates.

## [0.6.2] - 2026-03-20

### Fixed

- **Insertion-based HDR detection**: Fixed fragmented insertion detection caused by Smith-Waterman alignment. Added `consolidate_donor_insertions()` function that merges fragmented insertions within 10bp of each other. This resolves issues where insertion-based edits (like EMX1 10bp insertion) were split into multiple smaller insertions and not properly detected as HDR.

- **Flexible insertion matching**: Updated insertion matching logic to use position tolerance (±5bp) and substring matching. Read insertions that are subsets of expected insertions (or vice versa) are now correctly classified as donor-encoded.

## [0.6.1] - 2026-03-18

### Fixed

- Package metadata and documentation updates from audit.

## [0.6.0] - 2026-03-18

### Fixed

- **Homology arm calculation**: Fixed off-by-one error in right homology arm length calculation. Now correctly accounts for multi-base edits (deletions, insertions) when determining the end of the edit region.

- **UMI deduplication quality bias**: Changed from sum-based quality scoring to mean quality per base. Previously, longer reads were favored over shorter high-quality reads during UMI deduplication.

- **R1/R2 read count validation**: Added explicit validation that paired-end FASTQ files have matching read counts. Mismatched files now raise a clear error instead of silently processing corrupted data.

- **Batch processing silent failures**: Preprocessing failures are now explicitly logged with warnings, and affected samples are flagged with `preprocessing_failed=True` in the output. A summary of failed samples is logged at the end of batch processing.

- **Malformed FASTQ handling**: Added validation for FASTQ format (4 lines per record, proper `+` separator). Malformed files now raise descriptive errors.

- **Empty sequence validation**: Needleman-Wunsch and Smith-Waterman alignment functions now raise `ValueError` for empty input sequences instead of returning empty alignments.

### Added

- **FDR correction `use_total_tests` parameter**: Optional conservative FDR correction that uses total tests (including NaN) instead of only valid tests. Default behavior unchanged.

- **`strict` mode for sample key loading**: New `strict=True` parameter in `load_sample_key()` raises exceptions for validation errors (missing files, etc.) instead of just logging warnings.

- **Support for USEARCH/VSEARCH count format**: Pre-collapsed FASTQs with `;size=N` headers (USEARCH format) are now supported in addition to `;count=N` (TRACE format).

- **`preprocessing_failed` and `preprocessing_error` fields**: `CollapsedSample` dataclass now tracks preprocessing failures for downstream QC.

### Changed

- **README overhaul**: Comprehensive documentation update reflecting all 12 classification categories, NHEJ/MMEJ distinction, output columns, and CLI commands. Removed outdated "MIXED" category documentation.

### Documentation

- Added complete classification category reference with biological descriptions
- Documented NHEJ vs MMEJ microhomology-based classification
- Added full output column reference table
- Added CLI commands reference table

## [0.4.0] - 2026-02-20

### Added

- **Multi-reference alignment classifier** (`trace_crispr.core.multi_ref_classifier`): Classify reads by aligning to a FASTA containing WT + all HDR variants. Provides accurate HDR_PERFECT vs HDR_IMPERFECT distinction with configurable mismatch thresholds.

- **Multi-reference FASTA builder** (`trace_crispr.utils.multi_ref_builder`): Build full-length HDR amplicons from short donor templates using homology arm alignment. Automatically detects anchor sequences and expands templates to full amplicon length.

- **Alignment-only classification mode**: Now the default! Pure alignment-based classification using multi-reference FASTA. More accurate than k-mer classification, especially for experiments with many similar barcodes. Set `alignment_only=False` to use legacy k-mer mode.

- **Global sequence deduplication** with `min_global_count` filter: Remove singleton sequences (likely sequencing errors) across all samples before classification. Reduces false positives and speeds up processing.

- **Primary-only alignment flags** for BWA, BBMap, and minimap2: Suppress secondary alignments when aligning to multi-reference FASTA. Ensures each read gets exactly one best alignment per reference.

- **EditingTemplate data model** (`trace_crispr.core.models`): Structured representation of HDR templates with barcode, homology arms, and full sequence.

### Changed

- **BREAKING**: `alignment_only` parameter now defaults to `True`. Use `alignment_only=False` for legacy k-mer mode.
- BBMap subprocess handling: Redirect stderr to /dev/null to prevent pipe buffer deadlock on large verbose output.

### Fixed

- Version mismatch between `__init__.py` (was 0.2.0) and `pyproject.toml` (was 0.3.1).

## [0.3.1] - 2026-02-17

### Added

- 3-pass UMI detection algorithm for improved merge rates on weak-signal libraries (35% → 92.5% improvement).
- Barcode-style template auto-detection and optimized k-mer generation for better discrimination.
- Multi-template batch processing with global sequence deduplication (~100x faster than per-sample processing).
- CRISPResso2 optional validation dependency for result comparison.

## [0.3.0] - 2026-02-10

### Added

- Multi-HDR template support for barcode screening experiments.
- `trace multi-template` command for batch processing.
- `trace generate-templates` and `trace generate-manifest` helper commands.

## [0.2.0] - 2026-01-20

### Added

- Flexible input: DNA sequences directly or FASTA file paths.
- Large edit support (insertions up to 50+ bp).
- K-mer classification with auto-sizing for improved sensitivity.

## [0.1.0] - 2026-01-12

### Added

- Initial release.
- Triple-aligner consensus (BWA-MEM, BBMap, minimap2).
- Automatic PAM/cleavage site detection for Cas9 and Cas12a.
- UMI-based and position-based PCR deduplication.
- Classification of WT, HDR, NHEJ, and large deletion outcomes.
