# shahcompbio/bambu-nf: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## 1.2.0 - [2026-12-06]

### `Added`

- Support for CRAM inputs (automatically converted to BAM via `CRAM_TO_BAM` / `samtools view`)
- Optional prebuilt Bambu annotations RDS support via `--annotations` to skip per-sample `prepareAnnotations()`
- Automatic staging of FASTA `.fai` index into `BAMBU_ASSEMBLY` with `Rsamtools::indexFa()` fallback
- Pipeline stub `nf-test` suite covering single-sample, multi-sample merge, and single-sample `--quant_only` (BAM and CRAM + `--annotations`)

### `Fixed`

- Single-sample `--quant_only` routing in `workflows/bambu.nf` (no longer enters `BAMBU` discovery or `SEQUANT_MERGE`)
- `Rsamtools::FaFile` wrapping and `--yieldsize` coercion in `bin/transcript_assembly.R`
- Nextflow 26 `publishDir` closure compatibility across local modules
- `nf-core` lint (`assets/multiqc_config.yml`) and `pre-commit` formatting checks

## 1.1.1 - [2025-07-28]

Bug fix for filtering for detected transcripts for single samples

## 1.1.0 - [2025-07-27]

Updates to perform QC post-filtering; make filtering the default pre-assembly

### `Added`

- Perform QC with nanostats post-filtering
- filter reads pre-assembly as default behavior
- quant only mode
- merge only mode

## 1.0.0 - [2025-05-27]

Initial release of shahcompbio/bambu-nf, created with the [nf-core](https://nf-co.re/) template.

### `Added`

- Transcript assembly & quant with bambu
- Flags to pre-filter reads before assembly on read length & mapq (useful for samples with inadequate QC)
- Flags to pre-filter reads on accessory chromosomes (can sometimes cause issues for Bambu)
- Flag to adjust NDR in bambu
