# shahcompbio/bambu-nf

[![GitHub Actions CI Status](https://github.com/shahcompbio/bambu-nf/actions/workflows/ci.yml/badge.svg)](https://github.com/shahcompbio/bambu-nf/actions/workflows/ci.yml)
[![GitHub Actions Linting Status](https://github.com/shahcompbio/bambu-nf/actions/workflows/linting.yml/badge.svg)](https://github.com/shahcompbio/bambu-nf/actions/workflows/linting.yml)[![Cite with Zenodo](http://img.shields.io/badge/DOI-10.5281/zenodo.XXXXXXX-1073c8?labelColor=000000)](https://doi.org/10.5281/zenodo.XXXXXXX)
[![nf-test](https://img.shields.io/badge/unit_tests-nf--test-337ab7.svg)](https://www.nf-test.com)

[![Nextflow](https://img.shields.io/badge/nextflow%20DSL2-%E2%89%A524.04.2-23aa62.svg)](https://www.nextflow.io/)
[![run with conda](http://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)
[![Launch on Seqera Platform](https://img.shields.io/badge/Launch%20%F0%9F%9A%80-Seqera%20Platform-%234256e7)](https://cloud.seqera.io/launch?pipeline=https://github.com/shahcompbio/bambu-nf)

## Introduction

**shahcompbio/bambu-nf** is a Nextflow DSL2 bioinformatics pipeline for long-read (ONT) transcript discovery, assembly, and quantification using [Bambu](https://github.com/GoekeLab/bambu). It accepts aligned BAM or CRAM files (automatically converting CRAM to BAM when needed), optionally filters reads and generates read QC with NanoPlot/MultiQC, and supports single-sample assembly, multi-sample merged assembly + quantification, and quantification-only (`--quant_only`) modes with optional prebuilt Bambu annotation objects (`--annotations`).

1. CRAM to BAM conversion ([`samtools view`](https://www.htslib.org/)) when CRAM inputs are provided
2. Optional read filtering by MAPQ, read length, and accessory chromosomes ([`samtools view`](https://www.htslib.org/)) and Bambu read-class generation
3. Post-filtering read QC ([`NanoPlot`](https://github.com/wdecoster/NanoPlot))
4. Transcript discovery and/or quantification ([`Bambu`](https://github.com/GoekeLab/bambu)) in single-sample, multi-sample merge, or `--quant_only` mode
5. Filtering for full-length detected transcripts (`detected_transcripts.gtf`)
6. Aggregate QC and software version reporting ([`MultiQC`](http://multiqc.info/))

## Usage

> [!NOTE]
> If you are new to Nextflow and nf-core, please refer to [this page](https://nf-co.re/docs/usage/installation) on how to set-up Nextflow. Make sure to [test your setup](https://nf-co.re/docs/usage/introduction#how-to-run-a-pipeline) with `-profile test` before running the workflow on actual data.

First, prepare a samplesheet (`samplesheet.csv`) with `sample`, `bam` (`.bam` or `.cram`), `bai` (`.bai` or `.crai`), and optionally `rcFile` (`.rds` from a previous Bambu run when using `--skip_preprocessing`):

```csv
sample,bam,bai
SAMPLE1,/path/to/sample1.bam,/path/to/sample1.bam.bai
SAMPLE2,/path/to/sample2.cram,/path/to/sample2.cram.crai
```

Run transcript discovery and quantification:

```bash
nextflow run shahcompbio/bambu-nf \
   -profile <docker/singularity/.../institute> \
   --input samplesheet.csv \
   --fasta genome.fa \
   --gtf annotation.gtf \
   --outdir <OUTDIR>
```

Run quantification-only mode with optional prebuilt Bambu annotations (`annotations.rds`):

```bash
nextflow run shahcompbio/bambu-nf \
   -profile <docker/singularity/.../institute> \
   --input samplesheet.csv \
   --fasta genome.fa \
   --annotations annotations.rds \
   --quant_only \
   --skip_preprocessing \
   --skip_qc \
   --outdir <OUTDIR>
```

> [!WARNING]
> Please provide pipeline parameters via the CLI or Nextflow `-params-file` option. Custom config files including those provided by the `-c` Nextflow option can be used to provide any configuration _**except for parameters**_; see [docs](https://nf-co.re/docs/usage/getting_started/configuration#custom-configuration-files).

## Credits

shahcompbio/bambu-nf was originally written by Asher Preska Steinberg.

We thank the following people for their extensive assistance in the development of this pipeline:

<!-- TODO nf-core: If applicable, make list of people who have also contributed -->

## Contributions and Support

If you would like to contribute to this pipeline, please see the [contributing guidelines](.github/CONTRIBUTING.md).

## Citations

<!-- TODO nf-core: Add citation for pipeline after first release. Uncomment lines below and update Zenodo doi and badge at the top of this file. -->
<!-- If you use shahcompbio/bambu-nf for your analysis, please cite it using the following doi: [10.5281/zenodo.XXXXXX](https://doi.org/10.5281/zenodo.XXXXXX) -->

<!-- TODO nf-core: Add bibliography of tools and data used in your pipeline -->

An extensive list of references for the tools used by the pipeline can be found in the [`CITATIONS.md`](CITATIONS.md) file.

This pipeline uses code and infrastructure developed and maintained by the [nf-core](https://nf-co.re) community, reused here under the [MIT license](https://github.com/nf-core/tools/blob/main/LICENSE).

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
