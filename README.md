# resistogrid

`resistogrid` pivots long-format TSV outputs from [NCBI AMRFinder](https://github.com/ncbi/amr) and [Pathogen Detection](https://www.ncbi.nlm.nih.gov/pathogens/) into clean, sample-by-gene matrices.

Many Laboratory Information Management Systems (LIMS) require structured binary matrix inputs (0/1 indicating presence or absence) to process and store Antimicrobial Resistance (AMR) detection results automatically. `resistogrid` bridges the gap between raw bioinformatic tool outputs and LIMS ingestion pipelines by resolving gene families and exporting standardized matrices.

## Installation

```bash
pip install resistogrid
```

```bash
conda install -c bioconda resistogrid
```

For local development or installing directly from the repository:

```bash
git clone https://github.com/erinyoung/resistogrid.git
cd resistogrid
pip install .
```

## Quick Start

### Basic LIMS Binary Export
```bash
resistogrid -f sample1.tsv sample2.tsv -o lims_amr_matrix.tsv -m binary
```

### Filter & Add Gene Family Hierarchy
```bash
resistogrid -f data/amrfinder_results/ \
  -o processed_matrix.tsv \
  -m binary \
  -r \
  --hierarchy-counts \
  --element-type AMR \
  --min-cov 90.0 \
  --min-ident 95.0
```

### Update Embedded NCBI Gene Hierarchy

Download and optimize the latest NCBI ReferenceGeneHierarchy lookup table from the NCBI FTP server (defaults to package data at `src/resistogrid/data/ncbi_hierarchy.csv` and updates `ncbi_version.txt`).

```bash
resistogrid --update-db
```

To write `ncbi_hierarchy.csv` (and `ncbi_version.txt`) to a custom directory instead specify an output directory with `-u`.

```bash
resistogrid -u /path/to/hierarchy_dir
```

### Generate Sankey Flow Table (Requires `-r`)
```bash
resistogrid -f data/*.tsv -o matrix.tsv -r --sankey-out sankey_links.tsv
```

## Hierarchical Matrix Output Structure
When using `-r/--add-hierarchy` (and optionally `--hierarchy-counts`), `resistogrid` appends family summary columns alongside gene columns:

| Sample | blaOXA-181 | blaOXA-48 | blaOXA-48_genes | blaOXA-48_count |
| :--- | :---: | :---: | :--- | :---: |
| Sample_01 | 1 | 1 | blaOXA-181 | 1 |
| Sample_02 | 0 | 0 | | 0 |

## Python API Usage

`resistogrid` can be called directly from Python using `convert_files()` with an `argparse.Namespace`, either writing an output file or returning the pivoted pd.DataFrame in memory

```python
from argparse import Namespace
from pathlib import Path
from resistogrid.converter import convert_files

args = Namespace(
    output=None,
    sankey_out=None,
    key_file=None,
    matrix_value="binary",
    gene_filter=None,
    add_hierarchy=True,
    hierarchy_counts=True,
    element_type=["AMR"],
    scope=None,
    method=None,
    min_target_len=None,
    min_ref_len=None,
    min_cov=90.0,
    min_ident=95.0,
    min_aln_len=None,
    pd_genotypes=["amr"],
    pd_match_types=None,
    pd_id_col=None,
)

matrix = convert_files(
    [Path("data/sample1.tsv"), Path("data/sample2.tsv")],
    args,
    write_output=False,
)
```

For lower-level control or in-memory DataFrame workflows, compose the pipeline modules directly:
- `process_amrfinder_files(files, parsed_args)` and `process_pathogen_detection_files(files, parsed_args)` will parse, filter, and pivot inputs into sample-by-gene DataFrames
- `combine_matrices(frames, matrix_value=...)` will merge matrices and normalize missing cells
- `add_hierarchy_columns(matrix, ...)` will append `family`, `_genes`, and (optional) `_count` columns
- `build_sankey_df(matrix, ...)` will build the 3-column (Sample, Family, Gene) edge DataFrame without writing to disk   

## CLI Reference

```output
usage: resistogrid [-h] [-v] [-q | -d] [-u [DIR]] [-f FILES [FILES ...]] [-o OUTPUT] [--sankey-out SANKEY_OUT] [-k KEY_FILE]
                   [-m {detected,binary,identity,coverage,count}] [-g GENE_FILTER [GENE_FILTER ...]] [-r] [--hierarchy-counts]
                   [--element-type ELEMENT_TYPE [ELEMENT_TYPE ...]] [-s {core,plus}] [--method METHOD [METHOD ...]] [--min-target-len MIN_TARGET_LEN]
                   [--min-ref-len MIN_REF_LEN] [--min-cov MIN_COV] [--min-ident MIN_IDENT] [--min-aln-len MIN_ALN_LEN]
                   [-p {amr,amr-core,virulence,stress,all} [{amr,amr-core,virulence,stress,all} ...]]
                   [--pd-match-types {COMPLETE,POINT,HMM,PARTIAL,PARTIAL_END_OF_CONTIG,INTERNAL_STOP,MISTRANSLATION} [{COMPLETE,POINT,HMM,PARTIAL,PARTIAL_END_OF_CONTIG,INTERNAL_STOP,MISTRANSLATION} ...]]
                   [--pd-id-col PD_ID_COL]

Pivot NCBI AMRFinder/AMRFinderPlus and Pathogen Detection outputs into tidy sample x gene matrices.

options:
  -h, --help            show this help message and exit
  -v, --version         Show program's version number and exit.
  -q, --quiet           Suppress informational messages (only show warnings and errors). (default: False)
  -d, --debug           Enable verbose debug logging. (default: False)
  -u, --update-db [DIR]
                        Download and optimize the latest NCBI gene family key. If DIR is omitted, saves to package data (src/resistogrid/data). If DIR is
                        provided, saves ncbi_hierarchy.csv to that directory. (default: None)

Input/Output Options:
  -f, --files FILES [FILES ...]
                        One or more AMRFinder/AMRFinderPlus or Pathogen Detection TSV/CSV files or directories. (default: None)
  -o, --output OUTPUT   Path for the output pivoted matrix TSV file. (default: resistogrid_matrix.tsv)
  --sankey-out SANKEY_OUT
                        Optional path to output a 3-column TSV (Sample, Family, Gene) for Sankey diagrams. (default: None)
  -k, --key-file KEY_FILE
                        Optional path to a custom ncbi_hierarchy.csv file instead of package defaults. (default: None)

Matrix Value Options:
  -m, --matrix-value {detected,binary,identity,coverage,count}
                        Value type to populate in matrix cells: 'detected' ('Detected'/'Not Detected'), 'binary' (1/0), 'identity' (% identity, AMRFinder
                        only), 'coverage' (% coverage, AMRFinder only), or 'count' (hit count). (default: detected)

Shared Filtering Options:
  -g, --gene-filter GENE_FILTER [GENE_FILTER ...]
                        Filter results by matching one or more substrings in Gene/Element Symbol or Name (case-insensitive). (default: None)
  -r, --add-hierarchy   Add gene family hierarchy columns to the output matrix (requires ncbi_hierarchy.csv). (default: False)
  --hierarchy-counts    Also include <family>_count columns when --add-hierarchy is enabled. (default: False)

Filtering Options for AMRFinder Results:
  --element-type ELEMENT_TYPE [ELEMENT_TYPE ...]
                        Filter by Element Type or Subtype (e.g., AMR, VIRULENCE, STRESS, POINT, BIOCIDE). (default: None)
  -s, --scope {core,plus}
                        Filter AMRFinder results by database scope ('core' or 'plus'). (default: None)
  --method METHOD [METHOD ...]
                        Filter by identification method (e.g., BLASTX, EXACTX, PARTIALX, PARTIAL_CONTIG_ENDX, ALLELEX, POINTX). (default: None)
  --min-target-len MIN_TARGET_LEN
                        Filter by minimum required Target length. (default: None)
  --min-ref-len MIN_REF_LEN
                        Filter by minimum required Reference sequence length. (default: None)
  --min-cov MIN_COV     Filter by minimum required % Coverage of reference sequence (0.0 - 100.0). (default: None)
  --min-ident MIN_IDENT
                        Filter by minimum required % Identity to reference sequence (0.0 - 100.0). (default: None)
  --min-aln-len MIN_ALN_LEN
                        Filter by minimum required Alignment length. (default: None)

Pathogen Detection Filtering Options:
  -p, --pd-genotypes {amr,amr-core,virulence,stress,all} [{amr,amr-core,virulence,stress,all} ...]
                        Which Pathogen Detection genotype column(s) to include: 'amr' (AMR genotypes), 'amr-core' (AMR genotypes core), 'virulence' (Virulence
                        genotypes), 'stress' (Stress genotypes), or 'all' (amr + virulence + stress). (default: ['amr'])
  --pd-match-types {COMPLETE,POINT,HMM,PARTIAL,PARTIAL_END_OF_CONTIG,INTERNAL_STOP,MISTRANSLATION} [{COMPLETE,POINT,HMM,PARTIAL,PARTIAL_END_OF_CONTIG,INTERNAL_STOP,MISTRANSLATION} ...]
                        Only include Pathogen Detection hits with these match types (e.g., COMPLETE POINT HMM). (default: None)
  --pd-id-col PD_ID_COL
                        Column to use as Sample ID in Pathogen Detection files (e.g., 'BioSample', 'Assembly', 'Isolate', 'Strain', 'Isolate identifiers').
                        Defaults to automatic fallback if omitted. (default: None)
```

## AI Assistance & Verification Disclaimer

This software was developed with the assistance of artificial intelligence (AI) coding tools. While the codebase includes automated unit tests and validation procedures, bioinformatic outputs processed by `resistogrid` are provided on an **"AS IS" basis, without warranties or conditions of any kind**.

Users are responsible for independently validating all matrix outputs, gene family mappings, and LIMS integrations prior to making clinical, diagnostic, or regulatory decisions.

## License
Distributed under the GNU General Public License v3 (GPLv3).