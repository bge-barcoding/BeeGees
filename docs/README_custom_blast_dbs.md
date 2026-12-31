# Custom BLASTn Databases for Taxonomic Validation
This guide explains how to prepare a custom BLAST database and its corresponding taxonomy for taxonomic validation within the BeeGees pipeline. It also covers using an NCBI BLAST database (e.g. `core_nt`) with the NCBI taxonomy (format C).

## Overview
The taxonomic validation step (run via `tv_local_blast.py` and `tv_blast2taxonomy.py`) requires three components configured in your `config.yaml`:

1. A **BLAST database** - specified via `taxonomic_validation.blast_db`
2. The **database taxonomy** - specified via `taxonomic_validation.db_taxonomy`: a TSV file (formats A and B) or an NCBI taxdump directory (format C)
3. An **input/expected taxonomy file** - specified via `taxonomic_validation.expected_taxonomy`

These paths are set in the config file and passed to the validation scripts automatically by Snakemake.

---

## Config.yaml Setup
In your `config.yaml`, the taxonomic validation section should point to your custom database and taxonomy file:

```yaml
## Taxonomic validation
taxonomic_validation:
    # Path to BLAST database directory, database name or FASTA file
    blast_db: "/path/to/your/blast_database/"
    
    # Path to taxonomy TSV file (formats A and B), or NCBI taxdump directory (format C)
    db_taxonomy: "/path/to/your/taxonomy.tsv"
    
    # Expected taxonomy for your samples (must contain Process ID column)
    expected_taxonomy: "/path/to/your/samples_metadata.csv"
```

---

## Database Taxonomy Formats
The database taxonomy gives the taxonomic classification of each sequence in your BLAST database. Three formats are accepted, and the format is detected automatically:

| Format | `db_taxonomy` points to | Hits are linked to taxonomy by |
|--------|------------------------|--------------------------------|
| A: Generic | a TSV file with `Feature ID` and `Taxon` columns | sequence ID (sseqid) |
| B: BOLDistilled-style | a TSV file with `bin` and one column per rank | sequence ID (sseqid) |
| C: NCBI taxdump | a directory containing NCBI taxdump files | taxid (staxid) stored in the BLAST database |

For formats A and B, only the rows for sequences that BLAST actually hit are kept in memory, so a large taxonomy file does not need a large memory allocation.

### Format A: Generic (Semicolon-Delimited)
A two-column TSV with `Feature ID` and `Taxon` headers:

| Column | Description |
|--------|-------------|
| `Feature ID` | Sequence identifier (accession number/sseqid) |
| `Taxon` | Semicolon-delimited lineage with rank prefix codes |

**E.g.:**
```
Feature ID	Taxon
MH021436.1	k__Viridiplantae;p__Streptophyta;c__Magnoliopsida;o__Solanales;f__Solanaceae;g__Solanum;s__Solanum bukasovii
MH522400.1	k__Viridiplantae;p__Streptophyta;c__Magnoliopsida;o__Poales;f__Poaceae;g__Melocanna;s__Melocanna baccifera
```

**Prefix codes:**
| Prefix | Rank |
|--------|------|
| `k__` | Kingdom |
| `p__` | Phylum |
| `c__` | Class |
| `o__` | Order |
| `f__` | Family |
| `g__` | Genus |
| `s__` | Species |

### Format B: BOLDistilled-Style (Multi-Column)
A TSV with separate columns for each taxonomic rank:

| Column | Description |
|--------|-------------|
| `bin` | Sequence identifier (accession number/sseqid) |
| `kingdom`, `phylum`, `class`, `order`, `family`, `genus`, `species` | Tab-separated taxonomic lineage |

**E.g.:**
```
bin	kingdom	phylum	class	order	family	genus	species
MH021436.1	Viridiplantae	Streptophyta	Magnoliopsida	Solanales	Solanaceae	Solanum	Solanum bukasovii
MH522400.1	Viridiplantae	Streptophyta	Magnoliopsida	Poales	Poaceae	Melocanna	Melocanna baccifera
```

Optional additional columns (`subfamily`, `tribe`, `subspecies`) are also supported.

### Notes for formats A and B
- The taxonomy file must be **tab-delimited** (TSV)
- The sequence ID in the taxonomy file must exactly match what BLAST returns in the hit ID (the sseqid)
- Empty ranks are permitted (leave the field blank (format B) or omit from the semicolon string (format A))

### Format C: NCBI Taxdump Directory
For BLAST databases that store a taxid for each sequence, such as NCBI's pre-built databases (e.g. `core_nt`, `nt`) or a custom database built with `makeblastdb -taxid_map`. BLAST reports each hit's taxid (`staxid`), and the lineage is looked up in the NCBI taxonomy. No per-sequence taxonomy file is needed.

**Config, e.g.:**
```yaml
taxonomic_validation:
    blast_db: "/path/to/ncbi/core_nt"            # database name: the path prefix of core_nt.00.nhr, core_nt.nal, ...
    db_taxonomy: "/path/to/ncbi_new_taxdump/"    # directory: format C
```

**Required files** in the `db_taxonomy` directory, all from NCBI's [new_taxdump.tar.gz](https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/new_taxdump/):

| File | Used for |
|------|----------|
| `rankedlineage.dmp` | the species, genus, family, order, class, phylum and kingdom of each taxid |
| `nodes.dmp` | the rank of each taxid, so its own name is placed at the right rank |
| `merged.dmp` | taxids that NCBI has since merged into another taxid (the database may be older than the taxdump) |

The other files in `new_taxdump` are not used and can stay in the directory. The older `taxdump.tar.gz` does not contain `rankedlineage.dmp` and cannot be used.

BeeGees itself downloads `new_taxdump.tar.gz` to `taxdump_dir` (default `resources/ncbi_taxdump/`) for the MultiQC plots. Once a run has downloaded it, that directory can be used as `db_taxonomy`.

**Download and extract the taxdump:**
```bash
mkdir -p ncbi_new_taxdump && cd ncbi_new_taxdump
wget https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/new_taxdump/new_taxdump.tar.gz
tar -xzf new_taxdump.tar.gz && rm new_taxdump.tar.gz
```

**Check that the BLAST database has taxids:**
```bash
blastdbcmd -db /path/to/ncbi/core_nt -entry all -outfmt "%a %T" | head
```
Each accession should be followed by a non-zero taxid (e.g. `XM_054476548.2 9600`). A taxid of `0` means the database was built without taxids, so format C cannot be used with it. (BLAST itself reports such hits with a taxid of `N/A`; if every hit is `N/A`, the `blast2taxonomy` step stops with an error saying so.)

**Notes:**
- Each hit is validated against one taxid: `staxid`, the taxid of the accession reported in `sseqid`. NCBI databases store identical sequences once, under every accession that has that sequence. BLAST reports one of those accessions, and the taxa of the others are not used. In a test with core_nt (50 COI barcodes, 100 hits each), 6.7% of hits were such shared records, and 2 of the 50 top hits.
- Hits whose taxid is `N/A`, or is not in the taxdump (e.g. deleted, or newer than the taxdump), get no taxonomy and cannot match. They are counted in the `blast2taxonomy` log.
- Only species, genus, family and order are used for matching and reported in `obs_taxonomy`, so differences at higher ranks between NCBI and BOLD (e.g. NCBI's kingdom `Metazoa` vs BOLD's `Animalia`) do not matter.
- NCBI names can differ from the names in your expected taxonomy (e.g. a different family placement or a synonym). Validation at family level is less affected by this than at species level.
- NCBI taxonomy has no `subfamily` or `tribe` columns, so these are only filled when a hit's taxid is itself a subfamily or tribe.
- Large databases such as `core_nt` are much slower to search than BOLDistilled. A marker-specific subset of an NCBI database also works with format C, as long as it keeps the taxids (see [Creating a BLAST Database](#creating-a-blast-database)).
- BLAST output from a BeeGees version before format C has no taxid column. Rerun the `local_blast` step (e.g. `--forcerun local_blast`) before using format C on an existing run.

---

## Creating a BLAST Database
The `taxonomic_validation.blast_db` config parameter can point to:
- An existing BLAST database by name: the path prefix of its files, e.g. `/path/to/ncbi/core_nt` for a multi-volume database (`core_nt.nal`, `core_nt.00.nhr` ... `core_nt.89.nhr`). Use this when the directory holds more than one database.
- A directory holding a single BLAST database (single- or multi-volume), which is detected automatically
- A FASTA file (the pipeline will create the database automatically; it will have no taxids, so use format A or B with it)

### From a Multi-FASTA File
If you have a multi-FASTA file of reference sequences and want to pre-build the database:

```bash
makeblastdb -in rbcl_seqs.fasta \
            -dbtype nucl \
            -out my_custom_rbcl_db \
            -parse_seqids
```

The `-parse_seqids` flag is necessary to allow BLAST to return the sequence identifiers (sseqids) in the BLAST output, as these link to the IDs in the taxonomy TSV file.

To use format C with a custom database, add the taxid of each sequence when building it, with a two-column (sequence ID, taxid) mapping file:
```bash
makeblastdb -in rbcl_seqs.fasta \
            -dbtype nucl \
            -out my_custom_rbcl_db \
            -parse_seqids \
            -taxid_map seqid_taxid.tsv
```

## Generating a Taxonomy TSV (format A)
For a BLAST database that has taxids, format C is usually simpler. Alternatively, you can extract the accessions and generate a taxonomy file (format A) using `blastdbcmd` and [TaxonKit](https://bioinf.shenwei.me/taxonkit/).

### Step 1: Install and Set Up TaxonKit
```bash
conda install -c bioconda taxonkit
```
Follow the [TaxonKit setup instructions](https://bioinf.shenwei.me/taxonkit/usage/#before-use) to download the required NCBI taxdump files.

### Step 2: Extract Accessions and Taxids from BLAST Database
```bash
blastdbcmd -db core_nt_rbcL \
           -entry all \
           -outfmt "%a\t%T" \
           > accession_taxid.tsv
```

This outputs accessions and numeric taxids, however the script requires full taxonomic lineage information.

### Step 3: Convert Taxids to Lineage Strings (format A)
```bash
cut -f2 accession_taxid.tsv | \
    taxonkit lineage | \
    taxonkit reformat -f "k__{k};p__{p};c__{c};o__{o};f__{f};g__{g};s__{s}" \
    > taxid_lineage.tsv
```

### Step 4: Join Files into Final Taxonomy TSV (format A)
```bash
paste <(cut -f1 accession_taxid.tsv) <(cut -f3 taxid_lineage.tsv) | \
    sed '1i Feature ID\tTaxon' \
    > rbcl_taxonomy.tsv
```

This produces a generic format taxonomy file ready for use in the pipeline.

## Expected Taxonomy File (samples.csv)
The `taxonomic_validation.expected_taxonomy` config parameter points to a file containing the expected taxonomy for each of your samples. The file must have either a `Process ID` or `ID` column to link samples to sequences, plus taxonomic rank columns (`phylum`, `class`, `order`, `family`, `genus`, `species`), such as the ``samples.csv example format (hierarchical taxonomy)` mentioned in the [set up](https://github.com/bge-barcoding/BeeGees?tab=readme-ov-file#generate-input-sample-csv-file) section of the repository


## ID Matching
For formats A and B, the script extracts sequence IDs from BLAST hits as follows:

- If the hit ID contains pipes (e.g., `gb|MH021436.1|` or `gi|12345|gb|MH021436.1|`), the last non-empty element after splitting on `|` is used (`MH021436.1`)
- Otherwise, the hit ID is used directly

Ensure your taxonomy file uses IDs that match this extracted format.

_If you also have a HMM corresponding to the same marker/barcode, the BeeGees pipeline can structurally and taxonomically validate those recovered barcodes. If you create a custom BLAStn database, taxonomy mapping file, and HMM (other than for COI and rbcL), please consider kindly creating a pull request so expand the BeeGees pipeline's capabilities._
