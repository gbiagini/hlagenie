# HLAGenie
Python package for dealing with HLA sequence data

![hlagenie_logo.png](images/hlagenie_logo.png)

Heavily inspired by and dependent on the fantastic [pyARD](https://www.github.com/nmdp-bioinformatics/py-ard) package. The `HLAGenie` package strives to streamline and standardize the bulk handling of HLA sequence data and provide functions to simplify matching analysis.

## Table of Contents
- [Installation](#installation)
  - [Install from PyPI](#install-from-pypi)
  - [Install from conda](#install-from-conda)
  - [Install from source](#install-from-source)
- [Using HLAGenie](#using-hlagenie)
  - [Using `hlagenie` from Python](#using-hlagenie-from-python)
    - [Initialize `hlagenie`](#initialize-hlagenie)
    - [Accessing sequence dictionaries for HLA alleles](#accessing-sequence-dictionaries-for-hla-alleles)
    - [Retrieve amino acid or nucleotide position from mature protein sequence](#retrieve-amino-acid-or-nucleotide-position-from-mature-protein-sequence)
    - [Retrieve amino acid substring from mature protein sequence](#retrieve-amino-acid-substring-from-mature-protein-sequence)
    - [Retrieve epitope from mature protein sequence](#retrieve-epitope-from-mature-protein-sequence)
    - [Check if two alleles have a mismatch at a given position](#check-if-two-alleles-have-a-mismatch-at-a-given-position)
    - [Count the number of amino acid mismatches at a position between donor and recipient](#count-the-number-of-amino-acid-mismatches-at-a-position-between-donor-and-recipient)
    - [Count the number of amino acid mismatches between donor and recipient at a given position given the alleles](#count-the-number-of-amino-acid-mismatches-between-donor-and-recipient-at-a-given-position-given-the-alleles)
    - [Get the antigen recognition domain sequence of an allele](#get-the-antigen-recognition-domain-sequence-of-an-allele)
    - [Get the extracellular domain sequence of an allele](#get-the-extracellular-domain-sequence-of-an-allele)
    - [Build a per-position amino acid table for a locus](#build-a-per-position-amino-acid-table-for-a-locus)
    - [Number positions by a custom reference allele](#number-positions-by-a-custom-reference-allele)
    - [Assign Bw4/Bw6/Aw4/Aw6 and KIR C1/C2 groups](#assign-bw4bw6aw4aw6-and-kir-c1c2-groups)
    - [Assign a serological specificity (HATS)](#assign-a-serological-specificity-hats)
  - [Using `hlagenie` from the command line](#using-hlagenie-from-the-command-line)
    - [Retrieval of specific amino acid positions](#retrieval-of-specific-amino-acid-positions)
    - [Retrieval of ARD sequence](#retrieval-of-ard-sequence)
    - [Retrieval of XRD sequence](#retrieval-of-xrd-sequence)
    - [Retrieval of mature protein sequence](#retrieval-of-mature-protein-sequence)
    - [Checking if positions are mismatched between two alleles](#checking-if-positions-are-mismatched-between-two-alleles)
    - [Counting mismatches between donor and recipient given two sets of alleles](#counting-mismatches-between-donor-and-recipient-given-two-sets-of-alleles)
    - [Managing the local databases](#managing-the-local-databases)
  - [Using `hlagenie` from R](#using-hlagenie-from-r)
- [Feature requests](#feature-requests)
- [Contributing](#contributing)

## Installation

### Install from PyPI

``` pip install hlagenie ```

### Install from conda

``` conda install -c gbiagini hlagenie ```

Each release is also built as a `noarch` conda package and published to Anaconda.org.

### Install from source

``` 
python3 -m venv venv
source venv/bin/activate
python setup.py install
```

## Using HLAGenie

### Using `hlagenie` from Python

`hlagenie` is intended to simplify the handling of HLA sequence data.

#### Initialize `hlagenie`

Import `hlagenie` package

```python
import hlagenie
```

Initialize `GENIE` object with a version of the IMGT/HLA database.

```python
import hlagenie

genie = hlagenie.init("3640")
```

The default behavior is to use ungapped sequences for HLA alleles. If you would prefer the alleles to maintain the gaps that exist in the sequence alignment, pass `ungap = False` to the `init` function.

```python
import hlagenie

genie = hlagenie.init("3640", ungap = False)
```

The first time an object is instantiated with a given IMGT/HLA database version, `hlagenie` downloads a prebuilt SQLite database for that version when one is available, and otherwise builds it locally from the IMGT/HLA alignment and nomenclature files. The database is cached in a persistent per-user cache directory (e.g. `~/.cache/hlagenie` on Linux, `~/Library/Caches/hlagenie` on macOS) so it is only fetched once.

To store the database somewhere other than the default cache, pass a `data_dir` to `init`. The directory is created if it does not already exist, and `~` is expanded.

```python
import hlagenie

genie = hlagenie.init("3640", data_dir="~/hla_databases")
```

You can also override the default location for all versions by setting the `HLAGENIE_CACHE_DIR` environment variable. An explicit `data_dir` argument takes precedence over `HLAGENIE_CACHE_DIR`, which takes precedence over the platform default.

#### Accessing sequence dictionaries for HLA alleles

The `GENIE` object contains dictionaries of amino acid and nucleotide sequences for each HLA allele. The keys for the dictionaries are the HLA allele names. The values are the genetic sequences.

The protein dictionaries (`seqs`, `full_seqs`) are keyed by two-field alleles, given the shared protein sequence of these alleles. The nucleotide dictionary (`nuc_seqs`) is keyed by full (three- or four-field) allele names, because alleles that share a two-field name can still differ in their nucleotide sequence (synonymous substitutions).

```python
genie.seqs # mature protein sequences (keyed by two-field allele)
genie.full_seqs # full protein sequences (keyed by two-field allele)
genie.nuc_seqs # full nucleotide sequences (keyed by full allele name)
```

#### Retrieve amino acid or nucleotide position from mature protein sequence

To get a given amino acid (or nucleotide) position from a given HLA allele, you can use the `getAA` or `getNuc` functions. These functions are 1-indexed to match standard IMGT/HLA database nomenclature.

For the amino-acid functions, if a three- or four-field allele name is passed, a call is made to `py-ard` to reduce to the two-field level. `getNuc` is the exception: it requires a full (three- or four-field) allele name and does not reduce, since one two-field name maps to several distinct nucleotide sequences. Passing a bare two-field name (that is not itself a valid key) raises a `ValueError`.

```python
genie.getAA("A*01:01",1) # returns "G"
genie.getNuc("A*01:01:01:01",1) # returns "A"
```

#### Retrieve amino acid substring from mature protein sequence

To get a given amino acid substring from a given HLA allele, you can use the `getPeptide` function. This function is 1-indexed as well and is inclusive of the start and end positions.

```python
genie.getPeptide("A*01:01",1,10) # returns "GSHSMRYFFT"
```

#### Retrieve epitope from mature protein sequence

If you pass an allele name and a list of positions to the `getEpitope` function, `hlagenie` will return a formatted epitope string.

```python
genie.getEpitope("A*01:01",[1,2,3,4,5]) # returns "1G_2S_3H_4S_5M"
```

#### Check if two alleles have a mismatch at a given position

If you pass two allele names and a position to the `isPositionMismatched` function, `hlagenie` will return a boolean indicating whether or not the two alleles have a mismatch at that position.

```python
genie.isPositionMismatched("A*01:01","A*01:02",1) # returns False (the amino acid is the same at position 1 for both alleles)
```

#### Count the number of amino acid mismatches at a position between donor and recipient

The `countAAMismatches` function takes as input four amino acids, two from the donor and two from the recipient (in order). The function returns the number of mismatches between the donor and recipient at that position.

This uses the logic that if a recipient has the donor's amino acid as either of their two amino acids, it is not a mismatch.

```python
genie.countAAMismatches("A","G","G","G") # returns 1
```

#### Count the number of amino acid mismatches between donor and recipient at a given position given the alleles

The `countAAMismatchesAllele` function takes as input four alleles and an amino acid position. The input order is: Donor Allele 1, Donor Allele 2, Recipient Allele 1, Recipient Allele 2, amino acid position. The function returns the number of mismatches between the donor and recipient at that position, adjusting for donor homozygosity.

```python
genie.countAAMismatchesAllele("A*02:01","A*02:01","A*01:01","A*01:01", 44) # returns 1
```

#### Get the antigen recognition domain sequence of an allele

The `getARD` function takes as input an allele name and returns the antigen recognition domain sequence of that allele.

```python
genie.getARD("A*01:01")
```

#### Get the extracellular domain sequence of an allele

The `getXRD` function takes as input an allele name and returns the extracellular domain sequence of that allele.

```python
genie.getXRD("A*01:01")
```

#### Build a per-position amino acid table for a locus

The `positionTable` function returns a table (a `pandas` DataFrame) of amino acids for every allele of a locus. The rows are alleles and the columns are amino acid positions, using the same mature 1-indexed numbering as `getAA`. This makes it easy to inspect or export the residues at each position.

```python
df = genie.positionTable("A")            # every allele, every position
df = genie.positionTable("A", positions=[9, 44, 45, 116, 156])  # only these positions
df = genie.positionTable("A", positions=45)  # a single position

df.to_csv("A_positions.csv")   # export to a spreadsheet
df.to_excel("A_positions.xlsx")
```

`pandas` is an optional dependency; install it with `pip install hlagenie[pandas]` (or `pip install pandas`). If you would rather not use `pandas`, `writePositionTable` writes the same content directly to a delimited file using only the standard library:

```python
genie.writePositionTable("A", "A_positions.csv", positions=[44, 45])
genie.writePositionTable("A", "A_positions.tsv", delimiter="\t")
```

Positions an allele does not have (for example beyond the length of a shorter sequence) are filled with `-` by default; pass `gap=...` to change the fill value.

#### Number positions by a custom reference allele

By default, positions are numbered by each locus's standard reference. The `referenceTable` function instead numbers positions by an allele you choose, which is useful for considering insertions and deletions relative to that allele. Because it reads the IMGT text alignment, it can also tell a true deletion apart from a region that was simply never sequenced:

- a residue is shown as its amino acid,
- a position the reference has but the allele lacks is a **deletion** (`.` by default),
- a position the allele never sequenced is **unsequenced** (`*` by default),
- an unknown residue is shown as `X`.

```python
df = genie.referenceTable("A", "A*01:01")               # numbered by A*01:01
df = genie.referenceTable("A", "A*02:01", positions=[44, 45, 116])
```

If you choose an *extended* allele (one with residues at positions the standard reference lacks) as the reference, those positions become deletions in the alleles that are missing them, exactly as expected. Change the markers with `deletion=...` and `unsequenced=...`, and export as before with `df.to_csv(...)` or, without pandas, `genie.writeReferenceTable("A", "A*02:01", "table.csv")`.

#### Assign Bw4/Bw6/Aw4/Aw6 and KIR C1/C2 groups

The `kirLigand` function assigns the serological/KIR-ligand group of an HLA-A, -B, or -C allele from the residues at positions 76, 77, 80, 82, and 83, following Osoegawa et al. (2022). HLA-A alleles with a Bw4/Bw6 motif are reported as Aw4/Aw6, and Bw-negative HLA-B alleles (B\*46:01, B\*73:01) are reported by their C1 epitope.

```python
genie.kirLigand("B*51:01")   # "Bw4"
genie.kirLigand("B*50:01")   # "Bw6"
genie.kirLigand("A*23:01")   # "Aw4"
genie.kirLigand("A*02:01")   # "Aw6"
genie.kirLigand("C*01:02")   # "C1"
genie.kirLigand("C*02:02")   # "C2"
```

The result is one of `Bw4`, `Bw6`, `Aw4`, `Aw6`, `C1`, `C2`, `Negative`, `Uncertain`, or `Unknown` (when a key residue is not sequenced).

#### Assign a serological specificity (HATS)

The `serotype` function assigns the serological specificity of an allele, following the [HATS](https://github.com/kosoegawa/HATS) strategy (Osoegawa et al.). It compares the allele's residues at each antigen's Determining Epitope Positions to the shipped antigen definitions and returns the antigen, a qualifier, the broad/split/associated antigen names, and (for an incomplete match) the mismatch detail. The assignment is a faithful port of the HATS algorithm and reproduces its published per-antigen tables exactly.

```python
result = genie.serotype("A*01:01")
result.antigen      # "A1"
result.qualifier    # "F"  (F=full, S=serotype, I=incomplete, U=unassigned, InSilico=curated)
result.broad        # "A1"

genie.serotype("A*02:01").antigen   # "A0201"
genie.serotype("B*07:02").broad     # "B7"
genie.serotype("DPB1*250:01")       # Serotype(..., qualifier="I", mismatch="DPB01_96")
```

The antigen definitions live in `hlagenie/data/serotype/` and are regenerated from HATS per IMGT/HLA release.

### Using `hlagenie` from the command line

Some command-line functions are now available.

- Retrieval of specific amino acid positions
- Retrieval of ARD sequence
- Retrieval of XRD sequence
- Retrieval of mature protein sequence

Note that the gapped sequences can be retrieved for any of the following by passing the `--gapped` flag.

If you do not pass `-i/--imgt-version`, the command automatically queries and uses the latest IMGT/HLA release (resolved to its numeric version, e.g. `3640`), reporting the version it used. If the latest version cannot be queried (for example, when offline), it falls back to the newest database already cached.

#### Retrieval of specific amino acid positions

Calling `hlagenie` from the command line with an allele name and space-delimited list of positions will allow you to retrieve the amino acid at those positions.

```bash
hlagenie -a "A*01:01" -p 1 2 3 4 5 # returns 1G_2S_3H_4S_5M
```

#### Retrieval of ARD sequence

Calling `hlagenie` from the command line with an allele name and the `--ard` flag will allow you to retrieve the ARD sequence of that allele.

```bash
hlagenie -a "A*01:01" --ard
```

#### Retrieval of XRD sequence

Calling `hlagenie` from the command line with an allele name and the `--xrd` flag will allow you to retrieve the XRD sequence of that allele.

```bash
hlagene -a "A*01:01" --xrd
```

#### Retrieval of mature protein sequence

Calling `hlagenie` from the command line with only an allele name will allow you to retrieve the mature protein sequence of that allele.

```bash

hlagenie -a "A*01:01"
```

#### Checking if positions are mismatched between two alleles

Calling `hlagenie-match` from the command line with two allele names and a position will allow you to check if the two alleles have a mismatch at that position. This is based on the mature protein sequence of the alleles. This uses the gapped sequences by default to best assess matching.

```bash
hlagenie-match --allele1 "A*01:01" --allele2 "A*01:02" --positions 1 # returns Matched
```

Supplying a space-delimited list of positions will provide a count of mismatches between the alleles.

```bash
hlagenie-match --allele1 "A*01:01" --allele2 "A*01:02" --positions 1 2 3 4 5 # returns 0
```

Calling `hlagenie-match` from the command line with two allele names and no specified positions will allow you to count the total number of mismatches between the two alleles.

```bash
hlagenie-match --allele1 "A*01:01" --allele2 "A*01:02" # returns 2
```

Alternatively, you can use the `--ard` or `--xrd` flags to check for mismatches in the ARD or XRD sequences, respectively.

```bash
hlagenie-match --allele1 "A*01:01" --allele2 "A*68:02" --ard # returns 23
hlagenie-match --allele1 "A*01:01" --allele2 "A*68:02" --ard # returns 29
```

#### Counting mismatches between donor and recipient given two sets of alleles

Calling `hlagenie-match` from the command line with a recipient genotype and a donor genotype and a set of positions will allow you to retrieve the number of mismatches between the donor and recipient at those positions. This is based on the mature protein sequence of the alleles. This uses the gapped sequences by default to best assess matching. This value is adjusted for donor homozygosity.

```bash
hlagenie-match --recip-haplo "A*01:01+A*01:02" --donor-haplo "A*02:01+A*01:02" --positions 1 2 3 4 5 # returns 0
```

This can also be done with a single position.

```bash
hlagenie-match --recip-geno "A*01:01+A*01:02" --donor-geno "A*02:01+A*01:02" --positions 1 # returns 0
```

Supplying no positions gets the total number of mismatches between the donor and recipient, adjusted for donor homozygosity.

```bash
hlagenie-match --recip-geno "A*01:01+A*01:02" --donor-geno "A*02:01+A*01:02" # returns 32
```

Alternatively, you can use the `--ard` or `--xrd` flags to get the mismatches between the donor and recipient at the ARD or XRD level, respectively.

```bash
hlagenie-match --recip-geno "A*01:01+A*01:02" --donor-geno "A*02:01+A*01:02" --ard # returns 24
hlagenie-match --recip-geno "A*01:01+A*01:02" --donor-geno "A*02:01+A*01:02" --xrd # returns 29
```

#### Managing the local databases

The `hlagenie-db` command inspects and imports the cached IMGT/HLA databases.

`hlagenie-db status` shows the cache location, the latest IMGT/HLA release, and every cached database with its size and contents:

```bash
hlagenie-db status
```

`hlagenie-db import` builds (or downloads, when a prebuilt database is available) the database for a version ahead of time, which is useful for pre-populating the cache or for offline use. It builds the protein and nucleotide tables by default; add `--gapped` to also build the gapped (alignment) tables, or `--no-nucleotides` to skip the nucleotide tables.

```bash
hlagenie-db import 3640
hlagenie-db import Latest --gapped
```

`hlagenie-db prune` removes superseded databases as newer IMGT/HLA releases accumulate, keeping the newest version by default. Use `--keep N` to keep the newest `N` versions, and `--dry-run` to preview what would be removed.

```bash
hlagenie-db prune --dry-run    # show what would be removed
hlagenie-db prune              # keep only the newest version
hlagenie-db prune --keep 2     # keep the two newest versions
```

All of these commands accept `-d/--data-dir` to operate on a directory other than the default cache.

### Using `hlagenie` from R

An R interface, `hlagenieR`, lives in the [`hlagenieR/`](hlagenieR) subdirectory. It is a thin wrapper that calls this Python package through [reticulate](https://rstudio.github.io/reticulate/), so R users get the same results without a separate implementation.

```r
# install.packages("remotes")
remotes::install_github("gbiagini/hlagenie", subdir = "hlagenieR")

library(hlagenieR)
install_hlagenie()             # one-time: install the Python package for reticulate

g <- genie("3640")
get_aa(g, "A*01:01", 44)
serotype(g, c("A*01:01", "A*02:01"))   # HATS record as a data frame
```

See [`hlagenieR/README.md`](hlagenieR/README.md) for details.

## Feature requests

If you have a feature request, please feel free to open a new discussion in the [Ideas](https://github.com/gbiagini/hlagenie/discussions/categories/ideas) page of the Discussions tab. Doing so allows for a more open discussion of the feature and allows others to chime in with their thoughts.

## Contributing

Contributions are welcome. Please feel free to open a pull request with your changes. If you are unsure of how to do this, please feel free to open a discussion in the [Q&A](https://github.com/gbiagini/hlagenie/discussions/categories/q-a). If you are interested in contributing but are unsure of where to start, please check out the [Issues](https://github.com/gbiagini/hlagenie/issues) tab.

Bug reporting is also welcome in the [Issues](https://github.com/gbiagini/hlagenie/issues) tab. Please include as much information as possible, including the version of `hlagenie` you are using, the version of Python you are using, and the operating system you are using. If you are able to provide a minimal reproducible example, that would be very helpful.