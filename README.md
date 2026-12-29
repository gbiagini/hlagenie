# HLAGenie
Python package for dealing with HLA sequence data

![hlagenie_logo.png](images/hlagenie_logo.png)

Heavily inspired by and dependent on the fantastic [pyARD](https://www.github.com/nmdp-bioinformatics/py-ard) package. The `HLAGenie` package strives to streamline and standardize the bulk handling of HLA sequence data and provide functions to simplify matching analysis.

## Table of Contents
- [Installation](#installation)
  - [Install from PyPI](#install-from-pypi)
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
  - [Using `hlagenie` from the command line](#using-hlagenie-from-the-command-line)
    - [Retrieval of specific amino acid positions](#retrieval-of-specific-amino-acid-positions)
    - [Retrieval of ARD sequence](#retrieval-of-ard-sequence)
    - [Retrieval of XRD sequence](#retrieval-of-xrd-sequence)
    - [Retrieval of mature protein sequence](#retrieval-of-mature-protein-sequence)
    - [Checking if positions are mismatched between two alleles](#checking-if-positions-are-mismatched-between-two-alleles)
    - [Counting mismatches between donor and recipient given two sets of alleles](#counting-mismatches-between-donor-and-recipient-given-two-sets-of-alleles)
- [Feature requests](#feature-requests)
- [Contributing](#contributing)

## Installation

### Install from PyPI

``` pip install hlagenie ```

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

genie = hlagenie.init("3510")
```

The default behavior is to use ungapped sequences for HLA alleles. If you would prefer the alleles to maintain the gaps that exist in the sequence alignment, pass `ungap = False` to the `init` function.

```python
import hlagenie

genie = hlagenie.init("3510", ungap = False)
```

The first time an object is instantiated with a given IMGT/HLA database version, the package will download the appropriate MSF files from the IMGT/HLA GitHub repository and create a SQLite database in the `/tmp` folder.

#### Accessing sequence dictionaries for HLA alleles

The `GENIE` object contains dictionaries of amino acid and nucleotide sequences for each HLA allele. The keys for the dictionaries are the HLA allele names. The values are the genetic sequences.

All of the keys are two-field alleles given the shared protein sequence of these alleles.

```python
genie.seqs # mature protein sequences
genie.full_seqs # full protein sequences
genie.nuc_seqs # full nucleotide sequences
```

#### Retrieve amino acid or nucleotide position from mature protein sequence

To get a given amino acid (or nucleotide) position from a given HLA allele, you can use the `getAA` or `getNuc` functions. These functions are 1-indexed to match standard IMGT/HLA database nomenclature.

For this and following functions, if a three- or four-field allele name is passed, a call is made to `py-ard` to reduce to the two-field level. `py-ard` ping mode is turned off, so an allele is never renamed to another allele in its P group.

`getNuc` is the exception. Alleles that share a two-field name can differ in nucleotide sequence, so it looks up a full name as it is. A shorter name stands for the first allele under it: `A*01:01` means `A*01:01:01:01`.

```python
genie.getAA("A*01:01",1) # returns "G"
genie.getNuc("A*01:01",1) # returns "A"
```

Amino acid positions follow the IPD-IMGT/HLA convention:

- The mature protein is numbered from 1.
- The leader peptide is numbered with negative positions. Position -1 is the last leader residue.
- There is no position 0.
- Residues that an allele has inserted relative to the locus reference sequence do not have a position and are not returned. Positions after an insertion keep their IPD-IMGT/HLA numbers.
- Residues of a C-terminal extension are numbered on from the last reference position.

```python
genie.getAA("A*01:01",-1) # returns "A", the last residue of the leader peptide
genie.getAA("A*01:01",-24) # returns "M", the first residue of the leader peptide
genie.getAA("A*01:01",0) # raises ValueError
```

Position 0, a position before the start of the leader peptide, and a position past the end of the allele raise a `ValueError`. Nucleotide positions start at 1; `getNuc` raises a `ValueError` for any other position.

These rules apply to the default ungapped sequences. With `ungap = False`, positions count alignment columns from the start of the mature protein.

#### Retrieve amino acid substring from mature protein sequence

To get a given amino acid substring from a given HLA allele, you can use the `getPeptide` function. This function is 1-indexed as well and is inclusive of the start and end positions.

```python
genie.getPeptide("A*01:01",1,10) # returns "GSHSMRYFFT"
genie.getPeptide("A*01:01",-2,3) # returns "WAGSH" (leader positions -2 and -1, then mature positions 1 to 3)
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

### Using `hlagenie` from the command line

Some command-line functions are now available.

- Retrieval of specific amino acid positions
- Retrieval of ARD sequence
- Retrieval of XRD sequence
- Retrieval of mature protein sequence

Note that the gapped sequences can be retrieved for any of the following by passing the `--gapped` flag.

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

## Insertions and deletions

`compareAlleles` lists the differences between two alleles of one locus.
Substitutions and indels are separate lists, both numbered on the locus
reference sequence, so an indel never shifts a later position.

```python
result = genie.compareAlleles("C*04:82", "C*17:01")

result.record1, result.record2  # ("C*04:82:01", "C*17:01:01:02")
[s.label for s in result.substitutions][-3:]  # ["V306A", "M308I", "C309H"]
[(i.allele1, i.allele2) for i in result.indels]
# [("C:300_301insAVL", "C:300_301insAVLAVL")]
```

- A two- or three-field name stands for the first allele under it in the
  alignment file. A full name is compared exactly. This matters because
  records that share a two-field name can differ by an indel, as
  `DQB1*05:03:01:01` and `DQB1*05:03:01:03` do.
- Each side of an indel is described against the locus reference: a label,
  `=` for the reference form, `?` for not sequenced, or `ended` where the
  protein stops earlier.
- `undetermined_indels`, `unsequenced1` and `unsequenced2` list what could not
  be compared. `ends1` and `ends2` give the first position missing from a
  protein that stops early.
- With `imputed=True` the inferred sequence is compared as well. Every
  substitution and indel that rests on it has `imputed` set, and `imputed1` and
  `imputed2` list the inferred positions. An allele with an expression suffix
  is never imputed, so its gaps in coverage are still listed as unsequenced.

The sequences are saved in the cache database the first time a locus is used,
and read back after that. The database lives in the system temporary folder,
which the system may clear; pass `data_dir` to `init` to keep it.

`listIndels` lists every indel of a locus with the records that carry it, and
can write the list as CSV.

```python
genie.listIndels("DQB1", "indels_DQB1.csv")
```

| Label | Meaning |
|---|---|
| `C:300_301insAVLAVL` | AVLAVL inserted between positions 300 and 301 |
| `DQA1:G56del` | reference residue G56 deleted |
| `A:-24_-22del` | positions -24 to -22 deleted |
| `B:338extACKA` | ACKA added after the last reference position, 338 |
| `DQB1:226_227insPQGPPPAX` | `X` is an inserted residue that was not sequenced |

The wording follows HGVS protein nomenclature, but the labels are not valid
HGVS: positions are IPD-IMGT/HLA mature protein positions, a repeat is written
`ins` rather than `dup`, and an insertion beside a deletion is two events. An
event keeps the place IPD-IMGT/HLA aligned it to; `equivalent_first` and
`equivalent_last` give the range of labels that describe the same protein.

`isPositionMismatched`, `countAAMismatchesAllele` and `hlagenie-match`
score substitutions at reference positions. In gapped mode this excludes
reference-gap columns even when both alleles carry different inserted
residues. The lower-level `countAAMismatches` takes four residue characters
and ignores gaps. It has no alignment or coverage information.

## Unsequenced residues

IPD-IMGT/HLA marks unsequenced columns with `*`. HLAGenie displays these
as gaps and stores the coverage state separately. Use `isUnknown` to
distinguish an unsequenced residue from a known deletion. It uses the
same position numbering as `getAA`, including negative leader positions.

```python
genie.isUnknown("C*01:11", 1)  # True
genie.isUnknown("C*01:02", 1)  # False
```

Pair and genotype mismatch counts skip a site if any participating
allele has an unknown, absent or inferred residue there. For example,
`hlagenie-match -i 3660 --allele1 'C*01:11' --allele2 'C*01:02'`
reports one substitution among the observed mature positions.

`listCompletes` and `listIncompletes` classify unsuffixed alleles over all
reference positions, including the protein leader. A known deletion counts
as observed. Insertions and padding after the reference end do not affect
coverage. `listExtendeds` requires a residue beyond the last reference
position. Both alignment modes use the same rules.

## Imputed sequences

With `imputed=True`, HLAGenie infers the unsequenced residues from the other
alleles at the locus. It computes them itself; it no longer downloads
precomputed files.

```python
genie = hlagenie.init("3660", imputed=True)
```

Four rules hold for every method:

- a sequenced residue is never altered,
- a column the allele does not have is never filled,
- an allele with an expression suffix (N, L, S, C, A or Q) is not imputed, so
  its unsequenced columns stay unknown, and
- no allele is dropped.

Every filled column is flagged, so `isUnknown` still returns `True` for an
imputed residue and mismatch counts stay honest. Each one also carries a
confidence in `[0, 1]`.

`imputation_method` is one of `nearest`, `nearest10`, `nearest10_weighted`
or `segment_knn` (the default). The first three methods are based on
`gbiagini/hla-imputed-sequences`. The weighted method here uses closeness
(1 minus distance, with a small positive floor) so closer donors contribute
more. `segment_knn` picks donors separately for each unsequenced block,
weights them by a kernel on sequence distance and gives more weight to
donors sharing the allele's first field.

Scored against residues that release 3.66.0 has since sequenced, imputing
3.40.0 and 3.53.0 (258,037 residues, 1,933 two-field allele clusters):

| Method | Accuracy |
|---|---|
| `segment_knn` | 99.891% |
| `nearest10_weighted` | 99.884% |
| `nearest10` | 99.883% |
| `nearest` | 99.830% |
| family consensus (baseline) | 99.751% |
| copy the reference (baseline) | 96.38% |

`segment_knn` beats `nearest` by 0.061 percentage points (95% CI 0.043 to
0.082) and the family consensus by 0.140 (95% CI 0.110 to 0.173), on a
bootstrap clustered by two-field allele. Against `nearest10` the difference
is 0.009 percentage points (95% CI -0.001 to 0.019), which is not a
meaningful gap: choose `segment_knn` for its calibrated confidence rather
than for its accuracy.

## Feature requests

If you have a feature request, please feel free to open a new discussion in the [Ideas](https://github.com/gbiagini/hlagenie/discussions/categories/ideas) page of the Discussions tab. Doing so allows for a more open discussion of the feature and allows others to chime in with their thoughts.

## Contributing

Contributions are welcome. Please feel free to open a pull request with your changes. If you are unsure of how to do this, please feel free to open a discussion in the [Q&A](https://github.com/gbiagini/hlagenie/discussions/categories/q-a). If you are interested in contributing but are unsure of where to start, please check out the [Issues](https://github.com/gbiagini/hlagenie/issues) tab.

Bug reporting is also welcome in the [Issues](https://github.com/gbiagini/hlagenie/issues) tab. Please include as much information as possible, including the version of `hlagenie` you are using, the version of Python you are using, and the operating system you are using. If you are able to provide a minimal reproducible example, that would be very helpful.