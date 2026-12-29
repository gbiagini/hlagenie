# Changelog

## 0.5.0

Position numbering now follows IPD-IMGT/HLA, an unsequenced residue is no
longer treated as a gap, and imputed sequences are computed locally.

### Changed

- `getAA` and `getPeptide` number positions as IPD-IMGT/HLA does. Ungapping
  removed a reference-gap column only where the allele also had a gap, so an
  inserted residue stayed and every later position shifted. 210 two-field
  alleles across nine loci were affected, among them the C\*17 family, 62
  DQB1 alleles and B\*73. `getAA("C*17:01", 301)` returned `A`, the first
  residue of a six-residue insertion; it now returns `G`.
- An inserted residue has no position and is not returned.
- Alignments are read from `alignments/<locus>_prot.txt` instead of
  `msf/<locus>_prot.msf`. The text files mark an unsequenced residue with
  `*`, which the MSF files do not.
- py-ard ping mode is off. It applied to `U2` reduction and mapped some
  two-field alleles to another allele in the same P group, so `C*01:11`
  became `C*01:02`. At release 3.66.0 that affected 119 records covering 117
  two-field names, and the folded allele had no key at all. Reported upstream
  as `nmdp-bioinformatics/py-ard#419`. U2 reduction keeps an expression
  suffix unless the alleles under the two-field name carry different ones,
  as A\*24:02 does with L and Q. No single suffix applies then, so none is
  kept: 47 records under 13 names in this release. Imputation checks the
  full record name before reduction.
- Allele mismatch counts skip unobserved sites and reference-gap columns,
  including differences between two insertions. On IPD-IMGT/HLA 3.66.0,
  `hlagenie-match -i 3660 --allele1 'C*01:11' --allele2 'C*01:02'`
  reports one substitution. The 70 unequal alignment columns include
  unsequenced sites. The eight unequal columns for `DQB1*05:01` and
  `DQB1*05:292` are all part of an insertion, giving zero substitutions.
- `listIncompletes` and `listCompletes` classify unsuffixed alleles over
  all reference positions, including the leader. A known deletion counts
  as observed. Both modes ignore insertion columns and terminal padding.
- With `imputed=True`, sequences are computed by `hlagenie.impute` instead of
  downloaded from `gbiagini/hla-imputed-sequences`. The default
  `imputation_method` is `segment_knn`, not `nearest`.
- The cache file name carries a format number, so a cache written by an
  earlier version is not reused. The first call after upgrading rebuilds it.
  Missing state or imputation confidence tables also trigger a rebuild.
- A reference-gap column beside an unsequenced residue is unsequenced. The
  alignment files print `.` there whether or not the allele was sequenced, so
  the gap does not show that an insertion is missing. `compareAlleles` lists
  such a site under `undetermined_indels`, and imputation infers it. The same
  holds for an extension when the other allele is unsequenced at its end.

### Added

- `compareAlleles(allele1, allele2)`: substitutions and indels between two
  alleles as separate lists, numbered on the locus reference sequence.
- `listIndels(locus, csv_path=None)`: every indel of a locus, with the records
  that carry it. Both use HGVS-style labels such as `C:300_301insAVLAVL`. With
  `imputed=True` both use the inferred sequence, cached like the other tables,
  and mark what rests on it.
- `isUnknown(allele, position)`: whether IPD-IMGT/HLA has sequenced a
  position. An imputed residue counts as unknown, since it is inferred
  rather than observed.
- `hlagenie.impute`, which fills unsequenced residues from the other alleles
  at the locus. `imputation_method` is one of `nearest`, `nearest10`,
  `nearest10_weighted` (based on `gbiagini/hla-imputed-sequences`, with
  the weighted vote adapted to favor closer donors) or `segment_knn`,
  which selects donors for each unsequenced block and weights them by
  sequence distance and whether they share the allele's first field.
- A confidence in `[0, 1]` for every imputed column.
- Negative positions address the leader peptide. `getAA("C*01:02", -1)`
  returns the last leader residue.

### Fixed

- `getNuc` raised `KeyError` for most alleles, `A*01:01` and `A*01:01:01:01`
  among them. A full name now returns its own sequence, and a shorter name
  stands for the first allele under it.
- A negative position indexed the string from the end and returned a wrong
  residue with no error. Position 0, an out-of-range position and a
  non-integer position now raise `ValueError`.
- `getARD` and `getXRD` cut every allele at the reference's end index, so an
  allele with an earlier insertion got a slice that ended early.
  `getARD("C*08:325Q")` ended in `GKKTLQ` and now ends in `TLQRAE`.
- `listExtendeds` counted an insertion as a C-terminal extension, so
  `C*17:01` was listed as both complete and extended.

### Upgrading

- A caller catching `IndexError` for a position past the end of an allele
  must catch `ValueError`.
- Whole-sequence comparisons no longer include inserted residues, so C\*17
  alleles are six transmembrane residues shorter than in 0.4.5.
- 194 of 27,527 cached protein sequences change, and 661 of 44,389
  nucleotide sequences.

### Verification

Checked against HLAtools 2.0.0 at IPD-IMGT/HLA 3.66.0, all eleven loci:
8,457,506 mature positions with matching labels and 710,933 leader
positions showed no residue disagreements. Another 342 mature positions
had no corresponding HLAtools label. Before the fix there were 9,645
mature residue disagreements across 210 alleles.

Imputation was scored by masked cross-validation on 3.66.0, with masks drawn
from the real unsequenced patterns and folds split by two-field name, so no
four-field sibling could supply the answer. Of the hidden residues,
`segment_knn` imputed 99.87% correctly, `nearest10` 99.81%, the family
consensus 99.79% and `nearest` 99.36%. Alleles with an expression suffix are
not imputed: they held 2.5% of the hidden residues but 37% of the errors,
which is consistent with null alleles stopping early after a frameshift that
no donor shares.
