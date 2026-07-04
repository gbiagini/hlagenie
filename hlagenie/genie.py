#!/usr/bin/env python3

# aa_matching.py - module for amino acid matching functions

# import necessary modules
from collections import namedtuple  # for structured position ranges
from functools import cmp_to_key  # for natural allele sorting
from . import db  # for database operations
from . import data_repository as dr  # for data repository operations
from . import redux  # for two-field allele reduction (ported from py-ard)
from . import alignment  # for text alignments (deletion vs unsequenced)
from . import kir  # for Bw4/Bw6/Aw4/Aw6 and KIR C1/C2 assignment
from . import serotype as serotype_module  # for HATS serological assignment
from .load import load_latest_version  # get most updated version of IMGT database
from .misc import regex_gen, coordinate  # for locating the mature-start column
from .smart_sort import smart_sort_comparator  # for natural allele sorting
from .configs import config  # for configurations

# Amino-acid position range for a locus, in IMGT numbering.
PositionRange = namedtuple(
    "PositionRange", ["min_position", "max_position", "num_positions"]
)


class GENIE:
    """
    Matching functions for HLA alleles
    Allows for matching of HLA alleles at the amino acid level
    """

    def __init__(
        self,
        imgt_version: str = "Latest",
        data_dir: str = None,
        load_mac: bool = True,
        cache_size: int = config["DEFAULT_CACHE_SIZE"],
        ungap: bool = True,
        imputed: bool = False,
        imputation_method: str = "nearest",
    ):
        # set values for needed variables
        self._data_dir = data_dir
        self.ungap = ungap
        self.load_mac = load_mac

        # allele-reduction data, loaded lazily on first multi-field allele
        # lookup so the cached fast path never pays the loading cost
        self._valid_alleles = None
        self._p_not_g = None

        # nucleotide sequences are large (~40 MB) and unused by protein-only
        # workflows, so they are built/loaded lazily on first access
        self._nuc_seqs = None
        self._imputed = imputed
        self._imputation_method = imputation_method

        # per-locus amino-acid position ranges, built lazily on first access
        self._position_ranges = None

        # per-locus text alignments for re-referencing, parsed lazily on first use
        self._referenced_alignments = {}

        # per-locus HATS-frame linear sequences for serotyping, built lazily
        self._serotype_alignments = {}

        # if database version is "Latest", get the latest version
        if imgt_version == "Latest":
            imgt_version = load_latest_version()

        self.imgt_version = imgt_version

        # make sure imputation method is valid
        if imputation_method not in ["nearest", "nearest10", "nearest10_weighted"]:
            raise ValueError(
                "Invalid imputation method specified, must be nearest or nearest10"
            )

        # create database connection to SQLite database
        self.db_connection = db.create_db_connection(
            data_dir, imgt_version, imputed, imputation_method
        )

        # save the IMGT version
        dr.set_db_version(self.db_connection, imgt_version)

        # load sequence data from database
        if self.ungap:
            self.full_seqs = dr.generate_ungapped_tables(
                self.db_connection, imgt_version, imputed, imputation_method
            )
            self.seqs = dr.generate_ungapped_mature_tables(self.db_connection)
            self.ards = dr.generate_ungapped_ard_table(self.db_connection, self.seqs)
            self.xrds = dr.generate_ungapped_xrd_table(self.db_connection, self.seqs)
        else:
            self.full_seqs = dr.generate_gapped_tables(
                self.db_connection, imgt_version, imputed, imputation_method
            )
            self.seqs = dr.generate_gapped_mature_tables(self.db_connection)
            self.ards = dr.generate_gapped_ard_table(self.db_connection, self.seqs)
            self.xrds = dr.generate_gapped_xrd_table(self.db_connection, self.seqs)

    @property
    def nuc_seqs(self):
        """Nucleotide sequences keyed by full allele name (built on first use)."""
        if self._nuc_seqs is None:
            if self.ungap:
                self._nuc_seqs = dr.generate_ungapped_nuc_tables(
                    self.db_connection,
                    self.imgt_version,
                    self._imputed,
                    self._imputation_method,
                )
            else:
                self._nuc_seqs = dr.generate_gapped_nuc_tables(
                    self.db_connection,
                    self.imgt_version,
                    self._imputed,
                    self._imputation_method,
                )
        return self._nuc_seqs

    def __del__(self):
        """Close the db connection, when HLAGenie instance goes away

        :return:
        """
        if hasattr(self, "db_connection") and self.db_connection:
            self.db_connection.close()

    def _reduce(self, allele: str) -> str:
        """Reduce a >2-field allele name to its two-field (U2) form.

        Names that are already two-field (or coarser) are returned unchanged.
        The nomenclature data is loaded on first use and reused thereafter.

        :param allele: allele name to reduce
        :return: two-field allele name
        """

        if allele.count(":") <= 1:
            return allele

        if self._valid_alleles is None:
            self._valid_alleles, self._p_not_g = dr.generate_nomenclature(
                self.db_connection, self.imgt_version
            )

        return redux.reduce_to_two_field(allele, self._valid_alleles, self._p_not_g)

    def reduce_allele(self, allele: str) -> str:
        """Reduce an allele name to its two-field (U2) form.

        Public wrapper around the internal reducer. Faithful to py-ard's
        ``redux(allele, "U2")`` for standard allele names.

        :param allele: allele name to reduce
        :return: two-field allele name
        """
        return self._reduce(allele)

    def getAA(self, allele: str, position: int):
        """
        Get the amino acid at a specific position in an allele

        :param allele: The allele to get the amino acid from
        :param position: The position to get the amino acid from
        :return: The amino acid at the specified position
        """

        allele = self._reduce(allele)

        # get the amino acid at the specified position
        return self.seqs[allele][position - 1]

    def getNuc(self, allele: str, position: int):
        """Get the nucleotide at a specific position in an allele

        Unlike the amino-acid lookups, a full (3- or 4-field) allele name is
        required: a single two-field name maps to many distinct nucleotide
        sequences (synonymous differences at the third field), so the name is
        not reduced. Alleles whose only name is two-field are looked up directly.

        :param allele: The full allele name to get the nucleotide from
        :type allele: str
        :param position: The position to get the nucleotide from
        :type position: int
        :return: The nucleotide at the specified position
        :raises ValueError: if the allele has no nucleotide sequence (e.g. a
            bare two-field name that maps to multiple sequences, or an unknown allele)
        """

        if allele not in self.nuc_seqs:
            raise ValueError(
                f"No nucleotide sequence for {allele!r}. getNuc requires a full "
                "(3- or 4-field) allele name, because one two-field name maps to "
                "multiple distinct nucleotide sequences."
            )

        # get the nucleotide at the specified position
        return self.nuc_seqs[allele][position - 1]

    def getPeptide(self, allele: str, start: int, stop: int):
        """
        Get the amino acid substring from a specified position to another specified position

        :param allele: The allele to get the amino acid substring from
        :param start: The position to start the substring
        :param stop: The position to end the substring
        :return: The amino acid substring from the specified positions
        """

        allele = self._reduce(allele)

        # get the amino acid substring
        return self.seqs[allele][start - 1 : stop]

    def getEpitope(self, allele: str, positions: list[int]):
        """
        Get the epitope string from a list of positions

        :param allele: The allele to get the epitope from
        :param positions: A list of positions to retrieve the epitope from
        :return: The epitope string from the specified positions
        """

        allele = self._reduce(allele)

        # get the epitope string
        return "_".join(
            [f"{position}{self.seqs[allele][position-1]}" for position in positions]
        )

    def isPositionMismatched(self, allele1: str, allele2: str, position: int):
        """
        Check if two alleles have a mismatch at a specified position

        :param allele1: The first allele to check
        :param allele2: The second allele to check
        :param position: The position to check
        :return: True if the alleles have a mismatch at the specified position, False otherwise
        """

        allele1 = self._reduce(allele1)
        allele2 = self._reduce(allele2)

        # get the amino acid at the specified position for each allele
        aa1 = self.getAA(allele1, position)
        aa2 = self.getAA(allele2, position)

        # check if the amino acids are the same
        return not (aa1 == aa2)

    def countAAMismatchesAllele(
        self,
        allele1donor: str,
        allele2donor: str,
        allele1recip: str,
        allele2recip: str,
        position: int,
    ):
        """
        Count the number of amino acid mismatches between two alleles at a specified position, adjusting for donor homozygosity

        :param allele1donor: The first allele of the donor to check
        :param allele2donor: The second allele of the donor to check
        :param allele1recip: The first allele of the recipient to check
        :param allele2recip: The second allele of the recipient to check
        :param position: The position to check
        :return: The number of amino acid mismatches between the two alleles at the specified position
        """
        allele1donor = self._reduce(allele1donor)
        allele2donor = self._reduce(allele2donor)
        allele1recip = self._reduce(allele1recip)
        allele2recip = self._reduce(allele2recip)

        # check if donor is homozygous
        donor_homozygous = False
        if allele1donor == allele2donor:
            donor_homozygous = True

        # get amino acids at specified position
        aa1_donor = self.getAA(allele1donor, position)
        aa2_donor = self.getAA(allele2donor, position)
        aa1_recip = self.getAA(allele1recip, position)
        aa2_recip = self.getAA(allele2recip, position)

        # count mismatches between donor and recipient
        mm_count = self.countAAMismatches(aa1_donor, aa2_donor, aa1_recip, aa2_recip)

        # adjust if donor is homozygous, due to mismatch being same AA
        if (mm_count == 2) and (donor_homozygous):
            mm_count = 1

        return mm_count

    def countAAMismatches(
        self, aa1_donor: str, aa2_donor: str, aa1_recip: str, aa2_recip: str
    ):
        """
        Count the number of amino acid mismatches at a position bewteen donor and recipient

        :param aa1_donor: The first amino acid of the donor to check
        :param aa2_donor: The second amino acid of the donor to check
        :param aa1_recip: The first amino acid of the recipient to check
        :param aa2_recip: The second amino acid of the recipient to check
        :return: The number of amino acid mismatches
        """

        # count mismatches between donor and recipient
        mm_count = 0
        if (aa1_donor != aa1_recip) and (aa1_donor != aa2_recip):
            mm_count += 1
        if (aa2_donor != aa2_recip) and (aa2_donor != aa1_recip):
            mm_count += 1

        return mm_count

    def getARD(self, allele: str):
        """
        Get the ARD sequence of an allele

        :param allele: The allele to get the ARD sequence from
        :return: The ARD sequence
        """

        # reduce to two field if greater than two field
        allele = self._reduce(allele)

        # get locus
        locus = allele.split("*")[0]

        # get the ARD sequence
        return self.seqs[allele][: self.ards[locus]]

    def getXRD(self, allele: str):
        """
        Get the XRD sequence of an allele

        :param allele: The allele to get the XRD sequence from
        :return: The XRD sequence
        """

        # reduce to two field if greater than two field
        allele = self._reduce(allele)

        # get locus
        locus = allele.split("*")[0]

        # get the ARD sequence
        return self.seqs[allele][: self.xrds[locus]]

    def kirLigand(self, allele: str):
        """Assign the Bw4/Bw6/Aw4/Aw6 or KIR C1/C2 group of an allele.

        Classification follows Osoegawa et al. (2022) from the residues at
        positions 76, 77, 80, 82 and 83. HLA-A alleles with a Bw4/Bw6 motif are
        reported as Aw4/Aw6; Bw-negative HLA-B alleles (B*46:01, B*73:01) are
        reported as their C1 epitope.

        :param allele: HLA-A, -B, or -C allele
        :return: one of "Bw4", "Bw6", "Aw4", "Aw6", "C1", "C2", "Negative",
            "Uncertain", or "Unknown" (if the key residues are not sequenced)
        :raises ValueError: if the allele is not an HLA-A, -B, or -C allele
        """
        allele = self._reduce(allele)
        locus = allele.split("*")[0]
        if locus not in ("A", "B", "C"):
            raise ValueError(
                "KIR ligand groups are only defined for HLA-A, -B, and -C alleles"
            )

        residues = {}
        for position in (76, 77, 80, 82, 83):
            try:
                residues[position] = self.getAA(allele, position)
            except (KeyError, IndexError):
                return "Unknown"
        if any(residue == "-" for residue in residues.values()):
            return "Unknown"  # a key residue was not sequenced

        return kir.assign(
            locus,
            residues[76],
            residues[77],
            residues[80],
            residues[82],
            residues[83],
        )

    def _reduce_full(self, allele: str) -> str:
        """Reduce an allele to two fields, including two-field P-not-G names.

        Unlike :meth:`_reduce`, this also resolves two-field P-not-G alleles
        (e.g. ``A*01:335`` -> ``A*01:01``), so serotyping matches HATS on the
        ARS-identical representative.
        """
        if self._valid_alleles is None:
            self._valid_alleles, self._p_not_g = dr.generate_nomenclature(
                self.db_connection, self.imgt_version
            )
        return redux.reduce_to_two_field(allele, self._valid_alleles, self._p_not_g)

    def _serotype_residues(self, locus: str):
        """Return {two-field allele: HATS-frame mature sequence} for a locus.

        HATS numbers by each allele's own linear sequence, so this reconstructs
        the mature sequence from the text alignment with deletions removed (but
        unsequenced positions kept), matching HATS's numbering. Where a two-field
        allele has several higher-resolution members, their residues are merged
        (any member's sequenced residue wins) so a fully sequenced member fills
        in for a partial one -- mirroring how HATS aggregates a two-field row.
        Built lazily and cached per locus.
        """
        if locus not in self._serotype_alignments:
            _ref_id, parsed = alignment.load_protein_alignment(
                self.imgt_version, locus
            )

            default_two = config["refseq"][locus]
            default_seq = parsed.get(config["refseq_full"][locus])
            if default_seq is None:
                default_seq = next(
                    seq
                    for fid, seq in parsed.items()
                    if self._reduce_full(fid) == default_two
                )
            residue_cols = [i for i, c in enumerate(default_seq) if c.isalpha()]
            ungapped = "".join(default_seq[i] for i in residue_cols)
            leader = coordinate(ungapped, regex_gen(config["first_ten"][default_two]))
            mature_start_col = residue_cols[leader]

            # Collect each two-field allele's aligned mature tails, then merge.
            tails = {}
            for full_id, seq in parsed.items():
                if full_id.split("*")[0] != locus:
                    continue
                reduced = self._reduce_full(full_id)
                tails.setdefault(reduced, []).append(seq[mature_start_col:])

            linear = {}
            for reduced, members in tails.items():
                width = max(len(tail) for tail in members)
                merged = []
                for col in range(width):
                    residue = alignment.UNSEQUENCED
                    for tail in members:
                        if col < len(tail) and tail[col] != alignment.UNSEQUENCED:
                            residue = tail[col]
                            break
                    merged.append(residue)
                # deletions ('.') are removed; unsequenced ('*') kept in place
                linear[reduced] = "".join(c for c in merged if c != ".")
            self._serotype_alignments[locus] = linear
        return self._serotype_alignments[locus]

    def serotype(self, allele: str):
        """Assign the serological specificity of an allele (HATS).

        Returns a :class:`hlagenie.serotype.Serotype` with the antigen, its
        qualifier (``F``/``S``/``I``/``U``), the broad/split/associated antigen
        names, and (for INCOMPLETE) the mismatch detail. Ported from HATS
        (Osoegawa et al.).

        :param allele: HLA allele
        :return: a :class:`Serotype`
        :raises ValueError: if the locus has no serological definitions
        """
        reduced = self._reduce_full(allele)
        locus = reduced.split("*")[0]
        try:
            serotype_module.load_definitions(locus)
        except FileNotFoundError:
            raise ValueError(
                f"No serological definitions for locus {locus!r}"
            )

        # A few alleles are too short to type and are curated by HATS.
        curated = serotype_module.insilico(reduced)
        if curated is not None:
            return curated

        sequence = self._serotype_residues(locus).get(reduced)
        if sequence is None:
            return serotype_module.UNASSIGNED

        return serotype_module.assign(locus, sequence, reduced)

    def listIncompletes(self, locus: str, seqtype: str = "prot"):
        """
        List the incomplete alleles in the database

        :param locus: The locus to list the incomplete alleles from
        :param seqtype: The sequence type to list the incomplete alleles for (prot or nuc)
        :return: A list of incomplete alleles
        """

        if seqtype == "prot":
            return dr.generate_incomplete_table(
                self.db_connection, locus, seqtype, self.seqs
            )
        elif seqtype == "nuc":
            return dr.generate_incomplete_table(
                self.db_connection, locus, seqtype, self.nuc_seqs
            )
        else:
            print("Invalid sequence type specified")

    def listCompletes(self, locus: str, seqtype: str = "prot"):
        """
        List the complete alleles in the database

        :param locus: The locus to list the complete alleles from
        :param seqtype: The sequence type to list the complete alleles for (prot or nuc)
        :return: A list of complete alleles
        """

        if seqtype == "prot":
            return dr.generate_completed_table(
                self.db_connection, locus, seqtype, self.seqs
            )
        elif seqtype == "nuc":
            return dr.generate_completed_table(
                self.db_connection, locus, seqtype, self.nuc_seqs
            )
        else:
            print("Invalid sequence type specified")

    def listExtendeds(self, locus: str, seqtype: str = "prot"):
        """
        List the extended alleles in the database

        :param locus: The locus to list the extended alleles from
        :param seqtype: The sequence type to list the extended alleles for (prot or nuc)
        :return: A list of extended alleles
        """

        if seqtype == "prot":
            return dr.generate_extended_table(
                self.db_connection, locus, seqtype, self.ungap, self.seqs
            )
        elif seqtype == "nuc":
            return dr.generate_extended_table(
                self.db_connection, locus, seqtype, self.ungap, self.nuc_seqs
            )
        else:
            print("Invalid sequence type specified")

    def positionRanges(self):
        """Return the amino-acid position range for every locus.

        Ports the ``hla_aa_position_ranges.R`` (HLAtools) functionality. Each
        value is a :class:`PositionRange` with ``min_position`` (negative leader
        start), ``max_position`` (mature length), and ``num_positions`` (protein
        alignment column count) in IMGT numbering. Built lazily on first use.

        :return: dict of ``locus -> PositionRange``
        """
        if self._position_ranges is None:
            raw = dr.generate_position_ranges(
                self.db_connection,
                self.imgt_version,
                self._imputed,
                self._imputation_method,
            )
            self._position_ranges = {
                locus: PositionRange(*values) for locus, values in raw.items()
            }
        return self._position_ranges

    def positionRange(self, locus: str):
        """Return the :class:`PositionRange` for a single locus.

        :param locus: HLA locus (e.g. ``"A"``, ``"DRB1"``)
        :return: :class:`PositionRange` for the locus
        """
        return self.positionRanges()[locus]

    def _position_grid(self, locus: str, positions=None, gap: str = "-"):
        """Build the (alleles, positions, rows) grid for a locus.

        Rows are amino acids per allele at each requested position, using the
        same mature 1-indexed numbering as :meth:`getAA`. Positions beyond an
        allele's length are filled with ``gap``.
        """
        if locus not in config["loci"]:
            raise ValueError(
                f"Unknown locus {locus!r}; expected one of {config['loci']}"
            )

        alleles = sorted(
            (a for a in self.seqs if a.split("*")[0] == locus),
            key=cmp_to_key(smart_sort_comparator),
        )

        if positions is None:
            ref_length = len(self.seqs[config["refseq"][locus]])
            positions = list(range(1, ref_length + 1))
        elif isinstance(positions, int):
            positions = [positions]
        else:
            positions = list(positions)

        rows = [
            [
                self.seqs[allele][p - 1] if 1 <= p <= len(self.seqs[allele]) else gap
                for p in positions
            ]
            for allele in alleles
        ]
        return alleles, positions, rows

    def positionTable(self, locus: str, positions=None, gap: str = "-"):
        """Return a pandas DataFrame of amino acids for every allele of a locus.

        Rows are alleles (natural-sorted), columns are amino-acid positions in
        the same mature 1-indexed numbering as :meth:`getAA`, and each cell is
        the residue at that position. Positions beyond a shorter allele are
        filled with ``gap``. Export with e.g. ``df.to_csv(path)`` or
        ``df.to_excel(path)``.

        :param locus: HLA locus (e.g. ``"A"``, ``"DRB1"``)
        :param positions: an iterable (or single int) of positions to include;
            ``None`` includes every position of the reference mature protein
        :param gap: fill value for positions an allele does not have
        :return: ``pandas.DataFrame`` indexed by allele, columns are positions
        :raises ImportError: if pandas is not installed
        """
        try:
            import pandas as pd
        except ImportError as e:
            raise ImportError(
                "positionTable requires pandas; install it with "
                "`pip install hlagenie[pandas]` (or `pip install pandas`). "
                "Use writePositionTable for a CSV export without pandas."
            ) from e

        alleles, positions, rows = self._position_grid(locus, positions, gap)
        return pd.DataFrame(rows, index=alleles, columns=positions)

    def writePositionTable(
        self, locus: str, path, positions=None, delimiter: str = ",", gap: str = "-"
    ):
        """Write the amino-acid position table for a locus to a delimited file.

        Same content as :meth:`positionTable`, written with the standard library
        so no pandas dependency is required. The first column is ``allele`` and
        the remaining column headers are the position numbers.

        :param locus: HLA locus (e.g. ``"A"``, ``"DRB1"``)
        :param path: output file path
        :param positions: positions to include (see :meth:`positionTable`)
        :param delimiter: field delimiter (``","`` for CSV, ``"\\t"`` for TSV)
        :param gap: fill value for positions an allele does not have
        :return: the path written
        """
        import csv

        alleles, positions, rows = self._position_grid(locus, positions, gap)
        with open(path, "w", newline="") as handle:
            writer = csv.writer(handle, delimiter=delimiter)
            writer.writerow(["allele"] + [str(p) for p in positions])
            for allele, row in zip(alleles, rows):
                writer.writerow([allele] + row)
        return path

    def _referenced_alignment(self, locus: str):
        """Load (lazily) the text alignment for a locus, reduced to two fields.

        Returns ``(two_field_alignment, mature_start_column)`` where the
        alignment maps each two-field allele to its column string (residues,
        ``.`` for deletions, ``X`` for unknown, and the unsequenced sentinel),
        and ``mature_start_column`` is the alignment column at which mature
        position 1 begins for this locus.
        """
        if locus not in self._referenced_alignments:
            _ref_id, parsed = alignment.load_protein_alignment(
                self.imgt_version, locus
            )

            # reduce full allele ids to two-field, keeping the first (most
            # complete) sequence per group and only this locus's alleles
            two_field = {}
            for full_id, seq in parsed.items():
                if full_id.split("*")[0] != locus:
                    continue
                reduced = self._reduce(full_id)
                if reduced not in two_field:
                    two_field[reduced] = seq

            # locate the mature-start column using the configured reference
            default_two = config["refseq"][locus]
            default_seq = parsed.get(config["refseq_full"][locus])
            if default_seq is None:
                default_seq = next(
                    seq
                    for fid, seq in parsed.items()
                    if self._reduce(fid) == default_two
                )
            residue_cols = [i for i, c in enumerate(default_seq) if c.isalpha()]
            ungapped = "".join(default_seq[i] for i in residue_cols)
            leader = coordinate(ungapped, regex_gen(config["first_ten"][default_two]))
            mature_start_col = residue_cols[leader]

            self._referenced_alignments[locus] = (two_field, mature_start_col)
        return self._referenced_alignments[locus]

    def _reference_grid(
        self, locus, reference, positions=None, deletion=".", unsequenced="*"
    ):
        """Build the (alleles, positions, rows) grid numbered by a reference."""
        if locus not in config["loci"]:
            raise ValueError(
                f"Unknown locus {locus!r}; expected one of {config['loci']}"
            )

        two_field, mature_start_col = self._referenced_alignment(locus)

        ref_two = self._reduce(reference)
        if ref_two not in two_field:
            raise ValueError(
                f"Reference allele {reference!r} is not an allele of locus {locus}"
            )

        # mature positions of the reference: its residues at/after the mature start
        ref_seq = two_field[ref_two]
        ref_cols = [
            i
            for i in range(mature_start_col, len(ref_seq))
            if ref_seq[i].isalpha()
        ]
        max_position = len(ref_cols)

        if positions is None:
            positions = list(range(1, max_position + 1))
        elif isinstance(positions, int):
            positions = [positions]
        else:
            positions = list(positions)

        out_of_range = [p for p in positions if not 1 <= p <= max_position]
        if out_of_range:
            raise ValueError(
                f"positions {out_of_range} are outside the range of reference "
                f"{ref_two} (1..{max_position})"
            )
        column_for = [ref_cols[p - 1] for p in positions]

        def classify(char):
            if char == ".":
                return deletion
            if char == alignment.UNSEQUENCED:
                return unsequenced
            return char  # a residue letter, or "X" for an unknown residue

        alleles = sorted(two_field, key=cmp_to_key(smart_sort_comparator))
        rows = [
            [classify(two_field[allele][col]) for col in column_for]
            for allele in alleles
        ]
        return alleles, positions, rows

    def referenceTable(
        self,
        locus: str,
        reference: str,
        positions=None,
        deletion: str = ".",
        unsequenced: str = "*",
    ):
        """Return a per-position amino acid table numbered by a reference allele.

        Like :meth:`positionTable`, but positions are numbered by the residues of
        ``reference`` rather than the locus's default reference. Because it uses
        the IMGT text alignment, cells distinguish a residue, a true deletion
        (``deletion``, where the reference has a residue the allele lacks), and
        an unsequenced position (``unsequenced``); ``X`` marks an unknown
        residue. Choosing an extended allele as the reference exposes positions
        that are deletions in the other alleles.

        :param locus: HLA locus (e.g. ``"A"``)
        :param reference: allele whose residues define the position numbering
        :param positions: positions to include (see :meth:`positionTable`);
            ``None`` includes every mature position of the reference
        :param deletion: marker for a position the allele is missing (a deletion)
        :param unsequenced: marker for a position the allele did not sequence
        :return: ``pandas.DataFrame`` indexed by allele, columns are positions
        :raises ImportError: if pandas is not installed
        """
        try:
            import pandas as pd
        except ImportError as e:
            raise ImportError(
                "referenceTable requires pandas; install it with "
                "`pip install hlagenie[pandas]` (or `pip install pandas`). "
                "Use writeReferenceTable for a CSV export without pandas."
            ) from e

        alleles, positions, rows = self._reference_grid(
            locus, reference, positions, deletion, unsequenced
        )
        return pd.DataFrame(rows, index=alleles, columns=positions)

    def writeReferenceTable(
        self,
        locus: str,
        reference: str,
        path,
        positions=None,
        delimiter: str = ",",
        deletion: str = ".",
        unsequenced: str = "*",
    ):
        """Write the reference-numbered amino acid table to a delimited file.

        Same content as :meth:`referenceTable`, using only the standard library
        (no pandas dependency).

        :param locus: HLA locus
        :param reference: allele whose residues define the position numbering
        :param path: output file path
        :param positions: positions to include (see :meth:`referenceTable`)
        :param delimiter: field delimiter (``","`` for CSV, ``"\\t"`` for TSV)
        :param deletion: marker for a deletion
        :param unsequenced: marker for an unsequenced position
        :return: the path written
        """
        import csv

        alleles, positions, rows = self._reference_grid(
            locus, reference, positions, deletion, unsequenced
        )
        with open(path, "w", newline="") as handle:
            writer = csv.writer(handle, delimiter=delimiter)
            writer.writerow(["allele"] + [str(p) for p in positions])
            for allele, row in zip(alleles, rows):
                writer.writerow([allele] + row)
        return path
