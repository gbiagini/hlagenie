#!/usr/bin/env python3

# aa_matching.py - module for amino acid matching functions

# import necessary modules
from collections import namedtuple  # for structured position ranges
from functools import cmp_to_key  # for natural allele sorting
from . import db  # for database operations
from . import data_repository as dr  # for data repository operations
from . import redux  # for two-field allele reduction (ported from py-ard)
from .load import load_latest_version  # get most updated version of IMGT database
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
