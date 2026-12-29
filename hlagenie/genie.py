#!/usr/bin/env python3

# aa_matching.py - module for amino acid matching functions

# import necessary modules
from pathlib import Path  # for path manipulation
import pyard  # for HLA nomenclature
from . import db  # for database operations
from . import data_repository as dr  # for data repository operations
from .load import load_latest_version  # get most updated version of IMGT database
from .configs import config  # for configurations
from . import impute  # for inferring unsequenced residues
from . import indels  # for insertions and deletions
from .misc import coordinate, regex_gen  # for finding the mature protein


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
        imputation_method: str = "segment_knn",
    ):
        # set values for needed variables
        self._data_dir = data_dir
        self.ungap = ungap
        self.load_mac = load_mac

        # if database version is "Latest", get the latest version
        if imgt_version == "Latest":
            imgt_version = load_latest_version()

        self.imgt_version = imgt_version
        self.imputed = imputed
        self.imputation_method = imputation_method

        # make sure imputation method is valid
        if imputation_method not in impute.METHODS:
            raise ValueError(
                "Invalid imputation method specified, must be one of "
                + ", ".join(impute.METHODS)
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
                self.db_connection, imgt_version, imputed, imputation_method, self.load_mac
            )
            self.nuc_seqs = dr.generate_ungapped_nuc_tables(
                self.db_connection, imgt_version, imputed, imputation_method
            )
            self.seqs = dr.generate_ungapped_mature_tables(self.db_connection)
            self.ards = dr.generate_ungapped_ard_table(self.db_connection, self.seqs)
            self.xrds = dr.generate_ungapped_xrd_table(self.db_connection, self.seqs)
        else:
            self.full_seqs = dr.generate_gapped_tables(
                self.db_connection, imgt_version, imputed, imputation_method, self.load_mac
            )
            self.nuc_seqs = dr.generate_gapped_nuc_tables(
                self.db_connection, imgt_version, imputed, imputation_method
            )
            self.seqs = dr.generate_gapped_mature_tables(self.db_connection)
            self.ards = dr.generate_gapped_ard_table(self.db_connection, self.seqs)
            self.xrds = dr.generate_gapped_xrd_table(self.db_connection, self.seqs)

        # length of the leader peptide for each locus, from the reference allele
        self.leader_lengths = {
            locus: len(self.full_seqs[ref_allele]) - len(self.seqs[ref_allele])
            for locus, ref_allele in config["refseq"].items()
        }

        # per-column state of each sequence: "." sequenced, "*" not sequenced,
        # "i" imputed, "X" absent. Without this an unsequenced residue reads as
        # a gap and is counted as a mismatch.
        suffix = "ungapped_state" if self.ungap else "gapped_state"
        self.full_states = db.load_locus_tables(self.db_connection, suffix, "state")
        self.nuc_states = db.load_locus_tables(
            self.db_connection,
            "ungapped_nuc_state" if self.ungap else "gapped_nuc_state",
            "state",
        )
        self.states = {
            allele: state[self.leader_lengths[allele.split("*")[0]] :]
            for allele, state in self.full_states.items()
        }

    def isUnknown(self, allele: str, position: int, seqtype: str = "prot") -> bool:
        """
        Check whether IPD-IMGT/HLA has not sequenced a position of an allele

        An imputed position counts as unknown: the residue is inferred, not
        observed.

        :param allele: The allele to check
        :param position: The position to check, in IPD-IMGT/HLA numbering
        :param seqtype: "prot" for the mature protein, "full" to include the leader
        :return: True if the position is not sequenced or is imputed
        """

        allele = self._reduce(allele)
        states = self.full_states if seqtype == "full" else self.states

        if allele not in states:
            raise KeyError(f"{allele} is not in the database")

        index = position - 1 if position > 0 else position
        try:
            state = states[allele][index]
        except IndexError:
            raise IndexError(f"Position {position} is outside {allele}")

        return state in ("*", impute.STATE_IMPUTED, "X")

    def _reduce(self, allele: str) -> str:
        """Reduce an allele to the two-field key the tables are stored under"""

        if allele.count(":") > 1:
            try:
                return self.ard.redux(allele, "U2")
            except AttributeError:
                # add an ard object
                self.ard = pyard.init(
                    self.imgt_version, load_mac=self.load_mac, config=config["pyard"]
                )
                return self.ard.redux(allele, "U2")

        return allele

    def __del__(self):
        """Close the db connection, when HLAGenie instance goes away

        :return:
        """
        if hasattr(self, "db_connection") and self.db_connection:
            self.db_connection.close()

    def _residue(self, allele: str, position: int):
        """
        Get the amino acid at a position of an allele already reduced to its key

        Positions follow the IPD-IMGT/HLA convention: the mature protein is
        numbered from 1, the leader peptide from -1 backwards, and there is no
        position 0.

        :param allele: The allele (as stored) to get the amino acid from
        :param position: The position to get the amino acid from
        :return: The amino acid at the specified position
        """

        mature = self.seqs[allele]
        leader = self.leader_lengths[allele.split("*")[0]]

        # bool is a subclass of int, but is not a position
        if isinstance(position, bool) or not isinstance(position, int):
            # ValueError for every invalid position, so callers catch one type
            raise ValueError(  # noqa: TRY004
                f"{allele}: position {position!r} is not valid; "
                "positions must be integers"
            )

        if position == 0 or position < -leader or position > len(mature):
            raise ValueError(
                f"{allele}: position {position} is not valid; valid positions "
                f"are -{leader}..-1 and 1..{len(mature)}"
            )

        if position < 0:
            return self.full_seqs[allele][leader + position]

        return mature[position - 1]

    def getAA(self, allele: str, position: int):
        """
        Get the amino acid at a specific position in an allele

        :param allele: The allele to get the amino acid from
        :param position: The position to get the amino acid from. Positive for
            the mature protein, negative for the leader peptide, never 0
        :return: The amino acid at the specified position
        """

        if allele.count(":") > 1:
            try:
                allele = self.ard.redux(allele, "U2")
            except AttributeError:
                # add an ard object
                self.ard = pyard.init(
                    self.imgt_version, load_mac=self.load_mac, config=config["pyard"]
                )
                allele = self.ard.redux(allele, "U2")

        # get the amino acid at the specified position
        return self._residue(allele, position)

    def getNuc(self, allele: str, position: int):
        """Get the nucleotide at a specific position in an allele

        Alleles that share a two-field name can differ in nucleotide sequence,
        so a full name is looked up as it is. A shorter name stands for the
        first allele under it, so A*01:01 means A*01:01:01:01.

        :param allele: The allele to get the nucleotide from
        :type allele: str
        :param position: The position to get the nucleotide from
        :type position: int
        :return: The nucleotide at the specified position
        """

        if allele not in self.nuc_seqs:
            # remember the answer: finding it scans every name
            found = self.__dict__.setdefault("_nuc_names", {})
            if allele not in found:
                found[allele] = self._find_record(allele, self.nuc_seqs)
            allele = found[allele]

        # nucleotide positions start at 1
        nuc_seq = self.nuc_seqs[allele]
        if (
            isinstance(position, bool)
            or not isinstance(position, int)
            or position < 1
            or position > len(nuc_seq)
        ):
            raise ValueError(
                f"{allele}: nucleotide position {position!r} is not valid; "
                f"valid positions are 1..{len(nuc_seq)}"
            )

        # get the nucleotide at the specified position
        return nuc_seq[position - 1]

    def getPeptide(self, allele: str, start: int, stop: int):
        """
        Get the amino acid substring from a specified position to another specified position

        :param allele: The allele to get the amino acid substring from
        :param start: The position to start the substring
        :param stop: The position to end the substring (inclusive)
        :return: The amino acid substring from the specified positions
        """

        if start > stop:
            raise ValueError(f"start position {start} is after stop position {stop}")

        if allele.count(":") > 1:
            try:
                allele = self.ard.redux(allele, "U2")
            except AttributeError:
                # add an ard object
                self.ard = pyard.init(
                    self.imgt_version, load_mac=self.load_mac, config=config["pyard"]
                )
                allele = self.ard.redux(allele, "U2")

        # get the amino acid substring; there is no position 0 between -1 and 1
        return "".join(
            [
                self._residue(allele, position)
                for position in range(start, stop + 1)
                if position != 0 or start == 0 or stop == 0
            ]
        )

    def getEpitope(self, allele: str, positions: list[int]):
        """
        Get the epitope string from a list of positions

        :param allele: The allele to get the epitope from
        :param positions: A list of positions to retrieve the epitope from
        :return: The epitope string from the specified positions
        """

        if allele.count(":") > 1:
            try:
                allele = self.ard.redux(allele, "U2")
            except AttributeError:
                # add an ard object
                self.ard = pyard.init(
                    self.imgt_version, load_mac=self.load_mac, config=config["pyard"]
                )
                allele = self.ard.redux(allele, "U2")

        # get the epitope string
        return "_".join(
            [f"{position}{self._residue(allele, position)}" for position in positions]
        )

    def isPositionMismatched(self, allele1: str, allele2: str, position: int):
        """
        Check if two alleles have a mismatch at a specified position

        A gap in either allele is an indel, not an amino acid mismatch; use
        compareAlleles to list indels.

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

        # a position IPD-IMGT/HLA has not sequenced is not a difference; it is
        # an absence of evidence, and counting it as a mismatch is what made
        # hlagenie-match report 70 mismatches between C*01:11 and C*01:02
        if self.isUnknown(allele1, position) or self.isUnknown(allele2, position):
            return False

        # an indel is not a substitution
        if indels.GAP in (aa1, aa2):
            return False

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

        # a position that IPD-IMGT/HLA has not sequenced in any of the four
        # alleles cannot be scored, so report no mismatch rather than a
        # difference that may not exist
        if any(
            self.isUnknown(allele, position)
            for allele in (allele1donor, allele2donor, allele1recip, allele2recip)
        ):
            return 0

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

        A gap is not an amino acid, so it is never a mismatch. A donor residue
        is compared with the residues the recipient has at the position, and
        with none there it is an indel rather than a mismatch.

        :param aa1_donor: The first amino acid of the donor to check
        :param aa2_donor: The second amino acid of the donor to check
        :param aa1_recip: The first amino acid of the recipient to check
        :param aa2_recip: The second amino acid of the recipient to check
        :return: The number of amino acid mismatches
        """

        # count mismatches between donor and recipient
        recip = {aa1_recip, aa2_recip} - {indels.GAP}
        if not recip:
            return 0

        return sum(
            aa != indels.GAP and aa not in recip for aa in (aa1_donor, aa2_donor)
        )

    def _load_records(self, locus: str):
        """Every record of a locus as aligned, and the numbering of its columns"""

        if locus not in config["loci"]:
            raise ValueError(f"{locus} is not one of {', '.join(config['loci'])}")

        # built on first use; most callers never need the full alignment
        cache = self.__dict__.setdefault("_record_cache", {})
        if locus not in cache:
            seqs, states = dr.generate_record_tables(
                self.db_connection,
                self.imgt_version,
                locus,
                self.imputed,
                self.imputation_method,
            )
            ref_two_field = config["refseq"][locus]
            reference = self._find_record(ref_two_field, seqs)
            ref_seq = seqs[reference]
            start = coordinate(ref_seq, regex_gen(config["first_ten"][ref_two_field]))
            frame = indels.ReferenceFrame(locus, ref_seq, start)
            cache[locus] = (seqs, states, reference, frame)

        return cache[locus]

    @staticmethod
    def _find_record(allele: str, seqs: dict) -> str:
        """The record a name stands for: itself, or the first one under it

        The first record in the alignment file is the lowest-numbered name. A
        name without an expression suffix never stands for a suffixed record.
        """

        if allele in seqs:
            return allele

        suffix = allele[-1] if allele[-1].isalpha() else ""
        prefix = allele.removesuffix(suffix) + ":"
        below = [name for name in seqs if name.startswith(prefix)]
        for name in below:
            if (name[-1] if name[-1].isalpha() else "") == suffix:
                return name

        hint = f"; did you mean {', '.join(below[:3])}?" if below else ""
        raise KeyError(f"{allele} is not in the alignment{hint}")

    def compareAlleles(self, allele1: str, allele2: str) -> indels.AlleleComparison:
        """
        List the differences between two alleles of one locus

        Substitutions and indels are separate lists, both numbered on the
        locus reference sequence. A deleted residue is an indel, never a
        substitution. Positions not sequenced in either allele are listed, not
        counted as matches.

        A full allele name is compared as it is. A shorter name stands for the
        first allele under it, so DQB1*05:03 means DQB1*05:03:01:01; the result
        carries the full names used.

        With imputed=True the inferred sequence is compared, and each result
        that rests on it is marked. What could not be inferred, such as an
        allele with an expression suffix, is still listed as unsequenced.

        :param allele1: The first allele to compare
        :param allele2: The second allele to compare
        :return: The substitutions, indels and positions not compared
        """

        locus = allele1.split("*")[0]
        if allele2.split("*")[0] != locus:
            raise ValueError(f"{allele1} and {allele2} are not of the same locus")

        seqs, states, reference, frame = self._load_records(locus)
        record1 = self._find_record(allele1, seqs)
        record2 = self._find_record(allele2, seqs)

        return indels.compare(
            frame,
            reference,
            record1,
            (seqs[record1], states[record1]),
            record2,
            (seqs[record2], states[record2]),
        )

    def listIndels(self, locus: str, csv_path=None) -> list[indels.IndelSummary]:
        """
        List every indel of a locus relative to its reference sequence

        :param locus: The locus to list the indels of
        :param csv_path: Also write the list to this file
        :return: One entry per distinct indel, with the records that carry it
        """

        seqs, states, reference, frame = self._load_records(locus)
        rows = indels.summarize(frame, reference, self.imgt_version, seqs, states)

        if csv_path is not None:
            indels.write_indels_csv(rows, csv_path)

        return rows

    def getARD(self, allele: str):
        """
        Get the ARD sequence of an allele

        :param allele: The allele to get the ARD sequence from
        :return: The ARD sequence
        """

        # reduce to two field if greater than two field
        if allele.count(":") > 1:
            try:
                allele = self.ard.redux(allele, "U2")
            except AttributeError:
                # add an ard object
                self.ard = pyard.init(
                    self.imgt_version, load_mac=self.load_mac, config=config["pyard"]
                )
                allele = self.ard.redux(allele, "U2")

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
        if allele.count(":") > 1:
            try:
                allele = self.ard.redux(allele, "U2")
            except AttributeError:
                # add an ard object
                self.ard = pyard.init(
                    self.imgt_version, load_mac=self.load_mac, config=config["pyard"]
                )
                allele = self.ard.redux(allele, "U2")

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
                self.db_connection, locus, seqtype, self.seqs, self.states
            )
        elif seqtype == "nuc":
            return dr.generate_incomplete_table(
                self.db_connection, locus, seqtype, self.nuc_seqs, self.nuc_states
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
                self.db_connection, locus, seqtype, self.seqs, self.states
            )
        elif seqtype == "nuc":
            return dr.generate_completed_table(
                self.db_connection, locus, seqtype, self.nuc_seqs, self.nuc_states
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
