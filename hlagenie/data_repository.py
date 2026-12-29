import copy
import functools
import sqlite3
import hlagenie.load
from hlagenie.configs import config
from hlagenie.smart_sort import smart_sort_comparator
from . import db
from .misc import (
    find_gaps,
    regex_gen,
    coordinate,
    coordinate_end,
    kept_columns,
    apply_columns,
)
from .load import load_alignment_txt, STATE_UNKNOWN, STATE_ABSENT
from . import impute as impute_module
import pyard  # for HLA nomenclature


# column states that mean the residue was not read off a sequenced allele
INCOMPLETE_STATES = frozenset(
    {STATE_UNKNOWN, STATE_ABSENT, impute_module.STATE_IMPUTED}
)

# one alignment per locus and sequence type, kept for the life of the process
# so that the gapped and ungapped builders do not fetch or impute twice
_alignments = {}


def locus_alignment(
    imgt_version, locus: str, seqtype: str, imputed: bool, imputation_method: str
):
    """The text alignment of one locus, imputed if asked for

    Imputation runs here, on full allele names at the full alignment width,
    before any reduction to two fields: every record is available as a donor,
    and the columns still line up with the reference.

    :return: (sequences, states, confidences); confidences is None unless imputed
    """

    key = (imgt_version, locus, seqtype, imputed, imputation_method)
    if key in _alignments:
        return _alignments[key]

    seqs, states = load_alignment_txt(imgt_version, locus, seqtype)

    # DRB1 and DRB3/4/5 share a file; keep only this locus
    keep = [a for a in seqs if a.split("*")[0] == locus]
    seqs = {a: seqs[a] for a in keep}
    states = {a: states[a] for a in keep}

    confidences = None
    if imputed:
        seqs, states, confidences = impute_module.impute_locus(
            seqs, states, imputation_method
        )

    _alignments[key] = (seqs, states, confidences)
    return _alignments[key]


def generate_record_tables(
    db_conn: sqlite3.Connection, imgt_version, locus: str, imputed, imputation_method
):
    """
    Create tables with the aligned sequence of every record of a locus

    Unlike the other tables these keep full allele names and every alignment
    column, because records that share a two-field name can differ by an indel.
    They are built once and then read back. An imputed database is a separate
    file for each release and method, so the two kinds never mix.

    :param db_conn: The database connection object
    :param imgt_version: The version of the IMGT/HLA database
    :param locus: The locus to load
    :param imputed: whether to infer the unsequenced residues
    :param imputation_method: the method to infer them with
    :return: tuple of (sequences, states), both dicts keyed by full allele name
        in the order of the alignment file
    """

    names = [f"{locus}_record", f"{locus}_record_state"]
    if db.tables_exist(db_conn, names):
        return (
            db.load_dict(db_conn, names[0], ("allele", "seq")),
            db.load_dict(db_conn, names[1], ("allele", "state")),
        )

    seqs, states, _ = locus_alignment(
        imgt_version, locus, "prot", imputed, imputation_method
    )
    db.save_dict(db_conn, names[0], seqs, ("allele", "seq"))
    db.save_dict(db_conn, names[1], states, ("allele", "state"))

    return seqs, states


def generate_gapped_tables(
    db_conn: sqlite3.Connection, imgt_version, imputed, imputation_method, load_mac: bool = True
):
    """
    Create tables with gapped sequences for every allele in the IMGT/HLA database for each locus

    :param db_conn: The database connection object
    :return: dictionary of gapped sequences
    """

    # check if the tables exist so as to not rebuild if unnecessary
    if db.tables_exist(db_conn, config["gapped_tables"]):
        return db.load_gapped_tables(db_conn)

    # initialize pyard object
    ard = pyard.init(imgt_version, load_mac=load_mac, config=config["pyard"])

    # initialize the dictionary to store all sequences
    gapped_seqs = {}

    # retrieve multiple sequence alignment for each locus
    for locus in config["loci"]:
        # load the sequence alignment
        seqs, states, confidences = locus_alignment(
            imgt_version, locus, "prot", imputed, imputation_method
        )

        # turn the sequence alignment into a dictionary

        ## initialize a per-locus dictionary
        loc_seqs = {}
        loc_states = {}
        loc_conf = {}

        ## iterate through the sequence alignment
        for record_id, sequence in seqs.items():
            ### use py-ard to get two-field allele
            allele = ard.redux(record_id, "U2")

            # for DRB345, skip if not specific locus
            if allele.split("*")[0] != locus:
                continue

            ### only add allele if not already present to avoid overwriting with less complete sequence
            if allele not in loc_seqs.keys():
                loc_seqs[allele] = sequence
                loc_states[allele] = states[record_id]
                if confidences:
                    loc_conf[allele] = confidences[record_id]

        # save the sequence alignment to the database
        db.save_dict(db_conn, f"{locus}_gapped", loc_seqs, ("allele", "seq"))
        db.save_dict(
            db_conn, f"{locus}_gapped_state", loc_states, ("allele", "state")
        )
        if loc_conf:
            db.save_dict(
                db_conn, f"{locus}_gapped_conf", loc_conf, ("allele", "confidence")
            )

        # update overall dictionary
        gapped_seqs.update(loc_seqs)

    return gapped_seqs


def generate_gapped_mature_tables(db_conn: sqlite3.Connection):
    """
    Create tables with gapped mature sequences for every allele in the IMGT/HLA database for each locus

    :return: dictionary of gapped mature sequences
    """

    # check if the tables exist so as to not rebuild if unnecessary
    if db.tables_exist(db_conn, config["gapped_mature_tables"]):
        return db.load_gapped_mature_tables(db_conn)

    # initialize dictionary to store all sequences
    mature_seqs = {}

    # retrieve gapped sequences for each locus
    for locus in config["loci"]:
        # get the gapped sequences
        locus_seqs = db.load_dict(db_conn, f"{locus}_gapped", ("allele", "seq"))

        # get the reference sequence
        ref_allele = config["refseq"][locus]
        for record, seq in locus_seqs.items():
            if record == ref_allele:
                ref_seq = seq
                break

        # get the regex based on the first ten residues
        regex = regex_gen(config["first_ten"][ref_allele])

        # get the start coordinates based on reference sequence
        start_coords = coordinate(ref_seq, regex)

        # initialize a per-locus dictionary
        loc_dict = {}

        # iterate through the sequences, removing the leader sequence
        for key, value in locus_seqs.items():
            loc_dict[key] = value[start_coords:]

        # save the dictionary to the database
        db.save_dict(db_conn, f"{locus}_gapped_mature", loc_dict, ("allele", "seq"))

        # update overall dictionary
        mature_seqs.update(loc_dict)

    return mature_seqs


# TODO - consider if this should leave positions which are simply unknown (current) or also remove these
def generate_ungapped_tables(
    db_conn: sqlite3.Connection, imgt_version, imputed, imputation_method, load_mac: bool = True
):
    """
    Create tables with ungapped sequences for every allele in the IMGT/HLA database for each locus

    :param db_conn: The database connection object
    :return: dictionary of ungapped sequences
    """

    # check if the tables exist so as to not rebuild if unnecessary
    if db.tables_exist(db_conn, config["ungapped_tables"]):
        return db.load_ungapped_tables(db_conn)

    # initialize pyard object
    ard = pyard.init(imgt_version, load_mac=load_mac, config=config["pyard"])

    # initialize the dictionary to store all sequences
    ungapped_seqs = {}

    # retrieve multiple sequence alignment for each locus
    for locus in config["loci"]:
        # load the sequence alignment
        seqs, states, confidences = locus_alignment(
            imgt_version, locus, "prot", imputed, imputation_method
        )

        # get the reference sequence
        ref_allele = config["refseq"][locus]
        for record_id, sequence in seqs.items():
            if ard.redux(record_id, "U2") == ref_allele:
                ref_seq = sequence
                break

        # turn the sequence alignment into a dictionary

        ## initialize a per-locus dictionary
        loc_seqs = {}
        loc_states = {}
        loc_conf = {}

        ## iterate through the sequence alignment
        for record_id, sequence in seqs.items():
            ### use py-ard to get two-field allele
            allele = ard.redux(record_id, "U2")

            # for DRB345, skip if not specific locus
            if allele.split("*")[0] != locus:
                continue

            ### only add allele if not already present to avoid overwriting with less complete sequence
            if allele not in loc_seqs.keys():
                #### remove the reference gap columns from the sequence, and
                #### cut the state and confidence to the same columns
                columns = kept_columns(sequence, ref_seq)

                loc_seqs[allele] = apply_columns(sequence, columns)
                loc_states[allele] = apply_columns(states[record_id], columns)
                if confidences:
                    loc_conf[allele] = apply_columns(confidences[record_id], columns)

        # save the sequence alignment to the database
        db.save_dict(db_conn, f"{locus}_ungapped", loc_seqs, ("allele", "seq"))
        db.save_dict(
            db_conn, f"{locus}_ungapped_state", loc_states, ("allele", "state")
        )
        if loc_conf:
            db.save_dict(
                db_conn, f"{locus}_ungapped_conf", loc_conf, ("allele", "confidence")
            )

        # update overall dictionary
        ungapped_seqs.update(loc_seqs)

    return ungapped_seqs


def generate_completed_table(
    db_conn: sqlite3.Connection, locus: str, seqtype: str, seqs: dict, states: dict
):
    """
    Create table with list of allele with completed sequences

    :param db_conn: SQLite3 database connection object to HLAGenie database
    :type db_conn: sqlite3.Connection
    :param locus: HLA locus to generate completed table for
    :type locus: str
    :param seqtype: sequence type to generate completed table for
    :type seqtype: str
    :param seqs: dictionary of sequences
    :type seqs: dict
    :return: list of alleles with completed sequences
    """

    if db.table_exists(db_conn, f"{locus}_completed_{seqtype}"):
        return db.load_set(db_conn, f"{locus}_completed_{seqtype}", ("allele"))

    # an allele is complete when every column of it has been sequenced, gaps
    # and all; a deletion is known sequence, not missing sequence
    completed = [
        allele
        for allele in seqs
        if allele.split("*")[0] == locus
        and set(states[allele]).isdisjoint(INCOMPLETE_STATES)
    ]

    # remove null alleles
    completed = [allele for allele in completed if not allele[-1].isalpha()]

    # save the list to the database
    db.save_set(db_conn, f"{locus}_completed_{seqtype}", set(completed), ("allele"))

    return completed


def generate_incomplete_table(
    db_conn: sqlite3.Connection, locus: str, seqtype: str, seqs: dict, states: dict
):
    """
    Create table with list of allele with incomplete sequences

    :param db_conn: SQLite3 database connection object to HLAGenie database
    :type db_conn: sqlite3.Connection
    :param locus: HLA locus to generate incomplete table for
    :type locus: str
    :param seqtype: sequence type to generate incomplete table for
    :type seqtype: str
    :param seqs: dictionary of sequences
    :type seqs: dict
    :return: list of alleles with incomplete sequences
    """

    if db.table_exists(db_conn, f"{locus}_incomplete_{seqtype}"):
        return db.load_set(db_conn, f"{locus}_incomplete_{seqtype}", ("allele"))

    # an allele is incomplete when IPD-IMGT/HLA has not sequenced part of it.
    # Classifying on gaps instead counted a deletion as missing sequence, which
    # is how DQA1*02:01 came to be called incomplete over one deleted residue.
    incomplete = [
        allele
        for allele in seqs
        if allele.split("*")[0] == locus
        and not set(states[allele]).isdisjoint(INCOMPLETE_STATES)
    ]

    # remove null alleles
    incomplete = [allele for allele in incomplete if not allele[-1].isalpha()]

    # save the list to the database
    db.save_set(db_conn, f"{locus}_incomplete_{seqtype}", set(incomplete), ("allele"))

    return incomplete


def generate_extended_table(
    db_conn: sqlite3.Connection, locus: str, seqtype: str, ungap: bool, seqs: dict
):
    """
    Create table with list of allele with extended sequences

    :param db_conn: SQLite3 database connection object to HLAGenie database
    :type db_conn: sqlite3.Connection
    :param locus: HLA locus to generate extended table for
    :type locus: str
    :param seqtype: sequence type to generate extended table for
    :type seqtype: str
    :param ungap: whether ungapped sequences were used
    :type ungap: bool
    :param seqs: dictionary of sequences
    :type seqs: dict
    :return: list of alleles with extended sequences
    """

    if db.table_exists(db_conn, f"{locus}_extended_{seqtype}"):
        return db.load_set(db_conn, f"{locus}_extended_{seqtype}", ("allele"))

    if seqtype == "prot":
        # get the reference sequence
        ref_allele = config["refseq"][locus]
    else:
        # get the reference sequence
        ref_allele = config["refseq_full"][locus]

    # get the reference sequence
    ref_seq = seqs[ref_allele]

    # limit to alleles in locus
    loc_seqs = {
        allele: seq for allele, seq in seqs.items() if allele.split("*")[0] == locus
    }

    # check if ungap=True was used
    if ungap:
        # get the length of the reference sequence
        ref_len = len(ref_seq)

        # initialize list to store extended alleles
        extended = [allele for allele, seq in loc_seqs.items() if len(seq) > ref_len]
    else:
        # get the gaps in the reference sequence
        gaps = len(find_gaps(ref_seq))
        # initialize list to store extended alleles
        extended = [
            allele for allele, seq in loc_seqs.items() if len(find_gaps(seq)) < gaps
        ]

    # save the list to the database
    db.save_set(db_conn, f"{locus}_extended_{seqtype}", set(extended), ("allele"))

    return extended


def generate_ungapped_mature_tables(db_conn: sqlite3.Connection):
    """
    Create tables with ungapped mature sequences for every allele in the IMGT/HLA database for each locus

    :return: dictionary of ungapped mature sequences
    """

    # check if the tables exist so as to not rebuild if unnecessary
    if db.tables_exist(db_conn, config["ungapped_mature_tables"]):
        return db.load_ungapped_mature_tables(db_conn)

    # initialize dictionary to store all sequences
    mature_seqs = {}

    # retrieve gapped sequences for each locus
    for locus in config["loci"]:
        # get the gapped sequences
        locus_seqs = db.load_dict(db_conn, f"{locus}_ungapped", ("allele", "seq"))

        # get the reference sequence
        ref_allele = config["refseq"][locus]
        for record, seq in locus_seqs.items():
            if record == ref_allele:
                ref_seq = seq
                break

        # get the regex based on the first ten residues
        regex = regex_gen(config["first_ten"][ref_allele])

        # get the start coordinates based on reference sequence
        start_coords = coordinate(ref_seq, regex)

        # initialize a per-locus dictionary
        loc_dict = {}

        # iterate through the sequences, removing the leader sequence
        for key, value in locus_seqs.items():
            loc_dict[key] = value[start_coords:]

        # save the dictionary to the database
        db.save_dict(db_conn, f"{locus}_ungapped_mature", loc_dict, ("allele", "seq"))

        # update overall dictionary
        mature_seqs.update(loc_dict)

    return mature_seqs


def generate_gapped_ard_table(db_conn: sqlite3.Connection, seqs: dict):
    """
    Generate a table with the ARD ending position for each locus

    :param db_conn: The database connection object
    :param seqs: dictionary of sequences to get reference sequence
    :return: dictionary of ARD ending positions
    """

    # check if the table exists so as to not rebuild if unnecessary
    if db.table_exists(db_conn, "gapped_ard"):
        ard_ends = db.load_dict(db_conn, "gapped_ard", ("locus", "ard_end"))
        # convert the values to integers
        ard_ends = dict(map(lambda x: (x[0], int(x[1])), ard_ends.items()))
        return ard_ends

    # initialize dictionary to store ard positions
    ard_ends = {}

    # iterate through loci
    for locus in config["loci"]:
        # get the reference allele
        ref_allele = config["refseq"][locus]

        # get the regex based on the last ten residues of the ARD
        regex = regex_gen(config["ard_last_ten"][ref_allele])

        # get the reference sequence
        ref_seq = seqs[ref_allele]

        # get the end coordinates based on reference sequence
        end_coords = coordinate_end(ref_seq, regex)

        # add to dictionary
        ard_ends[locus] = int(end_coords)

    # save the dictionary to the database
    db.save_dict(db_conn, "gapped_ard", ard_ends, ("locus", "ard_end"))

    return ard_ends


def generate_gapped_xrd_table(db_conn: sqlite3.Connection, seqs: dict):
    """
    Generate a table with the XRD ending position for each locus

    :param db_conn: The database connection object
    :param seqs: dictionary of sequences to get reference sequence
    :return: dictionary of XRD ending positions
    """

    # check if the table exists so as to not rebuild if unnecessary
    if db.table_exists(db_conn, "gapped_xrd"):
        xrd_ends = db.load_dict(db_conn, "gapped_xrd", ("locus", "xrd_end"))
        # convert the values to integers
        xrd_ends = dict(map(lambda x: (x[0], int(x[1])), xrd_ends.items()))
        return xrd_ends

    # initialize dictionary to store ard positions
    xrd_ends = {}

    # iterate through loci
    for locus in config["loci"]:
        # get the reference allele
        ref_allele = config["refseq"][locus]

        # get the regex based on the last ten residues of the XRD
        regex = regex_gen(config["xrd_last_ten"][ref_allele])

        # get the reference sequence
        ref_seq = seqs[ref_allele]

        # get the end coordinates based on reference sequence
        end_coords = coordinate_end(ref_seq, regex)

        # add to dictionary
        xrd_ends[locus] = int(end_coords)

    # save the dictionary to the database
    db.save_dict(db_conn, "gapped_xrd", xrd_ends, ("locus", "xrd_end"))

    return xrd_ends


def generate_ungapped_ard_table(db_conn: sqlite3.Connection, seqs: dict):
    """
    Generate a table with the ARD ending position for each locus

    :param db_conn: The database connection object
    :param seqs: dictionary of sequences to get reference sequence
    :return: dictionary of ARD ending positions
    """

    # check if the table exists so as to not rebuild if unnecessary
    if db.table_exists(db_conn, "ungapped_ard"):
        ard_ends = db.load_dict(db_conn, "ungapped_ard", ("locus", "ard_end"))
        # convert the values to integers
        ard_ends = dict(map(lambda x: (x[0], int(x[1])), ard_ends.items()))
        return ard_ends

    # initialize dictionary to store ard positions
    ard_ends = {}

    # iterate through loci
    for locus in config["loci"]:
        # get the reference allele
        ref_allele = config["refseq"][locus]

        # get the regex based on the last ten residues of the ARD
        regex = regex_gen(config["ard_last_ten"][ref_allele])

        # get the reference sequence
        ref_seq = seqs[ref_allele]

        # get the end coordinates based on reference sequence
        end_coords = coordinate_end(ref_seq, regex)

        # add to dictionary
        ard_ends[locus] = int(end_coords)

    # save the dictionary to the database
    db.save_dict(db_conn, "ungapped_ard", ard_ends, ("locus", "ard_end"))

    return ard_ends


def generate_ungapped_xrd_table(db_conn: sqlite3.Connection, seqs: dict):
    """
    Generate a table with the XRD ending position for each locus

    :param db_conn: The database connection object
    :param seqs: dictionary of sequences to get reference sequence
    :return: dictionary of XRD ending positions
    """

    # check if the table exists so as to not rebuild if unnecessary
    if db.table_exists(db_conn, "ungapped_xrd"):
        xrd_ends = db.load_dict(db_conn, "ungapped_xrd", ("locus", "xrd_end"))
        # convert the values to integers
        xrd_ends = dict(map(lambda x: (x[0], int(x[1])), xrd_ends.items()))
        return xrd_ends

    # initialize dictionary to store ard positions
    xrd_ends = {}

    # iterate through loci
    for locus in config["loci"]:
        # get the reference allele
        ref_allele = config["refseq"][locus]

        # get the regex based on the last ten residues of the XRD
        regex = regex_gen(config["xrd_last_ten"][ref_allele])

        # get the reference sequence
        ref_seq = seqs[ref_allele]

        # get the end coordinates based on reference sequence
        end_coords = coordinate_end(ref_seq, regex)

        # add to dictionary
        xrd_ends[locus] = int(end_coords)

    # save the dictionary to the database
    db.save_dict(db_conn, "ungapped_xrd", xrd_ends, ("locus", "xrd_end"))

    return xrd_ends


def generate_ungapped_nuc_tables(
    db_conn: sqlite3.Connection, imgt_version, imputed, imputation_method
):
    """Generate a table with ungapped nucleotide sequences for every locus

    :param db_conn: The database connection object
    :type db_conn: sqlite3.Connection
    :return: dictionary of ungapped nucleotide sequences
    """
    # check if the tables exist so as to not rebuild if unnecessary
    if db.tables_exist(db_conn, config["ungapped_nuc_tables"]):
        return db.load_ungapped_nuc_tables(db_conn)


    # initialize the dictionary to store all sequences
    ungapped_seqs = {}

    # retrieve multiple sequence alignment for each locus
    for locus in config["loci"]:
        # load the nucleotide sequence alignment
        seqs, states, confidences = locus_alignment(
            imgt_version, locus, "nuc", imputed, imputation_method
        )

        # get the reference sequence
        ref_allele = config["refseq_full"][locus]
        ref_seq = seqs[ref_allele]

        # turn the sequence alignment into a dictionary

        ## initialize a per-locus dictionary
        loc_seqs = {}
        loc_states = {}
        loc_conf = {}

        ## iterate through the sequence alignment
        for allele, sequence in seqs.items():
            # for DRB345, skip if not specific locus
            if allele.split("*")[0] != locus:
                continue

            ### only add allele if not already present to avoid overwriting with less complete sequence
            if allele not in loc_seqs.keys():
                #### remove the reference gap columns from the sequence, and
                #### cut the state and confidence to the same columns
                columns = kept_columns(sequence, ref_seq)

                loc_seqs[allele] = apply_columns(sequence, columns)
                loc_states[allele] = apply_columns(states[allele], columns)
                if confidences:
                    loc_conf[allele] = apply_columns(confidences[allele], columns)

        # save the sequence alignment to the database
        db.save_dict(db_conn, f"{locus}_ungapped_nuc", loc_seqs, ("allele", "seq"))
        db.save_dict(
            db_conn, f"{locus}_ungapped_nuc_state", loc_states, ("allele", "state")
        )
        if loc_conf:
            db.save_dict(
                db_conn,
                f"{locus}_ungapped_nuc_conf",
                loc_conf,
                ("allele", "confidence"),
            )

        # update overall dictionary
        ungapped_seqs.update(loc_seqs)

    return ungapped_seqs


def generate_gapped_nuc_tables(
    db_conn: sqlite3.Connection, imgt_version, imputed, imputation_method
):
    """
    Create tables with gapped nucleotide sequences for every allele in the IMGT/HLA database for each locus

    :param db_conn: The database connection object
    :return: dictionary of gapped sequences
    """

    # check if the tables exist so as to not rebuild if unnecessary
    if db.tables_exist(db_conn, config["gapped_nuc_tables"]):
        return db.load_gapped_nuc_tables(db_conn)

    # initialize the dictionary to store all sequences
    gapped_seqs = {}

    # retrieve multiple sequence alignment for each locus
    for locus in config["loci"]:
        # load the sequence alignment
        seqs, states, confidences = locus_alignment(
            imgt_version, locus, "nuc", imputed, imputation_method
        )

        # turn the sequence alignment into a dictionary

        ## initialize a per-locus dictionary
        loc_seqs = {}
        loc_states = {}
        loc_conf = {}

        ## iterate through the sequence alignment
        for allele, sequence in seqs.items():
            # for DRB345, skip if not specific locus
            if allele.split("*")[0] != locus:
                continue

            ### only add allele if not already present to avoid overwriting with less complete sequence
            if allele not in loc_seqs.keys():
                loc_seqs[allele] = sequence
                loc_states[allele] = states[allele]
                if confidences:
                    loc_conf[allele] = confidences[allele]

        # save the sequence alignment to the database
        db.save_dict(db_conn, f"{locus}_gapped_nuc", loc_seqs, ("allele", "seq"))
        db.save_dict(
            db_conn, f"{locus}_gapped_nuc_state", loc_states, ("allele", "state")
        )
        if loc_conf:
            db.save_dict(
                db_conn, f"{locus}_gapped_nuc_conf", loc_conf, ("allele", "confidence")
            )

        # update overall dictionary
        gapped_seqs.update(loc_seqs)

    return gapped_seqs


def set_db_version(db_connection: sqlite3.Connection, imgt_version):
    """
    Set the IMGT database version number as a user_version string in
    the database itself.

    :param db_connection: Active SQLite Connection
    :param imgt_version: current imgt_version
    """
    # If version already exists, don't reset
    version = db.get_user_version(db_connection)
    if version:
        return version

    db.set_user_version(db_connection, int(imgt_version))
    print("Version:", imgt_version)
    return imgt_version
