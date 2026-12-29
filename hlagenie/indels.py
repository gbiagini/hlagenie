"""Insertions and deletions, kept apart from amino acid substitutions.

Every position is a position of the locus reference sequence, in IPD-IMGT/HLA
numbering: the mature protein from 1, the leader peptide from -1 backwards, no
position 0. An indel never shifts a later position.

Labels borrow the wording of HGVS protein nomenclature but are not valid HGVS,
which numbers from the start codon. They carry the locus and no "p." prefix::

    C:300_301insAVLAVL   six residues inserted between positions 300 and 301
    DQA1:G56del          the reference residue G56 is deleted
    A:-24_-22del         positions -24 to -22 are deleted
    B:338extACKA         four residues after the last reference position, 338

Two further departures from HGVS: a repeat is written "ins", never "dup", so
that the inserted residues stay visible; and an insertion next to a deletion
is reported as two events, not one "delins".

An event keeps the place IPD-IMGT/HLA aligned it to. Where a repeat makes the
place ambiguous, ``equivalent_first`` and ``equivalent_last`` give the range
of labels that describe the same protein, for matching against other tools.

Imputed sequence is compared like sequenced residues, but every substitution,
indel and difference that rests on it has ``imputed`` set.

Nothing here does any I/O except :func:`write_indels_csv`.
"""

from __future__ import annotations

import csv
import itertools
from dataclasses import asdict, dataclass, field, fields, replace

from .impute import STATE_IMPUTED
from .load import STATE_ABSENT, STATE_KNOWN, STATE_UNKNOWN

GAP = "-"

# states with a residue or a true gap to compare, observed or inferred
HAS_SEQUENCE = frozenset({STATE_KNOWN, STATE_IMPUTED})

# an inserted residue that was not sequenced; the residue may also not exist
UNKNOWN_RESIDUE = "X"

INSERTION = "ins"
DELETION = "del"
EXTENSION = "ext"

# descriptions of an allele that has no event of its own at a site
SAME_AS_REFERENCE = "="
NOT_SEQUENCED = "?"
PROTEIN_ENDED = "ended"


@dataclass(frozen=True)
class Substitution:
    """Two alleles with different residues at one reference position"""

    locus: str
    position: int
    residue1: str
    residue2: str
    imputed: bool = False

    @property
    def label(self) -> str:
        return f"{self.residue1}{self.position}{self.residue2}"


@dataclass(frozen=True)
class Indel:
    """One insertion, deletion or extension of an allele against the reference

    ``start`` and ``end`` are the first and last deleted positions, or the two
    positions an insertion lies between. For a C-terminal extension both are
    the last reference position; for an N-terminal one, the first.

    ``sequence`` is the inserted residues, or the deleted reference residues.
    ``complete`` is False when part of an insertion was not sequenced.
    ``imputed`` is True when any of it was inferred; it does not take part in
    comparisons, so an inferred indel equals the same indel when sequenced.
    """

    locus: str
    kind: str
    start: int
    end: int
    sequence: str
    complete: bool
    equivalent_first: str
    equivalent_last: str
    # alignment columns covered, used to line up the events of two alleles
    columns: tuple[int, int] = field(repr=False)
    imputed: bool = field(default=False, compare=False)

    @property
    def label(self) -> str:
        return _label(self.locus, self.kind, self.start, self.end, self.sequence)


@dataclass(frozen=True)
class IndelDifference:
    """One place where two alleles differ by an indel

    ``allele1`` and ``allele2`` describe each allele against the locus
    reference: event labels, "=" for the reference form, "?" for not
    sequenced, or "ended" where the protein stops earlier. ``imputed`` is
    True when either allele was inferred anywhere at this place.
    """

    locus: str
    start: int
    end: int
    allele1: str
    allele2: str
    events1: tuple[Indel, ...]
    events2: tuple[Indel, ...]
    imputed: bool = False


@dataclass(frozen=True)
class AlleleComparison:
    """The differences between two alleles, by kind

    ``record1`` and ``record2`` are the full names of the records compared.

    ``undetermined_indels`` are places where an indel difference can neither
    be shown nor ruled out, because an allele is not sequenced there or its
    protein has already ended. They are not counted as matches.

    ``unsequenced1`` and ``unsequenced2`` are inclusive ranges of reference
    positions, and so are ``imputed1`` and ``imputed2``, the positions that
    were inferred. ``ends1`` and ``ends2`` are the first reference position the
    allele lacks because its protein stops early, or None.
    """

    locus: str
    reference: str
    record1: str
    record2: str
    substitutions: list[Substitution]
    indels: list[IndelDifference]
    undetermined_indels: list[IndelDifference]
    unsequenced1: list[tuple[int, int]]
    unsequenced2: list[tuple[int, int]]
    imputed1: list[tuple[int, int]]
    imputed2: list[tuple[int, int]]
    ends1: int | None
    ends2: int | None


def _label(locus: str, kind: str, start: int, end: int, sequence: str) -> str:
    if kind == INSERTION:
        return f"{locus}:{start}_{end}ins{sequence}"
    if kind == EXTENSION:
        return f"{locus}:{start}ext{sequence}"
    if start == end:
        return f"{locus}:{sequence}{start}del"
    return f"{locus}:{start}_{end}del"


class ReferenceFrame:
    """Reference numbering of the columns of one locus alignment

    :param locus: HLA locus
    :param ref_seq: aligned reference sequence, leader included
    :param mature_start: column of the first residue of the mature protein
    """

    def __init__(self, locus: str, ref_seq: str, mature_start: int):
        if ref_seq[mature_start] == GAP:
            raise ValueError(f"{locus}: the mature protein starts at a reference gap")

        self.locus = locus
        self.ref_seq = ref_seq

        # reference residues, their columns and their positions, in parallel
        self.ref_columns = [i for i, char in enumerate(ref_seq) if char != GAP]
        self.residues = [ref_seq[i] for i in self.ref_columns]
        leader = self.ref_columns.index(mature_start)
        self.positions = [
            i - leader if i < leader else i - leader + 1
            for i in range(len(self.ref_columns))
        ]

        # number of reference residues before each column
        self.index_at = []
        count = 0
        for char in ref_seq:
            self.index_at.append(count)
            count += char != GAP

    def position_ranges(self, columns) -> list[tuple[int, int]]:
        """Group reference columns into inclusive ranges of positions"""

        wanted = set(columns)
        ranges = []
        previous = None
        for index, column in enumerate(self.ref_columns):
            if column not in wanted:
                continue
            if previous is not None and index == previous + 1:
                ranges[-1] = (ranges[-1][0], self.positions[index])
            else:
                ranges.append((self.positions[index], self.positions[index]))
            previous = index
        return ranges

    def gap_runs(self) -> list[tuple[int, int]]:
        """Half-open column ranges where the reference has a gap"""

        edges = [-1, *self.ref_columns, len(self.ref_seq)]
        return [(a + 1, b) for a, b in itertools.pairwise(edges) if b > a + 1]

    def insertion(self, columns, sequence: str, complete: bool) -> Indel:
        """Describe residues found in one run of reference gap columns"""

        index = self.index_at[columns[0]]

        # outside the reference protein there is no pair of flanking positions
        if index in (0, len(self.residues)):
            position = self.positions[0 if index == 0 else -1]
            label = _label(self.locus, EXTENSION, position, position, sequence)
            return Indel(
                self.locus,
                EXTENSION,
                position,
                position,
                sequence,
                complete,
                label,
                label,
                columns,
            )

        def describe(at, inserted):
            start, end = self.positions[at - 1], self.positions[at]
            return _label(self.locus, INSERTION, start, end, inserted)

        first = last = describe(index, sequence)
        if complete:
            at, inserted = index, sequence
            while at > 1 and self.residues[at - 1] == inserted[-1]:
                at, inserted = at - 1, inserted[-1] + inserted[:-1]
            first = describe(at, inserted)

            at, inserted = index, sequence
            while at < len(self.residues) - 1 and self.residues[at] == inserted[0]:
                at, inserted = at + 1, inserted[1:] + inserted[0]
            last = describe(at, inserted)

        return Indel(
            self.locus,
            INSERTION,
            self.positions[index - 1],
            self.positions[index],
            sequence,
            complete,
            first,
            last,
            columns,
        )

    def deletion(self, first_index: int, last_index: int) -> Indel:
        """Describe the loss of a run of reference residues"""

        def describe(start, stop):
            return _label(
                self.locus,
                DELETION,
                self.positions[start],
                self.positions[stop],
                "".join(self.residues[start : stop + 1]),
            )

        start, stop = first_index, last_index
        while start > 0 and self.residues[start - 1] == self.residues[stop]:
            start, stop = start - 1, stop - 1
        first = describe(start, stop)

        start, stop = first_index, last_index
        while (
            stop < len(self.residues) - 1
            and self.residues[start] == self.residues[stop + 1]
        ):
            start, stop = start + 1, stop + 1
        last = describe(start, stop)

        return Indel(
            self.locus,
            DELETION,
            self.positions[first_index],
            self.positions[last_index],
            "".join(self.residues[first_index : last_index + 1]),
            True,
            first,
            last,
            (self.ref_columns[first_index], self.ref_columns[last_index] + 1),
        )


def _mark_imputed(event: Indel, states: str) -> Indel:
    start, stop = event.columns
    return replace(event, imputed=STATE_IMPUTED in states[start:stop])


def find_indels(frame: ReferenceFrame, sequence: str, states: str) -> list[Indel]:
    """List the indels of one aligned allele against the locus reference

    A residue that was not sequenced, or that lies past the end of the
    protein, is not a deletion.

    :param frame: numbering of the locus alignment
    :param sequence: aligned sequence of the allele, leader included
    :param states: state of each column, as returned by the alignment parser
    :return: the indels in alignment order
    """

    if not len(sequence) == len(states) == len(frame.ref_seq):
        raise ValueError(
            f"{frame.locus}: sequence has {len(sequence)} columns, states "
            f"{len(states)}, reference {len(frame.ref_seq)}"
        )

    events = []

    for start, stop in frame.gap_runs():
        inserted = sequence[start:stop]
        # with no residue at all there is nothing to report as inserted, even
        # if part of the run was not sequenced
        if inserted.strip(GAP):
            residues = "".join(
                UNKNOWN_RESIDUE if state == STATE_UNKNOWN else char
                for char, state in zip(inserted, states[start:stop])
                if state == STATE_UNKNOWN or char != GAP
            )
            complete = STATE_UNKNOWN not in states[start:stop]
            event = frame.insertion((start, stop), residues, complete)
            events.append(_mark_imputed(event, states))

    # runs of deleted reference residues; an insertion inside a run splits it
    run = None
    for index, column in enumerate(frame.ref_columns):
        deleted = sequence[column] == GAP and states[column] in HAS_SEQUENCE
        if run is not None:
            between = sequence[frame.ref_columns[index - 1] + 1 : column]
            if not deleted or between.strip(GAP):
                events.append(_mark_imputed(frame.deletion(run, index - 1), states))
                run = None
        if deleted and run is None:
            run = index
    if run is not None:
        event = frame.deletion(run, len(frame.ref_columns) - 1)
        events.append(_mark_imputed(event, states))

    return sorted(events, key=lambda event: event.columns)


def _sites(frame, events1, events2) -> list[tuple[int, int]]:
    """Column ranges to compare: every event and every reference gap run

    Ranges that overlap or touch are merged, so that a deletion and an
    insertion side by side are compared as one place.
    """

    spans = sorted([event.columns for event in (*events1, *events2)])
    merged = []
    for start, stop in spans:
        if merged and start <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(stop, merged[-1][1]))
        else:
            merged.append((start, stop))

    # reference gap runs where neither allele has an event still matter if an
    # allele was not sequenced there
    for start, stop in frame.gap_runs():
        if not any(start < b and a < stop for a, b in merged):
            merged.append((start, stop))

    return sorted(merged)


def _compare_site(frame, site, allele1, allele2) -> str:
    """Whether two alleles differ by an indel at a site

    :return: "different", "same" or "undetermined"
    """

    (seq1, states1), (seq2, states2) = allele1, allele2
    start, stop = site
    undetermined = False

    # a run of reference gap columns is compared as a whole when both alleles
    # are fully sequenced, so the alignment inside the run does not matter
    columns = []
    column = start
    while column < stop:
        if frame.ref_seq[column] != GAP:
            columns.append((column, column + 1, False))
            column += 1
            continue
        end = column
        while end < stop and frame.ref_seq[end] == GAP:
            end += 1
        columns.append((column, end, True))
        column = end

    for first, last, is_gap_run in columns:
        part1, part2 = seq1[first:last], seq2[first:last]
        known1, known2 = states1[first:last], states2[first:last]

        if is_gap_run and not {STATE_UNKNOWN} & set(known1 + known2):
            # a protein that ended has no insertion here, but is not evidence
            # of an indel unless the other allele has residues
            residues1, residues2 = part1.replace(GAP, ""), part2.replace(GAP, "")
            if residues1 == residues2:
                continue
            if any(
                not residues
                and (
                    _ended_before(frame, states, first)
                    or _end_not_sequenced(frame, states, first)
                )
                for residues, states in ((residues1, states1), (residues2, states2))
            ):
                undetermined = True
                continue
            return "different"

        for char1, char2, state1, state2 in zip(part1, part2, known1, known2):
            if state1 in HAS_SEQUENCE and state2 in HAS_SEQUENCE:
                if char1 == char2:
                    continue
                # residue against residue at a reference position is a
                # substitution, reported elsewhere
                if is_gap_run or GAP in (char1, char2):
                    return "different"
            elif not (state1 == state2 == STATE_ABSENT):
                undetermined = True

    return "undetermined" if undetermined else "same"


def _ended_before(frame, states: str, column: int) -> bool:
    """Whether a protein stops before a column

    Past the last reference residue every normal protein has stopped, so what
    counts there is whether it reached that residue.
    """

    if frame.index_at[column] == len(frame.residues):
        column = frame.ref_columns[-1]
    return states[column] == STATE_ABSENT


def _end_not_sequenced(frame, states: str, column: int) -> bool:
    """Whether a column is past the reference and the end of it is unsequenced

    Whether the protein extends beyond the reference is then not known.
    """

    past_end = frame.index_at[column] == len(frame.residues)
    return past_end and states[frame.ref_columns[-1]] == STATE_UNKNOWN


def _describe(frame, events, states: str, site) -> str:
    if events:
        return ";".join(event.label for event in events)
    known = states[site[0] : site[1]]
    if STATE_UNKNOWN in known or _end_not_sequenced(frame, states, site[0]):
        return NOT_SEQUENCED
    if _ended_before(frame, states, site[0]):
        return PROTEIN_ENDED
    return SAME_AS_REFERENCE


def compare(
    frame: ReferenceFrame,
    reference: str,
    record1: str,
    allele1: tuple[str, str],
    record2: str,
    allele2: tuple[str, str],
) -> AlleleComparison:
    """Compare two aligned alleles of one locus

    :param frame: numbering of the locus alignment
    :param reference: full name of the locus reference allele
    :param record1: full name of the first allele
    :param allele1: aligned sequence and column states of the first allele
    :param record2: full name of the second allele
    :param allele2: aligned sequence and column states of the second allele
    """

    (seq1, states1), (seq2, states2) = allele1, allele2
    events1 = find_indels(frame, seq1, states1)
    events2 = find_indels(frame, seq2, states2)

    substitutions = [
        Substitution(
            frame.locus,
            position,
            seq1[column],
            seq2[column],
            STATE_IMPUTED in (states1[column], states2[column]),
        )
        for position, column in zip(frame.positions, frame.ref_columns)
        if seq1[column] != seq2[column] and GAP not in (seq1[column], seq2[column])
    ]

    different, undetermined = [], []
    for site in _sites(frame, events1, events2):
        result = _compare_site(frame, site, allele1, allele2)
        if result == "same":
            continue

        here1, here2 = (
            tuple(
                e for e in events if e.columns[0] < site[1] and site[0] < e.columns[1]
            )
            for events in (events1, events2)
        )
        here = (*here1, *here2)
        if here:
            start, end = min(e.start for e in here), max(e.end for e in here)
        else:
            index = frame.index_at[site[0]]
            start = frame.positions[max(index - 1, 0)]
            end = frame.positions[min(index, len(frame.positions) - 1)]

        # an allele not sequenced past the end of the reference is no sign of
        # an extension
        past_end = frame.index_at[site[0]] == len(frame.residues)
        if result == "undetermined" and past_end and not here:
            continue

        (different if result == "different" else undetermined).append(
            IndelDifference(
                frame.locus,
                start,
                end,
                _describe(frame, here1, states1, site),
                _describe(frame, here2, states2, site),
                here1,
                here2,
                STATE_IMPUTED in states1[slice(*site)] + states2[slice(*site)],
            )
        )

    def in_state(states, wanted):
        return frame.position_ranges(
            c for c in frame.ref_columns if states[c] == wanted
        )

    def ends(states):
        for position, column in zip(frame.positions, frame.ref_columns):
            if states[column] == STATE_ABSENT:
                return position
        return None

    return AlleleComparison(
        frame.locus,
        reference,
        record1,
        record2,
        substitutions,
        different,
        undetermined,
        in_state(states1, STATE_UNKNOWN),
        in_state(states2, STATE_UNKNOWN),
        in_state(states1, STATE_IMPUTED),
        in_state(states2, STATE_IMPUTED),
        ends(states1),
        ends(states2),
    )


@dataclass(frozen=True)
class IndelSummary:
    """One indel of a locus and the records that carry it"""

    label: str
    locus: str
    kind: str
    start: int
    end: int
    sequence: str
    length: int
    complete: bool
    equivalent_first: str
    equivalent_last: str
    n_records: int
    n_records_imputed: int
    n_records_without_suffix: int
    suffixed_only: bool
    reference: str
    imgt_version: str
    records: tuple[str, ...]


def summarize(
    frame: ReferenceFrame,
    reference: str,
    imgt_version: str,
    seqs: dict[str, str],
    states: dict[str, str],
) -> list[IndelSummary]:
    """List every indel of a locus, in alignment order

    Records whose sequence was inferred at the indel are counted with the
    others and again in ``n_records_imputed``.

    :param seqs: aligned sequences keyed by full allele name
    :param states: column states keyed by full allele name
    """

    carriers = {}
    for record, sequence in seqs.items():
        for event in find_indels(frame, sequence, states[record]):
            carriers.setdefault(event, []).append((record, event.imputed))

    rows = []
    for event in sorted(carriers, key=lambda e: (e.columns, e.sequence)):
        records = [record for record, _ in carriers[event]]
        plain = sum(not record[-1].isalpha() for record in records)
        rows.append(
            IndelSummary(
                label=event.label,
                locus=event.locus,
                kind=event.kind,
                start=event.start,
                end=event.end,
                sequence=event.sequence,
                length=len(event.sequence),
                complete=event.complete,
                equivalent_first=event.equivalent_first,
                equivalent_last=event.equivalent_last,
                n_records=len(records),
                n_records_imputed=sum(imputed for _, imputed in carriers[event]),
                n_records_without_suffix=plain,
                suffixed_only=plain == 0,
                reference=reference,
                imgt_version=str(imgt_version),
                records=tuple(records),
            )
        )
    return rows


def write_indels_csv(rows: list[IndelSummary], path) -> None:
    """Write the result of :func:`summarize` as UTF-8 CSV, text fields quoted

    The carrying records are joined with a space in the last column.
    """

    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            [f.name for f in fields(IndelSummary)],
            quoting=csv.QUOTE_NONNUMERIC,
            lineterminator="\n",
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({**asdict(row), "records": " ".join(row.records)})
