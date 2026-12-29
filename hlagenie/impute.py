"""Inference of residues that IPD-IMGT/HLA has not sequenced.

Many alleles are typed over part of the gene only. In the alignment files
those columns carry "*", which HLAGenie records as the state
:data:`~hlagenie.load.STATE_UNKNOWN`. This module fills them in from the
other alleles at the locus.

Three rules hold for every method here:

* a column that was sequenced is never altered,
* a column the allele does not have ("X") is never filled, and
* an allele with an expression suffix (N, L, S, C, A or Q) is never filled.
  Most null alleles stop early, often after a frameshift that no donor shares.
  They still act as donors for what they have sequenced.

Every filled column gets a confidence in [0, 1] and its state becomes
:data:`STATE_IMPUTED`, so a caller can always tell an inferred residue from a
sequenced one.

``nearest``, ``nearest10`` and ``nearest10_weighted`` are based on the schemes
published in ``gbiagini/hla-imputed-sequences``. The weighted variant here
uses closeness instead of distance. ``segment_knn`` is this
package's own method; :func:`impute_locus` explains how it differs.
"""

import numpy as np

from .load import STATE_ABSENT, STATE_KNOWN, STATE_UNKNOWN

# state of a column this module has filled in
STATE_IMPUTED = "i"

METHODS = ("nearest", "nearest10", "nearest10_weighted", "segment_knn")

# expression suffixes of the HLA nomenclature
EXPRESSION_SUFFIXES = frozenset("NLSCAQ")

# confidence is stored one character per column; 90 steps is finer than the
# accuracy of any of these methods and keeps the tables the same shape as the
# sequences
_CONF_BASE = 33
_CONF_STEPS = 90


def encode_confidence(values) -> str:
    """Pack per-column confidences into one printable character each"""

    return "".join(
        [chr(_CONF_BASE + round(min(max(v, 0.0), 1.0) * _CONF_STEPS)) for v in values]
    )


def decode_confidence(encoded: str) -> list[float]:
    """Unpack a string written by :func:`encode_confidence`"""

    return [(ord(c) - _CONF_BASE) / _CONF_STEPS for c in encoded]


def first_field(allele: str) -> str:
    """The locus and first field of an allele name, e.g. ``A*02``"""

    return allele.split(":")[0]


def has_expression_suffix(allele: str) -> bool:
    """Whether an allele name ends in an expression suffix, e.g. ``A*01:04N``"""

    return allele[-1] in EXPRESSION_SUFFIXES


def runs(columns) -> list[tuple[int, int]]:
    """Group sorted column indices into contiguous (start, stop) runs"""

    blocks = []
    for column in columns:
        if blocks and column == blocks[-1][1]:
            blocks[-1][1] = int(column) + 1
        else:
            blocks.append([int(column), int(column) + 1])
    return [(start, stop) for start, stop in blocks]


def encode_locus(seqs: dict, states: dict):
    """Encode one locus as a code matrix with per-column state masks

    :param seqs: aligned sequences, keyed by allele name, all the same width
    :param states: per-column states, keyed by allele name
    :return: (alleles, codes, known, unknown, absent)
    """

    alleles = list(seqs)
    if not alleles:
        raise ValueError("no sequences to encode")

    width = len(seqs[alleles[0]])
    for allele in alleles:
        if len(seqs[allele]) != width or len(states[allele]) != width:
            raise ValueError(f"{allele} is not {width} columns wide")

    codes = np.zeros((len(alleles), width), dtype=np.uint8)
    state = np.zeros((len(alleles), width), dtype=np.uint8)
    for row, allele in enumerate(alleles):
        codes[row] = np.frombuffer(seqs[allele].encode("ascii"), dtype=np.uint8)
        state[row] = np.frombuffer(states[allele].encode("ascii"), dtype=np.uint8)

    known = state == ord(STATE_KNOWN)
    unknown = state == ord(STATE_UNKNOWN)
    absent = state == ord(STATE_ABSENT)

    return alleles, codes, known, unknown, absent


def distances(codes, known, rows, min_overlap: int = 50):
    """Normalised Hamming distance from `rows` to every allele of the locus

    Only columns both alleles have sequenced are compared, so a column the
    target is missing can never influence the distance: the region being
    imputed is excluded automatically, and no donor is chosen on the strength
    of the very residues it is about to supply.

    Columns where the locus shows a single residue cannot produce a
    difference, so only the polymorphic ones are compared; the denominator
    still counts every shared column.

    :param codes: residue codes, one row per allele
    :param known: mask of sequenced columns
    :param rows: indices of the alleles to measure from
    :param min_overlap: fewest shared columns for a distance to be usable
    :return: array of shape (len(rows), n_alleles); np.inf where unusable
    """

    observed = known.astype(np.float32)
    overlap = observed[rows] @ observed.T

    # columns carrying more than one residue among the alleles that have them
    polymorphic = []
    for column in range(codes.shape[1]):
        seen = np.unique(codes[known[:, column], column])
        if seen.size > 1:
            polymorphic.append(column)

    mismatches = np.zeros_like(overlap)
    if polymorphic:
        sub_codes = codes[:, polymorphic]
        sub_known = known[:, polymorphic]
        agree = np.zeros_like(overlap)
        for value in np.unique(sub_codes[sub_known]):
            indicator = ((sub_codes == value) & sub_known).astype(np.float32)
            agree += indicator[rows] @ indicator.T
        shared = sub_known.astype(np.float32)[rows] @ sub_known.astype(np.float32).T
        mismatches = shared - agree

    with np.errstate(divide="ignore", invalid="ignore"):
        distance = np.where(overlap > 0, mismatches / overlap, np.inf)

    distance[overlap < min_overlap] = np.inf
    return distance


def _tally(codes, donor_rows, weights, block, lookup, n_values):
    """Weighted votes for each residue value in each column of a block

    :return: array of shape (n_values, len(block))
    """

    donor_codes = lookup[codes[np.ix_(donor_rows, block)]]
    width = len(block)
    flat = donor_codes.astype(np.int64) * width + np.arange(width)
    counts = np.bincount(
        flat.ravel(),
        weights=np.repeat(weights.astype(np.float64), width),
        minlength=n_values * width,
    )
    return counts.reshape(n_values, width)


def impute_locus(
    seqs: dict,
    states: dict,
    method: str = "segment_knn",
    *,
    min_overlap: int = 50,
    bandwidth: float = 0.003,
    alpha: float = 0.0,
    family_weight: float = 3.0,
    max_donors: int = 200,
):
    """Fill the unsequenced columns of one locus

    Alleles with an expression suffix are returned unfilled, with their
    unsequenced columns still marked unknown and a confidence of 0.

    ``segment_knn`` departs from the published schemes in four ways:

    * donors are chosen separately for each unsequenced block, since the
      allele closest overall need not be closest in the part that is missing;
    * every eligible donor votes with weight ``exp(-d / bandwidth)``, so the
      result does not hinge on an arbitrary cut at ten neighbours;
    * donors sharing the allele's first field are weighted up, because allele
      families predict the unsequenced part of the gene well; and
    * an allele with too little sequence to measure a distance from falls back
      to its family's consensus instead of going unfilled.

    Only the ``max_donors`` closest donors vote, which bounds the work; the
    kernel makes the rest contribute almost nothing in any case.

    ``alpha`` mixes in the residue frequencies of the column itself. It
    defaults to 0 because it lost accuracy at every bandwidth tried: donors
    are nearly always available and more informative than the marginal.

    :param seqs: aligned sequences, keyed by allele name, all the same width
    :param states: per-column states from :func:`hlagenie.load.parse_alignment_txt`
    :param method: one of :data:`METHODS`
    :param min_overlap: fewest columns two alleles must share for a donor to count
    :param bandwidth: kernel width ``h`` in ``exp(-d / h)`` (``segment_knn``)
    :param alpha: weight of the per-column background frequency (``segment_knn``)
    :param family_weight: extra weight for donors sharing the first field
    :param max_donors: most donors allowed to vote for one block
    :return: (sequences, states, confidences), confidences encoded as text
    """

    if method not in METHODS:
        raise ValueError(f"{method} is not a valid imputation method")

    alleles, codes, known, unknown, _absent = encode_locus(seqs, states)
    codes = codes.copy()
    filled = np.zeros(codes.shape, dtype=bool)
    confidence = np.zeros(codes.shape, dtype=np.float32)

    suffixed = np.array([has_expression_suffix(a) for a in alleles])
    incomplete = np.flatnonzero(unknown.any(axis=1) & ~suffixed)
    if incomplete.size == 0:
        return _results(seqs, states, alleles, codes, unknown, filled, confidence)

    distance = distances(codes, known, incomplete, min_overlap)
    # an allele is never its own donor
    distance[np.arange(incomplete.size), incomplete] = np.inf

    families = np.array([first_field(a) for a in alleles])

    # compact residue codes, so votes can be tallied with bincount
    present = np.unique(codes[known])
    lookup = np.zeros(256, dtype=np.int64)
    lookup[present] = np.arange(present.size)
    n_values = present.size

    # alleles missing the same block are handled together, so the donor set
    # and the background frequencies are worked out once per block
    blocks = {}
    for position, row in enumerate(incomplete):
        for block in runs(np.flatnonzero(unknown[row])):
            blocks.setdefault(block, []).append(position)

    for (start, stop), members in blocks.items():
        block = np.arange(start, stop)

        # a donor must have sequenced every column of the block
        eligible = np.flatnonzero(known[:, block].all(axis=1))
        if eligible.size == 0:
            continue

        background = None
        if alpha and method == "segment_knn":
            background = _tally(
                codes, eligible, np.ones(eligible.size), block, lookup, n_values
            )
            background /= eligible.size

        block_distance = distance[:, eligible]

        for position in members:
            row = incomplete[position]
            order = np.argsort(block_distance[position], kind="stable")
            order = order[np.isfinite(block_distance[position][order])]

            if order.size == 0:
                # Too little sequence to measure a distance against. Fall back
                # to what this allele's family carries in the block, or to the
                # whole locus when the family has nothing to say. The share of
                # the winning residue becomes the confidence, which is how a
                # caller sees that this column rests on weak evidence.
                family = np.flatnonzero(families[eligible] == families[row])
                pool = eligible[family] if family.size else eligible
                votes = _tally(codes, pool, np.ones(pool.size), block, lookup, n_values)
                total = votes.sum(axis=0)
                best = votes.argmax(axis=0)
                codes[row, block] = present[best]
                filled[row, block] = True
                confidence[row, block] = np.where(
                    total > 0, votes[best, np.arange(block.size)] / total, 0.0
                )
                continue

            if method == "segment_knn":
                order = order[:max_donors]
                weights = np.exp(-block_distance[position][order] / bandwidth)
                weights[families[eligible[order]] == families[row]] *= family_weight
            elif method == "nearest":
                order = order[:1]
                weights = np.ones(1)
            else:
                order = order[:10]
                if method == "nearest10":
                    weights = np.ones(order.size)
                else:
                    # the published "weighted" vote weights by distance, which
                    # favours the most distant neighbour; weight by closeness
                    weights = np.clip(1.0 - block_distance[position][order], 1e-6, None)

            if not weights.sum() > 0:
                weights = np.ones(order.size)

            votes = _tally(codes, eligible[order], weights, block, lookup, n_values)
            if background is not None:
                votes = votes + alpha * background

            total = votes.sum(axis=0)
            best = votes.argmax(axis=0)

            codes[row, block] = present[best]
            filled[row, block] = True
            confidence[row, block] = np.where(
                total > 0, votes[best, np.arange(block.size)] / total, 0.0
            )

    return _results(seqs, states, alleles, codes, unknown, filled, confidence)


def _results(seqs, states, alleles, codes, unknown, filled, confidence):
    """Rebuild the sequence, state and confidence strings"""

    out_seqs = {}
    out_states = {}
    out_conf = {}

    for row, allele in enumerate(alleles):
        sequence = list(seqs[allele])
        state = list(states[allele])
        conf = [1.0] * len(state)

        for column in np.flatnonzero(unknown[row]):
            if filled[row, column]:
                sequence[column] = chr(codes[row, column])
                state[column] = STATE_IMPUTED
                conf[column] = float(confidence[row, column])
            else:
                conf[column] = 0.0

        out_seqs[allele] = "".join(sequence)
        out_states[allele] = "".join(state)
        out_conf[allele] = encode_confidence(conf)

    return out_seqs, out_states, out_conf
