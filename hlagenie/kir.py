"""Assign Bw4/Bw6/Aw4/Aw6 and KIR C1/C2 groups from key residues.

Classification follows Table 1 of Osoegawa et al. (2022), "A new strategy for
systematically classifying HLA alleles into serological specificities", which
defines these groups from the amino acids at positions 76, 77, 80, 82 and 83:

    Bw4        82=L, 83=R
    Bw6        76=E, 82=R, 83=G
    Negative   76=V, 82=R, 83=G                 (e.g. B*46:01, B*73:01)
    KIR C1     76=V, 77=S/G, 80=N
    KIR C2     76=V, 77=N,   80=K
    Uncertain  76=V, 77=N, 80=N  or  76=V, 77=S, 80=K

For HLA-A alleles a Bw4/Bw6 motif is reported as Aw4/Aw6. HLA-B alleles that are
Bw-negative (B*46:01, B*73:01) carry the C1 epitope and are reported as C1.
"""


def c_group(r76, r77, r80):
    """Return the KIR C group ("C1", "C2", "Uncertain") or None from 76/77/80."""
    if r76 != "V":
        return None
    if r77 in ("S", "G") and r80 == "N":
        return "C1"
    if r77 == "N" and r80 == "K":
        return "C2"
    if (r77 == "N" and r80 == "N") or (r77 == "S" and r80 == "K"):
        return "Uncertain"
    return None


def assign(locus, r76, r77, r80, r82, r83):
    """Assign the Bw/KIR-ligand group for an allele from its key residues.

    :param locus: HLA locus ("A", "B", or "C")
    :param r76, r77, r80, r82, r83: residues at those positions
    :return: one of "Bw4", "Bw6", "Aw4", "Aw6", "C1", "C2", "Negative",
        "Uncertain", or "Unknown"
    """
    if locus == "A":
        # The KIR-C (76=V) distinction does not apply to HLA-A; a Bw4/Bw6 motif
        # is simply reported as Aw4/Aw6.
        if r82 == "L" and r83 == "R":
            return "Aw4"
        if r82 == "R" and r83 == "G":
            return "Aw6"
        return "Unknown"

    if locus == "B":
        if r82 == "L" and r83 == "R":
            return "Bw4"
        if r82 == "R" and r83 == "G":
            if r76 == "V":
                # Bw-negative B alleles (B*46:01, B*73:01) carry the C1 epitope.
                return c_group(r76, r77, r80) or "Negative"
            return "Bw6"
        return "Unknown"

    if locus == "C":
        return c_group(r76, r77, r80) or "Unknown"

    raise ValueError(
        f"KIR ligand groups are only defined for HLA-A, -B, and -C, not {locus!r}"
    )
