import pytest
import hlagenie

# create an object for testing
aa_mm = hlagenie.init("3510")

# set known alleles for testing
allele1 = "A*02:01"
allele2 = "A*01:01"

# set known position for testing
position1 = 8

# C*17:01 residues at positions 299-302 in alignments/C_prot.txt of release 3.51.0
EXPECTED_C1701_299_302 = "VLGA"


# test getAA function
def test_getAA():
    assert aa_mm.getAA(allele1, position1) == "F"
    assert aa_mm.getAA(allele2, position1) == "F"
    assert aa_mm.getAA(allele1, 44) == "R"
    assert aa_mm.getAA(allele2, 44) == "K"
    assert aa_mm.getAA(allele1, 45) == "M"
    assert aa_mm.getAA(allele2, 45) == "M"


# test leader peptide (negative) positions
def test_getAA_leader():
    assert aa_mm.getAA(allele2, -1) == "A"
    assert aa_mm.getAA(allele2, -24) == "M"
    assert aa_mm.getPeptide(allele2, -2, 3) == "WAGSH"
    with pytest.raises(ValueError):
        aa_mm.getAA(allele2, 0)
    with pytest.raises(ValueError):
        aa_mm.getAA(allele2, -25)


# test that positions after an insertion keep IPD-IMGT/HLA numbering
# C*17:01 has six residues inserted after position 300
def test_getAA_after_insertion():
    assert aa_mm.getPeptide("C*17:01", 299, 302) == EXPECTED_C1701_299_302
    assert len(aa_mm.seqs["C*17:01"]) == len(aa_mm.seqs["C*01:02"])


# test that alleles are not renamed to another allele in the same P group
# (py-ard ping mode turns C*01:11 into C*01:02 and DQB1*05:43:01 into DQB1*05:03)
def test_no_ping_reduction():
    assert "C*01:11" in aa_mm.seqs
    assert aa_mm.getAA("DQB1*05:43:01", 126) == "H"
    assert aa_mm.getAA("DQB1*05:03", 126) == "Q"


# test getPeptide function
def test_getPeptide():
    # check first 10 residues
    assert aa_mm.getPeptide(allele1, 1, 10) == "GSHSMRYFFT"


# test getEpitope function
def test_getEpitope():
    assert aa_mm.getEpitope(allele1, [1, 3, 5, 8, 10]) == "1G_3H_5M_8F_10T"


# test isPositionMismatched function
def test_isPositionMismatched():
    assert aa_mm.isPositionMismatched(allele1, allele2, 44) == True
    assert aa_mm.isPositionMismatched(allele1, allele2, 45) == False


# test countAAMismatchesAllele function
def test_countAAMismatchesAllele():
    assert aa_mm.countAAMismatchesAllele(allele1, allele1, allele2, allele2, 44) == 1


# test countAAMismatches function
def test_countAAMismatches():
    # this is directional, so if the recipient has either AA from the donor, it's not a mismatch
    assert aa_mm.countAAMismatches("Y", "Y", "D", "D") == 2
    assert aa_mm.countAAMismatches("Y", "Y", "Y", "D") == 0


# test defining of ARD
def test_getARD():
    assert len(aa_mm.getARD("A*01:01")) == 183
    assert aa_mm.getARD("A*01:01")[0:5] == "GSHSM"
    assert aa_mm.getARD("A*01:01")[-5:] == "LQRTD"


# test defining of XRD
def test_getXRD():
    assert len(aa_mm.getXRD("A*01:01")) == 275
    assert aa_mm.getXRD("A*01:01")[0:5] == "GSHSM"
    assert aa_mm.getXRD("A*01:01")[-5:] == "TLRWE"


# test handling of deleted alleles
# def test_deleted_alleles():
#     assert aa_mm.getAA("B*38:158", 180) == "Q"
#     assert aa_mm.getAA("B*38:158", 178) == "T"
