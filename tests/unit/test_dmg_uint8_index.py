"""profileTriNucMismatches' damage (SSM) matrix with uint8 reference/trinuc
arrays, as read from the index's .ref.h5/.tn.h5.

The damage path bins each site at trinuc + allele * 96. With uint8 inputs
that sum overflowed for allele G (3 * 96 = 288 wraps to 32), so G sites
landed in the wrong cell. The result must not depend on the input dtype.
"""
import numpy as np
import pysam
import pytest

from DupCaller_sub.funcs.learn import profileTriNucMismatches

CHROM = "chr1"
CONTIG_LEN = 1000
POS = 500  # single-position window under test


def _read(header, name, is_read1, base):
    rec = pysam.AlignedSegment(header)
    rec.query_name = name
    rec.query_sequence = base
    rec.query_qualities = [30]
    rec.reference_id = 0
    rec.reference_start = POS
    rec.mapping_quality = 60
    rec.cigar = [(0, 1)]
    rec.is_paired = True
    rec.is_read1 = is_read1
    rec.is_read2 = not is_read1
    rec.is_reverse = False  # both mates forward -> read1s are F1R2, read2s F2R1
    return rec


def _dmg_matrix(ref_code, trinuc, f1r2_base, f2r1_base, dtype):
    header = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6"}, "SQ": [{"SN": CHROM, "LN": CONTIG_LEN}]}
    )
    seqs = [_read(header, f"r1_{i}", True, f1r2_base) for i in range(3)] + [
        _read(header, f"r2_{i}", False, f2r1_base) for i in range(3)
    ]
    result = profileTriNucMismatches(
        seqs=seqs,
        reference_start=POS,
        reference_int=np.array([ref_code], dtype=dtype),
        trinuc_int=np.array([trinuc], dtype=dtype),
        hp_raw=np.zeros([2, 1]),
        str_raw=np.zeros([3, 1]),
        antimask=np.array([True]),
        params={"trinuc2num_dict": {}, "minBq": 10, "minRef": 1, "minAlt": 1},
    )
    return result[3]


# seq_mat codes: A=0, T=1, C=2, G=3. Cases cover a G reference and a G
# single-strand alt, the two ways allele * 96 reached 288.
@pytest.mark.parametrize(
    "ref_code,trinuc,f1r2_base,f2r1_base",
    [
        (3, 40, "G", "G"),  # G reference, both strands ref
        (2, 40, "G", "C"),  # C reference, F1R2 carries a G (C>G on one strand)
        (0, 10, "A", "G"),  # A reference, F2R1 carries a G
    ],
)
def test_dmg_matrix_independent_of_index_dtype(ref_code, trinuc, f1r2_base, f2r1_base):
    expected = _dmg_matrix(ref_code, trinuc, f1r2_base, f2r1_base, np.int64)
    actual = _dmg_matrix(ref_code, trinuc, f1r2_base, f2r1_base, np.uint8)
    assert expected.sum() == 2  # the site is counted once per strand
    np.testing.assert_array_equal(actual, expected)
