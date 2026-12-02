import importlib.util
import os

HERE = os.path.dirname(os.path.abspath(__file__))
SPEC = importlib.util.spec_from_file_location(
    "variants",
    os.path.join(
        HERE, "..", "..", "analysis", "rhodotorula_mucilage", "dairenensis", "variants.py"
    ),
)
variants = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(variants)

# chr1: ATG AAA TGG TAA at 1-12 on the + strand
GENOME = {"chr1": "ATGAAATGGTAAGG"}
GFF = "chr1\tf\tCDS\t1\t12\t.\t+\t0\tID=g1-T1.cds;Parent=g1-T1;\n"
SNPS = (
    "[P1]\t[SUB]\t[SUB]\t[P2]\t[BUFF]\t[DIST]\t[LEN R]\t[LEN Q]\t[FRM]\t[FRM]\t[TAGS]\t[TAGS]\n"
    "3\tG\tT\t3\t9\t9\t14\t14\t1\t1\tchr1\tq1\n"  # ATG -> ATT : M->I missense
    "6\tA\tG\t6\t9\t9\t14\t14\t1\t1\tchr1\tq1\n"  # AAA -> AAG : K->K synonymous
    "11\tA\tG\t11\t9\t9\t14\t14\t1\t1\tchr1\tq1\n"  # TAA -> TGA : stop stays stop? TAA(*)->TGA(*) synonymous
    "8\tG\tA\t8\t9\t9\t14\t14\t1\t1\tchr1\tq1\n"  # TGG -> TAG : W->* nonsense
    "13\tG\t.\t12\t9\t9\t14\t14\t1\t1\tchr1\tq1\n"  # deletion outside the CDS
    "5\tA\t.\t5\t9\t9\t14\t14\t1\t1\tchr1\tq1\n"  # 1-bp deletion in the CDS: frameshift
)


def write(tmp_path, name, text):
    path = tmp_path / name
    path.write_text(text)
    return str(path)


def test_parse_snps_splits_snps_and_indels(tmp_path):
    snps, indels = variants.parse_snps(write(tmp_path, "s.snps", SNPS))
    assert [s[1] for s in snps] == [3, 6, 11, 8]
    assert indels == [("chr1", 5, "del", 1), ("chr1", 13, "del", 1)]


def test_consecutive_deletions_merge(tmp_path):
    text = "".join(f"{p}\tA\t.\t1\t9\t9\t14\t14\t1\t1\tchr1\tq\n" for p in (4, 5, 6, 10))
    _snps, indels = variants.parse_snps(write(tmp_path, "d.snps", text))
    assert indels == [("chr1", 4, "del", 3), ("chr1", 10, "del", 1)]


def test_effects(tmp_path):
    cds = variants.read_cds(write(tmp_path, "a.gff3", GFF))
    idx = variants.index_cds(cds)
    snps, indels = variants.parse_snps(write(tmp_path, "s.snps", SNPS))
    rows = variants.strain_variants(snps, indels, GENOME, cds, idx)
    eff = {r[1]: r[6] for r in rows}
    assert eff[3] == "missense" and eff[6] == "synonymous" and eff[11] == "synonymous"
    assert eff[8] == "nonsense"
    assert eff[5] == "frameshift"
    assert 13 not in eff


def test_minus_strand_effect(tmp_path):
    genome = {"c": "TTATTCCAT"}  # reverse complement = ATG GAA TAA
    gff = "c\tf\tCDS\t1\t9\t.\t-\t0\tID=x.cds;Parent=x-T1;\n"
    cds = variants.read_cds(write(tmp_path, "m.gff3", gff))
    # plus-strand T->A at position 5 is minus-strand A->T in codon 2: GAA -> GTA, E2V
    assert variants.snp_effect(genome, cds, "x-T1", 5, "T", "A") == ("missense", "E2V")


def test_separating_needs_every_wrinkle_strain_and_no_other():
    hi = ("c", 1, "A", "T", "g1-T1", "g1", "missense", "M1I")
    lo = ("c", 2, "A", "T", "g2-T1", "g2", "missense", "M1I")
    v = {"w1": [hi, lo], "w2": [hi], "o1": [lo]}
    assert variants.separating(v, ["w1", "w2"], ["o1"]) == [("g1", 1)]


def test_shared_matrix():
    names, mat = variants.shared_matrix({"a": {1, 2, 3}, "b": {2, 3}})
    assert names == ["a", "b"] and mat == [[3, 2], [2, 2]]


def test_n50():
    assert variants.n50({"a": "A" * 10, "b": "A" * 4, "c": "A" * 4}) == 10


def test_codon_table():
    assert (
        variants.CODON["ATG"] == "M"
        and variants.CODON["TAA"] == "*"
        and variants.CODON["TGG"] == "W"
    )
