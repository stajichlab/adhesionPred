import gzip

import build_orthofinder_input as bi
import pytest


def fasta(tag, n, suffix="-T1"):
    return "".join(f">{tag}_{i:06d}{suffix} {tag}_{i:06d}\nMKV\n" for i in range(1, n + 1))


@pytest.fixture
def world(tmp_path):
    rodeo = tmp_path / "rodeo"
    bfd = tmp_path / "bfd"
    rodeo.mkdir()
    bfd.mkdir()
    (rodeo / "Rhodotorula_foo_S1.proteins.fa").write_text(fasta("AAA", 3))
    with gzip.open(bfd / "Genus_one_X1.proteins.fa.gz", "wt") as h:
        h.write(fasta("BBB", 2))
    with gzip.open(bfd / "Genus_two.proteins.fa.gz", "wt") as h:  # file name without strain
        h.write(fasta("CCC", 4))
    focal = tmp_path / "focal.tsv"
    focal.write_text("proteome\tspecies\tstrain\tpop\nRhodotorula_foo_S1\tRhodotorula foo\tS1\t3\n")
    og = tmp_path / "og.tsv"
    og.write_text(
        "SPECIES\tSTRAIN\tORDER\tCLASS\tLOCUSTAG\tbusco_duplicated\r\n"
        "Genus one\tX1\tOrdA\tCl\tBBB\t0.5\r\n"
        "Genus two\t\t\tCl\tCCC\t40.0\r\n"
    )
    return {
        "tmp": tmp_path,
        "rodeo": str(rodeo),
        "bfd": str(bfd),
        "focal": str(focal),
        "og": str(og),
    }


def args(w, out, *extra):
    return [
        "--focal", w["focal"], "--outgroups", w["og"], "--rodeo-pep", w["rodeo"],
        "--bfd-pep", w["bfd"], "--out-dir", str(w["tmp"] / out), *extra,
    ]  # fmt: skip


def test_end_to_end_builds_plain_files_and_manifest(world):
    assert bi.main(args(world, "in")) == 0
    out = world["tmp"] / "in"
    names = sorted(p.name for p in out.iterdir())
    assert names == [
        "Genus_one_BBB.proteins.fa",
        "Genus_two_CCC.proteins.fa",
        "Rhodotorula_foo_S1.proteins.fa",
    ]
    assert (out / "Genus_one_BBB.proteins.fa").read_text().startswith(">BBB_000001-T1")
    manifest = (world["tmp"] / "in.manifest.tsv").read_text().splitlines()
    assert manifest[0].split("\t")[:2] == ["file", "tier"]
    assert len(manifest) == 4 and any("\toutgroup\t" in m for m in manifest)


def test_max_outgroup_dup_drops_the_doubled_genome(world):
    assert bi.main(args(world, "in2", "--max-outgroup-dup", "10")) == 0
    assert not (world["tmp"] / "in2" / "Genus_two_CCC.proteins.fa").exists()


def test_refuses_to_overwrite(world):
    bi.main(args(world, "in"))
    with pytest.raises(SystemExit):
        bi.main(args(world, "in"))


def test_wrong_file_for_locus_tag_is_fatal(world):
    with gzip.open(world["tmp"] / "bfd" / "Genus_one_X1.proteins.fa.gz", "wt") as h:
        h.write(fasta("ZZZ", 2))
    with pytest.raises(bi.InputError, match="no BFD proteome"):
        bi.main(args(world, "in"))


def test_isoform_suffix_is_fatal(world):
    (world["tmp"] / "rodeo" / "Rhodotorula_foo_S1.proteins.fa").write_text(fasta("AAA", 2, "-T2"))
    with pytest.raises(bi.InputError, match="isoform"):
        bi.main(args(world, "in"))


def test_duplicate_ids_across_files_are_fatal(world):
    (world["tmp"] / "rodeo" / "Rhodotorula_foo_S1.proteins.fa").write_text(fasta("BBB", 2))
    with pytest.raises(bi.InputError, match="in "):
        bi.main(args(world, "in"))


def test_missing_focal_file_is_fatal(world):
    (world["tmp"] / "rodeo" / "Rhodotorula_foo_S1.proteins.fa").unlink()
    with pytest.raises(bi.InputError, match="missing focal"):
        bi.main(args(world, "in"))


def test_sanitize():
    assert bi.sanitize(" a b/c ") == "a_b_c"
