import importlib.util
import os

HERE = os.path.dirname(os.path.abspath(__file__))
SPEC = importlib.util.spec_from_file_location(
    "presence_check",
    os.path.join(
        HERE, "..", "..", "analysis", "rhodotorula_mucilage", "dairenensis", "presence_check.py"
    ),
)
pc = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(pc)


def paf_line(q, qlen, qs, qe, np_):
    return (
        "\t".join(
            [
                q,
                str(qlen),
                str(qs),
                str(qe),
                "+",
                "t",
                "1000",
                "0",
                "900",
                "300",
                "300",
                "60",
                f"np:i:{np_}",
            ]
        )
        + "\n"
    )


def test_best_hit_and_threshold(tmp_path):
    paf = tmp_path / "a.paf"
    paf.write_text(
        paf_line("q1", 100, 0, 100, 90)
        + paf_line("q1", 100, 0, 40, 30)
        + paf_line("q2", 100, 0, 30, 20)
    )
    best = pc.best_hits(str(paf))
    assert best["q1"] == (1.0, 0.9)
    assert pc.present(best["q1"]) and not pc.present(best["q2"]) and not pc.present(None)


def test_main_writes_tables(tmp_path):
    d = tmp_path / "paf"
    d.mkdir()
    (d / "g1.paf").write_text(paf_line("q1", 100, 0, 100, 90))
    (d / "g2.paf").write_text("")
    q = tmp_path / "q.faa"
    q.write_text(">q1 x\nAAA\n>q2\nCCC\n")
    out, per = tmp_path / "o.tsv", tmp_path / "p.tsv"
    assert (
        pc.main(
            ["--paf-dir", str(d), "--queries", str(q), "--out", str(out), "--per-query", str(per)]
        )
        == 0
    )
    assert out.read_text().splitlines() == ["target\tqueries\tpresent", "g1\t2\t1", "g2\t2\t0"]
    assert per.read_text().splitlines()[1].startswith("q1\t1.00/0.90")
