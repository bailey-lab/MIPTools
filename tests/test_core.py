"""Minimal fast tests of core MIPTools functions (no container, no genome)."""
import gzip
import os
import types

import mip_functions as mip

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def test_reverse_complement():
    assert mip.reverse_complement("ACGTN") == "NACGT"
    assert mip.reverse_complement("aacg") == "cgtt"


def test_parse_cigar_sums_repeated_ops():
    assert mip.parse_cigar("2S20M1I2M5D") == {"S": 2, "M": 22, "I": 1, "D": 5}


def test_region_roundtrip():
    region = mip.create_region("Pf3D7_13_v3", 100, 250)
    assert region == "Pf3D7_13_v3:100-250"
    assert mip.get_coordinates(region) == ["Pf3D7_13_v3", 100, 250]


def test_merge_overlap():
    # overlapping and within-spacer intervals merge; distant ones stay separate
    assert mip.merge_overlap([[1, 10], [5, 20], [100, 110]]) == [[1, 20], [100, 110]]
    assert mip.merge_overlap([[1, 10], [15, 20]], spacer=10) == [[1, 20]]
    assert mip.merge_overlap([[1, 10], [15, 20]], spacer=0) == [[1, 10], [15, 20]]


def test_analysis_settings_roundtrip(tmp_path):
    settings = {"species": "pf", "processorNumber": "4", "bwaOptions": ["mem", "-t", "16"]}
    path = tmp_path / "settings.txt"
    mip.write_analysis_settings(settings, str(path))
    assert mip.get_analysis_settings(str(path)) == settings


def test_shipped_settings_template_parses():
    template = os.path.join(
        REPO, "base_resources/templates/analysis_settings_templates/settings.txt")
    settings = mip.get_analysis_settings(template)
    for key in ("species", "workingDir", "mipsterFile", "bwaOptions"):
        assert key in settings


def test_processed_fastq_has_one_read_per_umi(tmp_path):
    out = tmp_path / "s1.fq.gz"
    rows = {0: {"barcode_count": 3, "haplotype_ID": "h1", "sequence_quality": "IIII",
                "haplotype_sequence": "ACGT", "sample_name": "s1"}}
    mip.generate_processed_fastqs_worker(str(out), rows)
    lines = gzip.open(out, "rt").read().splitlines()
    assert len(lines) == 3 * 4
    assert lines[1::4] == ["ACGT"] * 3


def test_output_final_table_script(tmp_path):
    """Run snakemake/scripts/output_final_table.py with a stub snakemake object."""
    prefix = tmp_path / "popClust"
    header = "s_Sample\tp_targetName\tc_barcodeCnt\n"
    for target, rows in {"t2": ["s2\tt2\t5"], "t1": ["s1\tt1\t3"], "missing": None}.items():
        if rows is None:
            continue
        d = prefix / target / "analysis"
        d.mkdir(parents=True)
        with gzip.open(d / "selectedClustersInfo.tab.txt.gz", "wt") as f:
            f.write(header + "\n".join(rows) + "\n")
    final = tmp_path / "allInfo.tsv.gz"
    stub = types.SimpleNamespace(
        params=types.SimpleNamespace(all_targets=["t2", "t1", "missing"],
                                     prefix=str(prefix) + "/",
                                     suffix="/analysis/selectedClustersInfo.tab.txt.gz"),
        output=types.SimpleNamespace(final_table=str(final)))
    script = os.path.join(REPO, "snakemake/scripts/output_final_table.py")
    exec(compile(open(script).read(), script, "exec"), {"snakemake": stub})
    lines = gzip.open(final, "rt").read().splitlines()
    assert lines[0] == header.strip()
    assert lines[1:] == ["s1\tt1\t3", "s2\tt2\t5"]  # sorted, missing target skipped
