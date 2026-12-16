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


def test_convert_pmo_script(tmp_path):
    """convert_pmo.py writes panel, microhaplotype and combined PMO files as valid JSON."""
    import json
    import sys
    sys.path.insert(0, os.path.join(REPO, "src", "pmo_scripts"))
    arms = tmp_path / "mipArms.txt"
    arms.write_text(
        "mip_id\tmip_family\textension_arm\tligation_arm\n"
        "m1_ref\tm1\tACGTACGT\tTTGGCCAA\n"
        "m2_ref\tm2\tGGGTTTAA\tCCCAAATT\n")
    table = tmp_path / "allInfo.tsv.gz"
    with gzip.open(table, "wt") as f:
        f.write("s_Sample\tp_targetName\tc_seq\tc_barcodeCnt\n"
                "s1\tm1\tACGTAA\t5\n"
                "s1\tm2\tGGTTCC\t3\n"
                "s2\tm1\tACGTTT\t7\n")
    out = {k: str(tmp_path / f"{k}.json") for k in ("panel_pmo", "microhaplotype_pmo", "combined_pmo")}
    stub = types.SimpleNamespace(
        input=types.SimpleNamespace(final_table=str(table), mip_arms=str(arms)),
        params=types.SimpleNamespace(species_ID=36329, genome_URL="u", gff_URL="g", panel_ID="P",
                                     genome_name="n", genome_version="v", wrangled_name="run1"),
        output=types.SimpleNamespace(**out))
    script = os.path.join(REPO, "snakemake/scripts/convert_pmo.py")
    exec(compile(open(script).read(), script, "exec"), {"snakemake": stub})
    panel = json.load(open(out["panel_pmo"]))
    mhaps = json.load(open(out["microhaplotype_pmo"]))
    combined = json.load(open(out["combined_pmo"]))  # one JSON document, not two concatenated
    assert "panel_info" in panel
    assert "microhaplotypes_detected" in mhaps
    assert combined == {**panel, **mhaps}


def test_modify_ozkan_settings_reads_cpu_counts_from_config(tmp_path):
    """CPU counts come from the config, not rule params, so changing them does not rerun the rule (#89)."""
    template = os.path.join(REPO, "base_resources/templates/analysis_settings_templates/settings.txt")
    params = {"template_settings": template, "bwa_extra": ["-t", "4"], "species": "pf",
              "probe_set": "DR23K", "wdir": str(tmp_path), "min_haplotype_barcodes": 1,
              "min_haplotype_samples": 1, "min_haplotype_sample_fraction": 0.0001}
    stub = types.SimpleNamespace(params=params,
                                 config={"general_cpu_count": 7, "freebayes_cpu_count": 3})
    script = os.path.join(REPO, "snakemake/scripts/modify_ozkan_settings.py")
    exec(compile(open(script).read(), script, "exec"), {"snakemake": stub})
    settings = mip.get_analysis_settings(str(tmp_path / "settings.txt"))
    assert str(settings["processorNumber"]) == "7"
    assert str(settings["freebayes_threads"]) == "3"
    assert str(settings["species"]) == "pf"
