import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from click.testing import CliRunner

from exp_heatmap import cli as cli_module
from exp_heatmap.interactive import (
    create_population_focus_view,
    plot_interactive,
    plot_interactive_heatmap,
)
from exp_heatmap.plot import (
    create_plot_input,
    extract_top_regions,
    load_superpopulation_mapping,
    plot,
    resolve_population_configuration,
    resolve_row_pairs,
    summarize_by_superpopulation,
)


def _write_vnext_pair(
    directory: Path,
    stem: str,
    pop_a: str,
    pop_b: str,
    *,
    chrom="2",
    positions=(100, 200, 300),
    statistic="hudson_fst",
    raw_values=None,
    asc_scores=None,
    desc_scores=None,
    status_codes=None,
    superpopulations=None,
    include_rank_columns=True,
    extra_rows=None,
):
    n = len(positions)
    raw_values = [0.25 + 0.1 * i for i in range(n)] if raw_values is None else list(raw_values)
    status_codes = [0] * n if status_codes is None else list(status_codes)
    asc_scores = [0.5 + 0.2 * i for i in range(n)] if asc_scores is None else list(asc_scores)
    desc_scores = [1.5 + 0.3 * i for i in range(n)] if desc_scores is None else list(desc_scores)

    rows = []
    for idx in range(n):
        row = {
            "CHROM": chrom,
            "variant_pos": positions[idx],
            statistic: raw_values[idx],
            "status_code": status_codes[idx],
        }
        if include_rank_columns:
            row["-log10_rank_score_ascending"] = asc_scores[idx]
            row["-log10_rank_score_descending"] = desc_scores[idx]
        rows.append(row)

    if extra_rows:
        rows.extend(extra_rows)

    tsv_path = directory / f"{stem}.tsv"
    pd.DataFrame(rows).to_csv(tsv_path, sep="\t", index=False)

    sidecar = {
        "population_a": pop_a,
        "population_b": pop_b,
        "statistic": statistic,
    }
    if superpopulations is not None:
        sidecar["superpopulations"] = superpopulations

    sidecar_path = directory / f"{stem}.json"
    sidecar_path.write_text(json.dumps(sidecar, indent=2), encoding="utf-8")
    return tsv_path, sidecar_path


def _write_inventory(directory: Path):
    pd.DataFrame(
        [
            {
                "file": "pair_01.tsv",
                "statistic": "hudson_fst",
                "chrom": "2",
                "ranking_denominator": 1000,
            }
        ]
    ).to_csv(directory / "inventory.tsv", sep="\t", index=False)


def _write_legacy_pair(directory: Path, pop1: str, pop2: str, *, name="chr2", positions=(100, 200)):
    pd.DataFrame(
        {
            "name": [name] * len(positions),
            "variant_pos": list(positions),
            "xpehh": [0.4 + 0.1 * i for i in range(len(positions))],
            "-log10_p_value_ascending": [0.8 + 0.1 * i for i in range(len(positions))],
            "-log10_p_value_descending": [2.0 + 0.2 * i for i in range(len(positions))],
        }
    ).to_csv(directory / f"{pop1}_{pop2}.tsv", sep="\t", index=False)


def test_vnext_normalized_directory_with_inventory_and_non_xpehh_statistic(tmp_path):
    superpops = {"CEU": "EUR", "YRI": "AFR", "CHB": "EAS"}
    _write_inventory(tmp_path)
    _write_vnext_pair(
        tmp_path, "pair_01", "CEU", "YRI", statistic="hudson_fst", superpopulations=superpops
    )
    _write_vnext_pair(
        tmp_path, "pair_02", "CEU", "CHB", statistic="hudson_fst", superpopulations=superpops
    )
    _write_vnext_pair(
        tmp_path, "pair_03", "YRI", "CHB", statistic="hudson_fst", superpopulations=superpops
    )

    # Simple codes preserve legacy POP1_POP2 display even when filenames are opaque stems.
    frame = create_plot_input(str(tmp_path), start=100, end=300)
    assert list(frame.index) == ["CEU_YRI", "CEU_CHB", "YRI_CEU", "YRI_CHB", "CHB_CEU", "CHB_YRI"]
    assert list(frame.columns) == [100, 200, 300]
    assert frame.attrs["statistic"] == "hudson_fst"
    assert frame.attrs["chrom"] == "2"

    # resolve_population_configuration ignores inventory.tsv and reads sidecars.
    tsv_paths = sorted(str(p) for p in tmp_path.glob("*.tsv"))
    assert resolve_population_configuration("1000Genomes", tsv_paths) == ("CEU", "YRI", "CHB")

    static_out = tmp_path / "static_fst"
    plot(str(tmp_path), start=100, end=300, title="FST", output=str(static_out))
    assert (tmp_path / "static_fst.png").exists()

    html_out = tmp_path / "interactive_fst"
    plot_interactive(str(tmp_path), start=100, end=300, title="FST", output=str(html_out))
    assert (tmp_path / "interactive_fst.html").exists()


def test_vnext_empty_superpopulations_dict_in_sidecar_is_tolerated_by_plot(tmp_path):
    _write_vnext_pair(tmp_path, "p1", "Pop_A", "Pop_B", superpopulations={})
    frame = create_plot_input(str(tmp_path), start=100, end=300)
    assert frame.shape == (2, 3)
    assert "superpopulations" not in frame.attrs


def test_raw_compute_file_without_rank_columns_directs_user_to_normalize(tmp_path):
    _write_inventory(tmp_path)
    _write_vnext_pair(
        tmp_path,
        "pair_01",
        "CEU",
        "YRI",
        statistic="xpnsl",
        include_rank_columns=False,
    )

    with pytest.raises(ValueError) as excinfo:
        create_plot_input(str(tmp_path), start=100, end=300)
    assert "normalize" in str(excinfo.value).lower()

    runner = CliRunner()
    result = runner.invoke(
        cli_module.cli,
        ["plot", str(tmp_path), "--start", "100", "--end", "300", "--no-log"],
    )
    assert result.exit_code != 0
    assert "normalize" in result.output.lower()


def test_underscores_and_collision_prone_names_in_rows_reversal_sorting_and_completeness(tmp_path):
    # Collision torture test: ("A", "B_C") vs ("A_B", "C") would both stringify to "A_B_C".
    pops = ("A", "A_B", "B_C", "C")
    pairs = [
        ("p1", "B_C", "A", [1.0, 2.0], [10.0, 20.0]),
        ("p2", "A_B", "C", [3.0, 4.0], [30.0, 40.0]),
        ("p3", "A", "A_B", [5.0, 6.0], [50.0, 60.0]),
        ("p4", "A", "C", [7.0, 8.0], [70.0, 80.0]),
        ("p5", "A_B", "B_C", [9.0, 10.0], [90.0, 100.0]),
        ("p6", "B_C", "C", [11.0, 12.0], [110.0, 120.0]),
    ]
    _write_inventory(tmp_path)
    for stem, pa, pb, asc, desc in pairs:
        _write_vnext_pair(
            tmp_path,
            stem,
            pa,
            pb,
            positions=(100, 200),
            asc_scores=asc,
            desc_scores=desc,
        )

    frame = create_plot_input(str(tmp_path), start=100, end=200, populations=pops, rank_scores="directional")
    assert frame.shape == (12, 2)
    assert frame.index.is_unique

    resolved = resolve_row_pairs(frame)
    expected_order = [(p1, p2) for p1 in pops for p2 in pops if p1 != p2]
    assert resolved == expected_order

    # Verify directional scores stayed attached to exact ordered pairs after reversal and sorting.
    # For p1: population_a="B_C", population_b="A" -> ("B_C", "A") gets desc [10, 20], ("A", "B_C") gets asc [1, 2].
    label_for = {pair: label for label, pair in frame.attrs["label_to_pair"].items()}
    assert list(frame.loc[label_for[("B_C", "A")]]) == [10.0, 20.0]
    assert list(frame.loc[label_for[("A", "B_C")]]) == [1.0, 2.0]
    # For p2: population_a="A_B", population_b="C" -> ("A_B", "C") gets desc [30, 40], ("C", "A_B") gets asc [3, 4].
    assert list(frame.loc[label_for[("A_B", "C")]]) == [30.0, 40.0]
    assert list(frame.loc[label_for[("C", "A_B")]]) == [3.0, 4.0]

    # Static and interactive plots succeed with underscore population IDs.
    plot(str(tmp_path), start=100, end=200, title="Collision Test", output=str(tmp_path / "static"), populations=pops)
    assert (tmp_path / "static.png").exists()
    plot_interactive(
        str(tmp_path), start=100, end=200, title="Collision Test", output=str(tmp_path / "inter"), populations=pops
    )
    assert (tmp_path / "inter.html").exists()

    # Completeness check catches missing pair with underscores cleanly.
    (tmp_path / "p2.tsv").unlink()
    (tmp_path / "p2.json").unlink()
    with pytest.raises(ValueError) as excinfo:
        create_plot_input(str(tmp_path), start=100, end=200, populations=pops)
    assert "1 of 6 population pairs are missing" in str(excinfo.value)
    assert "A_B | C" in str(excinfo.value)


def test_focus_selection_uses_exact_population_ids_for_overlapping_and_underscore_names(tmp_path):
    # Case 1: overlapping underscore names ("Han" vs "Han_NChina").
    dir_under = tmp_path / "underscore"
    dir_under.mkdir()
    superpops = {"Han": "EAS", "Han_NChina": "EAS", "French_Basque": "EUR"}
    _write_vnext_pair(dir_under, "p1", "Han", "Han_NChina", superpopulations=superpops)
    _write_vnext_pair(dir_under, "p2", "Han", "French_Basque", superpopulations=superpops)
    _write_vnext_pair(dir_under, "p3", "Han_NChina", "French_Basque", superpopulations=superpops)

    frame_under = create_plot_input(str(dir_under), start=100, end=300)
    fig = create_population_focus_view(
        frame_under,
        focus_population="Han",
        start=100,
        end=300,
        output=str(tmp_path / "focus_han"),
    )
    rendered_rows = list(fig.data[0].y)
    assert len(rendered_rows) == 4
    assert all("Han" in frame_under.attrs["label_to_pair"][row] for row in rendered_rows)
    assert not any(
        set(frame_under.attrs["label_to_pair"][row]) == {"Han_NChina", "French_Basque"}
        for row in rendered_rows
    )
    assert "(EAS)" in fig.layout.title.text

    # Case 2: simple overlapping codes without underscores ("Han", "HanN", "N").
    dir_simple = tmp_path / "simple"
    dir_simple.mkdir()
    _write_legacy_pair(dir_simple, "Han", "HanN")
    _write_legacy_pair(dir_simple, "Han", "N")
    _write_legacy_pair(dir_simple, "HanN", "N")

    frame_simple = create_plot_input(str(dir_simple), start=100, end=200)
    # Preserves simple POP1_POP2 display.
    assert "Han_HanN" in frame_simple.index
    fig_simple = create_population_focus_view(
        frame_simple,
        focus_population="N",
        start=100,
        end=200,
        output=str(tmp_path / "focus_n"),
    )
    assert sorted(fig_simple.data[0].y) == ["HanN_N", "Han_N", "N_Han", "N_HanN"]


def test_wide_interactive_heatmap_downsamples_without_numpy_name_error(tmp_path):
    n_cols = 60
    positions = list(range(100, 100 + n_cols * 10, 10))
    data = np.vstack([np.arange(n_cols, dtype=float), np.arange(n_cols, 0, -1, dtype=float)])
    frame = pd.DataFrame(data, index=["CEU_YRI", "YRI_CEU"], columns=positions)

    fig = plot_interactive_heatmap(
        frame,
        start=positions[0],
        end=positions[-1],
        title="Wide Interactive",
        output=str(tmp_path / "wide_interactive"),
        populations=("CEU", "YRI"),
        max_columns=10,
    )

    assert (tmp_path / "wide_interactive.html").exists()
    assert len(fig.data[0].x) == 10
    assert float(np.max(fig.data[0].z[0])) == float(n_cols - 1)


def test_mixed_chromosome_ambiguity_detected_and_disambiguated_by_chrom(tmp_path, monkeypatch):
    from exp_heatmap import plot as plot_module

    monkeypatch.setattr(plot_module, "PLOT_READ_CHUNK", 2)
    # 1. Mixed chromosomes within a single pair TSV.
    dir_within = tmp_path / "within"
    dir_within.mkdir()
    _write_vnext_pair(
        dir_within,
        "p1",
        "CEU",
        "YRI",
        chrom="2",
        positions=(100, 200),
        extra_rows=[
            {
                "CHROM": "3",
                "variant_pos": 150,
                "hudson_fst": 0.4,
                "status_code": 0,
                "-log10_rank_score_ascending": 0.9,
                "-log10_rank_score_descending": 1.8,
            }
        ],
    )
    with pytest.raises(ValueError) as excinfo:
        create_plot_input(str(dir_within), start=100, end=200)
    assert "multiple chromosomes" in str(excinfo.value).lower()

    # Specifying chrom disambiguates cleanly ("chr2" matches "2").
    frame_chr2 = create_plot_input(str(dir_within), start=100, end=200, chrom="chr2")
    assert list(frame_chr2.columns) == [100, 200]
    assert frame_chr2.attrs["chrom"] == "2"

    # 2. Mixed chromosomes across files in one directory.
    dir_across = tmp_path / "across"
    dir_across.mkdir()
    _write_vnext_pair(dir_across, "pair_chr2", "CEU", "YRI", chrom="2", positions=(100, 200))
    _write_vnext_pair(dir_across, "pair_chr3", "CEU", "CHB", chrom="3", positions=(100, 200))
    with pytest.raises(ValueError) as excinfo:
        create_plot_input(str(dir_across), start=100, end=200)
    assert "multiple chromosomes" in str(excinfo.value).lower()

    # 3. Same pair across two chromosome files in one directory.
    dir_multi = tmp_path / "multi"
    dir_multi.mkdir()
    _write_vnext_pair(dir_multi, "CEU_YRI.chr1", "CEU", "YRI", chrom="chr1", positions=(100, 200))
    _write_vnext_pair(dir_multi, "CEU_YRI.chr2", "CEU", "YRI", chrom="chr2", positions=(100, 200))
    with pytest.raises(ValueError):
        create_plot_input(str(dir_multi), start=100, end=200)
    frame_only_2 = create_plot_input(str(dir_multi), start=100, end=200, chrom="2")
    assert frame_only_2.shape == (2, 2)
    assert frame_only_2.attrs["chrom"] == "chr2"

    # 4. Legacy directory mixing chr1 and chr2 in the 'name' column.
    dir_legacy_mixed = tmp_path / "legacy_mixed"
    dir_legacy_mixed.mkdir()
    _write_legacy_pair(dir_legacy_mixed, "CEU", "YRI", name="chr1")
    _write_legacy_pair(dir_legacy_mixed, "CEU", "CHB", name="chr2")
    with pytest.raises(ValueError) as excinfo:
        create_plot_input(str(dir_legacy_mixed), start=100, end=200)
    assert "multiple chromosomes" in str(excinfo.value).lower()


def test_mixed_statistics_across_sidecars_raises(tmp_path):
    _write_vnext_pair(tmp_path, "p1", "CEU", "YRI", statistic="xpehh")
    _write_vnext_pair(tmp_path, "p2", "CEU", "CHB", statistic="hudson_fst")

    with pytest.raises(ValueError) as excinfo:
        create_plot_input(str(tmp_path), start=100, end=300)
    assert "multiple statistics" in str(excinfo.value).lower()


def test_superpopulation_summaries_canonical_1000g_custom_and_missing_mapping(tmp_path):
    # 1. Canonical 1000G summary continues to work out of the box.
    dir_1kg = tmp_path / "1kg"
    dir_1kg.mkdir()
    _write_legacy_pair(dir_1kg, "CEU", "GBR")
    _write_legacy_pair(dir_1kg, "CEU", "YRI")
    _write_legacy_pair(dir_1kg, "GBR", "YRI")
    frame_1kg = create_plot_input(str(dir_1kg), start=100, end=200)
    summary_1kg = summarize_by_superpopulation(frame_1kg, agg_func="mean")
    assert set(summary_1kg.index) == {"AFR_EUR", "EUR_AFR", "EUR_EUR"}
    assert pd.api.types.is_numeric_dtype(summary_1kg.columns)

    # 2. Custom underscore panel with complete sidecar superpopulation map.
    dir_custom = tmp_path / "custom"
    dir_custom.mkdir()
    superpops = {
        "French_Basque": "West_EUR",
        "Han": "East_Asia",
        "Han_NChina": "East_Asia",
    }
    _write_vnext_pair(
        dir_custom, "p1", "French_Basque", "Han", positions=(100, 200), asc_scores=[1.0, 2.0], desc_scores=[3.0, 4.0], superpopulations=superpops
    )
    _write_vnext_pair(
        dir_custom, "p2", "French_Basque", "Han_NChina", positions=(100, 200), asc_scores=[2.0, 4.0], desc_scores=[5.0, 6.0], superpopulations=superpops
    )
    _write_vnext_pair(
        dir_custom, "p3", "Han", "Han_NChina", positions=(100, 200), asc_scores=[0.5, 0.5], desc_scores=[1.5, 1.5], superpopulations=superpops
    )
    frame_custom = create_plot_input(str(dir_custom), start=100, end=200)
    summary_custom = summarize_by_superpopulation(frame_custom, agg_func="mean")
    assert set(summary_custom.index) == {
        "East_Asia | East_Asia",
        "East_Asia | West_EUR",
        "West_EUR | East_Asia",
    }
    # West_EUR -> East_Asia averages (3.0, 5.0) = 4.0 at pos 100 and (4.0, 6.0) = 5.0 at pos 200.
    assert summary_custom.loc["West_EUR | East_Asia", 100] == pytest.approx(4.0)
    assert summary_custom.loc["West_EUR | East_Asia", 200] == pytest.approx(5.0)

    # 3. Incomplete explicit mapping fails cleanly naming the missing population.
    with pytest.raises(ValueError) as excinfo:
        summarize_by_superpopulation(
            frame_custom,
            superpopulations={"French_Basque": "EUR", "Han": "EAS"},
        )
    assert "Han_NChina" in str(excinfo.value)

    # 4. Custom panel with no mapping gives a clear error instead of silent "Unknown".
    dir_nomap = tmp_path / "nomap"
    dir_nomap.mkdir()
    _write_legacy_pair(dir_nomap, "FULA", "GWD")
    _write_legacy_pair(dir_nomap, "FULA", "JOLA")
    _write_legacy_pair(dir_nomap, "GWD", "JOLA")
    frame_nomap = create_plot_input(str(dir_nomap), start=100, end=200)
    with pytest.raises(ValueError) as excinfo:
        summarize_by_superpopulation(frame_nomap)
    message = str(excinfo.value)
    assert "FULA" in message and "JOLA" in message
    assert "superpopulation mapping" in message.lower()


def test_cli_end_to_end_plot_focus_summary_regions_compare_on_vnext_directory(tmp_path):
    data_dir = tmp_path / "norm_out"
    data_dir.mkdir()
    _write_inventory(data_dir)
    superpops = {"Han": "EAS", "Han_NChina": "EAS", "French_Basque": "EUR"}
    positions = (100, 200, 300, 400)
    _write_vnext_pair(
        data_dir, "pair_a", "Han", "Han_NChina", chrom="2", positions=positions, superpopulations=superpops
    )
    _write_vnext_pair(
        data_dir, "pair_b", "Han", "French_Basque", chrom="2", positions=positions, superpopulations=superpops
    )
    _write_vnext_pair(
        data_dir, "pair_c", "Han_NChina", "French_Basque", chrom="2", positions=positions, superpopulations=superpops
    )

    runner = CliRunner()

    # Static plot
    res_plot = runner.invoke(
        cli_module.cli,
        [
            "plot",
            str(data_dir),
            "--start",
            "100",
            "--end",
            "400",
            "--populations",
            "French_Basque,Han,Han_NChina",
            "--out",
            str(tmp_path / "cli_static"),
            "--no-log",
        ],
    )
    assert res_plot.exit_code == 0, res_plot.output
    assert (tmp_path / "cli_static.png").exists()

    # Interactive plot with forced downsampling
    res_inter = runner.invoke(
        cli_module.cli,
        [
            "plot",
            str(data_dir),
            "--start",
            "100",
            "--end",
            "400",
            "--interactive",
            "--max-columns",
            "2",
            "--out",
            str(tmp_path / "cli_inter"),
            "--no-log",
        ],
    )
    assert res_inter.exit_code == 0, res_inter.output
    assert (tmp_path / "cli_inter.html").exists()

    # Focus view on exact population "Han"
    res_focus = runner.invoke(
        cli_module.cli,
        [
            "focus",
            str(data_dir),
            "--start",
            "100",
            "--end",
            "400",
            "--population",
            "Han",
            "--out",
            str(tmp_path / "cli_focus"),
            "--no-log",
        ],
    )
    assert res_focus.exit_code == 0, res_focus.output
    assert (tmp_path / "cli_focus.html").exists()

    # Summary via sidecar superpopulations AND via explicit --superpopulations TSV file
    res_sum = runner.invoke(
        cli_module.cli,
        [
            "summary",
            str(data_dir),
            "--start",
            "100",
            "--end",
            "400",
            "--out",
            str(tmp_path / "cli_summary"),
            "--no-log",
        ],
    )
    assert res_sum.exit_code == 0, res_sum.output
    assert (tmp_path / "cli_summary.tsv").exists()
    assert (tmp_path / "cli_summary.html").exists()

    panel_tsv = tmp_path / "custom_panel.tsv"
    pd.DataFrame(
        {
            "sample": ["s1", "s2", "s3"],
            "pop": ["Han", "Han_NChina", "French_Basque"],
            "super_pop": ["EastAsia", "EastAsia", "Europe"],
        }
    ).to_csv(panel_tsv, sep="\t", index=False)
    assert load_superpopulation_mapping(panel_tsv) == {
        "Han": "EastAsia",
        "Han_NChina": "EastAsia",
        "French_Basque": "Europe",
    }

    res_sum_tsv = runner.invoke(
        cli_module.cli,
        [
            "summary",
            str(data_dir),
            "--start",
            "100",
            "--end",
            "400",
            "--superpopulations",
            str(panel_tsv),
            "--out",
            str(tmp_path / "cli_summary_override"),
            "--no-plot",
            "--no-log",
        ],
    )
    assert res_sum_tsv.exit_code == 0, res_sum_tsv.output
    override_df = pd.read_csv(tmp_path / "cli_summary_override.tsv", sep="\t", index_col=0)
    assert set(override_df.index) == {"EastAsia_EastAsia", "EastAsia_Europe", "Europe_EastAsia"}

    # Regions + compare
    res_reg = runner.invoke(
        cli_module.cli,
        [
            "regions",
            str(data_dir),
            "--start",
            "100",
            "--end",
            "400",
            "--out",
            str(tmp_path / "cli_regions.tsv"),
            "--no-log",
        ],
    )
    assert res_reg.exit_code == 0, res_reg.output
    assert (tmp_path / "cli_regions.tsv").exists()

    res_cmp = runner.invoke(
        cli_module.cli,
        [
            "compare",
            str(data_dir),
            "--start-1",
            "100",
            "--end-1",
            "200",
            "--start-2",
            "300",
            "--end-2",
            "400",
            "--out",
            str(tmp_path / "cli_compare"),
            "--no-log",
        ],
    )
    assert res_cmp.exit_code == 0, res_cmp.output
    assert (tmp_path / "cli_compare.html").exists()

    # extract_top_regions works cleanly on underscore-separated labels
    frame = create_plot_input(str(data_dir), start=100, end=400)
    top_df = extract_top_regions(frame, n_top=2, window_size=100, min_gap=50)
    assert not top_df.empty
    assert top_df["top_population_pair"].iloc[0] in set(frame.index)


def test_duplicate_unordered_pairs_and_conflicting_sidecar_superpopulations_raise(tmp_path):
    dir_dup = tmp_path / "dup"
    dir_dup.mkdir()
    _write_vnext_pair(dir_dup, "p1", "Han", "Han_N")
    _write_vnext_pair(dir_dup, "p2", "Han_N", "Han")
    with pytest.raises(ValueError) as excinfo:
        create_plot_input(str(dir_dup), start=100, end=300)
    assert "duplicate" in str(excinfo.value).lower()

    dir_conflict = tmp_path / "conflict"
    dir_conflict.mkdir()
    _write_vnext_pair(
        dir_conflict, "p1", "Han", "Han_N", superpopulations={"Han": "EAS", "Han_N": "EAS"}
    )
    _write_vnext_pair(
        dir_conflict,
        "p2",
        "Han",
        "French_Basque",
        superpopulations={"Han": "North_Asia", "French_Basque": "EUR"},
    )
    with pytest.raises(ValueError) as excinfo:
        create_plot_input(str(dir_conflict), start=100, end=300)
    assert "conflicting superpopulation" in str(excinfo.value).lower()


def test_vnext_rank_score_modes_and_nan_status_preservation(tmp_path):
    _write_vnext_pair(
        tmp_path,
        "p1",
        "Pop_A",
        "Pop_B",
        positions=(100, 200, 300),
        status_codes=[0, 1, 0],
        asc_scores=[0.4, np.nan, 1.2],
        desc_scores=[2.5, np.nan, 0.8],
    )

    frame_asc = create_plot_input(str(tmp_path), start=100, end=300, rank_scores="ascending")
    assert frame_asc.loc["Pop_A | Pop_B", 100] == pytest.approx(0.4)
    assert frame_asc.loc["Pop_B | Pop_A", 100] == pytest.approx(0.4)
    assert np.isnan(frame_asc.loc["Pop_A | Pop_B", 200])

    frame_desc = create_plot_input(str(tmp_path), start=100, end=300, rank_scores="descending")
    assert frame_desc.loc["Pop_A | Pop_B", 100] == pytest.approx(2.5)
    assert frame_desc.loc["Pop_B | Pop_A", 100] == pytest.approx(2.5)

    frame_legacy_alias = create_plot_input(str(tmp_path), start=100, end=300, rank_scores="2-tailed")
    assert frame_legacy_alias.loc["Pop_A | Pop_B", 100] == pytest.approx(2.5)
    assert frame_legacy_alias.loc["Pop_B | Pop_A", 100] == pytest.approx(0.4)


def test_cli_reports_clean_errors_for_missing_superpops_and_mixed_chroms_and_supports_chrom_flag(tmp_path):
    runner = CliRunner()

    # 1. Missing superpopulations on custom panel yields clean Click error.
    dir_nomap = tmp_path / "nomap"
    dir_nomap.mkdir()
    _write_vnext_pair(dir_nomap, "p1", "Pop_A", "Pop_B")
    res_nomap = runner.invoke(
        cli_module.cli,
        ["summary", str(dir_nomap), "--start", "100", "--end", "300", "--no-plot", "--no-log"],
    )
    assert res_nomap.exit_code != 0
    assert "superpopulation mapping" in res_nomap.output.lower()

    # 2. Multi-chromosome directory fails cleanly without --chrom and succeeds with --chrom.
    dir_multi = tmp_path / "multi"
    dir_multi.mkdir()
    _write_vnext_pair(dir_multi, "p1_chr1", "Pop_A", "Pop_B", chrom="1")
    _write_vnext_pair(dir_multi, "p1_chr2", "Pop_A", "Pop_B", chrom="2")

    res_ambig = runner.invoke(
        cli_module.cli,
        ["plot", str(dir_multi), "--start", "100", "--end", "300", "--no-log"],
    )
    assert res_ambig.exit_code != 0
    assert "multiple chromosomes" in res_ambig.output.lower()

    res_disambig = runner.invoke(
        cli_module.cli,
        [
            "plot",
            str(dir_multi),
            "--chrom",
            "chr2",
            "--start",
            "100",
            "--end",
            "300",
            "--out",
            str(tmp_path / "chr2_only"),
            "--no-log",
        ],
    )
    assert res_disambig.exit_code == 0, res_disambig.output
    assert (tmp_path / "chr2_only.png").exists()


def test_repeated_coordinates_keep_each_allele_once_in_both_directions(tmp_path, monkeypatch):
    from exp_heatmap import plot as plot_module
    from exp_heatmap.interactive import create_comparison_view
    from exp_heatmap.benchmark_utils import read_variant_range

    monkeypatch.setattr(plot_module, "PLOT_READ_CHUNK", 2)
    tsv, _ = _write_vnext_pair(tmp_path, "pair0001", "A_B", "B", positions=(90, 100, 100, 110),
                               desc_scores=[0, 0, 9, 3], asc_scores=[0, 6, 0, 0])
    data = pd.read_csv(tsv, sep="\t")
    data["REF"], data["ALT"] = "G", ["A", "A", "C", "T"]
    data.to_csv(tsv, sep="\t", index=False)
    _write_inventory(tmp_path)
    assert read_variant_range(str(tmp_path)) == (90, 110)
    frame = create_plot_input(str(tmp_path), start=100, end=110)
    assert list(frame.columns) == [100, 100, 110]
    np.testing.assert_equal(frame.to_numpy(), [[0, 9, 3], [6, 0, 0]])
    summary = extract_top_regions(frame, n_top=1, window_size=40).iloc[0]
    assert summary["n_positions"] == 3
    assert summary["mean_score"] == pytest.approx(3.0)

    common = dict(start=100, end=110, output=str(tmp_path / "heat"))
    figures = [
        plot_interactive_heatmap(frame, populations=("A_B", "B"), **common),
        create_population_focus_view(frame, focus_population="B", **common),
        create_comparison_view(frame, (100, 110), (100, 110), output=str(tmp_path / "comparison")),
    ]
    for fig in figures:
        for trace in fig.data:
            assert list(trace.x) == ["100 [G>A]", "100 [G>C]", "110"]
            np.testing.assert_equal(trace.z, frame.to_numpy())

    # Positions match, but the second file puts the two alternate alleles in reverse order.
    other, _ = _write_vnext_pair(tmp_path, "pair0002", "A_B", "C", positions=(90, 100, 100, 110))
    mismatched = pd.read_csv(other, sep="\t")
    mismatched["REF"], mismatched["ALT"] = "G", ["A", "C", "A", "T"]
    mismatched.to_csv(other, sep="\t", index=False)
    with pytest.raises(ValueError, match="different ordered ALT"):
        create_plot_input(str(tmp_path), start=100, end=110)


def test_legacy_embedded_underscores_require_an_unambiguous_identity(tmp_path):
    _write_legacy_pair(tmp_path, "A_B", "C")
    _write_legacy_pair(tmp_path, "Other_A", "Other_B")
    named = create_plot_input(str(tmp_path), 100, 200, populations=("A_B", "C"))
    assert resolve_row_pairs(named) == [("A_B", "C"), ("C", "A_B")]
    _write_legacy_pair(tmp_path, "A", "C")
    with pytest.raises(ValueError, match="unambiguously"):
        create_plot_input(str(tmp_path), 100, 200)
    with pytest.raises(ValueError, match="Ambiguous"):
        create_plot_input(str(tmp_path), 100, 200, populations=("A", "B_C", "A_B", "C"))


def test_corrected_hudson_fst_is_symmetric_and_legacy_display_is_reproducible(tmp_path):
    _, sidecar = _write_vnext_pair(tmp_path, "pair0001", "CEU", "YRI", statistic="hudson_fst",
                                   positions=[100, 200], asc_scores=[2, 0], desc_scores=[0, 2])
    meta = json.loads(sidecar.read_text())
    for stage, expected_reverse in [("normalized", [0, 2]), ("legacy_compatibility", [2, 0])]:
        sidecar.write_text(json.dumps(dict(meta, output_stage=stage)))
        for mode, expected in [("directional", [[0, 2], expected_reverse]),
                               ("ascending", [[2, 0], [2, 0]]), ("descending", [[0, 2], [0, 2]])]:
            view = create_plot_input(str(tmp_path), 100, 200, rank_scores=mode)
            np.testing.assert_equal(view.to_numpy(), expected)


def test_plotted_pairs_share_declared_configuration_and_background_but_can_have_different_counts(tmp_path):
    import copy

    sources = []
    for stem, comparator, eligible in (("p1", "B", 8), ("p2", "C", 11)):
        _, path = _write_vnext_pair(tmp_path, stem, "A", comparator, statistic="xpehh")
        meta = json.loads(path.read_text())
        meta.update(output_stage="normalized", scientific_config_hash="config", chromosome="2",
                    grid_checksum="grid2", ranking_denominator=eligible,
                    ranking_background={"chromosomes": ["1", "2"], "grid_checksums": {"1": "grid1", "2": "grid2"},
                                        "eligible_per_chromosome": {"1": 3, "2": eligible-3},
                                        "total_eligible": eligible})
        path.write_text(json.dumps(meta))
        sources.append((path, meta))
    path, original = sources[-1]
    # The ranking background is a set. Per-pair eligibility and ordering of chromosomes may differ.
    original["ranking_background"]["chromosomes"].reverse()
    path.write_text(json.dumps(original))
    assert create_plot_input(str(tmp_path), 100, 200).shape == (4, 2)

    for change, error in (("config", "scientific_config_hash"), ("chrset", "background chromosomes"),
                          ("grid1", "ranking grid for 1"), ("grid2", "ranking grid for 2")):
        changed = copy.deepcopy(original)
        if change == "config":
            changed["scientific_config_hash"] = "other"
        elif change == "chrset":
            changed["ranking_background"]["chromosomes"].append("3")
            changed["ranking_background"]["grid_checksums"]["3"] = "grid3"
        else:
            chrom = change[-1]
            changed["ranking_background"]["grid_checksums"][chrom] = "different"
            if chrom == "2":
                changed["grid_checksum"] = "different"
        path.write_text(json.dumps(changed))
        with pytest.raises(ValueError, match=error):
            create_plot_input(str(tmp_path), 100, 200, chrom="2")

    for field in ("scientific_config_hash", "grid_checksum", "ranking_background"):
        original.pop(field)
    path.write_text(json.dumps(original))
    assert create_plot_input(str(tmp_path), 100, 200).shape == (4, 2)
