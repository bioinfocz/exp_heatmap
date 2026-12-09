"""CLI and on-disk integration across prepare, raw compute, normalize and plot."""

import csv
import hashlib
import json
from pathlib import Path
import shutil

import allel
from click.testing import CliRunner
import numpy as np
import pandas as pd
import pytest

from exp_heatmap.cli import cli


def invoke(*args, success=True):
    result = CliRunner().invoke(cli, [str(a) for a in args], catch_exceptions=False)
    if success:
        assert result.exit_code == 0, result.output
    else:
        assert result.exit_code != 0, result.output
    return result


def make_vcf(path, coordinates, genotypes, info, change_alt=None):
    """Write phased diploid GTs in their supplied order, with independently set INFO/AF."""
    samples = [f"s{i}" for i in range(genotypes.shape[1])]
    with path.open("w", encoding="utf-8") as f:
        f.write("##fileformat=VCFv4.2\n##contig=<ID=2,length=100000>\n")
        f.write('##INFO=<ID=AF,Number=A,Type=Float,Description="Full release allele frequency">\n')
        f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples) + "\n")
        for i, (pos, row, af) in enumerate(zip(coordinates, genotypes, info)):
            gt = ["|".join("." if a < 0 else str(a) for a in g) for g in row]
            fields = ["2", str(pos), ".", "A", "G" if i == change_alt else "C", ".", "PASS", f"AF={af}", "GT"]
            f.write("\t".join(fields + gt) + "\n")


def make_panel(path, ordered_ids, labels):
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["sample", "pop", "super_pop"])
        writer.writerows((f"s{i}", labels[i], f"group-{labels[i]}") for i in ordered_ids)
    return path


def checksum(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def marker_checksum(assembly, positions, alts):
    h = hashlib.sha256(f"ExP-grid-v1\t{assembly}\n".encode("ascii"))
    for pos, alt in zip(positions, alts):
        h.update(f"2\t{pos}\tA\t{alt}\n".encode("ascii"))
    return h.hexdigest()


def pair_output(directory):
    inventory = pd.read_csv(directory / "inventory.tsv", sep="\t", keep_default_na=False)
    assert len(inventory) == 1
    row = inventory.iloc[0]
    table = pd.read_csv(directory / row["file"], sep="\t", float_precision="round_trip")
    meta = json.loads((directory / row["sidecar"]).read_text())
    for name in ("population_a", "population_b", "statistic", "grid_checksum", "persisted_representation"):
        assert row[name] == meta[name]
    assert len(table) == meta["row_count"] == int(row["row_count"])
    return table, meta


@pytest.fixture
def prepared(tmp_path):
    rng = np.random.default_rng(92)
    pos = 100 + np.cumsum(rng.integers(10, 40, 67))
    g = rng.integers(0, 2, size=(len(pos), 7, 2), dtype="i1")
    g[::5] = 0
    g[::5, 4] = [1, 1]  # Omitted individual makes these polymorphic in the full VCF.
    g[2, 0] = [1, -1]
    g[3, [0, 2, 6]] = -1
    g[3, [1, 3, 5]] = [0, 1]
    info = np.where(np.arange(len(pos)) % 7 == 0, 0.04, 0.80)
    vcf, store = tmp_path / "source.vcf", tmp_path / "source.zarr"
    make_vcf(vcf, pos, g, info)
    labels = ["North_Han", "West", "North_Han", "West", "West", "West", "North_Han"]
    # Deliberately omit s4 and give samples in a different order than the callset.
    panel = make_panel(tmp_path / "subset.tsv", [5, 0, 3, 2, 1, 6], labels)
    invoke("prepare", vcf, "-o", store, "--no-log")
    return vcf, store, panel, pos, g, info, labels


def test_python_compute_uses_the_same_raw_files_as_the_cli(prepared, tmp_path):
    from exp_heatmap.compute import compute

    _, store, panel, *_ = prepared
    py_dir, cli_dir = tmp_path / "python", tmp_path / "cli"
    compute(store, panel, py_dir, test="hudson_fst", assembly="GRCh37", negative_fst="clip")
    invoke("compute", store, panel, "-t", "hudson_fst", "--assembly", "GRCh37",
           "--negative-fst", "clip", "-o", cli_dir, "--no-log")
    py_table, py_record = pair_output(py_dir)
    cli_table, cli_record = pair_output(cli_dir)
    pd.testing.assert_frame_equal(py_table, cli_table)
    assert py_record["output_stage"] == cli_record["output_stage"] == "raw"
    assert py_record["status_counts"] == cli_record["status_counts"]
    assert py_record["settings"] == cli_record["settings"]
    assert not any("rank_score" in name for name in py_table)


def test_cli_filtered_xpehh_normalizes_and_plots_with_verified_provenance(prepared, tmp_path):
    vcf, store, panel, pos, g, _, _ = prepared
    h1 = g[:, [0, 2, 6], :].reshape(len(pos), -1)
    h2 = g[:, [1, 3, 5], :].reshape(len(pos), -1)
    ac = np.column_stack([(h == 1).sum(axis=1) for h in (h1, h2)])
    an = np.column_stack([(h >= 0).sum(axis=1) for h in (h1, h2)])
    keep = ((np.minimum(ac, an - ac) >= 3) & (an >= 2)).any(axis=1)
    assert 8 < keep.sum() < len(pos)
    assert keep[3]  # The site is on the common grid, with insufficient calls in North_Han.

    knots = [int(pos[0]) - 1, int(pos[26]), int(pos[-1]) + 1]
    cm = [0.0, 0.09, 0.52]
    genetic_map = tmp_path / "maps.tsv"
    genetic_map.write_text("CHROM\tPOS\tcM\n" + "".join(f"2\t{x}\t{d}\n" for x, d in zip(knots, cm)))
    bed = tmp_path / "accessible.bed"
    bed.write_text(f"2\t0\t{pos[18]}\n2\t{pos[22]}\t{pos[-1]}\n")
    accessible = np.ones(pos[-1] + 1, dtype=bool)
    accessible[pos[18]:pos[22]] = False

    provenance = tmp_path / "meta.json"
    provenance.write_text(json.dumps({"assembly": "GRCh37", "dataset": "phased fixture",
                                      "dataset_release": "v1", "individual_manifest_version": "selection-1",
                                      "question": "Does the selected grid reach integration?"}))
    raw, norm = tmp_path / "raw", tmp_path / "normalized"
    invoke("compute", store, panel, "-t", "xpehh", "-o", raw, "--provenance", provenance,
           "--grid-rule", "union_mac", "--mac", 3, "--map-pos", genetic_map, "--is-accessible", bed,
           "--min-ehh", 0.10, "--gap-scale", 11, "--max-gap", 260, "--include-edges", "--no-threads", "--no-log")
    table, meta = pair_output(raw)
    assert meta["output_stage"] == "raw" and meta["persisted_representation"] == "pairwise"
    assert (meta["population_a"], meta["population_b"]) == ("North_Han", "West")
    assert set(table["population_a"]) == {"North_Han"} and set(table["population_b"]) == {"West"}
    assert meta["population_sizes"] == {"North_Han": 3, "West": 3}
    assert meta["grid_marker_count"] == int(keep.sum()) and meta["input_marker_count"] == len(pos)
    assert meta["grid_checksum"] == marker_checksum("GRCh37", pos[keep], ["C"] * int(keep.sum()))
    assert meta["ranking_background"] is None and meta["ranking_denominator"] is None
    assert meta["input_checksums"]["prepared_vcf"] == checksum(vcf)
    assert meta["input_checksums"]["panel_file"] == checksum(panel)
    assert meta["settings"]["effective_gap_policy"] == "accessibility"
    assert meta["settings"]["map_pos_sha256"] == checksum(genetic_map)
    assert meta["settings"]["is_accessible_sha256"] == checksum(bed)
    assert set(meta["software_versions"]) >= {"exp_heatmap", "scikit_allel", "python"}
    companion = raw / meta["population_counts"]["path"]
    assert checksum(companion) == meta["population_counts"]["sha256"]
    with np.load(companion, allow_pickle=False) as counts:
        assert counts["grid_checksum"].item() == meta["grid_checksum"]
        np.testing.assert_array_equal(counts["populations"], ["North_Han", "West"])
        np.testing.assert_array_equal(counts["AC"], ac[keep])
        np.testing.assert_array_equal(counts["AN"], an[keep])
        np.testing.assert_array_equal(counts["usable_haps"], an[keep])
        np.testing.assert_array_equal(counts["variant_pos"], pos[keep])

    opts = dict(min_ehh=0.1, gap_scale=11, max_gap=260, include_edges=True,
                is_accessible=accessible, use_threads=False)
    mapping = np.interp(pos, knots, cm)
    with np.errstate(divide="ignore", invalid="ignore"):
        direct = allel.xpehh(h1[keep], h2[keep], pos[keep], map_pos=mapping[keep], **opts)
        posthoc = allel.xpehh(h1, h2, pos, map_pos=mapping, **opts)[keep]
    # This fixture distinguishes input filtering from filtering scores after integration.
    common = np.isfinite(direct) & np.isfinite(posthoc)
    assert np.any(np.abs(direct[common] - posthoc[common]) > 1e-5)
    valid = np.isfinite(direct) & (an[keep] >= 2).all(axis=1)
    assert valid.sum() > 5
    status = np.where(np.isnan(direct), 7, np.where(np.isinf(direct), 4, 0))
    status[(an[keep] < 2).any(axis=1)] = 1
    np.testing.assert_array_equal(table["variant_pos"], pos[keep])
    np.testing.assert_array_equal(table["status_code"], status)
    np.testing.assert_allclose(table["xpehh"], np.where(valid, direct, np.nan), rtol=1e-12, atol=1e-14)
    assert meta["status_counts"] == {reason: int((status == code).sum()) for reason, code in meta["status_codes"].items()}

    invoke("normalize", raw, "-o", norm, "--no-log")
    scored, normalized = pair_output(norm)
    assert normalized["output_stage"] == "normalized"
    assert normalized["ranking_denominator"] == int(valid.sum())
    assert normalized["ranking_background"]["grid_checksums"] == {"2": meta["grid_checksum"]}
    assert checksum(norm / normalized["population_counts"]["path"]) == checksum(companion)
    np.testing.assert_array_equal(scored["xpehh"], table["xpehh"])
    for direction in ("ascending", "descending"):
        ranks = table["xpehh"].rank(method="min", ascending=direction == "ascending")
        np.testing.assert_allclose(scored[f"-log10_rank_score_{direction}"], -np.log10(ranks / valid.sum()))
    expected_z = (table["xpehh"] - table["xpehh"].mean()) / table["xpehh"].std(ddof=0)
    np.testing.assert_allclose(scored["genome_wide_zscore"], expected_z, rtol=1e-12, atol=1e-14)
    invoke("plot", norm, "--start", pos[0], "--end", pos[-1], "--out", tmp_path / "regional",
           "--populations", "North_Han,West", "--dpi", 60, "--no-log")
    assert (tmp_path / "regional.png").read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"


def test_legacy_cli_preserves_tagged_inf_nan_ranks_and_info_grid(tmp_path):
    n = 23
    pos = np.arange(1, n + 1) * 100
    g = np.zeros((n, 2, 2), dtype="i1")
    g[np.arange(n) % 4 >= 2, 0] = [0, 1]
    g[np.arange(n) % 3 == 0, 1] = [1, 0]
    info = np.resize([0.04, 0.05, 0.91, 0.79, 0.13], n)
    source = tmp_path / "legacy.vcf"
    make_vcf(source, pos, g, info)
    panel = make_panel(tmp_path / "all.panel", [0, 1], ["Group_A", "Group_B"])
    store = tmp_path / "chr2_legacy.zarr"
    invoke("prepare", source, "-o", store, "--no-log")
    output = tmp_path / "compatibility"
    with np.errstate(divide="ignore", invalid="ignore"):
        invoke("compute", store, panel, "-t", "xpnsl", "--legacy", "--assembly", "GRCh37", "-o", output, "--no-log")
    table, meta = pair_output(output)
    keep = np.asarray(info, dtype="f4").astype(float) > 0.05
    np.testing.assert_array_equal(table["variant_pos"], pos[keep])
    # Direct v1.3.2 XP-nSL call and independent minimum-competition ranking.
    with np.errstate(divide="ignore", invalid="ignore"):
        direct = allel.xpnsl(g[keep, 0, :], g[keep, 1, :], use_threads=True)
    for check in (np.isnan, np.isposinf, np.isneginf, np.isfinite):
        assert check(direct).any()
        np.testing.assert_array_equal(check(table["xpnsl"]), check(direct))
    np.testing.assert_allclose(table["xpnsl"], direct, atol=0, rtol=1e-12)
    np.testing.assert_array_equal(table["status_code"], np.where(np.isnan(direct), 7, np.where(np.isinf(direct), 4, 0)))
    denominator = np.count_nonzero(~np.isnan(direct))
    for direction in ("ascending", "descending"):
        ranks = pd.Series(direct).rank(method="min", ascending=direction == "ascending")
        np.testing.assert_array_equal(table[f"-log10_rank_score_{direction}"], np.round(-np.log10(ranks / denominator), 3))
    assert meta["ranking_denominator"] == denominator and meta["ranking_background"]["stored_rank_decimals"] == 3
    assert meta["frequency_source"] == "INFO/AF" and meta["output_stage"] == "legacy_compatibility"


def test_grid_checksum_changes_with_alleles_and_assembly_but_survives_relocation(prepared, tmp_path):
    vcf, store, panel, pos, g, info, labels = prepared

    def compute(directory, source, manifest, assembly):
        invoke("compute", source, manifest, "-o", directory, "-t", "hudson_fst", "--assembly", assembly, "--no-log")
        return pair_output(directory)[1]

    initial = compute(tmp_path / "initial", store, panel, "GRCh37")
    relocated = tmp_path / "inputs-elsewhere"
    relocated.mkdir()
    new_store = relocated / "renamed.zarr"
    shutil.copytree(store, new_store)
    new_manifest = make_panel(relocated / "reordered.tsv", [0, 1, 2, 3, 5, 6], labels)
    equivalent = compute(tmp_path / "second", new_store, new_manifest, "GRCh37")
    assert initial["timestamp_utc"] != equivalent["timestamp_utc"]
    assert initial["input_paths"] != equivalent["input_paths"]
    assert initial["input_checksums"]["panel_file"] != equivalent["input_checksums"]["panel_file"]
    assert initial["manifest_checksum"] == equivalent["manifest_checksum"]
    assert initial["scientific_config_hash"] == equivalent["scientific_config_hash"]
    assert initial["grid_checksum"] == equivalent["grid_checksum"] == marker_checksum("GRCh37", pos, ["C"] * len(pos))

    other_build = compute(tmp_path / "assembly", store, panel, "other-assembly")
    assert other_build["grid_checksum"] == marker_checksum("other-assembly", pos, ["C"] * len(pos))
    assert other_build["grid_checksum"] != initial["grid_checksum"]
    new_vcf = relocated / vcf.name
    make_vcf(new_vcf, pos, g, info, change_alt=5)
    changed_store = relocated / "changed.zarr"
    invoke("prepare", new_vcf, "-o", changed_store, "--no-log")
    changed = compute(tmp_path / "new-allele", changed_store, panel, "GRCh37")
    alts = ["C"] * len(pos)
    alts[5] = "G"
    assert changed["grid_checksum"] == marker_checksum("GRCh37", pos, alts)
    assert changed["grid_checksum"] != initial["grid_checksum"]
    assert changed["input_checksums"]["prepared_vcf"] == checksum(new_vcf)


def test_failed_configuration_never_publishes_partial_pair_files(prepared, tmp_path):
    _, store, panel, pos, _, _, _ = prepared
    genetic_map = tmp_path / "short-map.tsv"
    genetic_map.write_text(f"CHROM\tPOS\tcM\n2\t{pos[15]}\t0.0\n2\t{pos[20]}\t0.5\n")
    target = tmp_path / "failed"
    args = ("compute", store, panel, "-t", "xpehh", "--assembly", "GRCh37",
            "--map-pos", genetic_map, "-o", target, "--no-log")
    result = invoke(*args, success=False)
    assert "cover" in result.output.lower()
    assert not target.exists() and not list(tmp_path.glob(".failed-*"))
    assert not list(tmp_path.glob("failed*.failure.json"))
    target.mkdir()
    sentinel = target / "keep.tsv"
    sentinel.write_text("previous result\n")
    result = invoke(*args, success=False)
    assert "new or empty" in result.output.lower()
    assert list(target.iterdir()) == [sentinel] and sentinel.read_text() == "previous result\n"


def test_full_cli_connects_the_three_release_stages(prepared, tmp_path):
    vcf, _, panel, pos, _, _, _ = prepared
    prefix = tmp_path / "fast-full"
    invoke("full", vcf, panel, "-t", "hudson_fst", "--assembly", "GRCh37", "-o", prefix,
           "--start", pos[0], "--end", pos[-1], "--no-log", "--dpi", 60)
    _, raw = pair_output(tmp_path / "fast-full_compute")
    _, normalized = pair_output(tmp_path / "fast-full_normalized")
    assert raw["grid_checksum"] == normalized["grid_checksum"]
    assert normalized["ranking_denominator"] == raw["status_counts"]["ok"]
    assert (tmp_path / "fast-full_plot.png").read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"


def test_normalization_rejects_an_allele_count_archive_with_a_stale_digest(prepared, tmp_path):
    _, store, panel, *_ = prepared
    raw = tmp_path / "raw"
    invoke("compute", store, panel, "-t", "hudson_fst", "--assembly", "GRCh37", "-o", raw, "--no-log")
    _, meta = pair_output(raw)
    with (raw / meta["population_counts"]["path"]).open("ab") as archive:
        archive.write(b"content changed since raw computation")
    target = tmp_path / "invalid-companion"
    result = invoke("normalize", raw, "-o", target, "--no-log", success=False)
    assert "checksum" in result.output.lower() or "sha256" in result.output.lower()
    assert not target.exists()
    assert not list(tmp_path.glob("invalid-companion*.failure.json"))


def test_all_three_inventories_ignore_appledouble_metadata(prepared, tmp_path, monkeypatch):
    from exp_heatmap import normalize, vnext_compute, vnext_io

    def write_inventory_with_appledouble(directory):
        # exFAT creates non-JSON / non-TSV metadata alongside each scientific file.
        pair = next(directory.glob("pair-*.json"))
        for path in (pair, pair.with_suffix(".tsv")):
            path.with_name("._" + path.name).write_bytes(b"\x00\x05\x16\x07\xff\xfe")
        return vnext_io.write_inventory(directory)

    monkeypatch.setattr(vnext_compute, "write_inventory", write_inventory_with_appledouble)
    monkeypatch.setattr(normalize, "write_inventory", write_inventory_with_appledouble)
    _, store, panel, _, _, _, labels = prepared
    full_panel = make_panel(tmp_path / "ordered.tsv", range(len(labels)), labels)
    raw, legacy, norm = (tmp_path / name for name in ("raw", "legacy", "norm"))
    invoke("compute", store, panel, "-t", "hudson_fst", "--assembly", "GRCh37", "-o", raw, "--no-log")
    with np.errstate(divide="ignore", invalid="ignore"):
        invoke("compute", store, full_panel, "-t", "hudson_fst", "--legacy", "--assembly", "GRCh37",
               "-o", legacy, "--no-log")
    # The raw source reader also encounters the synthetic Mac metadata here.
    invoke("normalize", raw, "-o", norm, "--no-log")
    for path, stage in ((raw, "raw"), (legacy, "legacy_compatibility"), (norm, "normalized")):
        assert (path / "._pair-0001.json").is_file() and (path / "._pair-0001.tsv").is_file()
        assert pair_output(path)[1]["output_stage"] == stage


def test_compute_failure_keeps_traceback_discards_partial_pairs_and_allows_retry(prepared, tmp_path, monkeypatch):
    from exp_heatmap import vnext_compute

    _, store, _, *_ = prepared
    panel = make_panel(tmp_path / 'three.tsv', range(7), ['A', 'A', 'B', 'B', 'C', 'C', 'C'])
    dest = tmp_path / 'result'
    monkeypatch.chdir(tmp_path)
    compute_pair = vnext_compute.compute_pair
    error = RuntimeError('second pair interrupted')

    def fail_second(*args, pair, **kwargs):
        if pair == ('A', 'C'):
            assert list(tmp_path.glob('.result-*/pair-0001.tsv'))
            raise error
        return compute_pair(*args, pair=pair, **kwargs)

    monkeypatch.setattr(vnext_compute, 'compute_pair', fail_second)
    args = ['compute', str(store), str(panel), '-t', 'hudson_fst', '--assembly', 'GRCh37', '-o', str(dest)]
    latest = tmp_path / 'result.failure.json'
    attempts = []
    for flags in ([], ['--no-log']):
        result = CliRunner().invoke(cli, args + flags)
        assert result.exit_code != 0 and result.exception is error
        assert not dest.exists() and not list(tmp_path.glob('.result-*'))
        report = json.loads(latest.read_text())
        attempts.append(report['run_id'])
        assert report['stage'] == 'compute' and report['statistic'] == 'hudson_fst'
        assert report['pair'] == ['A', 'C'] and report['chromosome'] == '2'
        assert report['input_shard'] == str(store) and report['target_output'] == str(dest)
        assert report['exception_type'] == 'RuntimeError' and report['exception_message'] == str(error)
        assert 'raise error' in report['traceback'] and report['software_versions']['exp_heatmap']
        if flags:
            assert report['log_file'] is None
        else:
            assert 'RuntimeError: second pair interrupted' in Path(report['log_file']).read_text()
        assert (tmp_path / f'result.{attempts[-1]}.failure.json').read_bytes() == latest.read_bytes()
    assert len(set(attempts)) == 2

    monkeypatch.setattr(vnext_compute, 'compute_pair', compute_pair)
    invoke(*args, '--no-log')
    assert len(list(dest.glob('pair-*.tsv'))) == 3
    assert len(list(tmp_path.glob('result.*.failure.json'))) == 2
    assert json.loads(latest.read_text())['run_id'] == attempts[-1]


def test_python_compute_preserves_backend_exception_if_diagnostics_fail(prepared, tmp_path, monkeypatch):
    from exp_heatmap import run_failure, vnext_compute
    from exp_heatmap.compute import compute

    _, store, panel, *_ = prepared
    error = ValueError('unexpected backend shape')

    def bad_backend(*args, **kwargs):
        raise error

    def disk_full(*args):
        raise OSError('disk full')

    monkeypatch.setattr(vnext_compute, 'compute_pair', bad_backend)
    monkeypatch.setattr(run_failure, '_publish_json', disk_full)
    with pytest.raises(ValueError) as failed:
        compute(store, panel, tmp_path / 'result', test='hudson_fst', assembly='GRCh37')
    assert failed.value is error
    assert not list(tmp_path.glob('*result*'))


def test_recoverable_arithmetic_error_reports_the_pair_and_status(prepared, tmp_path, monkeypatch):
    _, store, panel, *_ = prepared
    monkeypatch.chdir(tmp_path)

    def arithmetic_fault(*args):
        raise FloatingPointError('backend arithmetic fault')

    monkeypatch.setattr(allel, 'hudson_fst', arithmetic_fault)
    dest = tmp_path / 'recoverable'
    invoke('compute', store, panel, '-t', 'hudson_fst', '--assembly', 'GRCh37', '-o', dest)
    rows, meta = pair_output(dest)
    assert meta['status_counts']['computation_failed'] == rows.status_code.eq(6).sum() > 0
    inventory = pd.read_csv(dest / 'inventory.tsv', sep='\t')
    assert json.loads(inventory.run_status_counts.iloc[0]) == meta['status_counts']
    log = next((tmp_path / 'logs').glob('*.log')).read_text()
    assert "('North_Han', 'West')" in log and 'FloatingPointError: backend arithmetic fault' in log
    assert not list(tmp_path.glob('*.failure.json'))


@pytest.mark.parametrize('error_type', [RuntimeError, OSError])
def test_full_records_a_normalization_crash_with_its_own_stage(prepared, tmp_path, monkeypatch, error_type):
    from exp_heatmap import normalize as normalizer

    vcf, _, panel, pos, *_ = prepared
    monkeypatch.chdir(tmp_path)

    def bad_transform(*args):
        raise error_type('score transformation interrupted')

    monkeypatch.setattr(normalizer, '_transform', bad_transform)
    args = ['full', str(vcf), str(panel), '-o', 'workflow', '-t', 'hudson_fst', '--assembly', 'GRCh37',
            '--start', str(pos[0]), '--end', str(pos[-1])]
    result = CliRunner().invoke(cli, args)
    assert result.exit_code != 0
    if error_type is OSError:
        assert 'Error: score transformation interrupted' in result.output
    else:
        assert isinstance(result.exception, RuntimeError)
    assert (tmp_path / 'workflow_compute' / 'inventory.tsv').is_file()
    assert not (tmp_path / 'workflow_normalized').exists()
    report = json.loads((tmp_path / 'workflow_normalized.failure.json').read_text())
    assert report['exception_type'] == error_type.__name__
    assert report['stage'] == 'normalize' and report['statistic'] == 'hudson_fst'
    assert report['pair'] == ['North_Han', 'West'] and report['chromosome'] == '2'
    assert Path(report['input_shard']).name == 'pair-0001.tsv'
    assert 'full' in Path(report['log_file']).name and 'bad_transform' in Path(report['log_file']).read_text()


def test_legacy_panel_missing_a_required_column_is_an_input_error(prepared, tmp_path):
    from exp_heatmap.compute import compute
    from exp_heatmap.vnext_io import InputError

    _, store, _, _, _, _, labels = prepared
    panel = make_panel(tmp_path / 'legacy.panel', range(7), labels)
    pd.read_csv(panel, sep='\t')[['sample', 'pop']].to_csv(panel, sep='\t', index=False)
    with pytest.raises(InputError, match='super_pop'):
        compute(store, panel, tmp_path / 'legacy', test='hudson_fst', assembly='GRCh37', legacy=True)
    assert not list(tmp_path.glob('legacy*.failure.json'))


def test_compute_reports_known_chromosome_if_counting_fails(prepared, tmp_path, monkeypatch):
    from exp_heatmap import vnext_inputs
    from exp_heatmap.compute import compute

    _, store, panel, *_ = prepared
    def interrupted(*args):
        raise RuntimeError('counting failed')
    monkeypatch.setattr(vnext_inputs, 'count_population', interrupted)
    with pytest.raises(RuntimeError, match='counting failed'):
        compute(store, panel, tmp_path / 'early', test='hudson_fst', assembly='GRCh37')
    record = json.loads((tmp_path / 'early.failure.json').read_text())
    assert record['chromosome'] == '2' and record['pair'] is None


@pytest.mark.parametrize('malformation', ['unequal_lengths', 'non_ascii'])
def test_invalid_coordinates_in_checksum_matched_archive_are_validation_errors(prepared, tmp_path, malformation):
    from exp_heatmap.compute import compute
    from exp_heatmap.normalize import normalize
    from exp_heatmap.vnext_io import InputError

    _, store, panel, *_ = prepared
    raw = tmp_path / 'raw'
    compute(store, panel, raw, test='hudson_fst', assembly='GRCh37')
    sidecar = raw / 'pair-0001.json'
    meta = json.loads(sidecar.read_text())
    path = raw / meta['population_counts']['path']
    with np.load(path, allow_pickle=False) as archive:
        arrays = dict(archive)
    if malformation == 'unequal_lengths':
        arrays['REF'] = arrays['REF'][:-1]
    else:
        arrays['REF'] = arrays['REF'].astype('U1')
        arrays['REF'][0] = 'Á'
    np.savez_compressed(path, **arrays)
    meta['population_counts']['sha256'] = checksum(path)
    sidecar.write_text(json.dumps(meta))
    with pytest.raises(InputError, match='population-counts.npz'):
        normalize(raw, tmp_path / 'normalized')
    assert not list(tmp_path.glob('normalized*.failure.json'))
