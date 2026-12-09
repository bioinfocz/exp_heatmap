"""Reproduce the v1.3.2 chromosome 2 benchmark on a POSIX host. See --help."""

import argparse
import csv
import hashlib
import importlib.metadata
import json
import os
import platform
import subprocess
import sys
import tarfile
import tempfile
import time
from pathlib import Path

TAG = "v1.3.2"
COMMIT = "433c3c7c86aa8316042b2c2010a486d645a9a408"
VCF = "ALL.chr2.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
PANEL = "integrated_call_samples_v3.20130502.ALL.panel"
SOURCE = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/"
STATS = ("hudson_fst", "delta_tajima_d", "xpehh", "xpnsl")


def dump(path, value):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    tmp.replace(path)


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        while chunk := stream.read(1024 * 1024):
            digest.update(chunk)
    return digest.hexdigest()


def footprint(path):
    if path.is_file():
        return path.stat().st_size
    return sum(f.stat().st_size for f in path.rglob("*") if f.is_file())


def subset(inputs, scratch):
    import pysam
    from pysam import bcftools

    src = inputs / VCF
    with pysam.VariantFile(str(src)) as variants, (inputs / PANEL).open() as panel:
        header_samples = list(variants.header.samples)
        records = {r["sample"]: r for r in csv.DictReader(panel, delimiter="\t")}
    if len(header_samples) != 2504 or set(header_samples) != set(records):
        raise ValueError("The VCF and the phase 3 panel must share exactly 2504 samples.")
    rows = [records[s] for s in header_samples if records[s]["pop"] in {"CEU", "YRI"}]
    counts = {p: sum(row["pop"] == p for row in rows) for p in ("CEU", "YRI")}
    if counts != {"CEU": 99, "YRI": 108}:
        raise ValueError(f"Unexpected population counts {counts}")
    ordered = scratch / "CEU_YRI.panel.tsv"
    with ordered.open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=["sample", "pop", "super_pop", "gender"],
                                extrasaction="ignore", delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    names = scratch / "samples.txt"
    names.write_text("".join(row["sample"] + "\n" for row in rows))
    tmp = scratch / "CEU_YRI.snps.part.vcf.gz"
    # Subset samples without changing INFO/AC, AN or AF. Keep all original biallelic SNPs.
    bcftools.view("--no-update", "-S", str(names), "-m2", "-M2", "-v", "snps",
                  "--threads", "3", "-Oz", "-o", str(tmp), str(src), catch_stdout=False)
    with pysam.VariantFile(str(tmp)) as variants:
        if list(variants.header.samples) != [r["sample"] for r in rows]:
            raise ValueError("Subset VCF order differs from its manifest.")
        first = next(variants)
        if "AF" not in first.info or first.contig != "2":
            raise ValueError("The subset lacks the original chromosome 2 INFO/AF.")
    tmp.replace(scratch / "CEU_YRI.snps.vcf.gz")


def measure(name, argv, env, out):
    logfile = out / (name + ".log")
    with logfile.open("wb") as stream:
        started = time.monotonic()
        proc = subprocess.Popen(argv, env=env, stdout=stream, stderr=subprocess.STDOUT)
        _, code, usage = os.wait4(proc.pid, 0)
        elapsed = time.monotonic() - started
        proc.returncode = os.waitstatus_to_exitcode(code)
    return {
        "argv": argv, "exit_code": proc.returncode, "wall_s": elapsed,
        "user_cpu_s": usage.ru_utime, "system_cpu_s": usage.ru_stime,
        "peak_rss_bytes": usage.ru_maxrss * (1 if sys.platform == "darwin" else 1024),
        "log": logfile.name,
    }


def table_summary(path, stat):
    import numpy as np
    import pandas as pd

    counts = dict(rows=0, finite=0, nan=0, posinf=0, neginf=0)
    for frame in pd.read_csv(path, sep="\t", usecols=[stat], chunksize=100_000):
        val = frame[stat].to_numpy()
        for key, n in (("rows", len(val)), ("finite", np.isfinite(val).sum()),
                       ("nan", np.isnan(val).sum()), ("posinf", np.isposinf(val).sum()),
                       ("neginf", np.isneginf(val).sum())):
            counts[key] += int(n)
    return {**counts, "tsv_bytes": path.stat().st_size, "tsv_sha256": sha(path)}



def audit_inputs(src, store, panel, out):
    """Check selected sample identities, phasing, alleles and preserved source AF at 17 spread-out loci."""
    import numpy as np
    import pysam
    import zarr

    group = zarr.open_group(str(store), mode="r")
    pos = group["variants/POS"]
    samples = list(group["samples"][:])
    with panel.open() as stream:
        if [r["sample"] for r in csv.DictReader(stream, delimiter="\t")] != samples:
            raise ValueError("The pair manifest and Zarr sample order differ.")
    checked = []
    missing = 0
    heterozygous = 0
    with pysam.VariantFile(str(src)) as variants:
        lengths = [variants.header.contigs[str(chrom)].length for chrom in range(1, 23)]
        variants.subset_samples(samples)
        for idx in np.linspace(0, len(pos) - 1, num=17, dtype=int):
            idx = int(idx)
            site = int(pos[idx])
            ref = str(group["variants/REF"][idx])
            alt = str(np.atleast_1d(group["variants/ALT"][idx])[0])
            rec = next(r for r in variants.fetch("2", site-1, site)
                       if r.pos == site and r.ref == ref and r.alts == (alt,))
            if not np.isclose(rec.info["AF"][0], np.atleast_1d(group["variants/AF"][idx])[0],
                              rtol=0, atol=1e-7):
                raise ValueError(f"Original INFO/AF mismatch at 2:{site}")
            gt = group["calldata/GT"][idx]
            for j, sample in enumerate(samples):
                call = rec.samples[sample]
                expected = tuple(-1 if a is None else a for a in call["GT"])
                if tuple(gt[j]) != expected:
                    raise ValueError(f"Source genotype mismatch at 2:{site} for {sample}")
                if -1 in expected:
                    missing += 1
                elif expected[0] != expected[1]:
                    heterozygous += 1
                    if not call.phased:
                        raise ValueError(f"Unphased source heterozygote at 2:{site} for {sample}")
            checked.append({"row": idx, "position": site})
    # Use the same published grid grammar as vNext, independently of its implementation.
    grid = hashlib.sha256(b"ExP-grid-v1\tGRCh37\n")
    selected = 0
    for start in range(0, len(pos), 65_536):
        sl = slice(start, min(start + 65_536, len(pos)))
        af = group["variants/AF"][sl]
        keep = np.nansum(af.astype(float), axis=1) > 0.05
        ref = group["variants/REF"][sl][keep]
        alt = group["variants/ALT"][sl, 0][keep]
        for position, base, allele in zip(pos[sl][keep], ref, alt):
            grid.update(f"2\t{position}\t{base}\t{allele}\n".encode("ascii"))
        selected += int(keep.sum())
    result = {"legacy_grid_checksum": grid.hexdigest(), "legacy_grid_markers": selected,
              "source_samples": 2504, "pair_samples": len(samples),
              "loci_checked": checked, "called_heterozygotes_phased": heterozygous,
              "missing_sample_calls": missing, "autosome_bp": sum(lengths), "chr2_bp": lengths[1]}
    dump(out / "input-audit.json", result)
    return sum(lengths) / lengths[1]


def write_projections(out, chr2_equivalents):
    """Cold one-pair jobs, equal per-base cost, separate settings; decimal GB for TSV output."""
    times = {s: json.loads((out / (s + ".json")).read_text()) for s in STATS}
    scenarios = [(str(p) + "-pop all four", p, p, True) for p in (8, 12, 50, 63)]
    scenarios.append(("50 haplotype / 63 FST, phased-cohort scenario", 50, 63, False))
    with (out / "cost-projections.tsv").open("w") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["scenario", "settings_per_stat", "haplotype_pairs", "frequency_pairs",
                         "statistics", "one_chr2_wall_h", "one_chr2_cpu_h", "one_chr2_tsv_GB",
                         "autosome_wall_h", "autosome_cpu_h", "autosome_tsv_GB", "autosome_tsv_files",
                         "interactive_html_MB"])
        for name, nh, nf, delta in scenarios:
            hp = nh * (nh - 1) // 2
            fp = nf * (nf - 1) // 2
            pairs = {s: (hp if s in ("xpehh", "xpnsl") else fp) for s in STATS}
            if not delta:
                pairs.pop("delta_tajima_d")
            for settings in (1, 3):
                wall = sum(times[s]["wall_s"] * n for s, n in pairs.items()) * settings / 3600
                cpu = sum((times[s]["user_cpu_s"] + times[s]["system_cpu_s"]) * n
                          for s, n in pairs.items()) * settings / 3600
                disk = sum(times[s]["tsv_bytes"] * n for s, n in pairs.items()) * settings / 1e9
                measured = [wall, cpu, disk]
                scaled = [one * chr2_equivalents for one in measured]
                writer.writerow([name, settings, hp, fp, ",".join(pairs),
                                 *(f"{value:.5f}" for value in [*measured, *scaled]),
                                 sum(pairs.values()) * 22 * settings, ""])
        writer.writerow(["Interactive HTML 63 populations, same region/settings as 50-population example",
                         "", "", "", "", "", "", "", "", "", "", "", f"{66.7 * 1.59:.1f}"])


def run(args):
    import zarr
    import numpy as np

    inputs, scratch, out, repo = (p.resolve() for p in (args.inputs, args.scratch, args.out, args.repo))
    scratch.mkdir(parents=True, exist_ok=True)
    out.mkdir(parents=True, exist_ok=True)
    actual = subprocess.check_output(["git", "-C", str(repo), "rev-parse", TAG + "^{commit}"], text=True).strip()
    if actual != COMMIT:
        raise ValueError(f"Unexpected {TAG} commit {actual}.")
    src = inputs / VCF
    if src.stat().st_size != 1_255_861_869:
        raise ValueError("Unexpected length for the 1000 Genomes v5b chromosome 2 release VCF.")
    manifest = {
        "tag": TAG, "commit": actual, "input_url": SOURCE + VCF, "vcf_sha256": sha(src),
        "panel_url": SOURCE + PANEL, "panel_sha256": sha(inputs / PANEL),
        "assembly": "GRCh37", "populations": {"CEU": 99, "YRI": 108},
        "python": platform.python_version(), "platform": platform.platform(),
        "versions": {p: importlib.metadata.version(p) for p in (
            "scikit-allel", "numpy", "pandas", "zarr", "pysam", "numcodecs")},
    }
    manifest_path = out / "input-environment.json"
    if manifest_path.exists() and json.loads(manifest_path.read_text()) != manifest:
        raise ValueError("Inputs/environment changed. Use a fresh output and scratch directory.")
    dump(manifest_path, manifest)
    checkout = scratch / COMMIT
    checkout.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=scratch) as area:
        tar = Path(area) / "tag-source.tar"
        subprocess.run(["git", "-C", str(repo), "archive", "--format=tar", "--output", str(tar),
                        COMMIT, "src"], check=True)
        with tarfile.open(tar) as source:
            source.extractall(checkout, filter="data")
    env = dict(os.environ, PYTHONPATH=str(checkout / "src"), MPLCONFIGDIR=str(scratch / "matplotlib"))
    tag_source = subprocess.check_output(
        [sys.executable, "-c", "from exp_heatmap import compute_core; print(compute_core.__file__)"],
        env=env, text=True).strip()
    if Path(tag_source).resolve() != checkout / "src" / "exp_heatmap" / "compute_core.py":
        raise RuntimeError(f"Imported an unexpected compute implementation {tag_source}.")
    cli = [sys.executable, "-m", "exp_heatmap.cli"]
    store = scratch / "chr2.zarr"
    panel = scratch / "CEU_YRI.panel.tsv"
    subset_vcf = scratch / "CEU_YRI.snps.vcf.gz"
    steps = [
        ("subset", [sys.executable, str(Path(__file__).resolve()), "_subset", str(inputs), str(scratch)], subset_vcf),
        ("prepare", [*cli, "prepare", str(subset_vcf), "-o", str(store), "--no-log"], store),
    ]
    for stat in STATS:
        directory = out / stat
        steps.append((stat, [*cli, "compute", str(store), str(panel), "-o", str(directory), "-t", stat,
                             "--no-log"], directory / "CEU_YRI.tsv"))
    for name, cmd, product in steps:
        receipt = out / (name + ".json")
        if receipt.exists():
            prior = json.loads(receipt.read_text())
            if prior["exit_code"] == 0 and prior["argv"] == cmd and product.exists():
                if prior.get("tsv_sha256") and prior["tsv_sha256"] != sha(product):
                    raise ValueError(f"Saved result changed since measurement: {product}")
                print(f"Using completed {name}", flush=True)
                continue
        if product.exists():
            raise FileExistsError(f"An unverified output already exists: {product}. Use a fresh destination.")
        print(f"Starting {name}", flush=True)
        result = measure(name, cmd, env, out)
        if result["exit_code"] == 0:
            result["output_bytes"] = footprint(product)
            if name in STATS:
                result.update(table_summary(product, name))
            elif name == "prepare":
                group = zarr.open_group(str(store), mode="r")
                af = np.asarray(group["variants/AF"][:], dtype=float)
                if af.ndim > 1:
                    af = np.nansum(af, axis=1)
                result.update(biallelic_snp_rows=int(af.size), legacy_alt_af_gt_005=int((af > .05).sum()),
                              genotypes_shape=list(group["calldata/GT"].shape), pair_panel_sha256=sha(panel))
        dump(receipt, result)
        print(f"{name}: exit {result['exit_code']}, {result['wall_s']:.1f} s, "
              f"peak {result['peak_rss_bytes'] / 2**30:.2f} GiB", flush=True)
        if name in ("subset", "prepare") and result["exit_code"]:
            raise RuntimeError(f"{name} failed: see {out / (name + '.log')}")
    if any(json.loads((out / (s + ".json")).read_text())["exit_code"] for s in STATS):
        raise SystemExit("One or more statistics failed. See their exit codes and captured stderr.")
    equivalents = audit_inputs(src, store, panel, out)
    write_projections(out, equivalents)


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "_subset":
        subset(Path(sys.argv[2]), Path(sys.argv[3]))
    else:
        parser = argparse.ArgumentParser(description=__doc__)
        parser.add_argument("--inputs", type=Path, required=True, help="directory with the original v5b chr2 VCF and 1KG panel")
        parser.add_argument("--scratch", type=Path, required=True, help="empty fast local directory for the tag source, subset VCF, manifest and Zarr")
        parser.add_argument("--out", type=Path, required=True, help="empty directory for legacy TSVs, logs and measurement receipts")
        parser.add_argument("--repo", type=Path, default=Path(__file__).resolve().parents[2], help="ExP git repository with v1.3.2 tag")
        run(parser.parse_args())
