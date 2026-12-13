import json
import os
import re
import sys
import matplotlib
import seaborn as sns
import pandas as pd
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import glob
from bisect import bisect_left
from itertools import combinations
from tqdm import tqdm

from exp_heatmap.logging import get_logger

logger = get_logger(__name__)

INVENTORY_FILENAME = "inventory.tsv"
DEFAULT_PAIR_SEPARATOR = "_"
UNDERSCORE_SAFE_PAIR_SEPARATOR = " | "
FALLBACK_PAIR_SEPARATOR = " :: "

NEW_RANK_SCORE_COLUMNS = {
    "ascending": "-log10_rank_score_ascending",
    "descending": "-log10_rank_score_descending",
}
LEGACY_RANK_SCORE_COLUMNS = {
    "ascending": "-log10_p_value_ascending",
    "descending": "-log10_p_value_descending",
}

# 1000 Genomes Project data
populations_1000genomes = ("ACB","ASW","ESN","GWD","LWK","MSL","YRI","BEB","GIH","ITU","PJL","STU","CDX","CHB","CHS","JPT","KHV","CEU","FIN","GBR","IBS","TSI","CLM","MXL","PEL","PUR")
superpopulations = {"AFR": ("ACB", "ASW", "ESN", "GWD", "LWK", "MSL", "YRI"),
                    "SAS": ("BEB", "GIH", "ITU", "PJL", "STU"),
                    "EAS": ("CDX", "CHB", "CHS", "JPT", "KHV"),
                    "EUR": ("CEU", "FIN", "GBR", "IBS", "TSI"),
                    "AMR": ("CLM", "MXL", "PEL", "PUR",)}


# Mapping from population to superpopulation
pop_to_superpop = {}
for superpop, pops in superpopulations.items():
    for pop in pops:
        pop_to_superpop[pop] = superpop

RANK_SCORE_MODE_ALIASES = {
    "ascending": "ascending",
    "descending": "descending",
    "2-tailed": "directional",
    "directional": "directional",
}

# Color-scale bounds applied to the recognized 1000 Genomes panel, so that heatmaps stay
# directly comparable across runs. The lower bound is -log10(0.05), the conventional 5%
# tail cutoff, below which cells collapse to the background color by design.
#
# The upper bound is a fixed ceiling. Empirical rank scores reach log10(n) for n ranked
# loci, so runs with more than about 68,000 loci per pair can produce values above it;
# those cells are clipped to the top color. warn_if_values_are_clipped reports when this
# happens. Pass cbar_vmax/zmax to widen the scale for a single figure.
CBAR_VMIN_1000G = 1.301
CBAR_VMAX_1000G = 4.833


def _is_inventory_file(path):
    return os.path.basename(str(path)) == INVENTORY_FILENAME


def _sidecar_path_for_tsv(tsv_path):
    stem, _ = os.path.splitext(str(tsv_path))
    return f"{stem}.json"


def _normalize_chromosome_name(chromosome):
    value = str(chromosome).strip()
    if value.lower().startswith("chr"):
        return value[3:]
    return value


def _choose_pair_separator(populations):
    pops = [str(pop) for pop in populations]
    if not any(DEFAULT_PAIR_SEPARATOR in pop for pop in pops):
        return DEFAULT_PAIR_SEPARATOR
    for candidate in (UNDERSCORE_SAFE_PAIR_SEPARATOR, FALLBACK_PAIR_SEPARATOR, " -> "):
        if not any(candidate in pop for pop in pops):
            return candidate
    return "\t"


def format_pair_label(pop1, pop2, separator=None):
    sep = _choose_pair_separator((pop1, pop2)) if separator is None else separator
    return f"{pop1}{sep}{pop2}"


def _validate_superpopulation_mapping(mapping, source_label="superpopulations"):
    """
    Validate and normalize a population-to-superpopulation mapping.

    Accepts either:
    - dict[str, str]: exact population ID -> group name (the vNext sidecar format), or
    - dict[str, Iterable[str]]: group name -> collection of population IDs.
    """
    if not isinstance(mapping, dict) or not mapping:
        raise ValueError(f"Invalid {source_label}: expected a non-empty mapping.")

    all_values_are_str = all(isinstance(v, str) for v in mapping.values())
    if all_values_are_str:
        normalized = {}
        for pop, group in mapping.items():
            if not isinstance(pop, str) or not pop.strip():
                raise ValueError(f"Invalid {source_label}: population IDs must be non-empty strings.")
            if not group.strip():
                raise ValueError(
                    f"Invalid {source_label}: superpopulation for '{pop}' must be a non-empty string."
                )
            normalized[pop] = group
        return normalized

    normalized = {}
    for group, members in mapping.items():
        if not isinstance(group, str) or not group.strip():
            raise ValueError(f"Invalid {source_label}: group names must be non-empty strings.")
        if isinstance(members, (str, bytes)) or not hasattr(members, "__iter__"):
            raise ValueError(
                f"Invalid {source_label}: values must all be group strings or iterables of population IDs."
            )
        for pop in members:
            if not isinstance(pop, str) or not pop.strip():
                raise ValueError(f"Invalid {source_label}: population IDs must be non-empty strings.")
            if pop in normalized and normalized[pop] != group:
                raise ValueError(
                    f"Conflicting superpopulation assignments for '{pop}' in {source_label}: "
                    f"'{normalized[pop]}' vs '{group}'."
                )
            normalized[pop] = group
    if not normalized:
        raise ValueError(f"Invalid {source_label}: mapping contains no population entries.")
    return normalized


def load_superpopulation_mapping(path):
    """
    Load an explicit population-to-superpopulation mapping from a JSON object or panel TSV.
    """
    path_str = str(path)
    if path_str.lower().endswith(".json"):
        try:
            with open(path_str, "r", encoding="utf-8") as handle:
                payload = json.load(handle)
        except (OSError, json.JSONDecodeError) as exc:
            raise ValueError(f"Failed to read superpopulation mapping '{path_str}': {exc}") from exc
        return _validate_superpopulation_mapping(payload, source_label=path_str)

    try:
        table = pd.read_csv(path_str, sep="\t")
    except Exception as exc:
        raise ValueError(f"Failed to read superpopulation table '{path_str}': {exc}") from exc

    pop_col = next((c for c in ("pop", "population", "population_id") if c in table.columns), None)
    group_col = next(
        (c for c in ("super_pop", "superpopulation", "group") if c in table.columns), None
    )
    if pop_col is None or group_col is None:
        raise ValueError(
            f"Superpopulation table '{path_str}' must contain 'pop' and 'super_pop' "
            f"(or 'population'/'superpopulation') columns; found {list(table.columns)}."
        )

    mapping = {}
    for _, row in table[[pop_col, group_col]].dropna().iterrows():
        pop = str(row[pop_col]).strip()
        group = str(row[group_col]).strip()
        if not pop or not group:
            continue
        if pop in mapping and mapping[pop] != group:
            raise ValueError(
                f"Conflicting superpopulation assignments for '{pop}' in '{path_str}': "
                f"'{mapping[pop]}' vs '{group}'."
            )
        mapping[pop] = group

    if not mapping:
        raise ValueError(f"Superpopulation table '{path_str}' contains no valid mappings.")
    return mapping


def _read_pair_sidecar(tsv_path):
    """Read and validate the optional <stem>.json sidecar paired with a TSV file."""
    sidecar_path = _sidecar_path_for_tsv(tsv_path)
    if not os.path.exists(sidecar_path):
        return None

    try:
        with open(sidecar_path, "r", encoding="utf-8") as handle:
            payload = json.load(handle)
    except (OSError, json.JSONDecodeError) as exc:
        raise ValueError(f"Failed to parse sidecar JSON '{sidecar_path}': {exc}") from exc

    if not isinstance(payload, dict):
        raise ValueError(f"Sidecar JSON '{sidecar_path}' must contain a JSON object.")

    pop_a = payload.get("population_a")
    pop_b = payload.get("population_b")
    if not isinstance(pop_a, str) or not pop_a.strip() or not isinstance(pop_b, str) or not pop_b.strip():
        raise ValueError(
            f"Sidecar JSON '{sidecar_path}' must provide non-empty string 'population_a' and 'population_b' fields."
        )
    if pop_a == pop_b:
        raise ValueError(
            f"Sidecar JSON '{sidecar_path}' has identical 'population_a' and 'population_b' ('{pop_a}')."
        )

    statistic = payload.get("statistic")
    if statistic is not None and (not isinstance(statistic, str) or not statistic.strip()):
        raise ValueError(f"Sidecar JSON '{sidecar_path}' has an invalid 'statistic' field.")

    superpop_raw = payload.get("superpopulations")
    superpop_map = None
    if superpop_raw is not None:
        if isinstance(superpop_raw, dict) and len(superpop_raw) == 0:
            superpop_map = None
        else:
            superpop_map = _validate_superpopulation_mapping(
                superpop_raw, source_label=f"sidecar '{sidecar_path}' superpopulations"
            )

    chrom_val = payload.get("chrom")
    if chrom_val is None:
        chrom_val = payload.get("chromosome")
    if chrom_val is not None:
        if not isinstance(chrom_val, (str, int)) or not str(chrom_val).strip():
            raise ValueError(f"Sidecar JSON '{sidecar_path}' has an invalid chromosome field.")
        chrom_val = str(chrom_val).strip()

    return {
        "path": sidecar_path,
        "population_a": pop_a,
        "population_b": pop_b,
        "statistic": statistic.strip() if isinstance(statistic, str) else None,
        "superpopulations": superpop_map,
        "chrom": chrom_val,
        "raw": payload,
    }


def _parse_legacy_pair_from_filename(segment_file):
    pop_pair = os.path.splitext(os.path.basename(segment_file))[0].split(".")[0]
    parts = pop_pair.split("_")
    if len(parts) != 2 or not parts[0] or not parts[1]:
        return None
    return (parts[0], parts[1])


def _discover_pair_record(segment_file):
    if _is_inventory_file(segment_file):
        logger.debug(f"Skipping directory inventory table: {segment_file}")
        return None

    sidecar = _read_pair_sidecar(segment_file)
    if sidecar is not None:
        return {
            "path": segment_file,
            "pair": (sidecar["population_a"], sidecar["population_b"]),
            "sidecar": sidecar,
        }

    legacy_pair = _parse_legacy_pair_from_filename(segment_file)
    if legacy_pair is not None:
        return {
            "path": segment_file,
            "pair": legacy_pair,
            "sidecar": None,
        }

    logger.debug(f"Skipping unrecognized TSV filename format without sidecar: {segment_file}")
    return None


def _extract_pop_pairs_from_files(segment_files):
    pop_pairs = []
    for segment_file in sorted(segment_files):
        record = _discover_pair_record(segment_file)
        if record is None:
            continue
        pop_pairs.append(record["pair"])
    return pop_pairs


def infer_populations_from_pairs(pop_pairs):
    seen = []
    for p1, p2 in pop_pairs:
        for pop in (p1, p2):
            if pop not in seen:
                seen.append(pop)
    return tuple(seen)


def resolve_population_configuration(populations, segment_files):
    """
    Resolve the population set and row order used for a plot.

    Pass an explicit iterable to declare the expected panel; the row-count check in
    plot_exp_heatmap then compares against the declared size, so a compute directory
    missing whole populations fails instead of silently rendering a smaller panel.
    Pass "1000Genomes" to recover the panel from the compute-output sidecars or filenames instead.
    """
    if populations != "1000Genomes":
        declared = tuple(populations)
        # A declared panel matching the canonical 1000 Genomes order gets the full
        # 1000G treatment; any other explicit order is respected as given.
        if declared == populations_1000genomes:
            return "1000Genomes"
        return declared

    pop_pairs = _extract_pop_pairs_from_files(segment_files)
    inferred = infer_populations_from_pairs(pop_pairs)
    if (
        len(inferred) == len(populations_1000genomes)
        and set(inferred) == set(populations_1000genomes)
    ):
        return "1000Genomes"

    return inferred


def _split_pair_label(label, known_populations=None, separator=None):
    """Resolve a single pair row label back into an exact (pop1, pop2) tuple."""
    if isinstance(label, tuple) and len(label) == 2:
        return (str(label[0]), str(label[1]))

    text = str(label)
    if separator is not None:
        parts = text.split(separator)
        if len(parts) == 2 and parts[0] and parts[1]:
            return (parts[0], parts[1])

    for safe_sep in (UNDERSCORE_SAFE_PAIR_SEPARATOR, FALLBACK_PAIR_SEPARATOR):
        if safe_sep in text:
            parts = text.split(safe_sep)
            if len(parts) == 2 and parts[0] and parts[1]:
                return (parts[0], parts[1])

    if known_populations:
        known_list = list(dict.fromkeys(str(p) for p in known_populations))
        matches = []
        for p1 in known_list:
            prefix = f"{p1}_"
            if text.startswith(prefix):
                rem = text[len(prefix):]
                if rem in known_list and rem != p1:
                    matches.append((p1, rem))
        if len(matches) == 1:
            return matches[0]
        if len(matches) > 1:
            raise ValueError(
                f"Ambiguous pair row label '{text}' matches multiple population pairs: {matches}. "
                f"Use explicit pair metadata or sidecar JSON files."
            )

    parts = text.split("_")
    if len(parts) == 2 and parts[0] and parts[1]:
        return (parts[0], parts[1])

    raise ValueError(
        f"Cannot unambiguously resolve population pair from row label '{text}'. "
        f"Population IDs containing '_' require explicit pair metadata (via create_plot_input "
        f"with <stem>.json sidecars or DataFrame.attrs['label_to_pair'])."
    )


def resolve_row_pairs(input_df, known_populations=None):
    """
    Return the ordered (pop1, pop2) tuple for every row of a heatmap DataFrame.

    Prefers explicit pair metadata stored in ``input_df.attrs['label_to_pair']`` so
    population IDs containing underscores or overlapping prefixes are never split by
    delimiter heuristics.
    """
    if isinstance(input_df.index, pd.MultiIndex) and input_df.index.nlevels == 2:
        return [(str(a), str(b)) for a, b in input_df.index]

    label_to_pair = input_df.attrs.get("label_to_pair")
    if isinstance(label_to_pair, dict) and all(label in label_to_pair for label in input_df.index):
        return [tuple(label_to_pair[label]) for label in input_df.index]

    if known_populations is None:
        attrs_pops = input_df.attrs.get("populations")
        if attrs_pops is not None:
            known_populations = tuple(attrs_pops)
    separator = input_df.attrs.get("pair_separator")
    return [
        _split_pair_label(label, known_populations=known_populations, separator=separator)
        for label in input_df.index
    ]


def verify_declared_panel_is_complete(declared_populations, loaded_pairs):
    """
    Fail with a specific message when a declared panel is not fully present on disk.

    Without a declared panel an incomplete compute directory still forms a self-consistent
    smaller panel and renders without complaint, so this check only runs when the caller
    stated which populations to expect.
    """
    expected = {tuple(sorted(pair)) for pair in combinations(declared_populations, 2)}
    found = {
        tuple(sorted(_split_pair_label(pair, known_populations=declared_populations)))
        for pair in loaded_pairs
    }
    missing = sorted(expected - found)
    if not missing:
        return

    absent = sorted(
        pop for pop in declared_populations if not any(pop in pair for pair in found)
    )
    preview_sep = _choose_pair_separator(declared_populations)
    preview = ", ".join(format_pair_label(p1, p2, separator=preview_sep) for p1, p2 in missing[:5])
    if len(missing) > 5:
        preview += f", ... ({len(missing) - 5} more)"

    detail = f"{len(missing)} of {len(expected)} population pairs are missing"
    if absent:
        detail += f", with no output at all for {', '.join(absent)}"

    raise ValueError(
        f"The declared population panel is incomplete in this compute directory: {detail}. "
        f"Missing pairs: {preview}. Re-run compute for the full panel, or omit the declared "
        f"panel to plot only the populations that are present."
    )


def warn_if_values_are_clipped(input_df, vmax):
    """
    Log a warning when data exceeds an explicit color-scale maximum.

    Clipped cells all render at the top color, so differences between them are not
    visible in the figure. Only the upper bound is reported: values below the lower bound
    are clipped deliberately, since the 1000 Genomes lower bound is the 5% tail cutoff.
    """
    if vmax is None:
        return

    values = input_df.to_numpy(dtype=float)
    if not np.isfinite(values).any():
        return

    data_max = float(np.nanmax(values))
    if data_max <= vmax:
        return

    clipped = int(np.count_nonzero(values > vmax))
    logger.warning(
        f"{clipped} of {values.size} rendered cells exceed the color-scale maximum "
        f"({vmax}); the data reaches {data_max:.3f}. Clipped cells all render at the top "
        f"color and cannot be told apart. Widen the scale to show them."
    )


def normalize_rank_score_mode(rank_scores):
    try:
        return RANK_SCORE_MODE_ALIASES[rank_scores]
    except KeyError as exc:
        valid_modes = "', '".join(RANK_SCORE_MODE_ALIASES)
        raise ValueError(
            f"Unknown value for 'rank_scores'. Expected one of '{valid_modes}', got '{rank_scores}'"
        ) from exc


def auto_max_columns(figsize, dpi):
    """
    Estimate a sensible static heatmap column budget from the export width.
    """
    return max(1000, int(figsize[0] * dpi))


def downsample_heatmap_columns(input_df, max_columns, aggregation="max"):
    """
    Downsample wide genomic windows into a fixed number of representative columns.

    Consecutive columns are grouped by index into approximately equal-sized
    groups; these are not equal-width base-pair bins, so a region containing
    no loci consumes no horizontal space. The representative x-position for
    each group is the genomic coordinate of its central column, which is an
    observed locus position rather than an interpolated midpoint. Aggregation
    defaults to 'max' to preserve sharp local signals.
    """
    if max_columns is None or max_columns <= 0 or input_df.shape[1] <= max_columns:
        return input_df, False

    aggregation = aggregation.lower()
    reducers = {
        "max": lambda frame: frame.max(axis=1, skipna=True),
        "mean": lambda frame: frame.mean(axis=1, skipna=True),
        "median": lambda frame: frame.median(axis=1, skipna=True),
    }
    if aggregation not in reducers:
        raise ValueError(
            f"Unknown aggregation '{aggregation}'. Expected one of: {', '.join(reducers)}"
        )

    reducer = reducers[aggregation]
    bins = np.array_split(np.arange(input_df.shape[1]), max_columns)
    downsampled_rows = []
    representative_positions = []

    for column_indices in bins:
        if len(column_indices) == 0:
            continue
        bin_frame = input_df.iloc[:, column_indices]
        bin_positions = input_df.columns[column_indices]
        representative_positions.append(int(bin_positions[len(bin_positions) // 2]))
        downsampled_rows.append(reducer(bin_frame))

    downsampled_df = pd.DataFrame(downsampled_rows, index=representative_positions).T
    downsampled_df.columns = representative_positions
    downsampled_df.attrs.update(input_df.attrs)
    downsampled_df.attrs.pop("repeated_position_alleles", None)
    return downsampled_df, True


def _resolve_rank_score_columns(columns, rank_mode, segment_file):
    """
    Resolve ascending/descending rank-score columns for a pair TSV.

    Supports both vNext ('-log10_rank_score_*') and legacy ('-log10_p_value_*') schemas.
    Raw compute files lacking rank-score columns fail with a message directing the user
    to run 'normalize' first.
    """
    col_set = set(columns)
    has_new = any(c in col_set for c in NEW_RANK_SCORE_COLUMNS.values())
    has_legacy = any(c in col_set for c in LEGACY_RANK_SCORE_COLUMNS.values())

    if has_new:
        schema = NEW_RANK_SCORE_COLUMNS
    elif has_legacy:
        schema = LEGACY_RANK_SCORE_COLUMNS
    else:
        raise ValueError(
            f"Input file '{segment_file}' does not contain rank-score columns "
            f"('-log10_rank_score_ascending'/'-log10_rank_score_descending' or legacy "
            f"'-log10_p_value_ascending'/'-log10_p_value_descending'). Raw compute outputs "
            f"must be normalized first: run 'exp_heatmap normalize' before plotting."
        )

    if rank_mode == "ascending":
        needed = (schema["ascending"], schema["ascending"])
    elif rank_mode == "descending":
        needed = (schema["descending"], schema["descending"])
    else:
        needed = (schema["descending"], schema["ascending"])

    missing = [col for col in dict.fromkeys(needed) if col not in col_set]
    if missing:
        raise ValueError(
            f"Input file '{segment_file}' is missing required rank-score column(s) "
            f"{', '.join(missing)} for rank_scores='{rank_mode}'. Run 'exp_heatmap normalize' "
            f"to produce normalized rank-score outputs."
        )
    return needed


def _legacy_name_matches_chrom(name_value, norm_requested):
    text = str(name_value).strip()
    if _normalize_chromosome_name(text) == norm_requested:
        return True
    match = re.match(r"^(?:chr)?([^_\-\s\.]+)", text, flags=re.IGNORECASE)
    return bool(match and match.group(1) == norm_requested)


def _check_rank_background(sidecar, chromosome, reference):
    """Compare declared scientific identities across plotted pairs. Finite counts are pair-specific."""
    record = sidecar["raw"]
    if record.get("output_stage") not in (None, "normalized"):
        return
    background = record.get("ranking_background")
    fields = {"scientific_config_hash": record.get("scientific_config_hash")}
    if isinstance(background, dict):
        grids = background.get("grid_checksums") or {}
        chroms = background.get("chromosomes")
        if not isinstance(grids, dict) or (chroms is not None and not isinstance(chroms, (list, tuple))):
            raise ValueError(f"Invalid ranking background metadata in '{sidecar['path']}'.")
        if chroms is not None or grids:
            names = chroms if chroms is not None else grids
            declared_chromosomes = frozenset(_normalize_chromosome_name(c) for c in names)
            if grids and declared_chromosomes != {_normalize_chromosome_name(c) for c in grids}:
                raise ValueError(f"Inconsistent ranking background chromosomes and grid checksums in '{sidecar['path']}'.")
            fields["ranking background chromosomes"] = declared_chromosomes
        for chrom, checksum in grids.items():
            fields[f"ranking grid for {_normalize_chromosome_name(chrom)}"] = checksum
    if chromosome is not None and record.get("grid_checksum") is not None:
        key = f"ranking grid for {chromosome}"
        if fields.get(key) is not None and fields[key] != record["grid_checksum"]:
            raise ValueError(f"Displayed grid disagrees with {key} in '{sidecar['path']}'.")
        fields[key] = record["grid_checksum"]
    for field, value in fields.items():
        if value is not None and reference.setdefault(field, value) != value:
            raise ValueError(f"Conflicting {field} across normalized pair files at '{sidecar['path']}'.")


PLOT_READ_CHUNK = 65_536


def _read_pair_region(path, sidecar, rank_mode, start, end, chrom):
    """Scan only coordinates and score columns, retaining rows in the displayed interval."""
    header = pd.read_csv(path, sep="\t", nrows=0).columns
    if "variant_pos" not in header:
        raise ValueError(f"Input file '{path}' is missing required 'variant_pos' column.")
    if ("REF" in header) != ("ALT" in header):
        raise ValueError(f"Input file '{path}' must supply REF and ALT together.")
    # Swapping population IDs preserves Hudson FST. Positive outliers use the same upper tail.
    if (rank_mode == "directional" and sidecar is not None
            and sidecar["statistic"] == "hudson_fst" and sidecar["raw"].get("output_stage") == "normalized"):
        rank_mode = "descending"
    scores = _resolve_rank_score_columns(header, rank_mode, path)
    marker_cols = ["variant_pos", *[c for c in ("REF", "ALT", "window_end") if c in header]]
    value_cols = list(dict.fromkeys([*marker_cols, *scores]))
    declared = sidecar["chrom"] if sidecar is not None else None
    label_col = "CHROM" if "CHROM" in header else ("name" if "name" in header and declared is None else None)
    requested = _normalize_chromosome_name(chrom) if chrom is not None else None
    cols = value_cols + ([label_col] if label_col else [])
    seen = {}
    selected_labels = {}
    min_pos = max_pos = None
    slices = []

    for block in pd.read_csv(path, sep="\t", usecols=cols, chunksize=PLOT_READ_CHUNK, float_precision="round_trip",
                             dtype={label_col: str} if label_col else None):
        if label_col:
            labels = block[label_col]
            raw_labels = [str(x) for x in labels.dropna().unique()]
            if label_col == "CHROM" and (labels.hasnans or any(not x.strip() for x in raw_labels)):
                raise ValueError(f"Missing or blank CHROM in '{path}'.")
            allowed = []
            for raw in raw_labels:
                label = raw.strip()
                if not label:
                    continue
                norm = _normalize_chromosome_name(label)
                seen[norm] = label
                matches = (label_col == "name" and requested is not None
                           and _legacy_name_matches_chrom(label, requested))
                if requested is None or norm == requested or matches:
                    selected_labels[requested or norm] = label
                    allowed.append(raw)
            if requested is None and len(seen) > 1:
                raise ValueError(f"Input file '{path}' contains multiple chromosomes. Pass --chrom to select one.")
            if requested is not None:
                block = block.loc[labels.isin(allowed)]
        elif declared is not None:
            norm = _normalize_chromosome_name(declared)
            if requested is not None and requested != norm:
                continue
            selected_labels[norm] = declared

        if block.empty:
            continue
        pos = block["variant_pos"]
        low, high = int(pos.min()), int(pos.max())
        min_pos = low if min_pos is None else min(min_pos, low)
        max_pos = high if max_pos is None else max(max_pos, high)
        mask = pos.between(start, end)
        if mask.any():
            slices.append(block.loc[mask, value_cols])

    if label_col == "CHROM" and declared is not None and len(seen) == 1:
        if _normalize_chromosome_name(declared) not in seen:
            raise ValueError(f"Chromosome mismatch between '{path}' and sidecar '{sidecar['path']}'.")
    selected = pd.concat(slices, ignore_index=True) if slices else pd.DataFrame(columns=value_cols)
    norm, display = next(iter(selected_labels.items()), (None, None))
    actual_range = None if min_pos is None else (min_pos, max_pos)
    return selected, scores, norm, display, actual_range



def create_plot_input(
    input_dir,
    start,
    end,
    populations="1000Genomes",
    rank_scores="directional",
    chrom=None,
):
    """
    Generate a pandas DataFrame for plotting from a directory of pairwise population .tsv files.

    Supports both legacy TSVs (``POP1_POP2.tsv`` with ``-log10_p_value_*`` columns) and vNext
    normalized TSVs paired with ``<stem>.json`` sidecars (explicit ``population_a``,
    ``population_b``, ``statistic``, optional ``superpopulations``, ``CHROM``, and
    ``-log10_rank_score_*`` columns), while ignoring ``inventory.tsv``.

    Parameters:
        input_dir (str): Directory containing pairwise .tsv files (and optional <stem>.json sidecars).
        start (int): Start genomic position (X-axis lower bound).
        end (int): End genomic position (X-axis upper bound).
        populations (iterable or "1000Genomes"): List of population names to include and order in the heatmap. If not using 1000 Genomes, provide a custom iterable.
        rank_scores (str): Determines which rank-score mode to use:
            - "ascending": Use ascending rank scores (lowest test values ranked first).
            - "descending": Use descending rank scores (highest test values ranked first).
            - "directional" / legacy "2-tailed": Use descending for pop1_pop2 and ascending for pop2_pop1.
              With normalized Hudson FST, swapping populations preserves the statistic and both rows use descending.
        chrom (str, optional): Target chromosome when an input directory or file spans multiple chromosomes.

    Returns:
        pd.DataFrame: Formatted data for heatmap plotting, with explicit pair metadata in ``attrs``.
    """
    rank_mode = normalize_rank_score_mode(rank_scores)
    all_tsv_files = sorted(glob.glob(os.path.join(input_dir, "*.tsv")))

    panel_was_declared = populations != "1000Genomes"
    declared_set = set(populations) if panel_was_declared else None
    discovered_records = []
    for path in all_tsv_files:
        if _is_inventory_file(path):
            continue
        record = _discover_pair_record(path)
        if record is None:
            header = pd.read_csv(path, sep="\t", nrows=0).columns
            if "variant_pos" not in header:
                continue
            stem = os.path.basename(path).split(".", 1)[0]
            if declared_set is not None and not any(
                stem.startswith(pop + "_") and stem[len(pop) + 1:] in declared_set for pop in declared_set
            ):
                continue
            pair = _split_pair_label(stem, known_populations=declared_set)
            record = {"path": path, "pair": pair, "sidecar": None}
        discovered_records.append(record)

    if not discovered_records:
        raise ValueError(f"No compatible TSV files were found in '{input_dir}'.")

    loaded_entries = []
    seen_chroms = {}
    seen_statistics = set()
    rank_reference = {}
    merged_superpopulations = {}
    _first_file_range = None

    for index, record in enumerate(tqdm(discovered_records, desc="Loading population pair files"), start=1):
        p1, p2 = record["pair"]
        segment_file = record["path"]
        sidecar = record["sidecar"]

        if declared_set is not None and not (p1 in declared_set and p2 in declared_set):
            logger.debug(
                f"[{index}/{len(discovered_records)}] Skipping ({p1}, {p2}) from {segment_file}. "
                f"Not in declared population list."
            )
            continue

        sliced, (score_col1, score_col2), norm_chrom, display_chrom, file_range = _read_pair_region(
            segment_file, sidecar, rank_mode, start, end, chrom
        )
        if chrom is not None and file_range is None:
            continue
        # A component export can contain several intervals for the same pair.
        # Keep duplicate-pair checks for all files contributing to this plot.
        if sliced.empty and sidecar is not None and "exported_region" in sidecar["raw"]:
            continue

        if norm_chrom is not None:
            seen_chroms.setdefault(norm_chrom, display_chrom)
            if chrom is None and len(seen_chroms) > 1:
                chrom_labels = ", ".join(seen_chroms.values())
                raise ValueError(
                    f"Input directory '{input_dir}' mixes multiple chromosomes ({chrom_labels}). "
                    f"A plot covers one chromosome; pass '--chrom' / chrom=... or provide a "
                    f"single-chromosome directory."
                )

        if sidecar is not None:
            _check_rank_background(sidecar, norm_chrom, rank_reference)
            if sidecar["statistic"] is not None:
                seen_statistics.add(sidecar["statistic"])
                if len(seen_statistics) > 1:
                    raise ValueError(
                        f"Input directory '{input_dir}' mixes multiple statistics "
                        f"({', '.join(sorted(seen_statistics))}). Plot one statistic at a time."
                    )
            if sidecar["superpopulations"] is not None:
                for pop_id, group_name in sidecar["superpopulations"].items():
                    if pop_id in merged_superpopulations and merged_superpopulations[pop_id] != group_name:
                        raise ValueError(
                            f"Conflicting superpopulation mapping for '{pop_id}' across sidecars: "
                            f"'{merged_superpopulations[pop_id]}' vs '{group_name}'."
                        )
                    merged_superpopulations[pop_id] = group_name

        if _first_file_range is None:
            _first_file_range = file_range
        loaded_entries.append(
            {
                "pair": (p1, p2),
                "path": segment_file,
                "df": sliced,
                "score_col1": score_col1,
                "score_col2": score_col2,
                "chrom": display_chrom,
            }
        )

    if not loaded_entries:
        if chrom is not None:
            raise ValueError(f"No data found for chromosome '{chrom}' in '{input_dir}'.")
        raise ValueError(f"No compatible TSV files were found in '{input_dir}'.")

    loaded_pairs = [entry["pair"] for entry in loaded_entries]

    # Guard against duplicate unordered pairs on the same chromosome.
    seen_unordered = {}
    for entry in loaded_entries:
        key = tuple(sorted(entry["pair"]))
        if key in seen_unordered:
            raise ValueError(
                f"Duplicate input files found for population pair {entry['pair']}: "
                f"'{seen_unordered[key]}' and '{entry['path']}'."
            )
        seen_unordered[key] = entry["path"]

    if panel_was_declared:
        resolved_populations = resolve_population_configuration(populations, [])
    else:
        inferred = infer_populations_from_pairs(loaded_pairs)
        if (
            len(inferred) == len(populations_1000genomes)
            and set(inferred) == set(populations_1000genomes)
        ):
            resolved_populations = "1000Genomes"
        else:
            resolved_populations = inferred

    population_sorter = (
        populations_1000genomes if resolved_populations == "1000Genomes" else resolved_populations
    )

    if panel_was_declared:
        verify_declared_panel_is_complete(population_sorter, loaded_pairs)

    # Validate variant position alignment across all loaded pair tables.
    variant_positions = loaded_entries[0]["df"]["variant_pos"].values
    identity_columns = ("REF", "ALT", "window_end")
    identities = {}
    for entry in loaded_entries:
        segment = entry["df"]
        if not np.array_equal(segment["variant_pos"].to_numpy(), variant_positions):
            raise ValueError(f"Population pair tables have different ordered variant positions: {entry['path']}")
        for column in identity_columns:
            if column not in segment:
                continue
            values = segment[column].to_numpy()
            if column in identities and not np.array_equal(identities[column], values):
                raise ValueError(f"Population pair tables have different ordered {column} values: {entry['path']}")
            identities[column] = values

    if len(variant_positions) == 0:
        if _first_file_range is None:
            raise ValueError(f"No data found in the requested genomic region ({start:,} - {end:,}).")
        raise ValueError(
            f"No data found in the requested genomic region ({start:,} - {end:,}). "
            f"The data in '{input_dir}' contains positions from {_first_file_range[0]:,} to {_first_file_range[1]:,}. "
            f"Please specify a region that overlaps with this range using --start/--end."
        )

    pair_separator = _choose_pair_separator(population_sorter)
    pop_order = {pop: idx for idx, pop in enumerate(population_sorter)}

    ordered_rows = []
    for entry in loaded_entries:
        p1, p2 = entry["pair"]
        df = entry["df"]
        ordered_rows.append(((p1, p2), df[entry["score_col1"]].to_numpy()))
        ordered_rows.append(((p2, p1), df[entry["score_col2"]].to_numpy()))

    ordered_rows.sort(key=lambda item: (pop_order[item[0][0]], pop_order[item[0][1]]))

    row_labels = [format_pair_label(p1, p2, separator=pair_separator) for (p1, p2), _ in ordered_rows]
    label_to_pair = {
        label: pair for label, (pair, _) in zip(row_labels, ordered_rows)
    }
    matrix = np.vstack([values for _, values in ordered_rows])
    numeric_positions = pd.to_numeric(pd.Index(variant_positions))
    concat_df = pd.DataFrame(matrix, index=row_labels, columns=numeric_positions)
    concat_df.index.name = "pop_pairs"
    repeated = np.flatnonzero(numeric_positions.duplicated(keep=False))
    if repeated.size and {"REF", "ALT"} <= identities.keys():
        marker_labels = {}
        for j in repeated:
            pos = int(numeric_positions[j])
            marker_labels.setdefault(pos, []).append(f"{identities['REF'][j]}>{identities['ALT'][j]}")
        concat_df.attrs["repeated_position_alleles"] = marker_labels

    # Get actual data range after filtering
    actual_start = int(concat_df.columns[0])
    actual_end = int(concat_df.columns[-1])
    num_variants = len(concat_df.columns)

    logger.debug(f"{'─' * 60}")
    logger.debug("Region Selection Summary")
    logger.debug(f"{'─' * 60}")
    logger.debug(f"  Requested region:    {start:,} - {end:,}")
    if _first_file_range is not None:
        logger.debug(f"  Available data:      {_first_file_range[0]:,} - {_first_file_range[1]:,}")
    logger.debug(f"  Selected region:     {actual_start:,} - {actual_end:,}")
    logger.debug(f"  Variants in region:  {num_variants:,}")

    adjustments = []
    if _first_file_range is not None:
        if start < _first_file_range[0]:
            adjustments.append(
                f"start adjusted from {start:,} to {actual_start:,} (requested start precedes available data)"
            )
        elif actual_start != start:
            adjustments.append(f"start snapped to nearest variant at {actual_start:,}")

        if end > _first_file_range[1]:
            adjustments.append(
                f"end adjusted from {end:,} to {actual_end:,} (requested end exceeds available data)"
            )
        elif actual_end != end:
            adjustments.append(f"end snapped to nearest variant at {actual_end:,}")

    if adjustments:
        logger.debug("  Note: Region boundaries adjusted to match available variant positions:")
        for adj in adjustments:
            logger.debug(f"    • {adj}")
    logger.debug(f"{'─' * 60}")

    concat_df.attrs["populations"] = tuple(population_sorter)
    concat_df.attrs["population_mode"] = resolved_populations
    concat_df.attrs["pair_separator"] = pair_separator
    concat_df.attrs["label_to_pair"] = label_to_pair
    if len(seen_statistics) == 1:
        concat_df.attrs["statistic"] = next(iter(seen_statistics))
    if len(seen_chroms) == 1:
        concat_df.attrs["chrom"] = next(iter(seen_chroms.values()))
    if merged_superpopulations:
        concat_df.attrs["superpopulations"] = merged_superpopulations

    return concat_df


def summarize_by_superpopulation(
    input_df,
    populations="1000Genomes",
    agg_func="mean",
    superpopulations=None,
):
    """
    Collapse population pair rows to superpopulation-level summaries.

    Uses an explicit ``superpopulations`` mapping (``pop -> group`` or ``group -> pops``) when
    supplied, falls back to sidecar-provided ``input_df.attrs['superpopulations']``, and retains
    the canonical 1000 Genomes mapping for 1000 Genomes panels. Custom panels without a complete
    mapping raise a clear ``ValueError``.

    Parameters
    ----------
    input_df : pandas.DataFrame
        Input DataFrame with population pairs as rows.
    populations : str or iterable, optional
        Population set. Default "1000Genomes" uses the standard 26 populations when no explicit
        mapping is supplied.
    agg_func : str or callable, optional
        Aggregation function: 'mean' (default), 'median', 'max', 'min', or callable.
    superpopulations : dict, optional
        Explicit mapping from exact population ID to group name (or group name to population IDs).

    Returns
    -------
    pandas.DataFrame
        DataFrame with superpopulation pairs as rows, aggregated values as data.
    """
    known_pops = None
    explicit_map = None
    if superpopulations is not None:
        explicit_map = _validate_superpopulation_mapping(
            superpopulations, source_label="superpopulations argument"
        )
        known_pops = tuple(explicit_map.keys())
    elif input_df.attrs.get("superpopulations"):
        explicit_map = _validate_superpopulation_mapping(
            input_df.attrs["superpopulations"], source_label="sidecar superpopulations"
        )
        known_pops = tuple(explicit_map.keys())
    elif populations != "1000Genomes":
        known_pops = tuple(populations)

    row_pairs = resolve_row_pairs(input_df, known_populations=known_pops)
    present_pops = list(dict.fromkeys(pop for pair in row_pairs for pop in pair))

    if explicit_map is not None:
        mapping = explicit_map
        missing_pops = [pop for pop in present_pops if pop not in mapping]
        if missing_pops:
            raise ValueError(
                f"Incomplete superpopulation mapping: missing group assignment(s) for "
                f"{', '.join(missing_pops)}. Provide a complete mapping covering every population "
                f"in the panel."
            )
    else:
        if populations != "1000Genomes":
            raise ValueError(
                "Custom panel summaries require an explicit, complete superpopulation mapping. "
                "Provide 'superpopulations' in pair sidecar JSON files, pass superpopulations=... "
                "to summarize_by_superpopulation(), or pass --superpopulations on the CLI."
            )
        unknown_pops = [pop for pop in present_pops if pop not in pop_to_superpop]
        if unknown_pops:
            raise ValueError(
                f"Cannot summarize non-1000 Genomes population(s) ({', '.join(unknown_pops)}) "
                f"without an explicit superpopulation mapping. Provide 'superpopulations' in pair "
                f"sidecar JSON files, pass superpopulations=..., or pass --superpopulations."
            )
        mapping = pop_to_superpop

    df = input_df.copy()
    df["superpop1"] = [mapping[p1] for p1, _ in row_pairs]
    df["superpop2"] = [mapping[p2] for _, p2 in row_pairs]

    grouped = df.groupby(["superpop1", "superpop2"]).agg(agg_func)
    if pd.api.types.is_numeric_dtype(input_df.columns):
        grouped.columns = pd.to_numeric(grouped.columns)
    group_names = list(dict.fromkeys(sp for pair in grouped.index for sp in pair))
    group_sep = _choose_pair_separator(group_names)

    group_pairs = [(sp1, sp2) for sp1, sp2 in grouped.index]
    group_labels = [format_pair_label(sp1, sp2, separator=group_sep) for sp1, sp2 in group_pairs]
    grouped.index = group_labels
    grouped.index.name = "superpop_pairs"
    grouped.attrs["pair_separator"] = group_sep
    grouped.attrs["label_to_pair"] = dict(zip(group_labels, group_pairs))
    for key in ("statistic", "chrom", "repeated_position_alleles"):
        if key in input_df.attrs:
            grouped.attrs[key] = input_df.attrs[key]

    return grouped


def extract_top_regions(input_df, n_top=100, window_size=10000, min_gap=5000):
    """
    Extract the top-scoring genomic regions from the heatmap data.

    This function identifies genomic windows with the highest aggregate scores
    across all population pairs, useful for automated discovery of selection signals.

    Parameters
    ----------
    input_df : pandas.DataFrame
        Input DataFrame with population pairs as rows and genomic positions as columns.
    n_top : int, optional
        Number of top regions to return (default: 100).
    window_size : int, optional
        Size of genomic windows in base pairs (default: 10000).
    min_gap : int, optional
        Minimum edge-to-edge gap in base pairs between reported regions to avoid
        overlapping or immediately adjacent hits (default: 5000).

    Returns
    -------
    pandas.DataFrame
        DataFrame with columns: 'start', 'end', 'center', 'mean_score', 'max_score',
        'top_population_pair', 'n_positions', sorted by mean_score descending.
        'start' and 'end' are the ±window_size/2 boundaries around 'center', so
        they are well-defined even when only one column position falls inside the
        window (e.g. pre-summarised 25 kb Roadmap windows). The legacy column name
        'n_variants' is retained as a duplicate of 'n_positions' for backwards
        compatibility.
    """
    positions = np.asarray(input_df.columns)
    position_scores = input_df.mean(axis=0)
    sorted_positions = position_scores.dropna().sort_values(ascending=False)

    results = []
    used_windows = []

    for pos in sorted_positions.index:
        # Define window around this position
        window_start = pos - window_size // 2
        window_end = pos + window_size // 2

        # Skip if this region overlaps or sits too close to an already-selected region
        if any(
            not (window_end + min_gap < used_start or window_start > used_end + min_gap)
            for used_start, used_end in used_windows
        ):
            continue

        # Calculate statistics for this window (NaN-safe)
        in_window = (positions >= window_start) & (positions <= window_end)
        window_data = input_df.iloc[:, in_window]
        window_values = window_data.to_numpy(dtype=float)
        if np.isnan(window_values).all():
            continue
        mean_score = np.nanmean(window_values)
        max_score = np.nanmax(window_values)

        # Find top population pair in this window
        pair_means = window_data.mean(axis=1)
        top_pair = pair_means.idxmax()

        n_positions = window_data.shape[1]
        results.append({
            'start': window_start,
            'end': window_end,
            'center': pos,
            'mean_score': mean_score,
            'max_score': max_score,
            'top_population_pair': top_pair,
            'n_positions': n_positions,
            'n_variants': n_positions,  # legacy alias
        })

        used_windows.append((window_start, window_end))

        if len(results) >= n_top:
            break

    return pd.DataFrame(results)


def plot_exp_heatmap(
    input_df,
    start,
    end,
    title=None,
    output="ExP_heatmap",
    output_suffix="png",
    cmap="Blues",
    populations="1000Genomes",
    vertical_line=True,
    cbar_vmin=None,
    cbar_vmax=None,
    xlabel=None,
    cbar_ticks=None,
    display_limit=None,
    display_values="higher",
    row_order=None,
    max_columns=None,
    column_aggregation="max",
    dpi=400,
):
    """
    Generate an ExP heatmap from a pandas DataFrame of pairwise statistics.

    Parameters
    ----------
    input_df : pandas.DataFrame
        Input data containing pairwise statistics or rank scores to visualize.
    start : int
        Start genomic position for the x-axis (region to display).
    end : int
        End genomic position for the x-axis (region to display).
    title : str, optional
        Title of the heatmap.
    output : str, optional
        Output filename (default: ExP_heatmap).
    output_suffix : str, optional
        File extension for the output (default: "png").
    cmap : str, optional
        Colormap for the heatmap (default Blues).
    populations : str or iterable, optional
        Population set to use. By default, expects "1000Genomes" (26 populations).
        For custom populations, provide an iterable of names. The input_df
        should contain all pairwise combinations in both directions.
    vertical_line : bool or list, optional
        If True, draws a vertical line at the center of the x-axis.
        If a list of (position, label) tuples is provided, draws multiple vertical lines with labels.
    cbar_vmin, cbar_vmax : float, optional
        Minimum and maximum values for the colorbar.
    xlabel : str, optional
        Custom x-axis label.
    cbar_ticks : list, optional
        Custom ticks for the colorbar.
    display_limit : float, optional
        If set, values above or below this threshold are set to zero, depending on `display_values`.
        Useful for highlighting only the most extreme results (e.g., top 1000 SNPs).
    display_values : {'higher', 'lower'}, optional
        Determines which values to retain when applying `display_limit`.
        Use "higher" for rank scores or distances (default), "lower" for metrics where smaller values are more extreme.
    row_order : list, optional
        Custom row order as a list of population pair names (e.g., ['ACB_ASW', 'ACB_BEB', ...]).
        If provided, rows will be reordered accordingly.
    max_columns : int or None, optional
        Maximum number of x-axis columns to render in the static figure. If None,
        an automatic budget is derived from the export width and DPI.
    column_aggregation : {'max', 'mean', 'median'}, optional
        Aggregation used when downsampling wide regions for static rendering.
    dpi : int, optional
        Output DPI for the saved figure.

    Returns
    -------
    matplotlib.axes.Axes
        The Matplotlib axis object. Also saves the heatmap to file.
    """

    # Helper functions to handle cases where start/end positions are not in the data
    def take_closest_start(sorted_list, target):
        """
        Given a sorted list, return the value equal to target if present,
        otherwise return the smallest value in the list that is >= target.
        If target is greater than all elements, raise ValueError.
        """
        if not sorted_list:
            raise ValueError("Input list is empty")
        pos = bisect_left(sorted_list, target)
        if pos < len(sorted_list) and sorted_list[pos] == target:
            return target
        if pos == len(sorted_list):
            raise ValueError("Your 'start' position index was higher than the range of the input data")
        return sorted_list[pos]

    def take_closest_end(sorted_list, target):
        """
        Given a sorted list, return the value equal to target if present,
        otherwise return the largest value in the list that is <= target.
        If target is less than all elements, raise ValueError.
        """
        if not sorted_list:
            raise ValueError("Input list is empty")
        pos = bisect_left(sorted_list, target)
        if pos < len(sorted_list) and sorted_list[pos] == target:
            return target
        if pos == 0:
            raise ValueError("Your 'end' position index was lower than the range of the input data")
        return sorted_list[pos - 1]
    
    input_df = input_df.copy()
    
    # Crop the input_df according to user defined range
    try: # Given values are in the data (column index)
        input_df = input_df.loc[:, start:end]
    # KeyError when a bound is absent; TypeError when the column index is not numeric, which
    # happens for externally built frames. Either way, fall back to the nearest positions.
    except (KeyError, TypeError):
        sorted_columns = sorted(list(input_df.columns))
        new_start = take_closest_start(sorted_columns, start)
        new_end = take_closest_end(sorted_columns, end)
        input_df = input_df.loc[:, new_start:new_end]
        
        logger.warning(f"Given 'start' and 'end' datapoints are not found in the input data. New closest datapoints were selected: start={new_start}, end={new_end}")
        
    # Check the input data for number of populations and input_df shape
    if populations == "1000Genomes":
        logger.debug("Input data: 1000 Genomes Project, phase 3 (26 populations expected)")
        logger.debug(f"Expecting 650 population pairwise comparisons: {input_df.shape[0]} found")
        if input_df.shape[0] != 650:
            raise ValueError(f"With selected populations='1000Genomes' option, the input_df was expected to have 650 rows, actual shape was: {input_df.shape[0]} rows, {input_df.shape[1]} columns")

    else:
        expected_pop_pairs = len(populations) * (len(populations) - 1)
        logger.debug(f"Input data: {len(populations)} custom populations")
        logger.debug(f"Expecting {expected_pop_pairs} population pairs: {input_df.shape[0]} found")
        if input_df.shape[0] != expected_pop_pairs:
            raise ValueError(f"With selected populations={populations} option, the input_df was expected to have {expected_pop_pairs} rows, actual shape was: {input_df.shape[0]} rows, {input_df.shape[1]} columns")

    # Apply the display_limit if selected
    if display_limit:
        if display_values == "higher":
            logger.debug(f"Displaying only values above the given display_limit: {display_limit}")
            input_df[input_df < display_limit] = 0
            
        elif display_values == "lower":
            logger.debug(f"Displaying only values below the given display_limit: {display_limit}")
            input_df[input_df > display_limit] = 0
            
        else:
            raise ValueError(f"plot_exp_heatmap() parameter 'display_values' has unknown value '{display_values}'. The only expected options are 'higher' or 'lower'.")
    
    # Apply custom row ordering
    if row_order is not None:
        try:
            input_df = input_df.loc[row_order]
            logger.debug(f"Applied custom row ordering with {len(row_order)} rows")
        except KeyError as e:
            raise ValueError(f"Some row names in row_order not found in data: {e}")
    
    # Custom expheatmap colormap
    if cmap == "expheatmap":
        from matplotlib import cm
        import matplotlib as mpl

        cmap = cm.gist_ncar_r(np.arange(256))
        cmap[0] = [1.0, 1.0, 1.0, 1.0]
        cmap[-1] = [0, 0, 0.302, 1.0]
        cmap = mpl.colors.ListedColormap(cmap, name='expheatmap_cmap', N=cmap.shape[0])

    # Determine if we're using 1000 Genomes populations
    is_1000genomes = populations == "1000Genomes"
    if is_1000genomes:
        populations = populations_1000genomes

    original_start = int(input_df.columns[0])
    original_end = int(input_df.columns[-1])

    # Calculate figure size
    if is_1000genomes:
        figsize = (15, 5)
    else:
        base_width = 15 + (input_df.shape[1] // 1000)
        base_height = 5 + (input_df.shape[0] // 900)
        figsize = (base_width, base_height)

    original_column_count = input_df.shape[1]
    if max_columns is None:
        max_columns = auto_max_columns(figsize, dpi)
    input_df, was_downsampled = downsample_heatmap_columns(
        input_df,
        max_columns=max_columns,
        aggregation=column_aggregation,
    )
    if was_downsampled:
        logger.info(
            "Static heatmap downsampled from "
            f"{original_column_count} to {input_df.shape[1]} columns "
            f"using {column_aggregation} aggregation"
        )

    # Create figure
    fig, ax = plt.subplots(figsize=figsize)

    # Resolve the color bounds. The recognized 1000 Genomes panel uses a fixed range for
    # cross-run comparability; other panels fall back to the data range via vmin/vmax=None.
    if is_1000genomes:
        effective_vmin = CBAR_VMIN_1000G if cbar_vmin is None else cbar_vmin
        effective_vmax = CBAR_VMAX_1000G if cbar_vmax is None else cbar_vmax
    else:
        effective_vmin = cbar_vmin
        effective_vmax = cbar_vmax

    warn_if_values_are_clipped(input_df, effective_vmax)

    # Plot the main heatmap
    cbar_kws = {"shrink": 0.9, "aspect": 30}
    if cbar_ticks:
        cbar_kws["ticks"] = cbar_ticks
    hm = sns.heatmap(
        input_df,
        yticklabels=False,
        xticklabels=False,
        vmin=effective_vmin,
        vmax=effective_vmax,
        ax=ax,
        cmap=cmap,
        cbar_kws=cbar_kws,
    )

    cbar = hm.collections[0].colorbar
    cbar.ax.tick_params(length=0, labelsize=7)

    ax.set_title(title)
    
    # Set x-axis ticks and labels
    x_extent = input_df.shape[1]
    mid_index = x_extent // 2
    ax.set_xticks([0, mid_index, x_extent - 1])
    ax.set_xticklabels([f"{original_start:,}",
                        f"{int(input_df.columns[mid_index]):,}",
                        f"{original_end:,}"],
                       fontsize=7,)
    ax.tick_params(axis="x", length=0, pad=8)
    ax.set_xlabel(xlabel if xlabel else "")
        
    # Set the y-axis ticks and labels
    y_axis_len = len(populations) * (len(populations) - 1)
    n_pops = len(populations)
    ax.set_yticks([])
    label_positions = np.arange((n_pops - 1) / 2, y_axis_len, step=(n_pops - 1))
    ax.set_yticks(label_positions, minor=True)
    ax.tick_params(axis="y", which="minor", length=0)
    fontsize = max(4, min(8, 200 // n_pops))
    ax.set_yticklabels(populations, minor=True, fontsize=fontsize)
    ax.set_ylabel('')
    
    # Add superpopulation labels for 1k Genomes data
    if is_1000genomes:
        superpop_order = ["AFR", "SAS", "EAS", "EUR", "AMR"]
        superpop_sizes = [len(superpopulations[sp]) for sp in superpop_order]

        x_extent = input_df.shape[1]
        
        cumulative_pos = 0
        for i, (sp, sp_size) in enumerate(zip(superpop_order, superpop_sizes)):
            sp_rows = sp_size * (n_pops - 1)
            center_pos = cumulative_pos + sp_rows / 2
            
            ax.text(x_extent * 1.005, center_pos, sp, 
                    ha='left', va='center', fontsize=7,
                    rotation=270, clip_on=False)
            
            if i < len(superpop_order) - 1:
                boundary_pos = cumulative_pos + sp_rows
                ax.axhline(y=boundary_pos, color='#CCCCCC', linewidth=0.3, zorder=1)
            
            cumulative_pos += sp_rows

    # Add vertical line
    if vertical_line is True:
        middle = int(input_df.shape[1] / 2)
        ax.axvline(x=middle, linewidth=0.3, color='#CCCCCC', zorder=1)
        
    elif vertical_line and hasattr(vertical_line, '__iter__') and not isinstance(vertical_line, str):
        list_of_columns = input_df.columns.to_list()
        positions_indices = []
        labels = []
        
        for item in vertical_line:
            if not isinstance(item, (tuple, list)) or len(item) != 2:
                raise ValueError(f"Each vertical line item must be a (position, label) tuple, got: {item}")
            
            pos, label = item
            try:
                col_index = list_of_columns.index(pos)
            except ValueError:
                if not list_of_columns:
                    logger.warning(f"Position {pos} not found in data columns, skipping this vertical line")
                    continue
                col_index = min(range(len(list_of_columns)), key=lambda idx: abs(list_of_columns[idx] - pos))
                logger.warning(
                    f"Position {pos} not found exactly after binning; using nearest rendered position "
                    f"{list_of_columns[col_index]}"
                )

            positions_indices.append(col_index)
            labels.append(label)
            ax.axvline(x=col_index, linewidth=0.3, color='#CCCCCC', zorder=1)
        
        if positions_indices:
            ax.set_xticks(positions_indices)
            ax.set_xticklabels(labels)
    
    ax.figure.savefig(f"{output}.{output_suffix}", dpi=dpi, bbox_inches="tight")
    logger.info(f"ExP heatmap saved to {output}.{output_suffix}")
    return ax


def prepare_cbar_params(data_df, n_cbar_ticks=4):
    """
    Calculate optimal colorbar parameters for heatmap visualization.
    
    This function analyzes the data range and automatically determines appropriate
    minimum and maximum values for the colorbar, along with evenly spaced tick marks.
    The colorbar bounds are intelligently chosen to provide good visual contrast
    while encompassing the full data range.
    
    Parameters
    ----------
    data_df : pandas.DataFrame
        Input DataFrame containing the data values to be visualized in the heatmap.
        All numeric values in the DataFrame are considered for range calculation.
    n_cbar_ticks : int, optional
        Number of tick marks to display on the colorbar (default: 4).
        Must be at least 2 to show minimum and maximum values.
    
    Returns
    -------
    tuple of (float, float, list)
        A tuple containing:
        - cbar_vmin (float): Minimum value for the colorbar scale
        - cbar_vmax (float): Maximum value for the colorbar scale  
        - cbar_ticks (list): List of evenly spaced tick values for the colorbar
   
    """
    from math import floor
    
    cbar_min = 0
    cbar_max = 0
    data_min = data_df.min().min()
    data_max = data_df.max().max()
    
    # Determine the colorbar minimum and maximum bounds
    if data_min < 0.5:
        cbar_min = 0    
    elif data_min < 1:
        cbar_min = 0.5
    else:
        cbar_min = floor(data_min)
        
    if data_max < 1:
        cbar_max = 1
    else:
        cbar_max = floor(data_max + 1)
        
    # Generate evenly spaced tick marks for the colorbar
    cbar_ticks = np.arange(cbar_min, cbar_max + 0.001, step=(cbar_max - cbar_min)/(n_cbar_ticks-1))
    
    return cbar_min, cbar_max, list(cbar_ticks)



def plot(
    input_dir,
    start,
    end,
    title,
    output="ExP_heatmap",
    cmap="Blues",
    max_columns=None,
    column_aggregation="max",
    dpi=400,
    rank_scores="directional",
    populations="1000Genomes",
    chrom=None,
):
    """
    Generate and save an ExP heatmap from XP-EHH analysis results.

    This function serves as a high-level wrapper that processes a directory of 
    XP-EHH (Cross-Population Extended Haplotype Homozygosity) results and creates 
    a publication-ready heatmap visualization. It combines data loading, processing, 
    and plotting into a single convenient function call.

    Parameters
    ----------
    input_dir : str
        Path to directory containing XP-EHH results as .tsv files.
        Files should be named in the format 'POP1_POP2.*.tsv' where POP1 and POP2 
        are population identifiers from the 1000 Genomes Project.
    start : int
        Start genomic position (inclusive) for the region to visualize.
        Positions are typically in base pairs along a chromosome.
    end : int
        End genomic position (inclusive) for the region to visualize.
        Must be greater than start position.
    title : str
        Main title for the heatmap plot.
    output : str
        Output filename (without extension) for saving the heatmap.
        The plot will be saved as '{output}.png' by default.
    cmap : str, optional
        Matplotlib colormap name for the heatmap visualization (default: "Blues").
        Can also use "expheatmap" for a custom colormap optimized for this analysis.
    max_columns : int or None, optional
        Maximum number of rendered x-axis columns. If None, choose automatically
        from figure width and DPI.
    column_aggregation : {'max', 'mean', 'median'}, optional
        Aggregation used when downsampling static output.
    dpi : int, optional
        DPI used when saving the static figure.
    rank_scores : {'directional', '2-tailed', 'ascending', 'descending'}, optional
        Which empirical rank-score mode to visualize.
    populations : str or iterable, optional
        Expected population panel. Provide an iterable of population codes to declare
        the panel explicitly, which makes an incomplete compute directory raise instead
        of rendering a smaller panel. The default "1000Genomes" recovers the panel from
        the compute-output filenames.

    Returns
    -------
    matplotlib.axes.Axes
        The Matplotlib axis object.

    Notes
    -----
    This function uses 1000 Genomes-specific layout only when the full canonical
    26-population set is detected. Other datasets are treated as custom population
    panels inferred from the compute output filenames.
    """
    try:
        plot_input = create_plot_input(
            input_dir,
            start=start,
            end=end,
            populations=populations,
            rank_scores=rank_scores,
            chrom=chrom,
        )
        resolved_populations = plot_input.attrs.get("population_mode", "1000Genomes")

        # Use actual data range for xlabel (not requested range)
        actual_start = int(plot_input.columns[0])
        actual_end = int(plot_input.columns[-1])

        return plot_exp_heatmap(
            plot_input, start=actual_start,
            end=actual_end,
            title=title,
            cmap=cmap,
            output=output,
            populations=resolved_populations,
            max_columns=max_columns,
            column_aggregation=column_aggregation,
            dpi=dpi,
        )
    except KeyboardInterrupt:
        logger.info("")
        sys.exit(1)
