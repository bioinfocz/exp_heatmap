"""Read one biallelic SNP chromosome and align named individuals to its calls."""

import hashlib
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import zarr

from .vnext_io import InputError, input_data, scientific_hash, validate_label
from .vnext_stats import PopulationCounts, count_population


def _strings(values):
    return np.asarray(values).astype(str)


def read_panel(group, path):
    with input_data(path):
        panel = pd.read_csv(path, sep='\t', dtype=str, keep_default_na=False)
    if not {'sample', 'pop'} <= set(panel):
        raise InputError('Panel requires sample and pop columns')
    for key in ('sample', 'pop'):
        for item in panel[key].unique():
            validate_label(item, key)
    if panel['sample'].duplicated().any():
        raise InputError('Duplicate sample ID in panel')
    samples = pd.Index(_strings(group['samples'][:]))
    if not samples.is_unique:
        raise InputError('Duplicate sample ID in Zarr')
    panel['zarr_index'] = samples.get_indexer(panel['sample'])
    missing = panel.loc[panel.zarr_index < 0, 'sample']
    if len(missing):
        raise InputError(f'Panel samples absent from Zarr: {list(missing[:5])}')
    if panel['pop'].nunique() < 2:
        raise InputError('At least two populations are required')
    return panel.sort_values('zarr_index').reset_index(drop=True)


@dataclass
class ChromosomeData:
    group: object
    panel: pd.DataFrame
    chromosome: str
    positions: np.ndarray
    refs: np.ndarray
    alts: np.ndarray
    counts: dict
    genotype_checksum: str
    manifest_checksum: str
    superpopulations: dict

    def legacy_af(self):
        if 'variants/AF' not in self.group:
            return None
        with input_data('variants/AF'):
            raw = np.asarray(self.group['variants/AF'][:], dtype=float)
        return raw if raw.ndim == 1 else np.nansum(raw, axis=1)

    def haplotypes(self, population, indices):
        gt = self.group['calldata/GT']
        samples = self.panel.loc[self.panel['pop'] == population, 'zarr_index'].to_numpy()
        result = np.empty((len(indices), len(samples) * gt.shape[2]), dtype=gt.dtype)
        for start in range(0, len(indices), 65536):
            loc = indices[start:start + 65536]
            result[start:start + len(loc)] = gt.oindex[loc, samples, :].reshape(len(loc), -1)
        return result


def read_chromosome(zarr_dir, panel_file, *, on_chromosome=None, count_alleles=True):
    """Read and fingerprint the selected genotypes, optionally reusing externally stored counts."""
    with input_data(zarr_dir):
        group = zarr.open_group(str(zarr_dir), mode='r')
    required = ('samples', 'calldata/GT', 'variants/CHROM', 'variants/POS', 'variants/REF', 'variants/ALT')
    for field in required:
        if field not in group:
            raise InputError(f'Prepared input is missing {field}')
    panel = read_panel(group, panel_file)
    gt = group['calldata/GT']
    positions = np.asarray(group['variants/POS'][:])
    if gt.ndim != 3 or gt.shape[:2] != (len(positions), len(group['samples'])) or gt.dtype.kind != 'i':
        raise InputError('Expected signed integer GT with axes site, sample, ploidy')
    if not len(positions) or (positions < 1).any() or (np.diff(positions.astype(np.int64)) < 0).any():
        raise InputError('Expected a nonempty chromosome in ascending one-based position order')
    chromosome = str(_strings(group['variants/CHROM'][0]))
    validate_label(chromosome, 'chromosome')
    if on_chromosome is not None:
        on_chromosome(chromosome)
    cols = panel.zarr_index.to_numpy()
    all_samples = np.array_equal(cols, np.arange(gt.shape[1]))
    by_pop = panel.groupby('pop', sort=True).indices if count_alleles else {}
    arrays = {p: [np.empty(len(positions), dtype=np.int32) for _ in range(3)] for p in by_pop}
    refs = np.empty(len(positions), dtype='S1')
    alts = np.empty_like(refs)
    digest = hashlib.sha256(f'ExP-GT-v1\t{len(positions)}\t{len(panel)}\t{gt.shape[2]}\n'.encode())
    for start in range(0, len(positions), 32768):
        section = slice(start, min(start + 32768, len(positions)))
        if not (_strings(group['variants/CHROM'][section]) == chromosome).all():
            raise InputError('Compute expects one chromosome per Zarr. Normalize chromosome outputs together.')
        ref = _strings(group['variants/REF'][section])
        alt = _strings(group['variants/ALT'][section])
        if alt.ndim == 2:
            if not np.isin(alt[:, 1:], ['', '.']).all():
                raise InputError('Multiple alternate alleles on input. Run filter-vcf before prepare.')
            alt = alt[:, 0]
        if not (np.isin(ref, list('ACGT')).all() and np.isin(alt, list('ACGT')).all()) or (ref == alt).any():
            raise InputError('Expected biallelic SNPs with distinct A/C/G/T alleles. Run filter-vcf before prepare.')
        refs[section], alts[section] = ref, alt
        block = gt[section, :, :] if all_samples else gt.oindex[section, cols, :]
        if not count_alleles and block.size and (block.min() < -1 or block.max() > 1):
            raise InputError('Expected biallelic genotypes encoded as 0, 1 or missing (-1)')
        digest.update(np.ascontiguousarray(block, dtype=np.int8))
        for pop, local_samples in by_pop.items():
            c = count_population(block[:, local_samples, :])
            ac, an, usable = arrays[pop]
            ac[section], an[section], usable[section] = c.ac, c.an, c.usable_haps
    same = np.flatnonzero(positions[1:] == positions[:-1])
    for pos in np.unique(positions[same]):
        i = np.searchsorted(positions, pos)
        j = np.searchsorted(positions, pos, side='right')
        if len(set(zip(refs[i:j], alts[i:j]))) != j - i:
            raise InputError(f'Duplicate marker identity at {chromosome}:{pos}')
    superpops = {}
    if 'super_pop' in panel:
        mapping = panel[['pop', 'super_pop']].drop_duplicates()
        if mapping['pop'].duplicated().any():
            raise InputError('Population has inconsistent super_pop labels')
        superpops = dict(mapping[mapping.super_pop != ''].itertuples(index=False, name=None))
    manifest = panel[['sample', 'pop']].sort_values('sample').values.tolist()
    counts = {p: PopulationCounts(*v) for p, v in arrays.items()}
    return ChromosomeData(group, panel, chromosome, positions, refs, alts, counts, digest.hexdigest(), scientific_hash(manifest), superpops)


def map_positions(path, chromosome, positions):
    """Interpolate a genetic map over the integration grid, without extrapolating."""
    with input_data(path):
        table = pd.read_csv(path, sep='\t', dtype={'CHROM': str}, keep_default_na=False)
    if not {'CHROM', 'POS', 'cM'} <= set(table):
        raise InputError('Genetic map requires a tab-separated CHROM, POS, cM header')
    rows = table[table.CHROM == chromosome]
    with input_data(path):
        bp = pd.to_numeric(rows.POS, errors='raise').to_numpy()
    if (not np.isfinite(bp).all() or (bp < 1).any() or (bp >= 2**63).any()
            or not np.equal(bp, np.floor(bp)).all()):
        raise InputError(f'Genetic map POS must contain one-based integer coordinates for chromosome {chromosome}')
    bp = bp.astype(np.int64)
    with input_data(path):
        cm = rows.cM.to_numpy(dtype=float)
    if not len(bp) or (np.diff(bp) <= 0).any() or not np.isfinite(cm).all() or (np.diff(cm) < 0).any():
        raise InputError(f'Invalid or missing genetic map for chromosome {chromosome}')
    if len(positions) and (positions[0] < bp[0] or positions[-1] > bp[-1]):
        raise InputError('Genetic map must cover all selected markers')
    return np.interp(positions, bp, cm)


def accessible_bases(path, chromosome, last_position):
    """Read a BED file of accessible bases (0-based, half-open coordinates)."""
    accessible = np.zeros(int(last_position) + 1, dtype=bool)
    found = False
    with input_data(path):
        with Path(path).open(encoding='utf-8') as stream:
            for line in stream:
                if not line.strip() or line.startswith(('#', 'track ', 'browser ')):
                    continue
                fields = line.rstrip('\r\n').split('\t')
                if len(fields) < 3:
                    raise InputError('Accessibility BED requires CHROM, start and end')
                if fields[0] == chromosome:
                    start, end = int(fields[1]), int(fields[2])
                    if start < 0 or end <= start:
                        raise InputError(f'Invalid accessibility interval: {fields[:3]}')
                    found = True
                    accessible[start:end] = True
    if not found:
        raise InputError(f'Accessibility BED has no intervals for chromosome {chromosome}')
    return accessible
