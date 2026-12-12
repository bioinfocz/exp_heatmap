"""Direction, confidence, pair-specific ranking and provenance for delta DAF."""

from fractions import Fraction
import gzip
import hashlib
import json

from click.testing import CliRunner
import numpy as np
import pandas as pd
import pytest
import zarr

from exp_heatmap.cli import cli
from exp_heatmap.normalize import ASC, DESC, ZSCORE, normalize
from exp_heatmap.plot import create_plot_input
from exp_heatmap.vnext_compute import compute_raw
from exp_heatmap.vnext_io import InputError
from exp_heatmap.vnext_stats import PopulationCounts, compute_pair


def _cli(*args):
    result = CliRunner().invoke(cli, [str(a) for a in args], catch_exceptions=False)
    assert result.exit_code == 0, result.output


def _input(root, chrom='2'):
    vcf, panel, store = root/'in.vcf', root/'panel.tsv', root/'in.zarr'
    panel.write_text('sample\tpop\na\tA\nb\tB\n')
    # Opposite fixed, opposite under ALT ancestry, both invariant states,
    # equal polymorphic, partial calls and several forms of uncertain ancestry.
    rows = [('A|||', '1|1', '0|0'), ('G', '1|1', '0|0'), ('A', '0|0', '0|0'),
            ('G', '1|1', '1|1'), ('A', '0|1', '1|0'), ('A', '0|.', '1|1'),
            ('a', '1|1', '0|0'), ('N', '1|1', '0|0'), ('T', '0|0', '1|1'),
            ('.', '1|1', '0|0'), ('AG', '1|1', '0|0'), ('A,G', '1|1', '0|0'),
            ('G|A|G', '0|1', '1|1')]
    with vcf.open('w') as f:
        f.write('##fileformat=VCFv4.2\n')
        f.write(f'##contig=<ID={chrom},length=30>\n')
        f.write('##INFO=<ID=AA,Number=1,Type=String,Description="Ancestral allele">\n')
        f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n')
        for i, (aa, a, b) in enumerate(rows, 1):
            f.write(f'{chrom}\t{i}\t.\tA\tG\t.\tPASS\tAA={aa}\tGT\t{a}\t{b}\n')
    _cli('prepare', vcf, '-o', store, '--assembly', 'GRCh37', '--no-log')
    return store, panel


@pytest.fixture
def prepared(tmp_path):
    return _input(tmp_path)


def _read(path):
    return (pd.read_csv(path/'pair-0001.tsv', sep='\t', float_precision='round_trip'),
            json.loads((path/'pair-0001.json').read_text()))


def test_info_full_pipeline_and_both_plot_directions(tmp_path, prepared):
    store, panel = prepared
    _cli('full', tmp_path/'in.vcf', panel, '-o', tmp_path/'out', '--assembly', 'GRCh37',
         '-t', 'delta_daf', '-s', 1, '-e', 13, '--no-log', '--dpi', 60)
    raw, meta = _read(tmp_path/'out_compute')
    table, summary = _read(tmp_path/'out_normalized')
    expected = [1, -1, 0, 0, 0] + [np.nan]*7 + [.5]
    np.testing.assert_array_equal(raw.delta_daf, expected)
    np.testing.assert_array_equal(table.delta_daf, expected)
    assert not np.any(np.signbit(raw.delta_daf[2:5]))
    assert raw.status_code.tolist() == [0]*5 + [1] + [5]*6 + [0]
    assert raw.pair_polymorphic.tolist() == [1, 1, 0, 0] + [1]*9
    assert meta['input_checksums']['prepared_vcf'] == hashlib.sha256((tmp_path/'in.vcf').read_bytes()).hexdigest()
    assert meta['settings']['ancestral']['source'] == 'INFO/AA'
    audit = meta['ancestral_provenance']
    assert audit['selected_site_counts'] == dict(ancestral_ref=4, ancestral_alt=3,
                                                allele_mismatch=1, lowercase=1, missing_or_ambiguous=4)
    assert audit['sha256'] == hashlib.sha256(b'A|||\nG\nA\nG\nA\nA\na\nN\nT\n.\nAG\nA,G\nG|A|G\n').hexdigest()
    assert summary['ranking_denominator'] == summary['normalization_denominator'] == 4
    assert 'pair_polymorphic' in summary['ranking_background']['eligibility']
    idx = [0, 1, 4, 12]
    assert table.drop(index=idx)[[ASC, DESC, ZSCORE]].isna().all().all()
    np.testing.assert_allclose(table[ASC][idx], -np.log10(np.array([4, 1, 2, 3])/4))
    np.testing.assert_allclose(table[DESC][idx], -np.log10(np.array([1, 4, 3, 2])/4))
    values = raw.delta_daf[idx]
    np.testing.assert_allclose(table[ZSCORE][idx], (values-values.mean())/values.std(ddof=0))
    plot = create_plot_input(tmp_path/'out_normalized', 1, 13)
    np.testing.assert_allclose(plot.loc['A_B'], table[DESC])
    np.testing.assert_allclose(plot.loc['B_A'], table[ASC])
    assert (tmp_path/'out_plot.png').read_bytes().startswith(b'\x89PNG')
    _cli('plot', tmp_path/'out_normalized', '-s', 1, '-e', 13, '--interactive',
         '-o', tmp_path/'interactive', '--no-log')
    assert 'Plotly.newPlot' in (tmp_path/'interactive.html').read_text()


def test_complement_swap_fraction_ties_and_undercoverage():
    def counts(ac, an):
        return PopulationCounts(np.array(ac), np.array(an), np.array(an))
    a = counts([2, 1, 5, 1, 0, 0], [3, 3, 6, 3, 0, 0])
    b = counts([1, 2, 3, 2, 2, 2], [3, 3, 6, 6, 2, 2])
    orient = np.array([1, -1, 1, -1, 1, 0], dtype='i1')
    def score(x, y, direction):
        return compute_pair('delta_daf', np.arange(1, 7), x, y, ancestral_orientation=direction)
    result = score(a, b, orient)
    np.testing.assert_array_equal(result.values, [float(Fraction(1, 3))]*3+[0, np.nan, np.nan])
    assert result.status_code.tolist() == [0, 0, 0, 0, 1, 5]
    np.testing.assert_array_equal(score(b, a, orient).values, -result.values)
    np.testing.assert_array_equal(score(a, b, -orient).values, -result.values)
    for invalid in (None, np.ones(5, int), np.full(6, 2), np.ones(6, bool)):
        with pytest.raises(InputError, match='ancestral'):
            score(a, b, invalid)


@pytest.mark.parametrize('kind', ['fasta', 'tsv'])
def test_external_calls_override_without_backfill_and_pin_source(prepared, tmp_path, kind):
    store, panel = prepared
    path = tmp_path/f'ancestral.{kind}.gz'
    with gzip.open(path, 'wt') as f:
        if kind == 'fasta':
            f.write('>1\nGGG\n>2 release 3\nGAAa\nTNNNNNNNN\n>3\nAAAA\n')
        else:
            f.write('CHROM\tPOS\tREF\tALT\tAA\n1\t1\tA\tG\tA\n2\t3\tA\tG\tA\n2\t1\tA\tG\tG\n'
                    '2\t2\tA\tG\tA\n2\t4\tA\tG\ta\n2\t5\tA\tG\tT\n2\t6\tA\tC\tA\n'
                    '2\t7\tA\tG\tA\n2\t7\tA\tG\tG\n')
    sha = hashlib.sha256(path.read_bytes()).hexdigest()
    _cli('compute', store, panel, '-t', 'delta_daf', '--ancestral-'+kind, path,
         '--ancestral-version', 'release-3', '--ancestral-sha256', sha, '--no-log', '-o', tmp_path/'raw')
    frame, meta = _read(tmp_path/'raw')
    assert frame.status_code.tolist() == [0]*3 + [5]*10
    np.testing.assert_array_equal(frame.delta_daf[:3], [-1, 1, 0])
    assert meta['settings']['ancestral']['version'] == 'release-3'
    assert meta['input_checksums']['ancestral_source'] == sha
    assert meta['ancestral_provenance']['sha256'] == sha
    archive = np.load(tmp_path/'raw/population-counts.npz')
    assert archive['ancestral_orientation'].tolist() == [-1, 1, 1]+[0]*10
    assert hashlib.sha256(archive['ancestral_orientation']).hexdigest() == meta['ancestral_provenance']['orientation_sha256']
    kwargs = {'ancestral_'+kind: path, 'ancestral_version': 'release-3'}
    with pytest.raises(InputError, match='SHA-256'):
        compute_raw(*prepared, tmp_path/'bad', 'delta_daf', **kwargs, ancestral_sha256='0'*64)
    assert not (tmp_path/'bad').exists()
    # An external callset must also work on inputs with no VCF AA field.
    del zarr.open_group(str(store), 'a')['variants/AA']
    compute_raw(*prepared, tmp_path/'subset', 'delta_daf', **kwargs, grid_rule='uniform_maf')
    subset, m = _read(tmp_path/'subset')
    assert subset.variant_pos.tolist() == frame.loc[frame.pair_polymorphic == 1, 'variant_pos'].tolist()
    assert subset.status_code.tolist() == [0, 0]+[5]*9
    assert m['grid_checksum'] != meta['grid_checksum']


@pytest.mark.parametrize(('kind', 'payload'), [
    ('fasta', b'invalid gzip header'),
    ('tsv', b'\x1f\x8b\x08\x00' + bytes(6) + b'\x07' + bytes(10)),  # reserved DEFLATE block type
])
def test_corrupt_ancestry_is_an_input_error_and_can_be_retried(prepared, tmp_path, kind, payload):
    source = tmp_path / f'ancestry.{kind}.gz'
    source.write_bytes(payload)
    dest = tmp_path / 'raw'
    args = {f'ancestral_{kind}': source, 'ancestral_version': 'test'}
    with pytest.raises(InputError, match=source.name):
        compute_raw(*prepared, dest, 'delta_daf', **args)
    assert not dest.exists()
    assert not list(tmp_path.glob('*.failure.json'))

    text = '>2\nAAAAAAAAAAAAA\n' if kind == 'fasta' else 'CHROM\tPOS\tREF\tALT\tAA\n2\t1\tA\tG\tA\n'
    source.write_bytes(gzip.compress(text.encode('ascii')))
    compute_raw(*prepared, dest, 'delta_daf', **args)
    assert _read(dest)[0].delta_daf.iloc[0] == 1


def test_input_contract_and_no_silent_fallback(prepared, tmp_path):
    path = tmp_path/'missing.fa'
    path.write_text('>chr2\nAAAAAAAAAAAAA\n')
    del zarr.open_group(str(prepared[0]), 'a')['variants/AA']
    for stat, options, message in [
        ('delta_daf', {}, 'INFO/AA'), ('delta_daf', {'legacy': True}, 'legacy'),
        ('hudson_fst', {'ancestral_fasta': path}, 'only to delta_daf'),
        ('delta_daf', {'ancestral_fasta': path}, 'version'),
        ('delta_daf', {'ancestral_fasta': path, 'ancestral_tsv': path}, 'Choose one'),
        ('delta_daf', {'ancestral_version': 'v1'}, 'require'),
        ('delta_daf', {'ancestral_fasta': path, 'ancestral_version': 'v1'}, 'contig'),
        ('delta_daf', {'ancestral_tsv': path, 'ancestral_version': 'v1'}, 'CHROM')]:
        with pytest.raises(InputError, match=message):
            compute_raw(*prepared, tmp_path/'raw', stat, **options)
        assert not (tmp_path/'raw').exists()


def test_ranking_fails_on_tampered_eligibility(prepared, tmp_path):
    raw = tmp_path/'raw'
    compute_raw(*prepared, raw, 'delta_daf')
    f, _ = _read(raw)
    for edited in [f.assign(pair_polymorphic=1), f.drop(columns='pair_polymorphic')]:
        edited.to_csv(raw/'pair-0001.tsv', index=False, sep='\t')
        with pytest.raises(InputError, match='pair_polymorphic'):
            normalize([raw], tmp_path/'bad')


def test_pool_chromosomes_by_release_not_path_or_per_chromosome_digest(tmp_path):
    inputs = []
    for c in ('2', '3'):
        root = tmp_path/c
        root.mkdir()
        prepared = _input(root, c)
        path = root/'aa.fa'
        path.write_text(f'>{c}\n'+('A' if c=='2' else 'G')*13+'\n')
        for release in ('v1', 'v2'):
            compute_raw(*prepared, root/release, 'delta_daf', ancestral_fasta=path, ancestral_version=release)
        inputs.append(root/'v1')
    normalize(inputs, tmp_path/'joint')
    table, meta = _read(tmp_path/'joint/chr2')
    assert meta['ranking_denominator'] == 20
    assert table.loc[[2, 3, 5], ASC].isna().all()
    with pytest.raises(InputError, match='scientific_config_hash'):
        normalize([inputs[0], tmp_path/'3/v2'], tmp_path/'mixed')


def test_multigroup_pair_specific_background_and_empty_pair(prepared, tmp_path):
    store, panel = prepared
    group = zarr.open_group(str(store), 'a')
    # Population C has only reference alleles. B and C share every
    # allele after replacing B's calls, even at sites polymorphic in A.
    gt = group['calldata/GT'][:]
    gt[:, 1, :] = 0
    group['calldata/GT'].resize(len(gt), 3, 2)
    group['calldata/GT'][:, :2] = gt
    group['calldata/GT'][:, 2] = 0
    group['samples'].resize(3)
    group['samples'][2] = 'c'
    panel.write_text(panel.read_text()+'c\tC\n')
    compute_raw(store, panel, tmp_path/'raw', 'delta_daf')
    normalize(tmp_path/'raw', tmp_path/'result')
    tables = sorted((tmp_path/'result').glob('pair-*.tsv'))
    assert len(tables) == 3
    meta = [json.loads(p.with_suffix('.json').read_text()) for p in tables]
    assert [m['ranking_denominator'] for m in meta] == [5, 5, 0]
    bc = pd.read_csv(tables[-1], sep='\t')
    assert (bc.loc[bc.status_code == 0, 'delta_daf'] == 0).all()
    assert bc[[ASC, DESC, ZSCORE]].isna().all().all()


def test_split_markers_and_conflicting_external_annotations(prepared, tmp_path):
    store, _ = prepared
    group = zarr.open_group(str(store), 'a')
    group['variants/POS'][1] = 1
    group['variants/ALT'][1, 0] = 'C'
    tsv = tmp_path/'split.tsv'
    tsv.write_text('CHROM\tPOS\tREF\tALT\tAA\n2\t1\tA\tC\tC\n2\t1\tA\tG\tA\n'
                   '2\t3\tA\tG\tA\n2\t3\tA\tG\tG\n2\t3\tA\tG\tA\n')
    compute_raw(*prepared, tmp_path/'raw', 'delta_daf', ancestral_tsv=tsv, ancestral_version='test')
    normalize(tmp_path/'raw', tmp_path/'result')
    frame, meta = _read(tmp_path/'result')
    assert frame.delta_daf[:2].tolist() == [1, -1]
    assert frame.status_code.tolist() == [0, 0]+[5]*11
    assert meta['ranking_denominator'] == 2


def test_same_chromosome_cannot_mix_ancestral_calls(prepared, tmp_path):
    raws = []
    for i, base in enumerate('AG'):
        fasta, target = tmp_path/f'{i}.fa', tmp_path/f'run{i}'
        fasta.write_text('>2\n'+base*13+'\n')
        compute_raw(*prepared, target, 'delta_daf', ancestral_fasta=fasta, ancestral_version='v1')
        raws.append(target)
    with pytest.raises(InputError, match='conflicting ancestral'):
        normalize(raws, tmp_path/'mixed')
