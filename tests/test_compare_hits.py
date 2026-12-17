"""Hit reporting from synthetic vNext raw outputs, including on-disk input checks."""

import csv
import json
import shutil

from click.testing import CliRunner
import numpy as np
import pytest

from exp_heatmap.cli import cli
from exp_heatmap.hits import compare, summarize
from exp_heatmap.vnext_io import InputError, sha256_file


def _invoke(*args, fail=None):
    result = CliRunner().invoke(cli, list(map(str, args)), catch_exceptions=False)
    if fail:
        assert result.exit_code != 0 and fail in result.output, result.output
    else:
        assert result.exit_code == 0, result.output
    return result.output


def _raw(tmp, chromosome, *, empty=False):
    """The first 60 markers are fixed for opposite alleles, the rest are singletons."""
    vcf, panel, store = tmp / 'source.vcf', tmp / 'panel.tsv', tmp / 'prepared'
    panel.write_text('sample\tpop\ns1\tNorth_A\ns2\tNorth_A\ns3\tWest\ns4\tWest\n')
    with vcf.open('w') as stream:
        stream.write('##fileformat=VCFv4.2\n'
                     f'##contig=<ID={chromosome},length=200000>\n'
                     '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                     '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\ts3\ts4\n')
        for i in range(100):
            gt = '1|1\t1|1' if i < 60 else '0|0\t0|1'
            if empty:
                gt = '0|0\t0|0'
            stream.write(f'{chromosome}\t{i + 1}\t.\tA\tG\t.\tPASS\t.\tGT\t0|0\t0|0\t{gt}\n')
    _invoke('prepare', vcf, '-o', store, '--no-log')
    raw = tmp / 'raw'
    _invoke('compute', store, panel, '--assembly', 'GRCh38', '-t', 'hudson_fst', '-o', raw, '--no-log')
    return raw


def _run(p, s, out, *options, fail=None):
    return _invoke('compare-hits', p, s, '-t', 'hudson_fst', '--population-a', 'North_A',
                   '--population-b', 'West', '-o', out, *options, fail=fail)


def _rows(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def test_compute_to_compare_hits(tmp_path, monkeypatch):
    # Exercise multiple chunks and split the tie across chunk boundaries.
    monkeypatch.setattr('exp_heatmap.normalize.CHUNK_ROWS', 17)
    raw = _raw(tmp_path, 'chr2')
    alt, out = tmp_path / 'filtered', tmp_path / 'out'
    _invoke('compute', tmp_path / 'prepared', tmp_path / 'panel.tsv', '--assembly', 'GRCh38',
            '-t', 'hudson_fst', '--grid-rule', 'uniform_maf', '--threshold', 0.2, '-o', alt, '--no-log')
    _run(raw, alt, out, fail='Chromosome coverage')
    assert not out.exists()
    msg = _run(raw, alt / 'pair-0001.tsv', out, '--chromosome', 2)
    assert 'preview ends inside a tie' in msg
    report = json.loads((out / 'report.json').read_text())
    assert report['chromosomes'] == [2]
    assert report['primary']['preview_splits_tie'] == {'upper': True}
    assert report['non_grid_differences'] == []
    assert 'differences beyond the grid' not in msg
    assert report['primary']['inputs']['2']['raw_sha256'] == sha256_file(raw / 'pair-0001.tsv')
    assert report['primary']['inputs']['2']['counts_sha256'] == sha256_file(raw / 'population-counts.npz')
    assert report['primary']['eligible_sites'] == 100
    assert report['sensitivity']['eligible_sites'] == 60
    assert len(report['files']) == 3
    for name, digest in report['files'].items():
        assert sha256_file(out / name) == digest
    hits = _rows(out / 'comparison.tsv')
    assert len(hits) == 8
    assert hits[0]['chromosome'] == 'all' and hits[0]['primary_selected'] == '60'
    assert hits[0]['recovered'] == '60' and float(hits[0]['jaccard']) == 1
    leaders = _rows(out / 'leaders.tsv')
    assert len(leaders) == 100
    assert all(r['tie_truncated'] == 'True' and r['tie_count'] == '60' for r in leaders)
    assert len(_rows(out / 'cutoffs.tsv')) == 8
    _run(raw, alt, out, '--chromosome', 2, fail='new or empty')
    assert _rows(out / 'comparison.tsv') == hits


def test_no_eligible_leaders(tmp_path):
    raw = _raw(tmp_path, '2', empty=True)
    out = tmp_path / 'out'
    _run(raw, raw, out, '--chromosome', 2)
    assert _rows(out / 'leaders.tsv') == []
    assert 'tie_truncated' in (out / 'leaders.tsv').read_text()
    assert all(r['recovery'] == r['jaccard'] == '' for r in _rows(out / 'comparison.tsv'))


def test_incompatible_inputs_and_corruption(tmp_path):
    raw = _raw(tmp_path, '2')
    alt, out = tmp_path / 'alt', tmp_path / 'out'
    shutil.copytree(raw, alt)
    sidecar = alt / 'pair-0001.json'
    meta = json.loads(sidecar.read_text())
    opts = ('--chromosome', 2)
    for change, error in [
        ({'population_a': 'West', 'population_b': 'North_A'}, 'ordered pair'),
        ({'output_stage': 'normalized'}, 'raw statistic'),
        ({'assembly': 'GRCh37'}, 'assembly'),
        ({'manifest_checksum': 'a' * 64}, 'sample manifests'),
        ({'population_sizes': {'North_A': 2, 'West': 4}}, 'Population sizes disagree'),
        ({'row_count': 99}, 'Marker count'),
        ({'status_counts': {'ok': 0}}, 'status_counts'),
        ({'settings': dict(meta['settings'], negative_fst='clip')}, 'configuration checksum'),
        ({'population_counts': dict(meta['population_counts'], grid_checksum='wrong')}, 'grid checksums'),
        ({'status_codes': {'ok': 7}}, 'status code definitions'),
        ({'input_checksums': {}}, 'selected_genotypes'),
    ]:
        sidecar.write_text(json.dumps(dict(meta, **change)))
        _run(raw, alt, out, *opts, fail=error)
        assert not out.exists()
    sidecar.write_text(json.dumps(meta))
    _run(raw, alt, out, fail='Chromosome coverage')
    _run(raw, alt, out, *opts, '--chromosome', 2, fail='distinct')
    shutil.copyfile(alt / 'pair-0001.tsv', alt / 'other.tsv')
    shutil.copyfile(sidecar, alt / 'other.json')
    _run(raw, alt, out, *opts, fail='Duplicate chromosome')
    (alt / 'other.tsv').unlink()
    table = alt / 'pair-0001.tsv'
    original = table.read_text()
    table.write_text(original.replace('status_code', 'status_code\thudson_fst', 1))
    _run(raw, alt, out, *opts, fail='Duplicate column')
    for before, after, error in [('\tNorth_A\t', '\tSouth\t', 'population_a'), ('\tA\tG\t', '\tA\tGT\t', 'ALT')]:
        table.write_text(original.replace(before, after, 1))
        _run(raw, alt, out, *opts, fail=error)
    table.write_text(original)
    for value, code in [('NaN', '0'), ('inf', '0'), ('-inf', '0'), ('', '0'), ('1.0', '5'), ('inf', '5')]:
        lines = original.splitlines()
        fields = lines[1].split('\t')
        fields[-2:] = [value, code]
        lines[1] = '\t'.join(fields)
        table.write_text('\n'.join(lines) + '\n')
        _run(raw, alt, out, *opts, fail='Score disagrees with status_code')
        assert not out.exists()
    table.write_text(original)
    (alt / 'population-counts.npz').write_bytes(b'changed')
    _run(raw, alt, out, *opts, fail='checksum')
    assert not out.exists()


def test_consistent_background_across_chromosomes(tmp_path):
    root = tmp_path / 'inputs'
    root.mkdir()
    for chrom in ('1', '2'):
        work = tmp_path / chrom
        work.mkdir()
        _raw(work, chrom).rename(root / chrom)
    options = ('--chromosome', 1, '--chromosome', 2)
    _run(root, root, tmp_path / 'out', *options)
    rows = _rows(tmp_path / 'out/comparison.tsv')
    assert [(r['chromosome'], r['primary_selected']) for r in rows[:3]] == [('all', '120'), ('1', '60'), ('2', '60')]
    sidecar = root / '2/pair-0001.json'
    meta = json.loads(sidecar.read_text())
    for field, value in [('software_versions', dict(meta['software_versions'], exp_heatmap='incompatible')),
                         ('population_sizes', {'North_A': 2, 'West': 3}), ('scientific_config_hash', '0' * 64)]:
        sidecar.write_text(json.dumps({**meta, field: value}))
        _run(root, root, tmp_path / 'bad', *options, fail='Inconsistent')
        assert not (tmp_path / 'bad').exists()


def test_same_panel_different_calls_or_policies(tmp_path):
    raw = _raw(tmp_path, 'chr02')
    opts = ('--chromosome', 2)
    panel = tmp_path / 'panel.tsv'

    def compute(label, prepared, *extra):
        alt = tmp_path / label
        _invoke('compute', prepared, panel, '--assembly', 'GRCh38', '-t', 'hudson_fst',
                '-o', alt, '--no-log', *extra)
        return alt

    # Reuse the sample IDs and marker list, changing a single genotype.
    changed = tmp_path / 'different.vcf'
    changed.write_text((tmp_path / 'source.vcf').read_text().replace('1|1', '0|1', 1))
    _invoke('prepare', changed, '-o', tmp_path / 'different', '--no-log')
    alt = compute('changed', tmp_path / 'different')
    for flags in (opts, (*opts, '--allow-panel-change')):
        _run(raw, alt, tmp_path / 'out', *flags, fail='Different genotypes')
        assert not (tmp_path / 'out').exists()

    for key in ('qc_policy', 'relatedness_policy', 'population_label_source'):
        prov = tmp_path / 'policy.json'
        prov.write_text(json.dumps({key: 'another policy'}))
        alt = compute(key, tmp_path / 'prepared', '--provenance', prov)
        _run(raw, alt, tmp_path / 'out', *opts, fail=key)
        assert not (tmp_path / 'out').exists()

    clipped = compute('clipped', tmp_path / 'prepared', '--negative-fst', 'clip')
    msg = _run(raw, clipped, tmp_path / 'out', *opts)
    assert 'differences beyond the grid (negative_fst)' in msg
    report = json.loads((tmp_path / 'out/report.json').read_text())
    assert report['non_grid_differences'] == ['negative_fst']
    for arm in ('primary', 'sensitivity'):
        assert 'qc_policy' in report[arm] and 'relatedness_policy' in report[arm]
        entry = report[arm]['inputs']['2']
        assert entry['software_versions']['scikit_allel']
        assert entry['input_checksums']['prepared_vcf'] == sha256_file(tmp_path / 'source.vcf')
        assert len(entry['input_checksums']['selected_genotypes']) == 64


def test_explicit_panel_change(tmp_path):
    raw = _raw(tmp_path, '2')
    alt = tmp_path / 'alt'
    (tmp_path / 'small.tsv').write_text('sample\tpop\ns1\tNorth_A\ns3\tWest\ns4\tWest\n')
    _invoke('compute', tmp_path / 'prepared', tmp_path / 'small.tsv', '--assembly', 'GRCh38',
            '-t', 'hudson_fst', '-o', alt, '--no-log')
    _run(raw, alt, tmp_path / 'out', '--chromosome', 2, fail='--allow-panel-change')
    msg = _run(raw, alt, tmp_path / 'out', '--chromosome', 2, '--allow-panel-change')
    assert 'Sample manifests differ' in msg
    assert json.loads((tmp_path / 'out/report.json').read_text())['panel_changed']


def test_missing_chromosome_is_not_an_absent_hit():
    pair = dict(assembly='GRCh38', population_a='A', population_b='B')
    block = (np.array([2]), np.array([b'A']), np.array([b'C']), np.array([1.]), np.array([0]))
    primary = summarize({1: block, 2: block}, 'xpehh', **pair)
    with pytest.raises(InputError, match='chromosomes'):
        compare(primary, summarize({1: block}, 'xpehh', **pair))
    empty = tuple(a[:0] for a in block)
    other = summarize({1: block, 2: empty}, 'xpehh', **pair)
    rows = compare(primary, other)
    assert rows[0]['recovered'] == 1 and rows[0]['absent'] == 1
    for changes in (dict(assembly='GRCh37'), dict(population_a='B', population_b='A'), dict(population_b='C')):
        with pytest.raises(InputError, match='Incompatible'):
            compare(primary, summarize({1: block, 2: block}, 'xpehh', **dict(pair, **changes)))
    with pytest.raises(InputError, match='status'):
        summarize({1: (*block[:-1], np.array([8]))}, 'xpehh', **pair)


def test_decompose_files_and_default_compatibility(tmp_path):
    primary = _raw(tmp_path, 'chr2')
    other = tmp_path / 'filtered'
    _invoke('compute', tmp_path / 'prepared', tmp_path / 'panel.tsv', '--assembly', 'GRCh38',
            '-t', 'hudson_fst', '--grid-rule', 'uniform_maf', '--threshold', 0.2, '-o', other, '--no-log')
    basic, extra = tmp_path / 'basic', tmp_path / 'extra'
    _run(primary, other, basic, '--chromosome', 2)
    message = _run(primary, other, extra, '--chromosome', 2, '--decompose')
    assert 'shared background is smaller' in message
    old, new = [_rows(p / 'comparison.tsv') for p in (basic, extra)]
    assert 'kept_b' not in old[0]
    assert all(x.items() <= y.items() for x, y in zip(old, new, strict=True))
    assert new[0]['kept_b'] == new[0]['kept_k'] == '60'
    assert new[0]['exact_recovery'] == '1' and new[0]['kept_b2'] == ''
    assert (basic / 'leaders.tsv').read_bytes() == (extra / 'leaders.tsv').read_bytes()
    cutoffs = _rows(extra / 'cutoffs.tsv')
    assert {r['arm'] for r in cutoffs if r['unit'] == 'site'} == {'primary', 'sensitivity', 'A0', 'B', 'K'}
    assert {r['arm'] for r in cutoffs if r['unit'] == 'window'} == {'primary', 'sensitivity', 'A0', 'B', 'B2'}
    assert len(cutoffs) == 20
    info = json.loads((extra / 'report.json').read_text())
    assert info['decomposition_version'] == 1
    assert info['restricted_primary_support'] == ['site']
    assert info['grid_comparison'] == dict(focal_samples_changed=False, grid_rule_changed=True,
                                          defining_panel_changed=None, different_grid_checksums=[2])
    for name, digest in info['files'].items():
        assert sha256_file(extra / name) == digest


def test_distinguish_focal_samples_from_grid_defining_panel(tmp_path):
    _raw(tmp_path, '2')
    opts = ('--chromosome', 2, '--decompose')

    def make(name, members):
        panel = tmp_path / f'{name}.tsv'
        panel.write_text('sample\tpop\n' + members)
        dest = tmp_path / name
        _invoke('compute', tmp_path / 'prepared', panel, '--assembly', 'GRCh38', '-t', 'hudson_fst',
                '--grid-rule', 'uniform_maf', '-o', dest, '--no-log')
        return dest

    focal = 's1\tNorth_A\ns3\tWest\n'
    primary = make('first', focal)
    other = make('second', focal + 's2\tZ\n')
    swapped = make('swapped', 's2\tNorth_A\ns3\tWest\n')
    _run(primary, other, tmp_path / 'rejected', *opts, fail='--allow-panel-change')

    def compare_to(dest, label):
        out = tmp_path / label
        _run(primary, dest, out, *opts, '--allow-panel-change')
        return json.loads((out / 'report.json').read_text())

    report = compare_to(other, 'added')
    assert report['panel_changed']
    assert report['grid_comparison'] == dict(focal_samples_changed=False, defining_panel_changed=True,
                                            grid_rule_changed=False, different_grid_checksums=[])
    assert report['sensitivity']['grid_provenance']['defining_populations'] == ['North_A', 'West', 'Z']
    assert compare_to(swapped, 'changed')['grid_comparison']['focal_samples_changed']

    # Without the new declarations equal group sizes cannot establish sample identity.
    sidecar = other / 'pair-0001.json'
    meta = json.loads(sidecar.read_text())
    del meta['population_sample_checksums'], meta['grid_provenance']
    sidecar.write_text(json.dumps(meta))
    grid = compare_to(other, 'old')['grid_comparison']
    assert grid['focal_samples_changed'] is grid['defining_panel_changed'] is None
    for key in ('population_sample_checksums', 'grid_provenance'):
        sidecar.write_text(json.dumps(dict(meta, **{key: []})))
        _run(primary, other, tmp_path / 'failed', *opts, '--allow-panel-change', fail=key)
        assert not (tmp_path / 'failed').exists()


def test_delta_daf_raw_interchange(tmp_path):
    """Make a v2 raw fixture so reading signed scores requires no external reference."""
    import hashlib
    from exp_heatmap.vnext_io import scientific_hash

    raw = _raw(tmp_path, '2')
    counts = raw / 'population-counts.npz'
    with np.load(counts) as archive:
        arrays = dict(archive)
    orientation = np.ones(100, dtype='i1')
    orientation[0], orientation[1] = -1, 0
    np.savez_compressed(counts, **arrays, ancestral_orientation=orientation)
    sidecar = raw / 'pair-0001.json'
    m = json.loads(sidecar.read_text())
    m['statistic'] = m['settings']['statistic'] = 'delta_daf'
    del m['settings']['negative_fst']
    m['settings']['ancestral'] = {'source': 'INFO/AA'}
    m['population_counts']['sha256'] = sha256_file(counts)
    m['input_checksums']['ancestral_source'] = 'a' * 64
    m['ancestral_provenance'] = dict(sha256='a' * 64, orientation_sha256=hashlib.sha256(orientation).hexdigest())
    m['status_counts'].update(ok=99, masked=1)
    identity = {k: m[k] for k in ('assembly', 'dataset', 'dataset_release', 'individual_manifest_version',
                                  'manifest_checksum', 'qc_policy', 'relatedness_policy',
                                  'population_label_source', 'settings')}
    m['scientific_config_hash'] = scientific_hash(dict(identity, backend=m['software_versions']['scikit_allel']))
    sidecar.write_text(json.dumps(m))
    table = raw / 'pair-0001.tsv'
    rows = _rows(table)
    for i, r in enumerate(rows):
        del r['hudson_fst']
        r.update(delta_daf=[1, 'NaN'][i] if i < 2 else (-1 if i < 60 else -0.25),
                 status_code=int(i == 1) * 5, pair_polymorphic=1)

    def write():
        with table.open('w') as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0], delimiter='\t')
            writer.writeheader()
            writer.writerows(rows)

    write()
    args = ('compare-hits', raw, raw, '-t', 'delta_daf', '--population-a', 'North_A',
            '--population-b', 'West', '--decompose', '--chromosome', 2, '-o')
    out = tmp_path / 'out'
    _invoke(*args, out)
    assert {(r['tail'], r['primary_eligible'], r['kept_b']) for r in _rows(out / 'comparison.tsv')
            if r['percent'] == '1' and r['unit'] == 'site'} == {('lower', '99', '58'), ('upper', '99', '1')}
    rows[0]['pair_polymorphic'] = 0
    write()
    _invoke(*args, tmp_path / 'bad', fail='pair_polymorphic')
    assert not (tmp_path / 'bad').exists()

    # A finite, in-range score with the wrong sign would swap the two tails.
    rows[0].update(pair_polymorphic=1, delta_daf=-1)
    write()
    _invoke(*args, tmp_path / 'wrong', fail='allele counts or ancestral orientation')
    assert not (tmp_path / 'wrong').exists()
    rows[0]['delta_daf'] = 1
    write()

    # A second mask may exclude a known call. Unknown calls always have status 5.
    other = tmp_path / 'other'
    shutil.copytree(raw, other)
    rows[2].update(delta_daf='NaN', status_code=5)
    m['status_counts'].update(ok=98, masked=2)
    sidecar.write_text(json.dumps(m))
    write()
    basic = tmp_path / 'basic'
    _invoke(*(x for x in args if x != '--decompose'), basic)
    assert 'kept_k' not in _rows(basic / 'comparison.tsv')[0]
    assert _rows(basic / 'comparison.tsv')[0]['primary_eligible'] == '98'
    rows[1], rows[3] = dict(rows[1], delta_daf=-1, status_code=0), dict(rows[3], delta_daf='NaN', status_code=5)
    write()
    _invoke(*args, tmp_path / 'unmasked', fail='Ancestral masking')
    rows[1].update(delta_daf='NaN', status_code=5)
    rows[3].update(delta_daf=-1, status_code=0)

    # Both files can be internally consistent yet contradict a common source.
    orientation[0] = 1
    rows[0]['delta_daf'] = -1
    np.savez_compressed(counts, **arrays, ancestral_orientation=orientation)
    m['population_counts']['sha256'] = sha256_file(counts)
    m['ancestral_provenance']['orientation_sha256'] = hashlib.sha256(orientation).hexdigest()
    sidecar.write_text(json.dumps(m))
    write()
    changed = (args[0], raw, other, *args[3:])
    _invoke(*changed, tmp_path / 'conflict', fail='Conflicting ancestral orientation')
    assert not (tmp_path / 'conflict').exists()
    m['ancestral_provenance']['sha256'] = m['input_checksums']['ancestral_source'] = 'b' * 64
    sidecar.write_text(json.dumps(m))
    assert 'ancestral_orientation' in _invoke(*changed, tmp_path / 'different')
    report = json.loads((tmp_path / 'different/report.json').read_text())
    assert report['changed_ancestral_calls'] == {'2': 1}
