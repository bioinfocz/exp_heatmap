"""Align ancestral calls to a biallelic SNP grid without inferring ancestry from REF."""

from bisect import bisect_left
import csv
import gzip
import hashlib
from pathlib import Path

import numpy as np

from .vnext_io import InputError, input_data, sha256_file, validate_label


def _base(token):
    # Never truncate an indel or a list of candidates to its first letter.
    return token if len(token) == 1 and token.isascii() else '?'


def _info(data):
    if 'variants/AA' not in data.group:
        raise InputError('delta_daf needs VCF INFO/AA or an external ancestral FASTA or TSV')
    field = data.group['variants/AA']
    n = len(data.positions)
    if field.ndim not in (1, 2) or field.shape[0] != n or (field.ndim == 2 and not field.shape[1]):
        raise InputError('Expected one INFO/AA string per input variant')
    calls = np.empty(n, dtype='S1')
    digest = hashlib.sha256()
    with input_data('variants/AA'):
        for i in range(0, n, 65536):
            block = np.asarray(field[i:i + 65536]).astype(str)
            if block.ndim == 1:
                values = block.tolist()
            else:
                values = [','.join(row).rstrip(',') for row in block.tolist()]
            # VCF fields cannot contain newlines. Include the full annotations, in order.
            digest.update(('\n'.join(values) + '\n').encode('utf-8'))
            calls[i:i + len(values)] = [
                _base(v.partition('|')[0]) if ',' not in v else '?' for v in values
            ]
    return calls, digest.hexdigest()


def _fasta(stream, chrom, positions):
    sequence = bytearray()
    selected = found = False
    for line in stream:
        if line.startswith('>'):
            name = line[1:].split()
            if not name:
                raise InputError('Missing FASTA contig identifier')
            selected = name[0] == chrom
            if selected and found:
                raise InputError(f'Duplicate FASTA contig {chrom}')
            found |= selected
        elif selected:
            bases = line.strip()
            if len(bases.split()) > 1:
                raise InputError('Whitespace within an ancestral FASTA sequence')
            sequence.extend(bases.encode('ascii'))
    if not found or len(sequence) < positions[-1]:
        raise InputError(f'Ancestral FASTA must contain contig {chrom} through position {positions[-1]}')
    return np.frombuffer(sequence, dtype='S1')[positions - 1]


def _tsv(stream, chrom, positions, refs, alts):
    """Accept sparse, unordered rows. A split position requires the matching allele key."""
    reader = csv.reader(stream, delimiter='\t', quoting=csv.QUOTE_NONE)
    fields = next(reader, [])
    required = ('CHROM', 'POS', 'REF', 'ALT', 'AA')
    if not set(required).issubset(fields) or len(set(fields)) != len(fields):
        raise InputError('Ancestral TSV needs unique columns CHROM, POS, REF, ALT, AA')
    cols = [fields.index(k) for k in required]
    sites = positions.tolist()
    calls = np.full(len(sites), b'', dtype='S1')
    found = False
    for row in reader:
        if len(row) != len(fields):
            raise InputError(f'Invalid ancestral TSV row {reader.line_num}')
        contig, pos, ref, alt, aa = (row[j] for j in cols)
        if contig != chrom:
            continue
        found = True
        if (not pos.isdecimal() or int(pos) < 1 or len(ref) != 1 or len(alt) != 1
                or ref not in 'ACGT' or alt not in 'ACGT' or ref == alt):
            raise InputError(f'Invalid ancestral TSV marker at row {reader.line_num}')
        coordinate = int(pos)
        i = bisect_left(sites, coordinate)
        while i < len(sites) and sites[i] == coordinate:
            if refs[i] == ref.encode() and alts[i] == alt.encode():
                call = _base(aa).encode()
                # A conflicting second annotation cannot restore confidence.
                calls[i] = call if calls[i] in (b'', call) else b'?'
                break
            i += 1
    if not found:
        raise InputError(f'Ancestral TSV lacks contig {chrom}')
    return calls


def ancestral_calls(data, indices, *, fasta=None, tsv=None, version=None, expected_sha256=None):
    """Return +1 for ancestral REF, -1 for ancestral ALT and 0 for unknown ancestry."""
    if fasta and tsv:
        raise InputError('Choose one ancestral source, FASTA or TSV')
    path = fasta or tsv
    if path:
        validate_label(version, 'ancestral version (--ancestral-version)')
        source = 'FASTA' if fasta else 'TSV'
        with input_data(path):
            sha = sha256_file(path)
            if expected_sha256 is not None and str(expected_sha256).lower() != sha:
                raise InputError('Ancestral file SHA-256 does not match --ancestral-sha256')
            opener = gzip.open if Path(path).suffix == '.gz' else open
            with opener(path, 'rt', encoding='ascii') as stream:
                if fasta:
                    calls = _fasta(stream, data.chromosome, data.positions)
                else:
                    calls = _tsv(stream, data.chromosome, data.positions, data.refs, data.alts)
        scope = 'external file bytes'
    else:
        if version is not None or expected_sha256 is not None:
            raise InputError('Ancestral version and file checksum options require a FASTA or TSV')
        source = 'INFO/AA'
        calls, sha = _info(data)
        scope = 'prepared INFO/AA per input row in order, UTF-8 with LF'
    calls = calls[indices]
    ref, alt = calls == data.refs[indices], calls == data.alts[indices]
    orientation = ref.astype('i1') - alt.astype('i1')
    high = np.isin(calls, np.array(list('ACGT'), dtype='S1'))
    low = np.isin(calls, np.array(list('acgt'), dtype='S1'))
    counts = dict(ancestral_ref=int(ref.sum()), ancestral_alt=int(alt.sum()),
                  allele_mismatch=int((high & ~(ref | alt)).sum()), lowercase=int(low.sum()),
                  missing_or_ambiguous=int((~(high | low)).sum()))
    settings = dict(source=source, version=version, policy='single uppercase A/C/G/T matching REF or ALT',
                    info_token='before first |' if not path else None)
    audit = dict(sha256=sha, sha256_scope=scope, selected_site_counts=counts,
                 orientation_sha256=hashlib.sha256(orientation).hexdigest(),
                 orientation_encoding='int8 in grid order, +1 ancestral REF, -1 ancestral ALT, 0 masked')
    return orientation, settings, audit
