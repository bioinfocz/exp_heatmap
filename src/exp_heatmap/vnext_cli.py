"""Command options shared by the standalone and full vNext pipelines."""

import json
from pathlib import Path
import sys

import click


def scientific_options(command):
    options = [
        click.option('--assembly', help='Genome assembly of the input, e.g. GRCh37. Also accepted in provenance JSON.'),
        click.option('--provenance', type=click.Path(exists=True, dir_okay=False), help='JSON describing the dataset, manifest, policies and input checksums.'),
        click.option('--legacy', is_flag=True, help='Reproduce v1.3.2 numerics and stored ranks in the new schema.'),
        click.option('--grid-rule', type=click.Choice(['none', 'legacy_alt_af', 'uniform_maf', 'union_maf', 'union_mac']), help='Integration grid. Defaults to uniform_maf for XP statistics and none for the other statistics.'),
        click.option('--threshold', type=float, default=.05, show_default=True, help='Strict allele-frequency cutoff for the selected frequency rule.'),
        click.option('--mac', type=click.IntRange(min=1), default=2, show_default=True, help='Inclusive minor-allele-count cutoff for union_mac.'),
        click.option('--min-haplotypes', type=click.IntRange(min=2), default=2, show_default=True, help='Minimum usable allele copies per population at a site. Choose the scientific floor per statistic.'),
        click.option('--map-pos', '--genetic-map', 'genetic_map', type=click.Path(exists=True, dir_okay=False), help='XP-EHH genetic map TSV with CHROM, POS and cM columns.'),
        click.option('--is-accessible', '--accessibility-bed', 'accessibility_bed', type=click.Path(exists=True, dir_okay=False), help='XP-EHH BED of accessible intervals (0-based, half-open).'),
        click.option('--min-ehh', type=click.FloatRange(0, 1), default=.05, show_default=True),
        click.option('--gap-scale', type=click.IntRange(min=0), default=20000, show_default=True, help='XP-EHH gap scale in bp. Zero disables scaling.'),
        click.option('--max-gap', type=click.IntRange(min=0), default=200000, show_default=True, help='XP-EHH maximum gap in bp. Zero disables the cutoff.'),
        click.option('--include-edges/--exclude-edges', default=False, show_default=True),
        click.option('--ancestral-fasta', type=click.Path(exists=True, dir_okay=False),
                     help='For delta_daf, use an ancestral FASTA on the input assembly instead of INFO/AA. Match contig IDs exactly.'),
        click.option('--ancestral-tsv', type=click.Path(exists=True, dir_okay=False),
                     help='For delta_daf, use CHROM, POS (one-based), REF, ALT, AA on the input assembly instead of INFO/AA.'),
        click.option('--ancestral-version', help='Required release identifier for an external ancestral FASTA or TSV. Only uppercase A/C/G/T matching REF or ALT are accepted.'),
        click.option('--ancestral-sha256', help='Verify the external ancestral file against this SHA-256 digest.'),
        click.option('--negative-fst', type=click.Choice(['keep', 'clip']), default='keep', show_default=True),
        click.option('--window-size', type=click.IntRange(min=1), default=13, show_default=True, help='SNPs per nonoverlapping delta Tajima D window.'),
        click.option('--threads/--no-threads', 'use_threads', default=True, show_default=True),
    ]
    for option in reversed(options):
        command = option(command)
    return command


def run_compute(zarr_dir, panel_file, output, test, chunked, options):
    from .vnext_compute import compute_raw
    path = options.pop('provenance')
    try:
        metadata = json.loads(Path(path).read_text(encoding='utf-8')) if path else {}
        if not isinstance(metadata, dict):
            raise ValueError('Provenance must be a JSON object')
        compute_raw(zarr_dir, panel_file, output, test, chunked=chunked, metadata=metadata,
                    command=list(sys.argv), **options)
    except (ValueError, OSError) as exc:
        raise click.ClickException(str(exc)) from exc


def run_normalize(inputs, output, methods=()):
    from .normalize import METHODS, normalize

    try:
        normalize(inputs, output, methods=methods or METHODS, command=list(sys.argv))
    except (ValueError, OSError) as exc:
        raise click.ClickException(str(exc)) from exc


@click.command(name='normalize', context_settings={'help_option_names': ['-h', '--help']})
@click.argument('inputs', nargs=-1, required=True, type=click.Path(exists=True))
@click.option('-o', '--out', required=True, type=click.Path(), help='New output directory.')
@click.option('--method', multiple=True, type=click.Choice(['empirical_rank_score', 'genome_wide_zscore']), help='Repeat to request both methods. Both are produced by default.')
@click.option('--no-log', is_flag=True, help='Disable the text log.')
@click.option('--verbose', is_flag=True, help='Show debug messages on the console.')
def normalize_cmd(inputs, out, method, no_log, verbose):
    """Normalize matching raw chromosome outputs against their combined background."""
    from .logging import _finalize_log_file, setup_logging

    logger = setup_logging('normalize', log_to_file=not no_log, verbose=verbose)
    run_normalize(inputs, out, method)
    _finalize_log_file(logger)
