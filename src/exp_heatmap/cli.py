import click
from exp_heatmap.vnext_cli import normalize_cmd, run_compute, run_normalize, scientific_options
from exp_heatmap import __version__
from exp_heatmap.logging import setup_logging, get_logger, _finalize_log_file

CONTEXT_SETTINGS = dict(help_option_names=['-h', '--help'])
RANK_SCORE_CHOICES = ['directional', '2-tailed', 'ascending', 'descending']


POPULATIONS_HELP = (
    'Comma-separated population codes to plot, e.g. "GWD,MSL,ESN". Declares the expected '
    'panel, so a compute directory missing whole populations fails instead of silently '
    'rendering a smaller heatmap. Omit to infer the panel from the compute-output filenames.'
)


def _parse_populations(populations):
    """Turn a --populations value into the argument expected by the plotting API."""
    if populations is None:
        return "1000Genomes"

    codes = tuple(code.strip() for code in populations.split(",") if code.strip())
    if len(codes) < 2:
        raise click.UsageError("--populations needs at least two comma-separated population codes")

    duplicates = sorted({code for code in codes if codes.count(code) > 1})
    if duplicates:
        raise click.UsageError(f"--populations contains duplicate codes: {', '.join(duplicates)}")

    return codes

@click.group(help="ExP Heatmap - Population genetics visualization tool", epilog="For more information, see the documentation at:\nhttps://github.com/bioinfocz/exp_heatmap/", context_settings=CONTEXT_SETTINGS)
@click.version_option(__version__, '-v', '--version', prog_name='exp_heatmap')
def cli():
    pass


cli.add_command(normalize_cmd)


@cli.command(name='compare-hits', short_help='Compare pooled site and window hits across two raw runs',
             context_settings=CONTEXT_SETTINGS)
@click.argument('primary', type=click.Path(exists=True))
@click.argument('sensitivity', type=click.Path(exists=True))
@click.option('-t', '--statistic', type=click.Choice(['xpehh', 'xpnsl', 'hudson_fst', 'delta_daf']), required=True)
@click.option('--population-a', required=True, help='First population in the stored order.')
@click.option('--population-b', required=True, help='Second population in the stored order.')
@click.option('--chromosome', 'chromosomes', type=click.IntRange(1, 22), multiple=True,
              help='Repeat for an explicit diagnostic background. Default: autosomes 1-22.')
@click.option('--allow-panel-change', is_flag=True, help='Allow a deliberate change of sample manifest.')
@click.option('--decompose', is_flag=True,
              help='Track rescoring, competition at a fixed nominal count and list expansion. Keep full ties.')
@click.option('-o', '--out', required=True, type=click.Path(), help='New or empty report directory.')
def compare_hits_cmd(primary, sensitivity, statistic, population_a, population_b, chromosomes,
                     allow_panel_change, decompose, out):
    """Compare top 1% and 5% hits for the same ordered pair in two raw compute outputs.

    Supply two directories or raw pair TSVs. Rank each input across the entire
    background before counting hits by chromosome. Include ties at both cutoffs.
    """
    import sys
    from .hit_report import comparison_report

    try:
        report = comparison_report(primary, sensitivity, out, statistic=statistic, population_a=population_a,
                                   population_b=population_b, chromosomes=chromosomes or None,
                                   allow_panel_change=allow_panel_change, decompose=decompose, command=list(sys.argv))
    except (ValueError, OSError) as exc:
        raise click.ClickException(str(exc)) from exc
    if report['panel_changed']:
        click.echo('Sample manifests differ. Check the focal samples before interpreting recovery.', err=True)
    if decompose and report['grid_comparison']['focal_samples_changed']:
        click.echo('The focal samples changed. The comparison includes that effect.', err=True)
    if decompose and report['restricted_primary_support']:
        units = ', '.join(report['restricted_primary_support'])
        click.echo(f'The shared background is smaller than the primary background ({units}). '
                   'Compare primary with A0 in cutoffs.tsv before attributing losses to rescoring.', err=True)
    if report['non_grid_differences']:
        fields = ', '.join(report['non_grid_differences'])
        click.echo(f'Warning about differences beyond the grid ({fields}). See report.json for both runs.', err=True)
    for arm in ('primary', 'sensitivity'):
        for tail, split in report[arm]['preview_splits_tie'].items():
            if split:
                click.echo(f'{arm} {tail} preview ends inside a tie. Counts include the entire tie.', err=True)
    click.echo(f'Comparison written to {out}')


@cli.command(name='filter-vcf', short_help='Keep only biallelic SNP records', context_settings=CONTEXT_SETTINGS)
@click.argument('input_vcf', type=click.Path(exists=True, readable=True, dir_okay=False), required=True, metavar='<input_vcf>')
@click.option('-o', '--out', 'output', type=click.Path(), required=True, help='Output VCF path (.vcf or .vcf.gz)')
@click.option('--chrom', type=str, help='Optional chromosome name for region-scoped filtering')
@click.option('--start', type=int, help='Optional region start position (inclusive)')
@click.option('--end', type=int, help='Optional region end position (inclusive)')
@click.option('--no-log', is_flag=True, help='Disable logging to file')
@click.option('--verbose', is_flag=True, help='Show detailed debug output in console')
def filter_vcf_cmd(input_vcf, output, chrom, start, end, no_log, verbose):
    """
    <input_vcf>  PATH  Input VCF or VCF.GZ file
    """
    from exp_heatmap.vcf_utils import filter_biallelic_snp_vcf

    setup_logging("filter_vcf", log_to_file=not no_log, verbose=verbose)
    logger = get_logger(__name__)
    logger.info("Starting filter-vcf command...")

    if (start is None) != (end is None):
        raise click.UsageError("--start and --end must be provided together")
    if start is not None and end is not None and start > end:
        raise click.UsageError("--start must be less than or equal to --end")

    stats = filter_biallelic_snp_vcf(
        input_vcf,
        output,
        chromosome=chrom,
        start=start,
        end=end,
    )

    region_text = ""
    if chrom is not None or start is not None or end is not None:
        region_bits = []
        if chrom is not None:
            region_bits.append(str(chrom))
        if start is not None and end is not None:
            region_bits.append(f"{start}-{end}")
        region_text = f" for region {'/'.join(region_bits)}"

    logger.info(
        "Filtered VCF written to %s%s (%s kept / %s total records)",
        output,
        region_text,
        stats["kept_records"],
        stats["total_records"],
    )
    _finalize_log_file(logger)

@cli.command(name='full', short_help='Run the full pipeline', context_settings=CONTEXT_SETTINGS)
@click.argument('vcf_file', type=click.Path(exists=True, readable=True, dir_okay=False), required=True, metavar='<vcf_file>')
@click.argument('panel_file', type=click.Path(exists=True, readable=True, dir_okay=False), required=True, metavar='<panel_file>')
@click.option('-o', '--out', 'output', type=click.Path(), default='exp_heatmap', show_default=True, help='Prefix for all output files')
@click.option('-s', '--start', type=int, required=True, help='Start position for the displayed region.')
@click.option('-e', '--end', type=int, required=True, help='End position for the displayed region.')
@click.option('-t', '--test', type=click.Choice(['xpehh', 'xpnsl', 'delta_tajima_d', 'hudson_fst']), default='xpehh', show_default=True, help='Statistical test to compute')
@click.option('-c', '--chunked', is_flag=True, help='Use chunked array to avoid memory exhaustion')
@click.option('--title', type=str, help='Title of the heatmap')
@click.option('--cmap', type=str, default='Blues', show_default=True, help='Matplotlib colormap for heatmap visualization')
@click.option('--interactive', is_flag=True, help='Generate interactive HTML visualization')
@click.option('--rank-scores', type=click.Choice(RANK_SCORE_CHOICES), default='directional', show_default=True, help='Rank-score mode to visualize')
@click.option('--populations', type=str, default=None, help=POPULATIONS_HELP)
@click.option('--max-columns', type=int, help='Maximum rendered columns for wide regions; enables explicit downsampling for static or interactive output')
@click.option('--column-aggregation', type=click.Choice(['max', 'mean', 'median']), default='max', show_default=True, help='Aggregation used when static output is downsampled')
@click.option('--dpi', type=int, default=400, show_default=True, help='DPI for saved static figures')
@click.option('--no-log', is_flag=True, help='Disable logging to file')
@click.option('--verbose', is_flag=True, help='Show detailed debug output in console')
@scientific_options
def full_cmd(vcf_file, panel_file, output, start, end, test, chunked, title, cmap, interactive, rank_scores, populations, max_columns, column_aggregation, dpi, no_log, verbose, **options):
    from exp_heatmap.interactive import plot_interactive
    from exp_heatmap.plot import plot
    from exp_heatmap.prepare import prepare

    setup_logging("full", log_to_file=not no_log, verbose=verbose)
    logger = get_logger(__name__)
    logger.info("Starting full command...")

    population_selection = _parse_populations(populations)

    # Prepare
    zarr_dir = f"{output}_zarr"
    prepare(vcf_file, zarr_dir, assembly=options.get("assembly"))
    
    # Compute
    compute_dir = f"{output}_compute"
    run_compute(zarr_dir, panel_file, compute_dir, test, chunked, dict(options))
    if not options["legacy"]:
        normalized_dir = f"{output}_normalized"
        run_normalize(compute_dir, normalized_dir)
        compute_dir = normalized_dir
    
    # Plot
    plot_output = f"{output}_plot"
    if interactive:
        # Use interactive Plotly visualization
        colorscale=cmap if cmap != 'expheatmap' else 'Blues'
        plot_interactive(
            compute_dir,
            start,
            end,
            title,
            plot_output,
            rank_scores=rank_scores,
            populations=population_selection,
            colorscale=colorscale,
            max_columns=max_columns,
        )
    else:
        # Use static matplotlib visualization
        plot(
            compute_dir,
            start,
            end,
            title,
            plot_output,
            cmap,
            max_columns=max_columns,
            column_aggregation=column_aggregation,
            dpi=dpi,
            rank_scores=rank_scores,
            populations=population_selection,
        )
    
    _finalize_log_file(logger)

# prepare command
@cli.command(name='prepare', short_help='Convert VCF file to ZARR format', context_settings=CONTEXT_SETTINGS)
@click.argument('vcf_file', type=click.Path(exists=True, readable=True, dir_okay=False), required=True, metavar='<vcf_file>')
@click.option('-o', '--out', 'output', type=click.Path(), default='zarr_output', show_default=True, help='Directory for ZARR files')
@click.option('--no-log', is_flag=True, help='Disable logging to file')
@click.option('--verbose', is_flag=True, help='Show detailed debug output in console')
@click.option('--assembly', help='Record the genome assembly in the prepared Zarr.')
def prepare_cmd(vcf_file, output, no_log, verbose, assembly):
    """
    <vcf_file>  PATH  Recoded VCF file
    """
    from exp_heatmap.prepare import prepare

    setup_logging("prepare", log_to_file=not no_log, verbose=verbose)
    logger = get_logger(__name__)
    logger.info("Starting prepare command...")
    
    prepare(vcf_file, output, assembly=assembly)
    _finalize_log_file(logger)

# compute command
@cli.command(name='compute', short_help='Compute population genetics statistics', context_settings=CONTEXT_SETTINGS)
@click.argument('zarr_dir', type=click.Path(exists=True, readable=True, file_okay=False), required=True, metavar='<zarr_dir>')
@click.argument('panel_file', type=click.Path(exists=True, readable=True, dir_okay=False), required=True, metavar='<panel_file>')
@click.option('-o', '--out', 'output', type=click.Path(), default='output', show_default=True, help='Directory for output files')
@click.option('-t', '--test', type=click.Choice(['xpehh', 'xpnsl', 'delta_tajima_d', 'hudson_fst']), default='xpehh', show_default=True, help='Statistical test to compute')
@click.option('-c', '--chunked', is_flag=True, help='Use chunked array to avoid memory exhaustion')
@click.option('--no-log', is_flag=True, help='Disable logging to file')
@click.option('--verbose', is_flag=True, help='Show detailed debug output in console')
@scientific_options
def compute_cmd(zarr_dir, panel_file, output, test, chunked, no_log, verbose, **options):
    """
    <zarr_dir>  PATH  Directory with ZARR files from 'exp_heatmap prepare'
    <panel_file>  PATH  Population panel file
    """

    setup_logging("compute", log_to_file=not no_log, verbose=verbose)
    logger = get_logger(__name__)
    logger.info("Starting compute command...")
    
    run_compute(zarr_dir, panel_file, output, test, chunked, options)
    _finalize_log_file(logger)

# plot command
@cli.command(name='plot', short_help='Generate heatmap visualization', context_settings=CONTEXT_SETTINGS)
@click.argument('input_dir', type=click.Path(exists=True, file_okay=False), required=True, metavar='<input_dir>')
@click.option('-s', '--start', type=int, required=True, help='Start position for the displayed region.')
@click.option('-e', '--end', type=int, required=True, help='End position for the displayed region.')
@click.option('--chrom', type=str, default=None, help='Chromosome to plot when inputs span multiple chromosomes')
@click.option('-t', '--title', type=str, help='Title of the heatmap')
@click.option('-o', '--out', 'output', type=click.Path(), default='ExP_heatmap', show_default=True, help='The output heatmap')
@click.option('-c', '--cmap', type=str, default='Blues', show_default=True, help='Matplotlib colormap for heatmap visualization')
@click.option('--interactive', is_flag=True, help='Generate interactive HTML visualization')
@click.option('--rank-scores', type=click.Choice(RANK_SCORE_CHOICES), default='directional', show_default=True, help='Rank-score mode to visualize')
@click.option('--populations', type=str, default=None, help=POPULATIONS_HELP)
@click.option('--max-columns', type=int, help='Maximum rendered columns for wide regions; enables explicit downsampling for static or interactive output')
@click.option('--column-aggregation', type=click.Choice(['max', 'mean', 'median']), default='max', show_default=True, help='Aggregation used when static output is downsampled')
@click.option('--dpi', type=int, default=400, show_default=True, help='DPI for saved static figures')
@click.option('--no-log', is_flag=True, help='Disable logging to file')
@click.option('--verbose', is_flag=True, help='Show detailed debug output in console')

def plot_cmd(input_dir, start, end, chrom, title, output, cmap, interactive, rank_scores, populations, max_columns, column_aggregation, dpi, no_log, verbose):
    from exp_heatmap.interactive import plot_interactive
    from exp_heatmap.plot import plot

    """
    <input_dir>  PATH  Directory with TSV files from 'exp_heatmap compute' or 'exp_heatmap normalize'
    """
    setup_logging("plot", log_to_file=not no_log, verbose=verbose)
    logger = get_logger(__name__)
    logger.info("Starting plot command...")

    population_selection = _parse_populations(populations)
    chrom_kwargs = {"chrom": chrom} if chrom is not None else {}

    try:
        if interactive:
            # Use interactive Plotly visualization
            colorscale=cmap if cmap != 'expheatmap' else 'Blues'
            plot_interactive(
                input_dir,
                start,
                end,
                title,
                output,
                rank_scores=rank_scores,
                populations=population_selection,
                colorscale=colorscale,
                max_columns=max_columns,
                **chrom_kwargs,
            )
        else:
            # Use static matplotlib visualization
            plot(
                input_dir,
                start,
                end,
                title,
                output,
                cmap,
                max_columns=max_columns,
                column_aggregation=column_aggregation,
                dpi=dpi,
                rank_scores=rank_scores,
                populations=population_selection,
                **chrom_kwargs,
            )
    except ValueError as error:
        raise click.ClickException(str(error)) from error
    
    _finalize_log_file(logger)


@cli.command(name='summary', short_help='Summarize to superpopulation pairs', context_settings=CONTEXT_SETTINGS)
@click.argument('input_dir', type=click.Path(exists=True, file_okay=False), required=True, metavar='<input_dir>')
@click.option('-s', '--start', type=int, required=True, help='Start position for the displayed region.')
@click.option('-e', '--end', type=int, required=True, help='End position for the displayed region.')
@click.option('--chrom', type=str, default=None, help='Chromosome to summarize when inputs span multiple chromosomes')
@click.option('--superpopulations', 'superpopulations_file', type=click.Path(exists=True, readable=True, dir_okay=False), default=None, help='Optional JSON map or panel TSV assigning each exact population ID to a superpopulation group')
@click.option('-o', '--out', 'output', type=click.Path(), default='ExP_superpopulation_summary', show_default=True, help='Output prefix for summary files')
@click.option('-t', '--title', type=str, help='Title for the summary view')
@click.option('-c', '--cmap', type=str, default='Blues', show_default=True, help='Plotly colorscale for the interactive summary heatmap')
@click.option('--rank-scores', type=click.Choice(RANK_SCORE_CHOICES), default='directional', show_default=True, help='Rank-score mode to visualize')
@click.option('--agg-func', type=click.Choice(['mean', 'median', 'max', 'min']), default='mean', show_default=True, help='Aggregation used to collapse population pairs to superpopulation pairs')
@click.option('--max-columns', type=int, help='Maximum rendered columns for the interactive summary heatmap')
@click.option('--no-plot', is_flag=True, help='Only write the collapsed TSV without generating an HTML view')
@click.option('--no-log', is_flag=True, help='Disable logging to file')
@click.option('--verbose', is_flag=True, help='Show detailed debug output in console')
def summary_cmd(input_dir, start, end, chrom, superpopulations_file, output, title, cmap, rank_scores, agg_func, max_columns, no_plot, no_log, verbose):
    from exp_heatmap.plot import create_plot_input, load_superpopulation_mapping, summarize_by_superpopulation
    from exp_heatmap.interactive import plot_interactive_heatmap

    """
    <input_dir>  PATH  Directory with TSV files from 'exp_heatmap compute' or 'exp_heatmap normalize'
    """
    setup_logging("summary", log_to_file=not no_log, verbose=verbose)
    logger = get_logger(__name__)
    logger.info("Starting summary command...")

    chrom_kwargs = {"chrom": chrom} if chrom is not None else {}

    try:
        plot_input = create_plot_input(
            input_dir, start=start, end=end, rank_scores=rank_scores, **chrom_kwargs
        )
        summary_kwargs = {"agg_func": agg_func}
        if superpopulations_file is not None:
            summary_kwargs["superpopulations"] = load_superpopulation_mapping(superpopulations_file)
        summary_df = summarize_by_superpopulation(plot_input, **summary_kwargs)
        summary_path = f"{output}.tsv"
        summary_df.to_csv(summary_path, sep="\t")
        logger.info(f"Superpopulation summary written to {summary_path}")

        if not no_plot:
            plot_interactive_heatmap(
                summary_df,
                start=int(summary_df.columns[0]),
                end=int(summary_df.columns[-1]),
                title=title or f"Superpopulation summary ({agg_func})",
                output=output,
                colorscale=cmap,
                max_columns=max_columns,
                show_superpop_annotations=False,
            )
    except ValueError as error:
        raise click.ClickException(str(error)) from error

    _finalize_log_file(logger)


@cli.command(name='regions', short_help='Extract top-scoring genomic regions', context_settings=CONTEXT_SETTINGS)
@click.argument('input_dir', type=click.Path(exists=True, file_okay=False), required=True, metavar='<input_dir>')
@click.option('-s', '--start', type=int, required=True, help='Start position for the scanned region.')
@click.option('-e', '--end', type=int, required=True, help='End position for the scanned region.')
@click.option('--chrom', type=str, default=None, help='Chromosome to scan when inputs span multiple chromosomes')
@click.option('-o', '--out', 'output', type=click.Path(), default='ExP_top_regions.tsv', show_default=True, help='Output TSV path')
@click.option('--rank-scores', type=click.Choice(RANK_SCORE_CHOICES), default='directional', show_default=True, help='Rank-score mode to use before region extraction')
@click.option('--n-top', type=int, default=100, show_default=True, help='Number of top regions to report')
@click.option('--window-size', type=int, default=10000, show_default=True, help='Window size in base pairs')
@click.option('--min-gap', type=int, default=5000, show_default=True, help='Minimum spacing between reported centers')
@click.option('--no-log', is_flag=True, help='Disable logging to file')
@click.option('--verbose', is_flag=True, help='Show detailed debug output in console')
def regions_cmd(input_dir, start, end, chrom, output, rank_scores, n_top, window_size, min_gap, no_log, verbose):
    from exp_heatmap.plot import create_plot_input, extract_top_regions

    """
    <input_dir>  PATH  Directory with TSV files from 'exp_heatmap compute' or 'exp_heatmap normalize'
    """
    setup_logging("regions", log_to_file=not no_log, verbose=verbose)
    logger = get_logger(__name__)
    logger.info("Starting regions command...")

    chrom_kwargs = {"chrom": chrom} if chrom is not None else {}

    try:
        plot_input = create_plot_input(
            input_dir, start=start, end=end, rank_scores=rank_scores, **chrom_kwargs
        )
        top_regions = extract_top_regions(
            plot_input,
            n_top=n_top,
            window_size=window_size,
            min_gap=min_gap,
        )
        top_regions.to_csv(output, sep="\t", index=False)
        logger.info(f"Top regions written to {output}")
    except ValueError as error:
        raise click.ClickException(str(error)) from error

    _finalize_log_file(logger)


@cli.command(name='focus', short_help='Generate a population-focused interactive view', context_settings=CONTEXT_SETTINGS)
@click.argument('input_dir', type=click.Path(exists=True, file_okay=False), required=True, metavar='<input_dir>')
@click.option('-s', '--start', type=int, required=True, help='Start position for the displayed region.')
@click.option('-e', '--end', type=int, required=True, help='End position for the displayed region.')
@click.option('--chrom', type=str, default=None, help='Chromosome to display when inputs span multiple chromosomes')
@click.option('-p', '--population', 'focus_population', type=str, required=True, help='Population code to focus on')
@click.option('-o', '--out', 'output', type=click.Path(), default='ExP_population_focus', show_default=True, help='Output HTML prefix')
@click.option('-t', '--title', type=str, help='Title of the focus view')
@click.option('-c', '--cmap', type=str, default='Blues', show_default=True, help='Plotly colorscale for the interactive heatmap')
@click.option('--rank-scores', type=click.Choice(RANK_SCORE_CHOICES), default='directional', show_default=True, help='Rank-score mode to visualize')
@click.option('--max-columns', type=int, help='Maximum rendered columns for wide focus views')
@click.option('--no-log', is_flag=True, help='Disable logging to file')
@click.option('--verbose', is_flag=True, help='Show detailed debug output in console')
def focus_cmd(input_dir, start, end, chrom, focus_population, output, title, cmap, rank_scores, max_columns, no_log, verbose):
    from exp_heatmap.interactive import create_population_focus_view
    from exp_heatmap.plot import create_plot_input

    """
    <input_dir>  PATH  Directory with TSV files from 'exp_heatmap compute' or 'exp_heatmap normalize'
    """
    setup_logging("focus", log_to_file=not no_log, verbose=verbose)
    logger = get_logger(__name__)
    logger.info("Starting focus command...")

    chrom_kwargs = {"chrom": chrom} if chrom is not None else {}

    try:
        plot_input = create_plot_input(
            input_dir, start=start, end=end, rank_scores=rank_scores, **chrom_kwargs
        )
        create_population_focus_view(
            plot_input,
            focus_population=focus_population,
            start=int(plot_input.columns[0]),
            end=int(plot_input.columns[-1]),
            title=title,
            output=output,
            colorscale=cmap,
            max_columns=max_columns,
        )
    except ValueError as error:
        raise click.ClickException(str(error)) from error

    _finalize_log_file(logger)


@cli.command(name='compare', short_help='Generate an interactive side-by-side region comparison', context_settings=CONTEXT_SETTINGS)
@click.argument('input_dir', type=click.Path(exists=True, file_okay=False), required=True, metavar='<input_dir>')
@click.option('--start-1', type=int, required=True, help='Start position of the first region')
@click.option('--end-1', type=int, required=True, help='End position of the first region')
@click.option('--start-2', type=int, required=True, help='Start position of the second region')
@click.option('--end-2', type=int, required=True, help='End position of the second region')
@click.option('--chrom', type=str, default=None, help='Chromosome to compare when inputs span multiple chromosomes')
@click.option('-o', '--out', 'output', type=click.Path(), default='ExP_comparison', show_default=True, help='Output HTML prefix')
@click.option('-t', '--title', type=str, help='Title of the comparison view')
@click.option('-c', '--cmap', type=str, default='Blues', show_default=True, help='Plotly colorscale for the interactive heatmap')
@click.option('--rank-scores', type=click.Choice(RANK_SCORE_CHOICES), default='directional', show_default=True, help='Rank-score mode to visualize')
@click.option('--max-columns', type=int, help='Maximum rendered columns per region in the comparison view')
@click.option('--no-log', is_flag=True, help='Disable logging to file')
@click.option('--verbose', is_flag=True, help='Show detailed debug output in console')
def compare_cmd(input_dir, start_1, end_1, start_2, end_2, chrom, output, title, cmap, rank_scores, max_columns, no_log, verbose):
    from exp_heatmap.interactive import create_comparison_view
    from exp_heatmap.plot import create_plot_input

    """
    <input_dir>  PATH  Directory with TSV files from 'exp_heatmap compute' or 'exp_heatmap normalize'
    """
    setup_logging("compare", log_to_file=not no_log, verbose=verbose)
    logger = get_logger(__name__)
    logger.info("Starting compare command...")

    start = min(start_1, start_2)
    end = max(end_1, end_2)
    chrom_kwargs = {"chrom": chrom} if chrom is not None else {}

    try:
        plot_input = create_plot_input(
            input_dir, start=start, end=end, rank_scores=rank_scores, **chrom_kwargs
        )
        create_comparison_view(
            plot_input,
            region1=(start_1, end_1),
            region2=(start_2, end_2),
            title=title,
            output=output,
            colorscale=cmap,
            max_columns=max_columns,
        )
    except ValueError as error:
        raise click.ClickException(str(error)) from error

    _finalize_log_file(logger)

if __name__ == "__main__":
    cli()
