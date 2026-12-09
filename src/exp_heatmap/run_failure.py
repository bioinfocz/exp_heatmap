"""Record failed compute and normalize attempts independently of staged results."""

import json
import logging
import os
import tempfile
import traceback
from contextlib import contextmanager, suppress
from datetime import datetime, timezone
from pathlib import Path
from uuid import uuid4

from .logging import get_log_file_path
from .vnext_io import InputError, run_provenance


logger = logging.getLogger(__name__)


def _publish_json(path, record):
    """Make only complete reports visible on the destination filesystem."""
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(mode='w', encoding='utf-8', dir=path.parent,
                                         prefix='.exp-failure-', delete=False) as stream:
            temporary = Path(stream.name)
            json.dump(record, stream, indent=2, allow_nan=False)
            stream.write('\n')
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temporary, path)
    finally:
        if temporary is not None:
            with suppress(OSError):
                temporary.unlink(missing_ok=True)


def _record_failure(destination, stage, command, context, error):
    run_id = uuid4().hex
    record = dict(schema_version=1, status='failed', run_id=run_id, stage=stage,
                  target_output=str(destination), **context,
                  exception_type=type(error).__name__, exception_message=str(error),
                  traceback=''.join(traceback.format_exception(type(error), error, error.__traceback__)),
                  log_file=get_log_file_path(), timestamp_utc=datetime.now(timezone.utc).isoformat())
    # Even an error collecting environment metadata should leave the diagnostic usable.
    try:
        record.update(run_provenance(command))
    except Exception:
        with suppress(Exception):
            logger.warning('Could not collect failure provenance', exc_info=True)
    destination.parent.mkdir(parents=True, exist_ok=True)
    attempt = destination.with_name(f'{destination.name}.{run_id}.failure.json')
    _publish_json(attempt, record)
    # The per-attempt copy survives concurrent failures. The conventional filename
    # points readers to the last failure even after a later attempt succeeds.
    latest = destination.with_name(f'{destination.name}.failure.json')
    if latest.is_symlink() or latest.exists() and not _is_failure_report(latest, destination):
        logger.warning('Failure recorded in %s; existing %s belongs to another file', attempt, latest)
        return
    _publish_json(latest, record)


def _is_failure_report(path, destination):
    if not path.is_file():
        return False
    try:
        record = json.loads(path.read_text(encoding='utf-8'))
    except (OSError, ValueError):
        return False
    return (isinstance(record, dict) and record.get('schema_version') == 1 and record.get('status') == 'failed' and
            record.get('target_output') == str(destination) and bool(record.get('run_id')))


@contextmanager
def report_failures(destination, stage, command, *, statistic=None):
    context = dict(statistic=statistic, chromosome=None, pair=None, input_shard=None)
    try:
        yield context
    except InputError:
        raise
    except Exception as error:
        # Diagnostics are best effort, including when a filesystem is full.
        # Neither the logger nor the report writer may replace the original error.
        with suppress(Exception):
            logger.exception('%s failed (statistic=%s, chromosome=%s, pair=%s, input=%s)',
                             stage, context['statistic'], context['chromosome'],
                             context['pair'], context['input_shard'])
        try:
            _record_failure(Path(destination).absolute(), stage, command, context, error)
        except Exception:
            with suppress(Exception):
                logger.warning('Could not save the %s failure record for %s', stage, destination, exc_info=True)
        raise
