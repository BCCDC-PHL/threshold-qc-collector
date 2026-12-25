"""
Run-level QC checks.

These aren't part of threshold. They're made by other tools soon after a sequencing run
finishes (eg. auto-nanopore-run-qc-check), and written to `qc_check_complete.json` in the
sequencing run directory. The format is the same for Illumina and nanopore.
"""
import logging

from pathlib import Path
from typing import Optional

import threshold_qc_collector.index as index
import threshold_qc_collector.parsers as parsers

from qc_collector_core import write_json_atomic
from threshold_qc_collector.config import Config

QC_CHECK_FILENAME = 'qc_check_complete.json'

log = logging.getLogger(__name__)


def find_run_qc_check(config: Config, sequencing_run_id: str) -> Optional[dict[str, object]]:
    """
    Find and parse the QC check of a sequencing run.

    :param config: Application config.
    :type config: Config
    :param sequencing_run_id: Sequencing run ID.
    :type sequencing_run_id: str
    :return: The QC check, or None if there isn't one that can be read (yet).
    :rtype: Optional[dict[str, object]]
    """
    for run_parent_dir in config.run_parent_dirs:
        path: Path = run_parent_dir / sequencing_run_id / QC_CHECK_FILENAME
        try:
            return parsers.parse_run_qc_check(path)
        except FileNotFoundError:
            continue
        except (OSError, ValueError):
            log.exception({"event_type": "parse_run_qc_check_failed", "sequencing_run_id": sequencing_run_id, "path": path})

    return None


def add_missing_run_qc_checks(config: Config) -> None:
    """
    Add QC checks to the summaries of sequencing runs that were collected without one, if there
    is one now. Sequencing runs are only collected once, so they'd never get it otherwise.

    :param config: Application config.
    :type config: Config
    :return: None
    :rtype: None
    """
    if not config.run_parent_dirs:
        return

    for summary in index.read_summaries(config):
        if summary.get('run_qc_check') is not None:
            continue
        sequencing_run_id = str(summary['run_id'])
        run_qc_check = find_run_qc_check(config, sequencing_run_id)
        if run_qc_check is not None:
            write_json_atomic(index.summary_path(config, sequencing_run_id), {**summary, 'run_qc_check': run_qc_check})
            log.info({"event_type": "run_qc_check_added", "sequencing_run_id": sequencing_run_id})
