"""
The index of sequencing runs that the site offers (`sequencing_runs.json`).

When a sequencing run is collected, a small summary of it is written to
`sequencing-run-summary/`. The index is built from those summaries, and never from
what a scan finds. So a sequencing run stays on the site once it's been collected,
even if it's later excluded, or its analysis directory is moved or deleted.
"""
import json
import logging

from pathlib import Path

from qc_collector_core import Config, sequencing_run_id_sort_key, write_json_atomic

SUMMARIES_DIRNAME = 'sequencing-run-summary'
SUMMARY_SUFFIX = '_summary.json'

log = logging.getLogger(__name__)


def summary_path(config: Config, sequencing_run_id: str) -> Path:
    """
    Path to the summary of a sequencing run. It only exists if the sequencing run has been collected.

    :param config: Application config.
    :type config: Config
    :param sequencing_run_id: Sequencing run ID.
    :type sequencing_run_id: str
    :return: Path to the summary.
    :rtype: Path
    """
    return config.output_dir / SUMMARIES_DIRNAME / f"{sequencing_run_id}{SUMMARY_SUFFIX}"


def read_summaries(config: Config) -> list[dict[str, object]]:
    """
    Read the summary of every sequencing run that has been collected, in date order.
    If one can't be read, that's logged and it's left out.

    :param config: Application config.
    :type config: Config
    :return: Summaries.
    :rtype: list[dict[str, object]]
    """
    summaries = []
    for path in (config.output_dir / SUMMARIES_DIRNAME).glob(f"*{SUMMARY_SUFFIX}"):
        try:
            with open(path, 'r') as f:
                summary = json.load(f)
            summaries.append((sequencing_run_id_sort_key(summary['run_id']), summary))
        except (OSError, ValueError, KeyError, TypeError):
            log.exception({"event_type": "read_sequencing_run_summary_failed", "path": path})

    return [summary for _, summary in sorted(summaries, key=lambda item: item[0])]


def write_index(config: Config) -> None:
    """
    Write the index of all sequencing runs that have been collected.

    :param config: Application config.
    :type config: Config
    :return: None
    :rtype: None
    """
    summaries = read_summaries(config)
    dst_file = config.output_dir / 'sequencing_runs.json'
    write_json_atomic(dst_file, summaries)
    log.info({"event_type": "write_sequencing_runs_file_complete", "dst_file": dst_file, "num_sequencing_runs": len(summaries)})
