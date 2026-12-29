import csv
import json
import logging
import math
import os
import re

from pathlib import Path
from typing import Optional

# Columns of sample_summary.csv that hold numbers. We go by the end of the name, so that
# metrics added to the pipeline later are recognized. Everything else (eg. sample and
# taxonomy IDs, which may look like numbers) is kept as text.
NUMERIC_COLUMN_REGEX = re.compile(r".*_(pct|x|bp|frac|bases|penalty|n_hits|n_contigs|complete|partial)")

log = logging.getLogger(__name__)


def parse_number(value: str) -> Optional[int | float]:
    """
    Parse a number.

    :param value: Text to parse.
    :type value: str
    :return: An int if possible, otherwise a float. None if it isn't a number that can be written as JSON (eg. 'nan').
    :rtype: Optional[int | float]
    """
    for type_ in (int, float):
        try:
            number = type_(value)
        except ValueError:
            continue
        return number if math.isfinite(number) else None

    return None


def parse_sample_summary(path: os.PathLike) -> list[dict[str, object]]:
    """
    Parse threshold's sample_summary.csv. All columns are kept, with their original names,
    except that `sample` is renamed to `library_id`.

    :param path: Path to sample_summary.csv
    :type path: os.PathLike
    :return: A record for each library. Values that are empty or 'NA' are None.
    :rtype: list[dict[str, object]]
    :raises ValueError: If there's no `sample` column, or a row is incomplete.
    """
    records = []
    with open(path, 'r', newline='') as f:
        reader = csv.DictReader(f)
        if 'sample' not in (reader.fieldnames or []):
            raise ValueError(f"No 'sample' column in {path}")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"Wrong number of fields on line {reader.line_num} of {path}")
            # Not converted to None, even if it's 'NA'
            record = {'library_id': row.pop('sample')}
            for column, value in row.items():
                if value in ('', 'NA'):
                    record[column] = None
                elif NUMERIC_COLUMN_REGEX.fullmatch(column):
                    record[column] = parse_number(value)
                    if record[column] is None:
                        log.warning({"event_type": "invalid_number", "path": path, "library_id": record['library_id'], "column": column, "value": value})
                else:
                    record[column] = value
            records.append(record)

    return records


def parse_speccheck_checks(path: os.PathLike) -> dict[str, list[dict[str, object]]]:
    """
    Parse threshold's speccheck_checks.tsv: every assembly QC check that was made, including the ones that passed.

    :param path: Path to speccheck_checks.tsv
    :type path: os.PathLike
    :return: Checks, by library ID. Keys: ['tool', 'metric', 'value', 'operator', 'warn_cutoff', 'fail_cutoff', 'source', 'status'].
             The value and cutoffs are numbers if they can be, otherwise text (eg. a species), or None.
    :rtype: dict[str, list[dict[str, object]]]
    :raises ValueError: If a column is missing, or a row is incomplete.
    """
    text_columns = ['tool', 'metric', 'operator', 'source', 'status']
    value_columns = ['value', 'warn_cutoff', 'fail_cutoff']
    checks = {}
    for row in _read_tsv(path, ['sample', *text_columns, *value_columns]):
        check = {column: row[column] for column in text_columns}
        for column in value_columns:
            number = parse_number(row[column])
            check[column] = number if number is not None else _none_if_missing(row[column])
        checks.setdefault(row['sample'], []).append(check)

    return checks


def _none_if_missing(value: str) -> Optional[str]:
    return None if value in ('', 'NA') else value


def parse_failed_tasks(path: os.PathLike) -> list[dict[str, object]]:
    """
    Parse threshold's failed_tasks.tsv: the tasks that failed and were skipped. The work directory isn't included.

    :param path: Path to failed_tasks.tsv
    :type path: os.PathLike
    :return: Failed tasks. Keys: ['process', 'tag', 'exit_status', 'attempts', 'message']. `tag` is usually the library ID.
             `message` is the end of what the task printed, or None if it's not known or there was nothing.
    :rtype: list[dict[str, object]]
    :raises ValueError: If a column is missing, or a row is incomplete.
    """
    return [_failed_task(row, exit_status=row['exit_status'], attempts=row['attempts'], message=row.get('message'))
            for row in _read_tsv(path, ['process', 'tag', 'exit_status', 'attempts'])]


def parse_failed_tasks_from_trace(path: os.PathLike) -> list[dict[str, object]]:
    """
    Get the tasks that failed and were skipped from Nextflow's trace file, in the same way that threshold does
    (see its `failed_tasks.nf`). A task that succeeded when it was retried isn't included.

    :param path: Path to the trace file.
    :type path: os.PathLike
    :return: Failed tasks, as from `parse_failed_tasks`.
    :rtype: list[dict[str, object]]
    :raises ValueError: If a column is missing, or a row is incomplete.
    """
    last_attempts = {}
    for row in _read_tsv(path, ['task_id', 'process', 'tag', 'name', 'status', 'exit', 'attempt']):
        previous = last_attempts.get(row['name'])
        if previous is None or int(row['task_id']) > int(previous['task_id']):
            last_attempts[row['name']] = row
    failed = [row for row in last_attempts.values() if row['status'] == 'FAILED']

    return [_failed_task(row, exit_status=row['exit'], attempts=row['attempt'])
            for row in sorted(failed, key=lambda row: (row['process'], row['tag']))]


def _read_tsv(path: os.PathLike, required_columns: list[str]) -> list[dict[str, str]]:
    with open(path, 'r', newline='') as f:
        reader = csv.DictReader(f, delimiter='\t', quoting=csv.QUOTE_NONE)
        missing = [column for column in required_columns if column not in (reader.fieldnames or [])]
        if missing:
            raise ValueError(f"Missing columns in {path}: {', '.join(missing)}")
        rows = list(reader)
    if any(None in row or None in row.values() for row in rows):
        raise ValueError(f"Wrong number of fields in {path}")

    return rows


def _failed_task(row: dict[str, str], exit_status: str, attempts: str, message: Optional[str] = None) -> dict[str, object]:
    return {
        # Without the names of the workflows that it's part of
        'process': row['process'].split(':')[-1],
        'tag': None if row['tag'] in ('', '-', 'NA') else row['tag'],
        # There's no exit status if the task was never started, or was lost.
        'exit_status': parse_number(exit_status),
        'attempts': parse_number(attempts),
        # Earlier versions of threshold didn't record it, and the trace file doesn't have it.
        'message': None if message in ('', 'NA') else message,
    }


def parse_run_qc_check(path: os.PathLike) -> dict[str, object]:
    """
    Parse the results of a run-level QC check (`qc_check_complete.json`).

    :param path: Path to the QC check.
    :type path: os.PathLike
    :return: The QC check. Keys: ['checked_metrics', 'overall_qc_pass_fail']
    :rtype: dict[str, object]
    :raises ValueError: If it isn't valid.
    """
    with open(path, 'r') as f:
        # NaN and Infinity aren't valid JSON, but Python reads and writes them. A web browser wouldn't be able to read the index.
        qc_check = json.load(f, parse_constant=lambda _: None)

    if not isinstance(qc_check, dict):
        raise ValueError(f"Not a JSON object: {path}")
    checked_metrics = qc_check.get('checked_metrics') or []
    if not isinstance(checked_metrics, list) or not all(isinstance(metric, dict) for metric in checked_metrics):
        raise ValueError(f"Invalid 'checked_metrics' in {path}")
    if not qc_check.get('overall_pass_fail'):
        raise ValueError(f"No 'overall_pass_fail' in {path}")

    return {
        'checked_metrics': checked_metrics,
        'overall_qc_pass_fail': qc_check['overall_pass_fail'],
    }


def parse_pipeline_version(threshold_output_dir: Path) -> Optional[str]:
    """
    Get the version of threshold that an analysis was run with, from its provenance file.

    :param threshold_output_dir: Threshold output directory.
    :type threshold_output_dir: Path
    :return: Pipeline version (eg. '0.1.0'), or None if it wasn't recorded.
    :rtype: Optional[str]
    """
    provenance_path = threshold_output_dir / 'run_info' / 'provenance' / 'run_provenance.yml'
    try:
        provenance = provenance_path.read_text()
    except FileNotFoundError:
        return None
    match = re.search(r"^[ -]*pipeline_version:\s*['\"]?([^'\"\s]+)", provenance, re.MULTILINE)

    return match.group(1) if match else None
