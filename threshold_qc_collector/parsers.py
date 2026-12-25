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
