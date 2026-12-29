import datetime
import logging
import os
import shutil

from pathlib import Path
from typing import Iterator, Optional

import threshold_qc_collector.index as index
import threshold_qc_collector.parsers as parsers
import threshold_qc_collector.run_qc as run_qc

from qc_collector_core import (
    SequencingRun,
    determine_instrument_type,
    find_latest_output,
    sequencing_run_id_sort_key,
    write_json_atomic,
)
from threshold_qc_collector.config import Config

THRESHOLD_OUTPUT_PATTERN = 'threshold-*-output'

log = logging.getLogger(__name__)


def create_output_dirs(config: Config) -> None:
    """
    Create output directories if they don't exist.

    :param config: Application config.
    :type config: Config
    :return: None
    :rtype: None
    """
    for name in ['library-qc', 'multiqc', index.SUMMARIES_DIRNAME]:
        os.makedirs(config.output_dir / name, exist_ok=True)


def before_collect(config: Config, sequencing_runs: list[SequencingRun]) -> None:
    """
    Prepare the output directory. The index is written here too, so that any sequencing
    runs whose data has been deleted are dropped from the site without waiting for the scan.
    Run QC checks that weren't available when a sequencing run was collected are added.

    :param config: Application config.
    :type config: Config
    :param sequencing_runs: The sequencing runs that this scan will collect. Not used for the index: see `index.py`.
    :type sequencing_runs: list[SequencingRun]
    :return: None
    :rtype: None
    """
    create_output_dirs(config)
    run_qc.add_missing_run_qc_checks(config)
    index.write_index(config)


def after_collect(config: Config, sequencing_runs: list[SequencingRun]) -> None:
    """
    Update the index, to include the sequencing runs that were just collected.

    :param config: Application config.
    :type config: Config
    :param sequencing_runs: The sequencing runs that this scan found. Not used for the index: see `index.py`.
    :type sequencing_runs: list[SequencingRun]
    :return: None
    :rtype: None
    """
    if sequencing_runs:
        index.write_index(config)


def library_qc_path(config: Config, sequencing_run_id: str) -> Path:
    return config.output_dir / 'library-qc' / f"{sequencing_run_id}_library_qc.json"


def multiqc_path(config: Config, sequencing_run_id: str) -> Path:
    return config.output_dir / 'multiqc' / f"{sequencing_run_id}_multiqc.html"


def project_multiqc_dir(config: Config, sequencing_run_id: str) -> Path:
    return config.output_dir / 'multiqc' / sequencing_run_id


def output_paths(config: Config, sequencing_run_id: str) -> list[Path]:
    """
    Get the paths of everything that we may have collected for a sequencing run, so that it can be deleted.
    If `collect_outputs` writes anything else, add it here too.

    :param config: Application config.
    :type config: Config
    :param sequencing_run_id: Sequencing run ID.
    :type sequencing_run_id: str
    :return: Paths. They may not all exist.
    :rtype: list[Path]
    """
    return [
        index.summary_path(config, sequencing_run_id),
        library_qc_path(config, sequencing_run_id),
        multiqc_path(config, sequencing_run_id),
        project_multiqc_dir(config, sequencing_run_id),
    ]


def can_collect(config: Config, sequencing_run_id: str) -> bool:
    """
    Check whether a sequencing run could be collected (again) now.

    :param config: Application config.
    :type config: Config
    :param sequencing_run_id: Sequencing run ID.
    :type sequencing_run_id: str
    :return: Whether its latest threshold analysis is complete.
    :rtype: bool
    """
    return is_analysis_complete(config.analysis_by_run_dir / sequencing_run_id)


def is_analysis_complete(analysis_directory: Path) -> bool:
    """
    Check whether the latest threshold analysis of a sequencing run is complete.

    :param analysis_directory: The sequencing run's analysis directory.
    :type analysis_directory: Path
    :return: Whether there's a threshold analysis, and it's complete.
    :rtype: bool
    """
    threshold_output_dir = find_latest_output(analysis_directory, THRESHOLD_OUTPUT_PATTERN)

    return threshold_output_dir is not None and (threshold_output_dir / 'analysis_complete.json').exists()


def scan(config: Config) -> Iterator[SequencingRun]:
    """
    Find all sequencing runs that have been analyzed with threshold but haven't been collected yet, in date order.

    :param config: Application config.
    :type config: Config
    :return: Sequencing runs that are ready to collect.
    :rtype: Iterator[SequencingRun]
    """
    with os.scandir(config.analysis_by_run_dir) as entries:
        subdirs = sorted(entries, key=lambda entry: sequencing_run_id_sort_key(entry.name))

    for subdir in subdirs:
        sequencing_run_id = subdir.name
        analysis_directory = config.analysis_by_run_dir / sequencing_run_id
        instrument_type = determine_instrument_type(sequencing_run_id)

        conditions_checked = {
            "is_directory": subdir.is_dir(),
            "matches_sequencing_run_id_format": instrument_type is not None,
            "not_excluded": sequencing_run_id not in config.excluded_sequencing_runs,
            "not_already_collected": not index.summary_path(config, sequencing_run_id).exists(),
        }
        # Only look inside the directories that we might collect, to keep scans quick.
        if all(conditions_checked.values()):
            conditions_checked["analysis_complete"] = is_analysis_complete(analysis_directory)

        if all(conditions_checked.values()):
            log.info({
                "event_type": "analysis_directory_found",
                "sequencing_run_id": sequencing_run_id,
                "analysis_directory_path": analysis_directory,
            })
            yield SequencingRun(
                sequencing_run_id=sequencing_run_id,
                analysis_directory=analysis_directory,
                instrument_type=instrument_type,
            )
        else:
            log.debug({
                "event_type": "directory_skipped",
                "analysis_directory_path": analysis_directory,
                "conditions_checked": conditions_checked,
            })


def collect_multiqc_report(config: Config, sequencing_run_id: str, threshold_output_dir: Path) -> bool:
    """
    Copy the MultiQC report for a sequencing run, if there is one.

    :param config: Application config.
    :type config: Config
    :param sequencing_run_id: Sequencing run ID.
    :type sequencing_run_id: str
    :param threshold_output_dir: Threshold output directory.
    :type threshold_output_dir: Path
    :return: Whether there is a report.
    :rtype: bool
    """
    src_file = threshold_output_dir / 'summary' / 'multiqc' / 'multiqc_report.html'
    dst_file = multiqc_path(config, sequencing_run_id)
    if not src_file.exists():
        log.warning({"event_type": "multiqc_report_not_found", "sequencing_run_id": sequencing_run_id, "path": src_file})
        return False

    copy_file_atomic(src_file, dst_file)

    return True


def collect_project_multiqc_reports(config: Config, sequencing_run_id: str, threshold_output_dir: Path) -> list[str]:
    """
    Copy the MultiQC report for each project in a sequencing run. There are none if threshold was run without
    grouping its reports by project, or no library has a project.

    :param config: Application config.
    :type config: Config
    :param sequencing_run_id: Sequencing run ID.
    :type sequencing_run_id: str
    :param threshold_output_dir: Threshold output directory.
    :type threshold_output_dir: Path
    :return: IDs of the projects that have a report, in alphabetical order.
    :rtype: list[str]
    """
    project_ids = []
    for project_dir in sorted((threshold_output_dir / 'by_project').glob('*/')):
        # The start of the name depends on the title that threshold was given. If there are several, use the latest.
        reports = sorted(project_dir.glob('*multiqc_report.html'), key=lambda path: path.stat().st_mtime)
        if not reports:
            log.warning({"event_type": "project_multiqc_report_not_found", "sequencing_run_id": sequencing_run_id, "path": project_dir})
            continue
        dst_dir = project_multiqc_dir(config, sequencing_run_id)
        dst_dir.mkdir(exist_ok=True)
        copy_file_atomic(reports[-1], dst_dir / f"{project_dir.name}_multiqc.html")
        project_ids.append(project_dir.name)

    return project_ids


def copy_file_atomic(src_file: Path, dst_file: Path) -> None:
    """
    Copy a file, then rename it, so that the site never serves part of one.

    :param src_file: File to copy.
    :type src_file: Path
    :param dst_file: Path to copy it to. Replaced if it exists.
    :type dst_file: Path
    :return: None
    :rtype: None
    """
    tmp_file = f"{dst_file}.tmp"
    shutil.copyfile(src_file, tmp_file)
    os.replace(tmp_file, dst_file)


def find_failed_tasks(sequencing_run_id: str, threshold_output_dir: Path) -> Optional[list[dict[str, object]]]:
    """
    Find the tasks that failed and were skipped, so their results are missing.

    Early versions of auto-threshold moved Nextflow's trace file, which stopped threshold from writing
    failed_tasks.tsv. For those analyses, they're found from the trace file instead.

    :param sequencing_run_id: Sequencing run ID.
    :type sequencing_run_id: str
    :param threshold_output_dir: Threshold output directory.
    :type threshold_output_dir: Path
    :return: Failed tasks, or None if it isn't known whether any failed.
    :rtype: Optional[list[dict[str, object]]]
    """
    for path, parse in [
        (threshold_output_dir / 'summary' / 'failed_tasks.tsv', parsers.parse_failed_tasks),
        (threshold_output_dir / f"{sequencing_run_id}_threshold_trace.tsv", parsers.parse_failed_tasks_from_trace),
    ]:
        try:
            return parse(path)
        except FileNotFoundError:
            continue
        except (OSError, ValueError):
            log.exception({"event_type": "parse_failed_tasks_failed", "sequencing_run_id": sequencing_run_id, "path": path})

    log.warning({"event_type": "failed_tasks_not_found", "sequencing_run_id": sequencing_run_id, "threshold_output_path": threshold_output_dir})
    return None


def add_assembly_checks(library_qc: list[dict[str, object]], sequencing_run_id: str, threshold_output_dir: Path) -> None:
    """
    Add `assembly_checks` to each library's QC: the assembly QC checks that were made, with their results. It's an empty
    list if none were, or None if that isn't known, because the analysis was done with an earlier version of threshold.

    :param library_qc: Library QC records, from `parsers.parse_sample_summary`. Modified in place.
    :type library_qc: list[dict[str, object]]
    :param sequencing_run_id: Sequencing run ID.
    :type sequencing_run_id: str
    :param threshold_output_dir: Threshold output directory.
    :type threshold_output_dir: Path
    :return: None
    :rtype: None
    """
    path = threshold_output_dir / 'summary' / 'stage_tables' / 'speccheck_checks.tsv'
    checks = None
    try:
        checks = parsers.parse_speccheck_checks(path)
    except FileNotFoundError:
        # Also if there were no assemblies to check
        log.debug({"event_type": "assembly_checks_not_found", "sequencing_run_id": sequencing_run_id, "path": path})
    except (OSError, ValueError):
        log.exception({"event_type": "parse_assembly_checks_failed", "sequencing_run_id": sequencing_run_id, "path": path})

    for library in library_qc:
        library['assembly_checks'] = None if checks is None else checks.get(library['library_id'], [])


def collect_outputs(config: Config, sequencing_run: SequencingRun) -> None:
    """
    Collect the threshold QC data for a sequencing run.

    The summary is written last. It puts the sequencing run on the site, and stops it from
    being collected again, so all of the other files must be there first.

    :param config: Application config.
    :type config: Config
    :param sequencing_run: The sequencing run.
    :type sequencing_run: SequencingRun
    :return: None
    :rtype: None
    """
    sequencing_run_id = sequencing_run.sequencing_run_id
    threshold_output_dir = find_latest_output(sequencing_run.analysis_directory, THRESHOLD_OUTPUT_PATTERN)
    sample_summary_path = threshold_output_dir / 'summary' / 'sample_summary.csv'

    library_qc = parsers.parse_sample_summary(sample_summary_path)
    if not library_qc:
        # Don't write anything, so that it's tried again on the next scan.
        log.warning({"event_type": "library_qc_not_found", "sequencing_run_id": sequencing_run_id, "path": sample_summary_path})
        return

    add_assembly_checks(library_qc, sequencing_run_id, threshold_output_dir)
    write_json_atomic(library_qc_path(config, sequencing_run_id), library_qc)
    has_multiqc_report = collect_multiqc_report(config, sequencing_run_id, threshold_output_dir)
    multiqc_project_ids = collect_project_multiqc_reports(config, sequencing_run_id, threshold_output_dir)

    write_json_atomic(index.summary_path(config, sequencing_run_id), {
        'run_id': sequencing_run_id,
        'sequencer_type': sequencing_run.sequencer_type,
        'num_libraries': len(library_qc),
        'has_multiqc_report': has_multiqc_report,
        'multiqc_project_ids': multiqc_project_ids,
        'pipeline_version': parsers.parse_pipeline_version(threshold_output_dir),
        'failed_tasks': find_failed_tasks(sequencing_run_id, threshold_output_dir),
        'run_qc_check': run_qc.find_run_qc_check(config, sequencing_run_id),
        'timestamp_collected': datetime.datetime.now().astimezone().isoformat(timespec='seconds'),
    })
    log.info({
        "event_type": "collect_outputs_complete",
        "sequencing_run_id": sequencing_run_id,
        "threshold_output_path": threshold_output_dir,
        "num_libraries": len(library_qc),
    })
