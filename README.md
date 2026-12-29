# threshold-qc-collector

Collects QC data from the [threshold](https://github.com/BCCDC-PHL/threshold) pipeline, and writes it as JSON files for a QC site.

It runs as a service, and is built on [qc-collector-core](https://github.com/BCCDC-PHL/qc-collector-core), which takes care of scanning, config reloading, logging and shutdown.

# Installation

```
conda create -n threshold-qc-collector "python>=3.12" pip
conda activate threshold-qc-collector
pip install .
```

# Usage

Copy `config_template.json`, edit the paths in it, then run:

```
threshold-qc-collector --config config.json
```

Add `--once` to run a single scan and then exit. To write logs to a file that's rotated daily, use `--log-file`. See
[qc-collector-core](https://github.com/BCCDC-PHL/qc-collector-core#behaviour) for the other arguments, and how errors are handled.

| Config | Description |
|---|---|
| `analysis_by_run_dir` | Directory with a subdirectory of analysis outputs for each sequencing run |
| `run_parent_dirs` | List of directories that contain sequencing run directories, for the run-level QC checks. Subdirectories aren't searched, so if there's one for each instrument or year, list them all (default: none) |
| `output_dir` | Directory to write the JSON files to |
| `scan_interval_seconds` | Time to wait between scans (default: 3600) |
| `excluded_runs_list` | Path to a file with one sequencing run ID per line. These aren't collected. Anything after a `#` or a comma is ignored |

# Inputs

A sequencing run is collected once its latest threshold analysis is complete:

```
<analysis_by_run_dir>/<SEQUENCING_RUN_ID>/threshold-v0.1-output/
├── analysis_complete.json                    # Written by the automation that runs the pipeline, not by threshold itself
├── by_project/<PROJECT_ID>/*multiqc_report.html   # Optional
├── run_info/provenance/run_provenance.yml    # For the pipeline version
└── summary/
    ├── failed_tasks.tsv
    ├── multiqc/multiqc_report.html
    ├── sample_summary.csv
    └── stage_tables/speccheck_checks.tsv     # Optional
```

The run-level QC check is made by other tools (eg. [auto-nanopore-run-qc-check](https://github.com/BCCDC-PHL/auto-nanopore-run-qc-check)), and read from:

```
<run_parent_dir>/<SEQUENCING_RUN_ID>/qc_check_complete.json
```

A sequencing run is still collected if it doesn't have one. Every scan looks for the ones that are missing, so it's added once it's available.
If a check is changed after it's been collected, reload the sequencing run (see below).

# Outputs

```
<output_dir>/
├── sequencing_runs.json                                        # Index of all sequencing runs that have been collected
├── library-qc/<SEQUENCING_RUN_ID>_library_qc.json              # All columns of sample_summary.csv, for each library
├── multiqc/<SEQUENCING_RUN_ID>_multiqc.html
├── multiqc/<SEQUENCING_RUN_ID>/<PROJECT_ID>_multiqc.html       # Only the libraries of that project
├── requests/                                                  # Requests to reload or delete a sequencing run
└── sequencing-run-summary/<SEQUENCING_RUN_ID>_summary.json     # That sequencing run's entry in the index
```

In the library QC, `sample` is renamed to `library_id`, and `NA` is `null`. Columns are treated as numbers based on the end of their names (eg. `_pct`),
so new ones are picked up automatically. See `NUMERIC_COLUMN_REGEX` in `parsers.py`.

Each library also has `assembly_checks`: every check that its assembly QC result is based on, including the ones that passed. For example:

```json
{"tool": "Quast", "metric": "N50", "operator": ">=", "source": "qualibact-v1.0", "status": "WARN", "value": 21500, "warn_cutoff": 23000, "fail_cutoff": 20000}
```

It's an empty list if none were made, and `null` if there's no `speccheck_checks.tsv`, which earlier versions of threshold didn't write.

Entries in the index look like this:

```json
{
  "run_id": "20240201_SH00123_0001_ASC2139476-SC3",
  "sequencer_type": "i100",
  "num_libraries": 96,
  "has_multiqc_report": true,
  "multiqc_project_ids": ["tb_genomics"],
  "pipeline_version": "0.1.0",
  "failed_tasks": [
    {"process": "SHOVILL", "tag": "SAMPLE-01", "exit_status": 1, "attempts": 2, "message": "ERROR: no reads"}
  ],
  "run_qc_check": {
    "checked_metrics": [
      {"metric": "ErrorRate", "threshold": 2.0, "pass_above_or_below": "below", "value": 0.4, "pass_fail": "PASS"}
    ],
    "overall_qc_pass_fail": "PASS"
  },
  "timestamp_collected": "2026-12-24T09:30:00-08:00"
}
```

`multiqc_project_ids` are the projects that have a MultiQC report of their own.

`run_qc_check` is `null` if there isn't one.

`failed_tasks` are the pipeline's tasks that failed and were skipped, so their results are missing from the library QC. `tag` is usually the library ID, but
not always: for `FETCH_REFERENCE_GENOME`, it's the genome's accession. `message` is the end of what the task printed, or `null` if there's none. It's an empty list if nothing failed, and `null` if that isn't known. If there's
no `failed_tasks.tsv`, they're found from `<SEQUENCING_RUN_ID>_threshold_trace.tsv`, which early versions of auto-threshold wrote instead.

## Which sequencing runs are in the index

The index is built from the files in `sequencing-run-summary`, not from what's found when scanning. So a sequencing run stays on the site once it's been
collected, even if it's then added to `excluded_runs_list`, its analysis directory is moved or deleted, or `analysis_by_run_dir` is changed.

Each sequencing run is only collected once, unless you ask for it to be collected again.

# Reloading or deleting a sequencing run

Run these with the same config as the running collector. There's no need to stop it, or to delete anything yourself.

To replace the data for a sequencing run (eg. after re-analyzing it):

```
threshold-qc-collector --config config.json --recollect <SEQUENCING_RUN_ID>
```

If its latest analysis isn't complete yet, the existing data stays on the site until it is.

To take a sequencing run off the site, and stop it from being collected again:

```
threshold-qc-collector --config config.json --delete <SEQUENCING_RUN_ID> --reason "Sample swap"
```

This lists what will be deleted, and asks for confirmation. To undo it, use `--recollect`.

Both accept several sequencing run IDs. The collector handles them within a few seconds if it's waiting for its next scan. You'll need permission to write
to `<output_dir>/requests/`. See [qc-collector-core](https://github.com/BCCDC-PHL/qc-collector-core#requests) for details.

# Running as a service

[`systemd/threshold-qc-collector.service`](systemd/threshold-qc-collector.service) runs the collector as a systemd user service. Check the paths in it, then install and start it:

```
mkdir -p ~/.config/systemd/user
cp systemd/threshold-qc-collector.service ~/.config/systemd/user/
systemctl --user daemon-reload
systemctl --user enable threshold-qc-collector
systemctl --user restart threshold-qc-collector
```

For the service to run while the user isn't logged in, lingering must be enabled for the user (`loginctl enable-linger`).

If the service exits with an error, it's restarted after a minute. If it's started 5 times within an hour, systemd gives up, and it stays in the `failed` state.
Once you've fixed the problem, start it again:

```
systemctl --user reset-failed threshold-qc-collector
systemctl --user start threshold-qc-collector
```

Starting or restarting the service yourself counts towards the limit too. If systemd refuses to start it, use `reset-failed`.

If the service fails before it can write to its log file (eg. because of a wrong path), run the `ExecStart` command by hand to see the error.

# Tests

```
python -m unittest
```
