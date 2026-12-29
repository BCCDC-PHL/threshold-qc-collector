import json
import logging
import shutil
import subprocess
import sys
import tempfile
import unittest

from pathlib import Path

import threshold_qc_collector.parsers as parsers

MISEQ = '240101_M00123_0001_000000000-ABCDE'
I100 = '20240201_SH00123_0001_ASC2139476-SC3'
GRIDION = '20240401_1200_X1_FAX12345_abcdef12'

SAMPLE_SUMMARY = 'sample,platform,raw_bases,naive_raw_depth_x\nS1,illumina,57000,1.629\nS2,illumina,NA,\n'


class CollectorTestCase(unittest.TestCase):
    """
    Sets up empty directories and a config, and runs the collector as a separate process.
    """
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = Path(tmp.name)
        self.analysis_by_run_dir = self.dir / 'analysis'
        self.output_dir = self.dir / 'output'
        self.analysis_by_run_dir.mkdir()
        self.exclude()
        self.write_config(self.analysis_by_run_dir)

    def write(self, path, text):
        path = self.dir / path
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)

    def write_config(self, analysis_by_run_dir):
        self.write('config.json', json.dumps({
            'analysis_by_run_dir': str(analysis_by_run_dir),
            'excluded_runs_list': str(self.dir / 'excluded.csv'),
            'output_dir': str(self.output_dir),
            'run_parent_dirs': [str(self.dir / 'runs' / 'empty'), str(self.dir / 'runs' / 'a')],
        }))

    def exclude(self, *sequencing_run_ids):
        self.write('excluded.csv', '\n'.join(sequencing_run_ids))

    def add_analysis(self, sequencing_run_id, version='v0.1', complete=True, sample_summary=SAMPLE_SUMMARY, multiqc='report'):
        outdir = f'analysis/{sequencing_run_id}/threshold-{version}-output'
        self.write(f'{outdir}/run_info/provenance/run_provenance.yml',
                   f"- pipeline_name: BCCDC-PHL/threshold\n  pipeline_version: {version[1:]}.0\n- process_name: MULTIQC\n")
        if sample_summary is not None:
            self.write(f'{outdir}/summary/sample_summary.csv', sample_summary)
        if multiqc is not None:
            self.write(f'{outdir}/summary/multiqc/multiqc_report.html', multiqc)
        if complete:
            self.write(f'{outdir}/analysis_complete.json', '{}')

    def add_run_qc_check(self, sequencing_run_id, text='{"overall_pass_fail": "PASS"}'):
        self.write(f'runs/a/{sequencing_run_id}/qc_check_complete.json', text)

    def collect(self, status=0):
        """
        Run a single scan, and return the types of all events logged.
        """
        result = subprocess.run(
            [sys.executable, '-m', 'threshold_qc_collector', '--config', self.dir / 'config.json', '--once'],
            stderr=subprocess.PIPE, text=True, timeout=30)
        self.assertEqual(status, result.returncode, result.stderr)
        return [json.loads(line)['message']['event_type'] for line in result.stderr.splitlines()]

    def read(self, path):
        return json.loads((self.output_dir / path).read_text())

    def index(self):
        return [entry['run_id'] for entry in self.read('sequencing_runs.json')]


class TestIndex(CollectorTestCase):
    """
    Once a sequencing run has been collected, it must stay on the site, whatever later scans find.
    """
    def setUp(self):
        super().setUp()
        for sequencing_run_id in [GRIDION, I100, MISEQ]:
            self.add_analysis(sequencing_run_id)
        self.collect()
        self.collected = self.read('sequencing_runs.json')

    def test_all_collected_sequencing_runs_are_listed_in_date_order(self):
        self.assertEqual([MISEQ, I100, GRIDION], self.index())

    def test_unchanged_by_another_scan(self):
        self.assertNotIn('collect_outputs_complete', self.collect())
        self.assertEqual(self.collected, self.read('sequencing_runs.json'))

    def test_excluded_after_collection(self):
        self.exclude(MISEQ, I100)
        self.collect()
        self.assertEqual(self.collected, self.read('sequencing_runs.json'))

    def test_analysis_directory_deleted(self):
        shutil.rmtree(self.analysis_by_run_dir / MISEQ)
        self.collect()
        self.assertEqual(self.collected, self.read('sequencing_runs.json'))

    def test_scanning_a_different_directory(self):
        later = '240501_M00123_0002_000000000-ABCDF'
        self.add_analysis(later)
        (self.dir / 'new').mkdir()
        (self.analysis_by_run_dir / later).rename(self.dir / 'new' / later)
        self.write_config(self.dir / 'new')
        self.collect()
        self.assertEqual([MISEQ, I100, GRIDION, later], self.index())

    def test_analysis_directory_unavailable(self):
        self.write_config(self.dir / 'missing')
        self.assertEqual('scan_failed', self.collect(status=1)[-1])
        self.assertEqual(self.collected, self.read('sequencing_runs.json'))

    def test_deleting_the_summary_removes_it_from_the_site(self):
        self.exclude(MISEQ)
        (self.output_dir / 'sequencing-run-summary' / f'{MISEQ}_summary.json').unlink()
        self.collect()
        self.assertEqual([I100, GRIDION], self.index())

    def test_unreadable_summary_does_not_affect_others(self):
        (self.output_dir / 'sequencing-run-summary' / f'{MISEQ}_summary.json').write_text('{')
        self.assertIn('read_sequencing_run_summary_failed', self.collect())
        self.assertEqual([I100, GRIDION], self.index())


class TestRequests(CollectorTestCase):
    def setUp(self):
        super().setUp()
        for sequencing_run_id in [I100, MISEQ]:
            self.add_analysis(sequencing_run_id)
            self.write(f'analysis/{sequencing_run_id}/threshold-v0.1-output/by_project/p/project_id-p_multiqc_report.html', 'report')
        self.collect()

    def request(self, *args):
        subprocess.run(
            [sys.executable, '-m', 'threshold_qc_collector', '--config', self.dir / 'config.json', *args],
            stdout=subprocess.PIPE, timeout=30, check=True)

    def pipeline_versions(self):
        return {entry['run_id']: entry['pipeline_version'] for entry in self.read('sequencing_runs.json')}

    def test_recollect_after_reanalysis(self):
        for sequencing_run_id in [I100, MISEQ]:
            self.add_analysis(sequencing_run_id, version='v0.2', complete=False)
        self.request('--recollect', MISEQ)
        self.collect()
        self.assertEqual({MISEQ: '0.1.0', I100: '0.1.0'}, self.pipeline_versions())

        self.add_analysis(MISEQ, version='v0.2')
        self.collect()
        self.assertEqual({MISEQ: '0.2.0', I100: '0.1.0'}, self.pipeline_versions())

    def test_delete_removes_every_file(self):
        self.request('--delete', MISEQ, '--yes')
        self.collect()
        self.assertEqual([I100], self.index())
        remaining = [path.name for path in self.output_dir.rglob(f'*{MISEQ}*')]
        self.assertEqual([f'{MISEQ}_delete.json'], remaining)


class TestCollect(CollectorTestCase):
    def test_outputs(self):
        self.add_analysis(GRIDION)
        self.collect()
        self.assertEqual([
            {'library_id': 'S1', 'platform': 'illumina', 'raw_bases': 57000, 'naive_raw_depth_x': 1.629, 'assembly_checks': None},
            {'library_id': 'S2', 'platform': 'illumina', 'raw_bases': None, 'naive_raw_depth_x': None, 'assembly_checks': None},
        ], self.read(f'library-qc/{GRIDION}_library_qc.json'))
        self.assertEqual('report', (self.output_dir / 'multiqc' / f'{GRIDION}_multiqc.html').read_text())
        entry = self.read('sequencing_runs.json')[0]
        self.assertTrue(entry.pop('timestamp_collected'))
        self.assertEqual({
            'run_id': GRIDION,
            'sequencer_type': 'nanopore',
            'num_libraries': 2,
            'has_multiqc_report': True,
            'multiqc_project_ids': [],
            'pipeline_version': '0.1.0',
            'failed_tasks': None,
            'run_qc_check': None,
        }, entry)

    def test_not_ready(self):
        self.add_analysis(MISEQ, complete=False)
        self.add_analysis(I100)
        self.add_analysis(I100, version='v0.10', complete=False)
        self.exclude(GRIDION)
        self.add_analysis(GRIDION)
        self.add_analysis(MISEQ + '_old')
        (self.analysis_by_run_dir / '240102_M00123_0002_000000000-ABCDF').mkdir()
        self.collect()
        self.assertEqual([], self.index())

    def test_latest_version_is_collected(self):
        self.add_analysis(MISEQ, version='v0.9')
        self.add_analysis(MISEQ, version='v0.10')
        self.collect()
        self.assertEqual('0.10.0', self.read('sequencing_runs.json')[0]['pipeline_version'])

    def test_failures_are_retried_and_do_not_affect_others(self):
        self.add_analysis(MISEQ, sample_summary=None)
        self.add_analysis(I100, sample_summary='sample\n')
        self.add_analysis(GRIDION)
        events = self.collect()
        self.assertIn('collect_outputs_failed', events)
        self.assertIn('library_qc_not_found', events)
        self.assertEqual([GRIDION], self.index())

        self.add_analysis(MISEQ)
        self.add_analysis(I100)
        self.collect()
        self.assertEqual([MISEQ, I100, GRIDION], self.index())

    def test_project_multiqc_reports(self):
        self.add_analysis(MISEQ)
        by_project = f'analysis/{MISEQ}/threshold-v0.1-output/by_project'
        self.write(f'{by_project}/tb.genomics-1/project_id-tb.genomics-1_multiqc_report.html', 'tb report')
        self.write(f'{by_project}/stec/A-title-project_id-stec_multiqc_report.html', 'stec report')
        self.write(f'{by_project}/no_report/sample_summary.csv', '')
        self.assertIn('project_multiqc_report_not_found', self.collect())
        self.assertEqual(['stec', 'tb.genomics-1'], self.read('sequencing_runs.json')[0]['multiqc_project_ids'])
        reports = {path.name: path.read_text() for path in (self.output_dir / 'multiqc' / MISEQ).iterdir()}
        self.assertEqual({'stec_multiqc.html': 'stec report', 'tb.genomics-1_multiqc.html': 'tb report'}, reports)

    def test_missing_multiqc_report(self):
        self.add_analysis(MISEQ, multiqc=None)
        self.assertIn('multiqc_report_not_found', self.collect())
        self.assertFalse(self.read('sequencing_runs.json')[0]['has_multiqc_report'])


class TestFailedTasks(CollectorTestCase):
    HEADER = 'process\ttag\texit_status\tattempts\twork_dir\n'
    TRACE_HEADER = 'task_id\thash\tprocess\ttag\tname\tstatus\texit\tattempt\n'

    def setUp(self):
        super().setUp()
        self.add_analysis(MISEQ)
        self.outdir = f'analysis/{MISEQ}/threshold-v0.1-output'

    def failed_tasks(self):
        self.events = self.collect()
        return self.read('sequencing_runs.json')[0]['failed_tasks']

    def test_collected(self):
        self.write(f'{self.outdir}/summary/failed_tasks.tsv', self.HEADER + 'SHOVILL\t007\t1\t2\t/work/a\nMULTIQC\tNA\t-\t1\t/work/b\n')
        self.assertEqual([
            {'process': 'SHOVILL', 'tag': '007', 'exit_status': 1, 'attempts': 2, 'message': None},
            {'process': 'MULTIQC', 'tag': None, 'exit_status': None, 'attempts': 1, 'message': None},
        ], self.failed_tasks())

    def test_messages(self):
        header = self.HEADER.rstrip('\n') + '\tmessage\tlog_file\n'
        self.write(f'{self.outdir}/summary/failed_tasks.tsv',
                   header + 'SHOVILL\tS1\t1\t2\t/work/a\tLoading | ERROR: "reads" is empty\tSHOVILL.S1.log\nFASTP\tS1\t137\t3\t/work/b\tNA\tNA\n')
        self.assertEqual(['Loading | ERROR: "reads" is empty', None], [task['message'] for task in self.failed_tasks()])

    def test_none_failed(self):
        self.write(f'{self.outdir}/summary/failed_tasks.tsv', self.HEADER)
        self.assertEqual([], self.failed_tasks())

    def test_unknown(self):
        self.assertIsNone(self.failed_tasks())
        self.assertIn('failed_tasks_not_found', self.events)

    def test_from_trace(self):
        self.write(f'{self.outdir}/{MISEQ}_threshold_trace.tsv', self.TRACE_HEADER + (
            '10\ta\tA:B:SHOVILL\tS2\tA:B:SHOVILL (S2)\tFAILED\t1\t2\n'
            '9\tb\tA:B:SHOVILL\tS2\tA:B:SHOVILL (S2)\tFAILED\t1\t1\n'
            '3\tc\tA:B:SHOVILL\tS1\tA:B:SHOVILL (S1)\tFAILED\t137\t1\n'
            '11\td\tA:B:SHOVILL\tS1\tA:B:SHOVILL (S1)\tCOMPLETED\t0\t2\n'
            '4\te\tA:FASTP\t"S3\tA:FASTP ("S3)\tCOMPLETED\t0\t1\n'))
        self.assertEqual([{'process': 'SHOVILL', 'tag': 'S2', 'exit_status': 1, 'attempts': 2, 'message': None}], self.failed_tasks())

    def test_invalid_file_does_not_prevent_collection(self):
        self.write(f'{self.outdir}/summary/failed_tasks.tsv', 'process\ttag\n')
        self.assertIsNone(self.failed_tasks())
        self.assertIn('parse_failed_tasks_failed', self.events)


class TestAssemblyChecks(CollectorTestCase):
    PATH = f'analysis/{MISEQ}/threshold-v0.1-output/summary/stage_tables/speccheck_checks.tsv'

    def setUp(self):
        super().setUp()
        self.add_analysis(MISEQ)

    def assembly_checks(self):
        self.events = self.collect()
        return [library['assembly_checks'] for library in self.read(f'library-qc/{MISEQ}_library_qc.json')]

    def test_checks_are_added_to_their_library(self):
        self.write(self.PATH, 'sample\ttool\tmetric\tvalue\toperator\twarn_cutoff\tfail_cutoff\tsource\tstatus\n'
                              'S1\tQuast\tN50\t21500\t>=\t23000\t20000\tqualibact-v1.0\tWARN\n'
                              'S1\tSylph\tspecies_name\tNA\tregex\tNA\t^Escherichia coli\tcustom\tNOT_EVALUATED\n')
        self.assertEqual([[
            {'tool': 'Quast', 'metric': 'N50', 'operator': '>=', 'source': 'qualibact-v1.0', 'status': 'WARN',
             'value': 21500, 'warn_cutoff': 23000, 'fail_cutoff': 20000},
            {'tool': 'Sylph', 'metric': 'species_name', 'operator': 'regex', 'source': 'custom', 'status': 'NOT_EVALUATED',
             'value': None, 'warn_cutoff': None, 'fail_cutoff': '^Escherichia coli'},
        ], []], self.assembly_checks())

    def test_invalid_file_does_not_stop_collection(self):
        self.write(self.PATH, 'sample\ttool\n')
        self.assertEqual([None, None], self.assembly_checks())
        self.assertIn('parse_assembly_checks_failed', self.events)


class TestRunQcCheck(CollectorTestCase):
    def setUp(self):
        super().setUp()
        self.add_analysis(MISEQ)

    def run_qc_check(self):
        return self.read('sequencing_runs.json')[0]['run_qc_check']

    def test_collected(self):
        metric = {'metric': 'ErrorRate', 'threshold': 2.0, 'pass_above_or_below': 'below', 'value': 3.1, 'pass_fail': 'FAIL'}
        self.add_run_qc_check(MISEQ, json.dumps({'checked_metrics': [metric], 'overall_pass_fail': 'FAIL', 'sequencing_run_id': MISEQ}))
        self.collect()
        self.assertEqual({'checked_metrics': [metric], 'overall_qc_pass_fail': 'FAIL'}, self.run_qc_check())

    def test_added_later(self):
        self.collect()
        before, = self.read('sequencing_runs.json')
        self.assertIsNone(before['run_qc_check'])

        self.add_run_qc_check(MISEQ)
        events = self.collect()
        self.assertIn('run_qc_check_added', events)
        self.assertNotIn('collect_outputs_complete', events)
        expected = {**before, 'run_qc_check': {'checked_metrics': [], 'overall_qc_pass_fail': 'PASS'}}
        self.assertEqual([expected], self.read('sequencing_runs.json'))
        self.assertNotIn('run_qc_check_added', self.collect())

    def test_added_to_summary_from_before_run_qc_checks_were_collected(self):
        self.collect()
        path = f'sequencing-run-summary/{MISEQ}_summary.json'
        summary = self.read(path)
        del summary['run_qc_check']
        self.write(f'output/{path}', json.dumps(summary))
        self.add_run_qc_check(MISEQ)
        self.collect()
        self.assertEqual('PASS', self.run_qc_check()['overall_qc_pass_fail'])

    def test_kept_if_the_sequencing_run_directory_is_deleted(self):
        self.add_run_qc_check(MISEQ)
        self.collect()
        shutil.rmtree(self.dir / 'runs')
        self.collect()
        self.assertEqual('PASS', self.run_qc_check()['overall_qc_pass_fail'])

    def test_invalid_check_does_not_prevent_collection(self):
        for text in ['{', '[]', '{}', '{"overall_pass_fail": "PASS", "checked_metrics": "x"}']:
            with self.subTest(text=text):
                self.add_run_qc_check(MISEQ, text)
                self.assertIn('parse_run_qc_check_failed', self.collect())
                self.assertIsNone(self.run_qc_check())

    def test_nan_is_not_written(self):
        self.add_run_qc_check(MISEQ, '{"overall_pass_fail": "UNDETERMINED", "checked_metrics": [{"metric": "ErrorRate", "value": NaN}]}')
        self.collect()
        self.assertEqual([{'metric': 'ErrorRate', 'value': None}], self.run_qc_check()['checked_metrics'])


class TestParsers(unittest.TestCase):
    def parse(self, text):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp, 'x.csv')
            path.write_text(text)
            return parsers.parse_sample_summary(path)

    def test_types(self):
        logging.disable(logging.CRITICAL)
        self.addCleanup(logging.disable, logging.NOTSET)
        record, = self.parse(
            'sample,tags,sylph_top_species_taxid,sylph_n_hits,new_metric_pct,a_pct,b_pct,speccheck_reasons\n'
            '007,1,562,3,0.00,nan,high,"x, y"\n')
        self.assertEqual({
            'library_id': '007', 'tags': '1', 'sylph_top_species_taxid': '562', 'sylph_n_hits': 3,
            'new_metric_pct': 0.0, 'a_pct': None, 'b_pct': None, 'speccheck_reasons': 'x, y',
        }, record)

    def test_library_named_na(self):
        self.assertEqual([{'library_id': 'NA', 'x_pct': None}], self.parse('sample,x_pct\nNA,NA\n'))

    def test_invalid_files(self):
        for text in ['', 'x\n1\n', 'sample,x\nS1\n', 'sample\nS1,2\n']:
            with self.subTest(text=text), self.assertRaises(ValueError):
                self.parse(text)


if __name__ == '__main__':
    unittest.main()
