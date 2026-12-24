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
            {'library_id': 'S1', 'platform': 'illumina', 'raw_bases': 57000, 'naive_raw_depth_x': 1.629},
            {'library_id': 'S2', 'platform': 'illumina', 'raw_bases': None, 'naive_raw_depth_x': None},
        ], self.read(f'library-qc/{GRIDION}_library_qc.json'))
        self.assertEqual('report', (self.output_dir / 'multiqc' / f'{GRIDION}_multiqc.html').read_text())
        entry = self.read('sequencing_runs.json')[0]
        self.assertTrue(entry.pop('timestamp_collected'))
        self.assertEqual({
            'run_id': GRIDION,
            'sequencer_type': 'nanopore',
            'num_libraries': 2,
            'has_multiqc_report': True,
            'pipeline_version': '0.1.0',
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

    def test_missing_multiqc_report(self):
        self.add_analysis(MISEQ, multiqc=None)
        self.assertIn('multiqc_report_not_found', self.collect())
        self.assertFalse(self.read('sequencing_runs.json')[0]['has_multiqc_report'])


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
