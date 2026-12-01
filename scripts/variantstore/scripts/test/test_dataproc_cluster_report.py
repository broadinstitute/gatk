#!/usr/bin/env python3
"""Unit tests for the dataproc-cluster-report helper.

The helper is deliberately extensionless -- see its docstring for why -- so it is loaded by path
rather than imported by name.

The fixtures are synthetic and name no real project or cluster. The tests cover the arithmetic
and the grouping, which is where a wrong figure would go unnoticed. Fetching from Cloud Logging
and Cloud Monitoring is not tested.
"""

import importlib.machinery
import importlib.util
import pathlib
import unittest

_HELPER = pathlib.Path(__file__).resolve().parents[1] / 'dataproc-cluster-report'
_spec = importlib.util.spec_from_loader(
    'dataproc_cluster_report',
    importlib.machinery.SourceFileLoader('dataproc_cluster_report', str(_HELPER)),
)
report = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(report)


def recommendation(time, asked, allocated, available, pending, decision='NO_SCALE'):
    return {'timestamp': time, 'jsonPayload': {'recommendation': {
        'inputs': {
            'currentClusterSize': {'primaryWorkerCount': 2, 'secondaryWorkerCount': asked},
            'clusterMetrics': {'avg-yarn-allocated-cores': str(allocated),
                               'avg-yarn-available-cores': str(available),
                               'avg-yarn-pending-cores': str(pending)}},
        'outputs': {'decision': decision}}}}


def status(time, state, details):
    return {'timestamp': time, 'jsonPayload': {'status': {'state': state, 'details': details}}}


def insert(time, name, machine=None, error=None, last=False, zone='us-central1-b'):
    payload = {'resourceName': f'projects/123/zones/{zone}/instances/{name}'}
    if machine:
        payload['request'] = {
            'machineType': f'projects/123/zones/{zone}/machineTypes/{machine}',
            'scheduling': {'provisioningModel': 'SPOT'},
            'disks': [{'initializeParams': {
                'diskType': f'projects/123/zones/{zone}/diskTypes/hyperdisk-balanced',
                'diskSizeGb': '40'}}]}
    if error:
        payload['status'] = {'code': 8, 'message': error}
    return {'timestamp': time, 'protoPayload': payload, 'operation': {'last': last}}


def run(section, *args):
    lines = []
    result = section(*args, lines.append)
    return lines, result


def line_with(lines, text):
    matches = [line for line in lines if text in line]
    if len(matches) != 1:
        raise AssertionError(f'expected one line containing {text!r}, found {matches}')
    return matches[0]


class AutoscalerSectionTest(unittest.TestCase):
    # Two hours in all. The cluster asks for 100 secondaries throughout, but for the first hour
    # YARN has only 42 nodes (40 secondaries), as when creates fail on quota. Half the capacity
    # is allocated in the first hour and all of it in the second.
    ENTRIES = [
        recommendation('2026-01-01T00:00:00Z', 100, 168, 168, 500),
        recommendation('2026-01-01T01:00:00Z', 100, 816, 0, 0),
        status('2026-01-01T02:00:00Z', 'STOPPED',
               'Stopped autoscaling Cluster(some-project/some-cluster/'
               '1f61145f-88f3-4305-b20e-10e399d2afef) with Autoscaling Policy projects/some-project'),
    ]

    def test_worker_hours_from_requested_size(self):
        lines, _ = run(report.autoscaler_section, self.ENTRIES, 8)
        self.assertIn(' 200.0 ', line_with(lines, 'size Dataproc asked for'))

    def test_worker_hours_from_yarn_capacity_exclude_primaries(self):
        lines, _ = run(report.autoscaler_section, self.ENTRIES, 8)
        # 40 secondaries for an hour, then 100 for an hour.
        self.assertIn(' 140.0 ', line_with(lines, 'from YARN capacity'))

    def test_allocated_worker_hours_and_backlog(self):
        lines, _ = run(report.autoscaler_section, self.ENTRIES, 8)
        # 168 cores for an hour and 816 for an hour, over 8 cores per worker.
        self.assertTrue(line_with(lines, 'allocated cores (work done').endswith(' 123.0'))
        self.assertTrue(line_with(lines, 'Hours with a backlog').endswith(' 1.00'))

    def test_cores_per_worker_is_honored(self):
        lines, _ = run(report.autoscaler_section, self.ENTRIES, 16)
        # (336 / 16 - 2) = 19 secondaries, then (816 / 16 - 2) = 49.
        self.assertIn('  68.0 ', line_with(lines, 'from YARN capacity'))

    def test_report_does_not_leak_the_project(self):
        lines, _ = run(report.autoscaler_section, self.ENTRIES, 8)
        self.assertNotIn('some-project', '\n'.join(lines))
        self.assertIn('STOPPED', '\n'.join(lines))

    def test_returns_the_log_window(self):
        _, (first, last) = run(report.autoscaler_section, self.ENTRIES, 8)
        self.assertEqual((last - first).total_seconds(), 7200)

    def test_empty_log(self):
        lines, result = run(report.autoscaler_section, [], 8)
        self.assertEqual(result, (None, None))
        self.assertIn('No autoscaler log entries', lines[0])


class InsertsSectionTest(unittest.TestCase):
    # Three creates under two names: sw-a is created, preempted and created again; sw-b fails
    # on quota. Each create has a first entry carrying the request and a last entry.
    ENTRIES = [
        insert('2026-01-01T00:00:00Z', 'c-sw-a', machine='c4d-highmem-8'),
        insert('2026-01-01T00:00:10Z', 'c-sw-a', last=True),
        insert('2026-01-01T00:00:00Z', 'c-sw-b', machine='c4d-highmem-8-lssd'),
        insert('2026-01-01T00:00:10Z', 'c-sw-b', last=True,
               error="QUOTA_EXCEEDED: Quota 'LOCAL_SSD_TOTAL_GB_PER_VM_FAMILY' exceeded. Limit: 30000.0"),
        insert('2026-01-01T00:30:00Z', 'c-sw-a', machine='c4d-highmem-8'),
        insert('2026-01-01T00:30:10Z', 'c-sw-a', last=True),
    ]

    def test_counts(self):
        lines, _ = run(report.inserts_section, self.ENTRIES)
        self.assertIn('3 requested under 2 names, 2 completed, 1 failed', lines[0])

    def test_shapes_come_from_the_first_entry_only(self):
        lines, _ = run(report.inserts_section, self.ENTRIES)
        self.assertRegex(line_with(lines, 'c4d-highmem-8  SPOT'),
                         r'^\s+2  c4d-highmem-8  SPOT  disks hyperdisk-balanced:40$')
        self.assertRegex(line_with(lines, 'c4d-highmem-8-lssd'), r'^\s+1  ')

    def test_failures_group_by_cause_with_names_and_numbers_removed(self):
        lines, _ = run(report.inserts_section, self.ENTRIES)
        failure = line_with(lines, 'QUOTA_EXCEEDED')
        self.assertNotIn('30000', failure)
        self.assertNotIn('LOCAL_SSD', failure)

    def test_zones(self):
        lines, _ = run(report.inserts_section, self.ENTRIES)
        self.assertEqual(line_with(lines, 'By zone'), 'By zone: us-central1-b 3')


class PreemptedSectionTest(unittest.TestCase):
    def test_counts_and_ten_minute_buckets(self):
        entries = [{'timestamp': t, 'protoPayload': {'resourceName': f'projects/1/zones/z/instances/{n}'}}
                   for t, n in [('2026-01-01T00:09:59Z', 'a'), ('2026-01-01T00:10:00Z', 'b'),
                                ('2026-01-01T00:19:59Z', 'a')]]
        lines, _ = run(report.preempted_section, entries)
        self.assertIn('Preemptions: 3, across 2 instance names', lines[0])
        self.assertRegex(lines[1], r'01 00:00\s+1\s')
        self.assertRegex(lines[2], r'01 00:10\s+2\s')


if __name__ == '__main__':
    unittest.main()
