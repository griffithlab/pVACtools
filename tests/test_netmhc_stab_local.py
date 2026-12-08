import os
import stat
import tempfile
import unittest
from unittest import mock

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from pvactools.lib.netmhc_stab import NetMHCStab, _LocalNetMHCStabResponse
from tests.utils import *

#python -m unittest tests/test_netmhc_stab_local.py


def _webface_response(allele, display_allele, peptides):
    """Build a NetMHCstabpan 1.0 webface-style response (as produced by the
    netMHCstabpan frontend with -w or returned by the DTU web service).

    peptides is a list of (sequence_id, peptide, pred, thalf, rank_stab) tuples.
    """
    delimiter = '-' * 85 + '\n'
    column_header = (' pos      HLA         peptide         Identity       Pred     '
                     'Thalf(h) %Rank_Stab BindLevel\n')
    response = (
        '# NetMHCstabpan version 1.0\n'
        '\n'
        '# Input is in FSA format\n'
        '\n'
        '# Peptide length 9\n'
        '\n'
        '{} : Distance to traning data  0.000 (using nearest neighbor {})\n'.format(allele, allele)
    )
    for sequence_id, peptide, pred, thalf, rank_stab in peptides:
        response += (
            '# Rank Threshold for Strong binding peptides   0.500\n'
            '# Rank Threshold for Weak binding peptides   2.000\n'
            + delimiter
            + column_header
            + delimiter
            + '    0  {}    {}      {}      {}       {}       {}\n'.format(
                display_allele, peptide, sequence_id, pred, thalf, rank_stab)
            + delimiter
            + '\n'
            + 'Protein {}. Allele {}. Number of high binders 0. Number of weak binders 0. Number of peptides 1\n'.format(
                sequence_id, display_allele)
            + '\n'
            + 'Link to Allele Frequencies in Worldwide Populations <a href="http://www.allelefrequencies.net/hla6006a.asp?hla_selection={}" target=_blank >{}</a>\n'.format(
                display_allele, display_allele)
            + delimiter
        )
    return response


class NetMHCStabLocalTests(unittest.TestCase):
    def _make_installation(self, directory, executable=True):
        frontend = os.path.join(directory, 'netMHCstabpan')
        with open(frontend, 'w') as fh:
            fh.write('#!/bin/sh\necho "fake netMHCstabpan output"\n')
        if executable:
            os.chmod(frontend, os.stat(frontend).st_mode | stat.S_IEXEC)
        return frontend

    def test_constructor_raises_for_missing_installation(self):
        with self.assertRaises(Exception) as context:
            NetMHCStab('input.tsv', 'output.tsv', file_type='pVACbind',
                       netmhcstabpan_path='/nonexistent/netmhcstabpan')
        self.assertIn('NetMHCstabpan executable not found', str(context.exception))

    def test_constructor_raises_for_directory_without_frontend(self):
        with tempfile.TemporaryDirectory() as directory:
            os.makedirs(os.path.join(directory, 'other'))
            with self.assertRaises(Exception) as context:
                NetMHCStab('input.tsv', 'output.tsv', file_type='pVACbind',
                           netmhcstabpan_path=directory)
            self.assertIn('NetMHCstabpan executable not found', str(context.exception))

    def test_constructor_raises_for_non_executable_frontend(self):
        with tempfile.TemporaryDirectory() as directory:
            self._make_installation(directory, executable=False)
            with self.assertRaises(Exception):
                NetMHCStab('input.tsv', 'output.tsv', file_type='pVACbind',
                           netmhcstabpan_path=directory)

    def test_local_query_invokes_frontend_with_expected_arguments(self):
        with tempfile.TemporaryDirectory() as directory:
            frontend = self._make_installation(directory)
            netmhc_stab = NetMHCStab('input.tsv', 'output.tsv', file_type='pVACbind',
                                     netmhcstabpan_path=directory)
            staging_file = tempfile.NamedTemporaryFile(mode='w+')
            records = [SeqRecord(Seq('ILKEVHAIY'), id='0000000000', description='0000000000')]
            SeqIO.write(records, staging_file.name, 'fasta')
            staging_file.seek(0)

            with mock.patch('pvactools.lib.netmhc_stab.subprocess.run') as run_mock:
                run_mock.return_value.stdout = b'fake netMHCstabpan output'
                response = netmhc_stab.query_netmhcstabpan_server(staging_file, 9, 'HLA-A02:01')

            run_mock.assert_called_once()
            args, kwargs = run_mock.call_args
            self.assertEqual(
                args[0],
                [frontend, '-w', '-a', 'HLA-A02:01', '-l', '9', staging_file.name]
            )
            self.assertIn('TMPDIR', kwargs['env'])
            self.assertIsInstance(response, _LocalNetMHCStabResponse)
            self.assertEqual(response.content, b'fake netMHCstabpan output')

    def test_local_query_runs_subprocess(self):
        with tempfile.TemporaryDirectory() as directory:
            self._make_installation(directory)
            netmhc_stab = NetMHCStab('input.tsv', 'output.tsv', file_type='pVACbind',
                                     netmhcstabpan_path=directory)
            staging_file = tempfile.NamedTemporaryFile(mode='w+')
            records = [SeqRecord(Seq('ILKEVHAIY'), id='0000000000', description='0000000000')]
            SeqIO.write(records, staging_file.name, 'fasta')
            staging_file.seek(0)

            response = netmhc_stab.query_netmhcstabpan_server(staging_file, 9, 'HLA-A02:01')
            self.assertEqual(response.content.decode().strip(), 'fake netMHCstabpan output')

    def test_default_query_uses_web_service(self):
        netmhc_stab = NetMHCStab('input.tsv', 'output.tsv', file_type='pVACbind')
        staging_file = tempfile.NamedTemporaryFile(mode='w+')
        records = [SeqRecord(Seq('ILKEVHAIY'), id='0000000000', description='0000000000')]
        SeqIO.write(records, staging_file.name, 'fasta')
        staging_file.seek(0)

        with mock.patch('pvactools.lib.netmhc_stab.requests.post') as post_mock:
            post_mock.return_value.status_code = 200
            post_mock.return_value.content = b'web service response'
            response = netmhc_stab.query_netmhcstabpan_server(staging_file, 9, 'HLA-A02:01')

        post_mock.assert_called_once()
        self.assertEqual(response.content, b'web service response')

    def test_execute_with_local_installation_writes_stability_columns(self):
        probe_sequence = 'ASTPGHTIIYEAVCLHNDRTTIP'
        peptides = [
            ('0000000000', 'ILKEVHAIY', '0.279', '0.54', '6.00'),
            ('0000000001', 'SILKEVHAI', '0.200', '0.43', '8.50'),
        ]

        def fake_run(args, **kwargs):
            with open(args[-1], 'r') as fh:
                content = fh.read()
            if probe_sequence in content:
                stdout = _webface_response('HLA-A02:01', 'HLA-A*02:01',
                                           [('0', probe_sequence[:9], '0.051', '0.23', '23.00')]).encode()
            else:
                stdout = _webface_response('HLA-A02:01', 'HLA-A*02:01', peptides).encode()
            return mock.Mock(stdout=stdout)

        with tempfile.TemporaryDirectory() as directory:
            installation = os.path.join(directory, 'netmhcstabpan-installation')
            os.makedirs(installation)
            self._make_installation(installation)

            input_file = os.path.join(directory, 'input.tsv')
            output_file = os.path.join(directory, 'output.tsv')
            with open(input_file, 'w') as fh:
                fh.write('Index\tHLA Allele\tEpitope Seq\tMedian IC50 Score\tMedian Percentile\n')
                fh.write('1\tHLA-A*02:01\tILKEVHAIY\t50.0\t20.0\n')
                fh.write('2\tHLA-A*02:01\tSILKEVHAI\t100.0\t35.0\n')

            netmhc_stab = NetMHCStab(input_file, output_file, file_type='pVACbind',
                                     top_score_metric='median',
                                     top_score_metric2=['ic50', 'combined_percentile'],
                                     netmhcstabpan_path=installation)
            with mock.patch('pvactools.lib.netmhc_stab.subprocess.run', side_effect=fake_run):
                netmhc_stab.execute()

            with open(output_file, 'r') as fh:
                lines = fh.read().strip().split('\n')

        headers = lines[0].split('\t')
        self.assertEqual(
            headers[-4:],
            ['Predicted Stability', 'Half Life', 'Stability Rank', 'NetMHCstab allele']
        )
        rows = [dict(zip(headers, line.split('\t'))) for line in lines[1:]]
        by_epitope = {row['Epitope Seq']: row for row in rows}

        self.assertEqual(by_epitope['ILKEVHAIY']['Predicted Stability'], '0.279')
        self.assertEqual(by_epitope['ILKEVHAIY']['Half Life'], '0.54')
        self.assertEqual(by_epitope['ILKEVHAIY']['Stability Rank'], '6.00')
        self.assertEqual(by_epitope['ILKEVHAIY']['NetMHCstab allele'], 'HLA-A02:01 (distance: 0.000)')

        self.assertEqual(by_epitope['SILKEVHAI']['Predicted Stability'], '0.200')
        self.assertEqual(by_epitope['SILKEVHAI']['Half Life'], '0.43')
        self.assertEqual(by_epitope['SILKEVHAI']['Stability Rank'], '8.50')


if __name__ == '__main__':
    unittest.main()
