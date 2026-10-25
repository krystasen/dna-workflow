"""HMR configuration/TPR contracts; these tests do not run production MD."""
import json
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import dna_workflow as wf
import md_pipeline as md


class HmrTests(unittest.TestCase):
    def test_default_and_hmr_stage_times_and_output_intervals(self):
        cfg = dict(temperature_K=310, nvt_ps=100, npt_ps=1000, md_ns=100, xtc_ps=10, seed=42)
        for model in wf.MD_MODELS:
            for integration in wf.MD_INTEGRATIONS:
                with self.subTest(model=model, integration=integration), tempfile.TemporaryDirectory() as tmp:
                    config = cfg | dict(md_model=model, md_integration=integration)
                    for stage in md.MD_STAGES:
                        path = Path(tmp) / f'{stage}.mdp'
                        path.write_text(wf.mdp_text(stage, config))
                        settings = md.mdp_settings(path)
                        if stage == 'em':
                            self.assertNotIn('mass-repartition-factor', settings)
                            continue
                        dt = .004 if integration == 'hmr_4fs' and stage == 'md' else .002
                        self.assertEqual(float(settings['dt']), dt)
                        duration = 100000 if stage == 'md' else cfg[stage+'_ps']
                        self.assertAlmostEqual(int(settings['nsteps'])*dt, duration)
                        self.assertAlmostEqual(int(settings['nstxout-compressed'])*dt, 10)
                        self.assertAlmostEqual(int(settings['nstenergy'])*dt, 1)
                        self.assertAlmostEqual(int(settings['nstlog'])*dt, 1)
                        self.assertEqual(int(settings['nstenergy']) % int(settings.get('nstcalcenergy', 100)), 0)
                        self.assertEqual(float(settings.get('mass-repartition-factor', 1)),
                                         3 if integration == 'hmr_4fs' else 1)
                        self.assertEqual(settings['gen-vel'], 'yes' if stage == 'nvt' else 'no')
                    self.assertEqual(wf.mdp_text('md', cfg | {'md_model': model}),
                                     wf.mdp_text('md', cfg | {'md_model': model, 'md_integration': 'standard_2fs'}))

    def test_hmr_build_preserves_modified_residue_and_rejects_invalid_intervals(self):
        with tempfile.TemporaryDirectory() as tmp:
            job = Path(tmp)/'hmr'
            args = wf.parser().parse_args(['build', '--sequence', 'CG', '--duplex', '--md-model', 'ol21_opc',
                    '--box-type', 'octahedron', '--md-integration', 'hmr_4fs', '--output', str(job),
                    '--modifications', json.dumps([dict(chain='B', position=2, base='oxo8dG')])])
            wf.build(args)
            config = json.loads((job/'workflow.json').read_text())
            self.assertEqual(config['md_integration'], 'hmr_4fs')
            self.assertEqual(config['modifications'][0]['base'], 'oxo8dG')
            self.assertIn('XG3', (job/'dna_input.pdb').read_text())
            self.assertEqual(md.mdp_settings(job/'md.mdp')['nsteps'], '25000000')
            self.assertTrue((job/'modified_base_library/oxo8dG/entry.json').is_file())
            args.output = Path(tmp)/'invalid'
            args.xtc_ps = .003
            with self.assertRaisesRegex(ValueError, '0.004 ps'):
                wf.build(args)
            self.assertFalse(args.output.exists())

    def test_hmr_prepare_rejects_ignored_grompp_option(self):
        for factor in (1, 3):
            with self.subTest(factor=factor), tempfile.TemporaryDirectory() as tmp:
                job = Path(tmp)
                (job/'workflow.json').write_text('{}')
                for name in ('topol.top', 'solv_ions.gro', 'em.gro'):
                    (job/name).write_text('fixture')
                (job/'nvt.mdp').write_text('nsteps = 100\ndt = .002\nmass-repartition-factor = 3\n')
                calls = []
                def command(argv, *args, **kwargs):
                    calls.append(argv)
                    if 'grompp' in argv:
                        (job/'nvt.tpr').write_text('fixture')
                    return f'mass-repartition-factor = {factor}\n'
                with patch.object(md, 'verified_return', return_value=True), patch.object(md, 'stream_process', command):
                    action = lambda: md.run(SimpleNamespace(job=job, stage='prepare_nvt', gmx='gmx'))
                    if factor == 1:
                        with self.assertRaisesRegex(ValueError, 'mass-repartition-factor'):
                            action()
                        self.assertFalse((job/'nvt.submitted.mdp').exists())
                    else:
                        action()
                        self.assertTrue((job/'nvt.submitted.mdp').is_file())
                self.assertTrue(any('dump' in argv for argv in calls))
                self.assertFalse(any('mdrun' in argv for argv in calls))

    def test_hmr_return_matches_step_time_and_mass_factor(self):
        with tempfile.TemporaryDirectory() as tmp:
            job = Path(tmp)
            (job/'md.mdp').write_text('integrator = md\nnsteps = 100\ndt = .004\nmass-repartition-factor = 3\n')
            for name in ('md.tpr', 'md.cpt'):
                (job/name).write_text('fixture')
            (job/'md.log').write_text('Finished mdrun\n')
            (job/'md.gro').write_text('fixture\n1\n    1SOL     OW    1   0.000   0.000   0.000\n1 1 1\n')
            factor = 3
            def command(argv, *args, **kwargs):
                if '-s' in argv:
                    return f'integrator = md\nnsteps = 100\ndt = .004\nnatoms = 1\nmass-repartition-factor = {factor}\n'
                return '#atoms = 1\nstep = 100\nt = .4\n'
            report = md.verify_return(job, 'md', command)
            self.assertEqual(report['duration_ps'], .4)
            self.assertEqual(report['mass_repartition_factor'], 3)
            factor = 1
            with self.assertRaisesRegex(ValueError, 'mass-repartition-factor'):
                md.verify_return(job, 'md', command)
            md.check_mass_repartition('dt = .002\n', {}, 'md')


if __name__ == '__main__':
    unittest.main()
