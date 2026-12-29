# SPDX-License-Identifier: MPL-2.0
"""Bundle selection and native-space checks without patient data."""
from pathlib import Path
import re
import shutil
import tempfile
from types import SimpleNamespace
import unittest

from tractography.cli import parse
from tractography.fingerprints import Key, native_key
from tractography.inputs import file_digest
from tractography.kul_bundles import BUNDLE_PAIRS, KUL_BUNDLES
from tractography.kul_regions import VOI_DRIVER, VOI_SHA256, _products, config_bytes
from tractography.kul_tracking import TCK_DRIVER, TCK_SHA256, _native_trace
from tractography.protocol import Protocol, load_protocol
from tractography.records import KulRegions


ROOT = Path(__file__).resolve().parents[1]


def regions(*targets):
    base = Path('/exam/regions')
    out = base / 'out'
    return KulRegions('test', None, targets, base / 'config/bundles.csv', base / 'dwi',
                      base / 'scale3', base / 'aseg', out, out / 'rois',
                      out / 'sub-test_prep/fa.nii.gz')


class BundleTests(unittest.TestCase):
    def test_native_cli_and_counts(self):
        with tempfile.TemporaryDirectory() as work:
            config = Path(work) / 'protocol.yaml'
            config.write_text('version: 1\nmethod: both\nkul:\n  counts: {DRT_RT: 7200}\n')
            args = parse(['--method', 'kul', '--config', str(config), '--raw', 'dwi', '--t1', 't1',
                          '--out', str(Path(work) / 'out'), '--bundles', *KUL_BUNDLES])
            targets = args.protocol.kul_targets(args.bundles)
            self.assertEqual(list(targets), list(KUL_BUNDLES))
            self.assertEqual(len(targets), 82)
            self.assertEqual(targets['DRT_RT'], 7200)
            self.assertEqual(targets['SLF_IIv_LT'], 5000)
            self.assertEqual(targets['AF_all_LT'], 10000)
            self.assertEqual(len(config_bytes(targets).splitlines()), 82)

    def test_pairs_and_legacy_protocol(self):
        cfg = load_protocol(ROOT / 'protocol.example.yaml')
        self.assertEqual(cfg.kul_targets(list(BUNDLE_PAIRS)),
                         {k: cfg.kul_counts.get(k, KUL_BUNDLES[k].count) for k in BUNDLE_PAIRS.values()})
        selected = cfg.kul_targets(['AF_left', 'CST_right', 'CA'])
        self.assertEqual(config_bytes(selected), b'AF_all_LT,10000\nCST_RT,12000\nAnt_Comm,10000\n')
        old = load_protocol(ROOT / 'setup/ucsd.yaml')
        self.assertEqual(old.kul_targets(['CST_left', 'CST_right']), {'CST_LT': 5000, 'CST_RT': 5000})
        with self.assertRaises(ValueError):
            cfg.kul_targets(['DRT_RT'])

    def test_resume_uses_effective_counts_for_unpaired_bundles(self):
        exam = SimpleNamespace(kul_anatomy={}, native_t1=ROOT / 'protocol.example.yaml',
                               reviewed_mask=None, needs_kul_bias=False)

        def key(**counts):
            args = SimpleNamespace(protocol=Protocol(method='kul', kul_counts=counts),
                                   bundles=['DRT_RT', 'CC_Motor_Comm'])
            return native_key('kul', args, SimpleNamespace(findings=[]), exam, Key('diffusion'))

        self.assertEqual(key(), key(DRT_RT=8000, CST_LT=2000))
        self.assertNotEqual(key(), key(DRT_RT=9000))

    def test_reject_invalid_protocol_before_reconstruction(self):
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / 'protocol.yaml'
            for entry in ['kul: {counts: {AF_all_RT: 0}}', 'kul: {counts: {unknown: 2000}}',
                          'bundle_pairs: {AF_right: AF_all_LT}']:
                path.write_text('version: 1\n' + entry)
                with self.subTest(entry=entry), self.assertRaises(ValueError):
                    load_protocol(path)

    def test_reject_invalid_or_duplicate_targets(self):
        for names in (['AF_all_LT', 'AF_left'], ['SLF_II_LT'], ['VOF_RT'], ['all'],
                      ['CST_LT,2'], ['CST_LT', 'CST_LT'], ['../OR_LT'], ['AF']):
            with self.subTest(names=names), self.assertRaises(ValueError):
                Protocol(method='kul').kul_targets(names)
        for settings in (dict(kul_counts={'OR_LT': True}), dict(kul_counts={'OR_LT': -1}),
                         dict(bundle_pairs={'OR_left': 'OR_RT'})):
            with self.assertRaises(ValueError):
                Protocol(method='kul', **settings).kul_targets(['OR_left'])

    def test_docs_agree_with_catalogue(self):
        text = (ROOT / 'docs/bundles.md').read_text()
        rows = re.findall(r'^\| `(\w+)` \| (\d+) \| (.+?) \|$', text, re.M)
        self.assertEqual(rows, [(name, str(spec.count), f'`{spec.tractseg}`' if spec.tractseg else '—')
                                for name, spec in KUL_BUNDLES.items()])
        names = text.split('```text\n')[1].split('```')[0].split()
        self.assertEqual(len(set(names)), 72)
        self.assertTrue(BUNDLE_PAIRS.keys() <= set(names))
        self.assertEqual(len(BUNDLE_PAIRS), 25)

    def test_masks_and_regions(self):
        masks, maps, _ = _products(regions(*KUL_BUNDLES))
        self.assertEqual(len(set(maps)), 262)
        self.assertEqual(len(set(masks)), len(masks))
        for name, n in [('AF_all_LT', 2), ('ML_RT', 3), ('Post_Comm', 3), ('DRT_LT', 4)]:
            masks, maps, _ = _products(regions(name))
            self.assertEqual(len(maps), n + 1)
            self.assertEqual(maps[-2].name, f'{name}_incs{n}_map.nii.gz')
        for name, required, absent in [
            ('DRT_LT', 'cerebellum_LT_X', 'cerebellum_RT_X'),
            ('MCP_LT', 'cerebellum_RT_X', 'cerebellum_LT_X'),
            ('ML_RT', 'BStemr_custom', 'cerebrum_hemi_RT_X_wv'),
            ('AF_all_LT', 'sub-test_T1bm_MSinFA_minCSF', 'BStemr_custom'),
            ('CC_Motor_Comm', 'cerebellum_Bil_X', 'cerebrum_hemi_LT_X_wv'),
            ('Fx_RT', 'cerebellum_Bil_X', 'cerebrum_hemi_LT_X_wv'),
        ]:
            masks = {p.name for p in _products(regions(name))[0]}
            self.assertIn(required + '.nii.gz', masks)
            self.assertNotIn(absent + '.nii.gz', masks)

    def test_native_paths_for_multiple_inclusions_and_optic_filter(self):
        r = regions('DRT_RT', 'OR_occlobe_LT', 'OT_RT')
        commands, finals = [], {}
        targets = {name: 1000 for name in r.targets}
        for name in targets:
            def track(stage):
                return r.output / f'{name}_{stage}_BT_iFOD2.tck'
            finals[name] = track('fin')
            includes = ' '.join(f'-include {p}' for p in _products(regions(name))[0]
                                if '_incs' in p.name)
            commands.append(f'tckgen -algorithm iFOD2 -select 1000 {includes} '
                            f'{r.dwi_dir}/wmfod.mif {track("initial")}')
            if name == 'DRT_RT':
                for tool, i, j in [('filter_by_roi', 'initial', 'filt1'), ('detect_loops', 'filt1', 'filt2')]:
                    commands.append(f'scil_tractogram_{tool} --reference {r.fa} {track(i)} {track(j)}')
                commands.append(f'scil_bundle_reject_outliers --reference {r.fa} {track("filt2")} {track("filt3")}')
                source = track('filt3')
            else:
                commands.append(f'kul-fbc -i {track("initial")} -r {r.fa} -o {track("filt1")}')
                source = track('filt1')
            commands.append(f'scil_tractogram_smooth --reference {r.fa} {source} {track("fin")}')

        def check(log):
            return _native_trace(log.encode(), r.output.parent, r, finals, targets)

        log = '\n'.join(commands)
        self.assertTrue(check(log))
        self.assertFalse(check(log.replace(f'-r {r.fa}', '-r wrong')))
        self.assertFalse(check(log + f'\ntcktransform input warp {finals["OT_RT"]}'))
        with self.assertRaises(ValueError):
            check(log.replace('incs4', 'incs3'))

    @unittest.skipUnless(shutil.which(VOI_DRIVER) and shutil.which(TCK_DRIVER), 'KUL not installed')
    def test_managed_driver_catalogue(self):
        path = Path(shutil.which(VOI_DRIVER))
        self.assertEqual(file_digest(path), VOI_SHA256)
        self.assertEqual(file_digest(Path(shutil.which(TCK_DRIVER))), TCK_SHA256)
        code = path.read_text()
        cases = re.split(r'^\s*(?:el)?if \[\[ \$\{tck_list\[\$q\]\} == "(\w+)"', code, flags=re.M)
        self.assertCountEqual(cases[1::2], KUL_BUNDLES)
        for name, body in zip(cases[1::2], cases[2::2]):
            roles = re.findall(r'^\s*tck_VOIs_2seg="[^"]+_(incs\d+|excs)"', body, re.M)
            self.assertEqual(roles, [*(f'incs{i+1}' for i in range(KUL_BUNDLES[name].inclusions)), 'excs'], name)
