# SPDX-License-Identifier: MPL-2.0
"""Small integration contracts for the UCSD launcher and KUL runtime."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import nibabel as nib
import numpy as np

from tractography.kul_masks import native_masks
from tractography.kul_parcellation import _materialize_orig
from tractography.preflight import inventory
from tractography.protocol import Protocol, load_protocol
from tractography.workflow import Run

PROJECT = Path(__file__).resolve().parents[1]


class CaseTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()

    def test_native_mask_preserves_voxels(self):
        data = np.zeros((3, 5, 7), dtype='uint8')
        data[1, 2, 1:5] = 1
        raw = nib.Nifti1Image(data, np.diag([2., 2., 2.5, 1.]))
        ref = raw.as_reoriented(np.array([[2, -1], [0, 1], [1, -1]]))
        t1 = self.root / 'T1.nii.gz'
        nib.save(ref, t1)
        for name in ('mask', 'segmentation'):
            nib.save(raw, self.root / f'{name}.nii.gz')
        native_masks(t1, self.root)
        for name in ('mask', 'segmentation'):
            out = nib.load(self.root / f'{name}_native.nii.gz')
            np.testing.assert_array_equal(out.dataobj, ref.dataobj)
            np.testing.assert_allclose(out.affine, ref.affine)
        data[1, 2, 3] = 3
        nib.save(raw, self.root / 'segmentation.nii.gz')
        with self.assertRaisesRegex(ValueError, 'labels'):
            native_masks(t1, self.root)
        nib.save(nib.Nifti1Image(data, np.eye(4)), self.root / 'mask.nii.gz')
        with self.assertRaisesRegex(ValueError, 'grid'):
            native_masks(t1, self.root)

    def test_msbp_orig_link_must_match_the_local_session(self):
        relative = Path('sub-x/ses-y')
        prefix = 'sub-x_ses-y'
        link = self.root / 'freesurfer' / prefix / 'mri/orig/001.mgz'
        link.parent.mkdir(parents=True)
        rel = Path('nipype') / relative / 'anatomical_pipeline/segmentation_stage/mgz_convert/T1.mgz'
        src = self.root / rel
        src.parent.mkdir(parents=True)
        src.write_bytes(b'mgz fixture')
        link.symlink_to('/output_dir/other.mgz')
        with self.assertRaisesRegex(ValueError, 'orig link'):
            _materialize_orig(self.root, relative, prefix)
        link.unlink()
        link.symlink_to(Path('/output_dir') / rel)
        _materialize_orig(self.root, relative, prefix)
        self.assertFalse(link.is_symlink())
        self.assertEqual(link.read_bytes(), src.read_bytes())
        self.assertFalse(link.samefile(src))

    def test_case_protocol_and_backend_selection(self):
        p = load_protocol(PROJECT / 'setup/ucsd.yaml')
        self.assertEqual(p.kul_graft_mask, 'initial_freesurfer')
        self.assertEqual(Protocol().kul_graft_mask, 'vbg')
        for mode, expected, other in [('rootless', 'kul-container', 'docker'),
                                      ('docker', 'docker', 'kul-container')]:
            with patch.dict(os.environ, DUALTRACT_KUL_BACKEND=mode):
                plan = inventory(p, 'preprocessed', lesion_source='hdglio')
                names = {req.name for req in plan.requirements}
                self.assertIn(expected, names)
                self.assertNotIn(other, names)
                self.assertNotIn('topup', names)

    def test_missing_outputs_and_nonzero_exit_keep_diagnostics(self):
        run = Run(self.root / 'run')
        driver = self.root / 'KUL_FWT_mock.sh'
        for code, error in [(0, RuntimeError), (2, subprocess.CalledProcessError)]:
            driver.write_text(f'#!/bin/sh\necho message{code}\nexit {code}\n')
            driver.chmod(0o700)
            with self.assertRaises(error):
                run.command(driver, capture_stdout=True, outputs=['missing'])
            log = run.out / (driver.name + '.stdout')
            self.assertEqual(log.read_text().strip(), f'message{code}')

    def test_launcher_selects_one_session_and_never_uses_kul_for_tractseg(self):
        with patch.object(sys, 'path', [str(PROJECT / 'setup'), *sys.path]):
            import ucsd
        data = self.root / 'data/shard'
        data.mkdir(parents=True)
        for suffix in ('run-pre_T1w.nii.gz', 'dwi.sz', 'run-post_T1w.nii.gz', 'T2w.nii.gz', 'FLAIR.nii.gz'):
            (data / f'sub-0002_ses-01_{suffix}').touch()
        for method in ('tractseg', 'both', 'kul'):
            work = self.root / method
            env = dict(DUALTRACT_ROOT=str(self.root), UCSD_DATA=str(data.parent), UCSD_OUT=str(work),
                       UCSD_KUL_EXAM=str(self.root) if method == 'tractseg' else '')
            with (patch.dict(os.environ, env), patch.object(sys, 'argv', ['ucsd.py', method]),
                  patch.object(ucsd, 'execute') as execute, patch.object(ucsd, 'dsi_studio'),
                  patch.object(ucsd.subprocess, 'run') as command):
                ucsd.main()
                args, = execute.call_args.args
                self.assertEqual((args.subject, args.session, args.method), ('0002', '01', method))
                self.assertEqual(args.kul_anatomy is None, method == 'tractseg')
                self.assertEqual(args.bundles, ['CST_left', 'CST_right'])
                self.assertEqual(command.call_count, 1 if method == 'kul' else 2)
                if method == 'tractseg':
                    self.assertEqual(command.call_args.args[0][-3], self.root)
