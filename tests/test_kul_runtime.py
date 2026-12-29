# SPDX-License-Identifier: MPL-2.0
"""Regression cases for native DSI Studio exports and the FreeSurfer handoff."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest
from unittest.mock import patch

import nibabel as nib
import numpy as np

from tractography.dsi import _fsl_vectors, _verify
from tractography.inputs import Inputs, file_digest
from tractography.kul_graft import _graft_environment
from tractography.kul_model import prepare_model
from tractography.nifti import _verified_record, prior_treatments
from tractography.protocol import Protocol
from tractography.records import DSI_STEPS, PreparedExam
from tractography.workflow import Run


class ExportTests(unittest.TestCase):
    def setUp(self):
        self.grid = np.diag([-2., -2., 2.5, 1.])
        self.img = nib.Nifti1Image(np.arange(32, dtype="f4").reshape(2, 2, 2, 4), self.grid)
        self.bval = np.array([0, 500, 1500, 4000])
        self.vec = np.vstack((np.zeros(3), np.eye(3)))
        self.meta = {
            "dimension": np.array([2, 2, 2]),
            "trans": self.grid.ravel(),
            "b_table": np.vstack((self.bval, self.vec.T * np.array([[1], [-1], [1]]))),
            "report": np.frombuffer(b"The eddy current distortions of 4 DWI were corrected using "
                                    b"FSL eddy. The bias field was corrected using b0 image.", "u1"),
        }

    def test_native_geometry_and_fsl_directions(self):
        self.assertIn("FSL eddy", _verify(self.meta, self.img, self.bval, self.vec))
        fsl = _fsl_vectors(self.meta["b_table"])
        np.testing.assert_array_equal(fsl, self.vec.T * np.array([[-1], [-1], [1]]))
        with self.assertRaisesRegex(ValueError, "gradients"):
            _verify(self.meta, self.img, self.bval, self.meta["b_table"][1:].T)
        with self.assertRaisesRegex(ValueError, "native LPS"):
            _verify(dict(self.meta, trans=np.eye(4)), self.img, self.bval, self.vec)
        with self.assertRaisesRegex(ValueError, "evidence"):
            _verify(dict(self.meta, report=np.array([], "u1")), self.img, self.bval, self.vec)

    def test_source_and_correction_history_are_bound(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inputs = Inputs(root / "dwi.nii.gz", root / "t1.nii.gz", root / "a.bval", root / "a.bvec")
            nib.save(self.img, inputs.dwi)
            np.savetxt(inputs.bval, self.bval)
            np.savetxt(inputs.bvec, self.vec.T)
            source = root / "input.sz"
            source.write_bytes(b"fixture")
            hashes = {k: file_digest(v) for k, v in dict(dwi=inputs.dwi, bval=inputs.bval,
                                                        bvec=inputs.bvec, source_sz=source).items()}
            data = dict(version=2, source_sz=source.name, frame="native_dwi", affine=self.grid.tolist(),
                        volume_count=4, gradients="dsi_lps_to_fsl", corrections=DSI_STEPS,
                        bias_corrected=True, sha256=hashes)

            def read(**changes):
                record = root / "processing.json"
                record.write_text(json.dumps({**data, **changes}))
                return _verified_record(record, inputs, self.img, {"dwi": "sha256:" + hashes["dwi"]})

            files, steps = read()
            self.assertEqual(files, {})
            self.assertEqual(steps, DSI_STEPS)
            self.assertEqual(prior_treatments(root / "processing.json"), steps)
            self.assertFalse(PreparedExam(*([root] * 6), {}, steps).needs_kul_bias)
            for change in (dict(bias_corrected=False), dict(gradients="corrected_fsl"),
                           dict(corrections=["eddy"]), dict(version=1),
                           dict(mif="prior.mif"), dict(mean_b0="prior.nii.gz"), dict(version=True)):
                with self.subTest(change=change), self.assertRaises(ValueError):
                    read(**change)
            source.write_bytes(b"changed")
            with self.assertRaisesRegex(ValueError, "does not match"):
                read()

    def test_compact_fit_uses_the_same_signal_mask_for_all_fits(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "source.mif"
            source.write_bytes(b"fixture")
            branch = Run(root / "branch")
            exam = PreparedExam(source, root, root, root, root / "b0.nii.gz", root, {}, DSI_STEPS)
            commands = {}

            def simulate(tool, *args, outputs=(), **kwargs):
                commands[tool] = args
                for output in outputs:
                    output.write_bytes(b"fixture")
                return b"0 500 1500 4000"

            with patch.object(branch, "command", side_effect=simulate):
                model = prepare_model(exam, branch, protocol=Protocol(method="kul"))
            self.assertNotIn("dwibiascorrect", commands)
            self.assertEqual(commands["mrcalc"][:6], (commands["dwi2mask"][1], exam.mean_b0,
                                                      "0", "-gt", "-mult", model.mask))
            for name in ("dwi2response", "dwi2fod", "dwi2tensor"):
                args = commands[name]
                self.assertEqual(args[args.index("-mask") + 1], model.mask)


class GraftTests(unittest.TestCase):
    @unittest.skipUnless(shutil.which("KUL_VBG.sh"), "requires installed KUL driver")
    def test_driver_propagates_pipeline_failure_and_keeps_retry(self):
        driver = Path(shutil.which("KUL_VBG.sh")).read_text()
        start = driver.index("function task_exec {")
        function = driver[start:driver.index("\n}", start) + 2]
        for task, result in (("true", 0), ("false", 1), ("false | true", 1)):
            with self.subTest(task=task):
                script = function + '\nprep_log=/dev/null; task_in=$1; task_exec'
                self.assertEqual(subprocess.run(["bash", "-c", script, "_", task],
                                                capture_output=True).returncode, result)
        retry = "\nprep_log=/dev/null; task_in=false; if ! task_exec retry; then exit 7; fi"
        self.assertEqual(subprocess.run(["bash", "-c", function + retry],
                                        capture_output=True).returncode, 7)

    def test_mni_perl_path_is_scoped_and_preserves_user_settings(self):
        with tempfile.TemporaryDirectory() as tmp, patch.dict(
                os.environ, FREESURFER_HOME=tmp, PERL5LIB="/other"):
            self.assertEqual(_graft_environment(), {})
            modules = Path(tmp) / "mni/share/perl5"
            (modules / "MNI").mkdir(parents=True)
            (modules / "MNI/Startup.pm").touch()
            self.assertEqual(_graft_environment(), {"PERL5LIB": f"{modules}:/other"})
            self.assertEqual(os.environ["PERL5LIB"], "/other")
