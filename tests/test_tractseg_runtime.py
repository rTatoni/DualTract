# SPDX-License-Identifier: MPL-2.0
"""Regression checks for the native TractSeg and mixed MRtrix/FSL environment."""
import os
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import nibabel as nib
import numpy as np
import pydicom
from pydicom.dataset import FileDataset, FileMetaDataset
from pydicom.uid import ExplicitVRLittleEndian, MRImageStorage, generate_uid

from tractography.correction import PairedAcquisition
from tractography.completion import registration_record
from tractography.dicom_export import _karawun_template
from tractography.fingerprints import Key
from tractography.recovery import registration
from tractography.registration import HistoricalRegistration
from tractography.tractseg import track_bundles
from tractography.workflow import Run


class RuntimeTests(unittest.TestCase):
    def test_registration_reuses_optional_inverse_and_checks_its_digest(self):
        with tempfile.TemporaryDirectory() as tmp:
            stage = Run(Path(tmp) / "registration")
            run = SimpleNamespace(registration=stage, resuming=False)
            exam = SimpleNamespace(native_t1=Path(tmp) / "T1.nii.gz")
            img = nib.Nifti1Image(np.arange(27, dtype="f4").reshape((3,)*3), np.eye(4))
            nib.save(img, exam.native_t1)
            inverse = stage.work / "rigid_InverseWarped.nii.gz"
            key = Key("test")

            def estimate(exam, stage, cores):
                (stage.work / "rigid_0GenericAffine.mat").write_bytes(b"affine")
                itk = stage.work / "rigid_itk.txt"
                itk.write_text("#Insight Transform File V1.0\n#Transform 0\n"
                               "Transform: AffineTransform_double_3_3\n"
                               "Parameters: 1 0 0 0 1 0 0 0 1 0 0 0\nFixedParameters: 0 0 0\n")
                overlay = stage.work / "rigid_Warped.nii.gz"
                nib.save(img, overlay)
                nib.save(img, inverse)
                return img, itk, overlay

            with patch("tractography.registration._estimate", side_effect=estimate) as launch, \
                    patch("tractography.fingerprints.registration_key", return_value=key):
                first, output = registration(run, HistoricalRegistration(exam, stage, 1), None)
                self.assertEqual(registration_record(first, key).verified(), output)
                run.resuming = True
                again, reused = registration(run, HistoricalRegistration(exam, stage, 1), None)
                self.assertTrue(again.verified)
                self.assertEqual(reused, output)
                launch.assert_called_once()
                inverse.write_bytes(b"changed")
                self.assertIsNone(registration_record(again, key).verified())

    def test_signed_mr_template_keeps_original_and_stages_unsigned_header(self):
        with tempfile.TemporaryDirectory() as tmp:
            original = Path(tmp) / "signed.dcm"
            meta = FileMetaDataset()
            meta.TransferSyntaxUID = ExplicitVRLittleEndian
            meta.MediaStorageSOPClassUID = MRImageStorage
            meta.MediaStorageSOPInstanceUID = generate_uid()
            ds = FileDataset(str(original), {}, file_meta=meta, preamble=bytes(128),
                             is_implicit_VR=False, is_little_endian=True)
            ds.SOPClassUID = MRImageStorage
            ds.SOPInstanceUID = meta.MediaStorageSOPInstanceUID
            ds.StudyInstanceUID = generate_uid()
            ds.PixelRepresentation = 1
            ds.BitsStored = 12
            ds.BitsAllocated = 16
            ds.HighBit = 11
            ds.SmallestImagePixelValue = -1
            ds.LargestImagePixelValue = 1
            ds.PixelData = bytes.fromhex("ffff0100")
            ds.save_as(original)
            before = original.read_bytes()
            staged = pydicom.dcmread(_karawun_template(original, Path(tmp) / "header.dcm"))
            self.assertEqual(original.read_bytes(), before)
            self.assertEqual(staged.StudyInstanceUID, ds.StudyInstanceUID)
            self.assertEqual(staged.PixelRepresentation, 0)
            self.assertEqual((staged.BitsStored, staged.BitsAllocated, staged.HighBit), (16, 16, 15))
            for tag in ("PixelData", "SmallestImagePixelValue", "LargestImagePixelValue"):
                self.assertNotIn(tag, staged)

    def test_paired_threads_use_fsl_syntax(self):
        pair = PairedAcquisition("j-", 0.0266003, (0,), (0, 1))
        options = pair.correction_options(Path("pair.mif"), 4)
        self.assertNotIn("-nthreads", options)
        for flag in ("-topup_options", "-eddy_options"):
            value = options[options.index(flag) + 1]
            self.assertTrue(value.startswith(" "))
            self.assertIn("--nthr=4", value.split())
        self.assertIn("--slm=linear", options[-1])
        self.assertIn("--data_is_shelled", options[-1])
        with self.assertRaises(ValueError):
            pair.correction_options(Path("pair.mif"), 0)

    def test_command_overrides_stay_local(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = Run(Path(tmp) / "stage")
            before = os.environ.get("MRTRIX_NTHREADS")
            value = run.command(sys.executable, "-c", "import os; print(os.environ['MRTRIX_NTHREADS'])",
                                env_overrides={"MRTRIX_NTHREADS": "3"}, capture_stdout=True)
            self.assertEqual(value.strip(), b"3")
            self.assertEqual(os.environ.get("MRTRIX_NTHREADS"), before)

    def test_tom_uses_configured_weights_only_for_native_process(self):
        for container in (None, "image"):
            with self.subTest(container=container), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                run = Run(root / "stage")
                weights = root / "cached weights"
                weights.mkdir()
                homes = []
                img = nib.Nifti1Image(np.ones((3, 3, 3, 9), dtype="f4"), np.eye(4))
                grad = root / "grad"
                grad.write_text("0")
                mean = root / "mean_b0.nii.gz"
                mask = np.zeros(img.shape[:3], dtype="u1")
                mask[1, 1, 1] = 1
                nib.save(nib.Nifti1Image(mask, img.affine), mean)

                def command(*args, cwd, outputs, env_overrides=None):
                    if args[0] == "bet":
                        self.assertIsNone(container)
                        self.assertEqual(args[1], mean)
                        nib.save(nib.load(mean), outputs[0])
                    if "tract_segmentation" in args:
                        self.assertEqual("--brain_mask" in args, container is None)
                        nib.save(img, outputs[0])
                    if "TOM" in args and container is None:
                        home = Path(env_overrides["HOME"])
                        self.assertTrue((home / ".tractseg").samefile(weights))
                        homes.append(home)
                    else:
                        self.assertIsNone(env_overrides)

                with patch.dict(os.environ, TRACTSEG_WEIGHTS_DIR=str(weights)), \
                        patch.object(run, "command", command):
                    track_bundles(run, img, mean_b0=mean, bval=grad, bvec=grad, bundles=["CST_left"],
                                  fibers=1, tractseg_image=container, cores=1)
                self.assertEqual(len(homes), int(container is None))
                self.assertFalse(any(home.exists() for home in homes))
                self.assertTrue(weights.is_dir())
