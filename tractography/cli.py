# SPDX-License-Identifier: MPL-2.0
"""Command line entry point for the research workflow."""
import argparse
import re
import sys
from dataclasses import replace
from pathlib import Path

from .protocol import METHODS, PREPROCESSING, Protocol, load_protocol, validate_bundles
from .workflow import execute


def path(value):
    return Path(value).expanduser().resolve()


def label(value):
    if not re.fullmatch(r"[a-zA-Z0-9]+", value):
        raise argparse.ArgumentTypeError("Use an alphanumeric label without a prefix")
    return value


def _configure(args):
    protocol = load_protocol(args.config) if args.config else Protocol()
    args.method = args.method or protocol.method
    if args.kul_anatomy and (args.dicom or args.method == "tractseg"):
        raise ValueError("--kul-anatomy requires NIfTI input and a KUL branch")
    if args.processing_record and not args.preprocessed:
        raise ValueError("--processing-record requires --preprocessed")
    if args.method == "kul" and (args.fibers is not None or args.tractseg_image is not None):
        raise ValueError("--fibers and --tractseg-image require a TractSeg branch")
    if args.fibers is None:
        args.fibers = protocol.tractseg_fibers
    if args.fibers < 1:
        raise ValueError("--fibers must be positive")
    if args.tractseg_image is None:
        args.tractseg_image = protocol.tractseg_image
    if args.tractseg_image is not None and (
        not args.tractseg_image.strip() or args.tractseg_image.startswith("-")
    ):
        raise ValueError("Invalid image name")

    if args.export_dicom and not args.dicom:
        raise ValueError("Use --export-template with NIfTI input. --export-dicom needs DICOM intake.")
    if args.export_dicom or args.export_template is not None:
        args.align = True
    if args.cores is None:
        args.cores = protocol.cores
    if args.cores < 1:
        raise ValueError("--cores must be positive")
    args.preprocessing = args.preprocessing or protocol.preprocessing
    args.protocol = replace(
        protocol, method=args.method, preprocessing=args.preprocessing, cores=args.cores,
        tractseg_fibers=args.fibers, tractseg_image=args.tractseg_image,
    )
    if args.method in ("kul", "both"):
        if not args.config:
            raise ValueError("KUL requires a version 1 protocol with --config")
        args.protocol.kul_targets(args.bundles)


def parse(argv=None):
    parser = argparse.ArgumentParser(
        prog="dualtract" if Path(sys.argv[0]).name == "dualtract" else "python -m tractography",
        description="DualTract generates native TCK bundles with KUL, TractSeg or both in sequence. "
                    "See status.json for current results under each method's native/, aligned/ "
                    "and dicom/ directories.",
        epilog="Explicit options override protocol values, then built-in defaults apply. "
               "DICOM export implies T1 alignment. Receiving-system acceptance is unverified.",
        allow_abbrev=False,
    )
    unified = parser.add_argument_group("unified options")
    unified.add_argument("--method", choices=METHODS, help="Override config method (default tractseg).")
    unified.add_argument("--resume", action="store_true",
                         help="Repeat the same case and --out to verify completed stages before reuse")
    unified.add_argument("--align", action="store_true",
                         help="Also write checked native T1 bundles per method. Requires visual review.")
    unified.add_argument("--config", type=path, help="Version 1 YAML protocol. DICOM needs conversion.config with reviewed JSON rules. Required for KUL.")
    unified.add_argument("--subject", type=label, help="Subject label without sub-")
    unified.add_argument("--session", type=label, help="Session label without ses-")
    unified.add_argument("--cores", type=int, help="Shared CPU budget (default 1)")
    unified.add_argument("--preprocessing", choices=PREPROCESSING,
                         help="Historical paired correction by default. Extended adds shared "
                              "HD-BET extraction, ANTs bias correction and signal drift correction.")
    unified.add_argument("--kul-anatomy", type=path,
                         help="Private JSON with KUL structural NIfTI paths or a reviewed lesion mask")
    unified.add_argument("--processing-record", type=path,
                         help="Private JSON documenting the unified --preprocessed image and gradients")
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--dicom", type=path, help="Single exported MR study directory")
    source.add_argument("--raw", type=path, help="Raw diffusion NIfTI")
    source.add_argument("--preprocessed", type=path, help="Corrected diffusion NIfTI with --processing-record and matching gradients")
    parser.add_argument("--out", type=Path, required=True, help="New private directory, or existing with --resume")
    parser.add_argument("--t1", type=path, help="Native T1 for either NIfTI mode")
    parser.add_argument("--bval", type=path, help="Defaults to the matching .bval")
    parser.add_argument("--bvec", type=path, help="Defaults to the matching .bvec")
    parser.add_argument("--dwi-uid", help="DICOM SeriesInstanceUID for primary DWI")
    parser.add_argument("--t1-uid", help="DICOM SeriesInstanceUID for target T1")
    parser.add_argument("--reverse-uid", help="DICOM SeriesInstanceUID for reverse b0 or DWI")
    parser.add_argument("--reverse", type=path, help="Opposite phase b0 or DWI required for --raw")
    parser.add_argument("--pe-dir", choices=("i", "i-", "j", "j-", "k", "k-"),
                        help="BIDS phase direction if missing from raw DWI metadata")
    parser.add_argument("--readout", type=float, help="Total readout time in seconds if missing")
    parser.add_argument("--bundles", nargs="+", required=True, help="KUL IDs (e.g. AF_all_LT DRT_RT), TractSeg names, or paired TractSeg names for both (e.g. AF_left CST_right)")
    parser.add_argument("--fibers", type=int, help="TractSeg streamlines per bundle (default 5000)")
    parser.add_argument("--tractseg-image", help="Use this Docker image for TractSeg and Tracking")
    export = parser.add_mutually_exclusive_group()
    export.add_argument("--export-template", type=path,
                        help="Export via Karawun using a matching T1 DICOM. NIfTI input "
                             "requires SeriesInstanceUID in the T1 JSON sidecar.")
    export.add_argument("--export-dicom", action="store_true",
                        help="Export using the selected T1 series from --dicom.")
    args = parser.parse_args(argv)
    output = args.out.expanduser()
    if output.is_symlink():
        parser.error("--out cannot be a symbolic link")
    args.out = output.resolve()
    if args.resume:
        if not args.out.is_dir():
            parser.error("--resume requires an existing unified run")
        for option, value in vars(args).items():
            if option != "out" and isinstance(value, Path) and value.is_relative_to(args.out):
                parser.error("Keep all resume inputs outside --out")
    elif args.out.exists():
        parser.error("--out must be a new directory")
    if args.dicom:
        if any((args.t1, args.bval, args.bvec, args.reverse)):
            parser.error("DICOM inputs use series UIDs rather than NIfTI paths")
        if args.out == args.dicom or args.dicom in args.out.parents:
            parser.error("Write outputs outside the DICOM directory")
    else:
        if not args.t1:
            parser.error("Both NIfTI modes require --t1")
        if any((args.dwi_uid, args.t1_uid, args.reverse_uid)):
            parser.error("Series UID arguments require --dicom")
        if args.preprocessed and any(x is not None for x in (args.pe_dir, args.readout, args.reverse)):
            parser.error("Raw correction arguments cannot be used with --preprocessed")
        if args.reverse and args.reverse == args.raw:
            parser.error("Use a separate reverse reference")
    try:
        validate_bundles(args.bundles)
        _configure(args)
    except ValueError as exc:
        parser.error(str(exc))
    return args


def main(argv=None):
    args = parse(argv)
    try:
        execute(args)
    except Exception as exc:
        print(f"Workflow error: {exc}", file=sys.stderr)
        return 1
    return 0
