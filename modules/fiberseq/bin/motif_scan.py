#!/usr/bin/env python3
"""Deprecated shim: the motif scan engine now lives in modules/motif/bin/."""
import pathlib
import runpy
import sys

_TARGET = pathlib.Path(__file__).resolve().parents[2] / "motif" / "bin" / "motif_scan.py"
sys.argv[0] = str(_TARGET)
runpy.run_path(str(_TARGET), run_name="__main__")
