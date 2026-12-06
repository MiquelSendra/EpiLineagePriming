"""Locate the data root.

All scripts read inputs relative to a single data root that mirrors the
layout described in docs/DATA.md. Set it once:

    export EPIPRIME_ROOT=/path/to/EpiLineagePriming_data

If unset, the current working directory is used.
"""
import os
from pathlib import Path

ROOT = Path(os.environ.get("EPIPRIME_ROOT", os.getcwd()))


def p(*parts) -> Path:
    return ROOT.joinpath(*parts)
