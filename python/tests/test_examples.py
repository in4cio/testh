"""Runs the programs in python/examples and compares with their expected output."""
import math
import re
import subprocess
import sys
from pathlib import Path

import pytest

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


def same(a, b):
    try:
        return math.isclose(float(a), float(b), rel_tol=1e-5, abs_tol=0.002)
    except ValueError:
        return a == b


@pytest.mark.parametrize("path", sorted(EXAMPLES.glob("*.py")), ids=lambda p: p.stem)
def test_example(path, tmp_path):
    out = subprocess.run([sys.executable, str(path)], cwd=tmp_path, check=True,
                         capture_output=True, text=True).stdout
    expected = (EXAMPLES / "expected" / f"{path.stem}.txt").read_text()
    words, wanted = (re.split(r"[\s,\[\]]+", s.strip()) for s in (out, expected))
    assert len(words) == len(wanted)
    assert all(same(a, b) for a, b in zip(words, wanted)), out
