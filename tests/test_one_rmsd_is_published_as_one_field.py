"""One measured quantity gets one field.

scripts/run_exhaustive_disproof.py wrote the same float twice for Angle 1, as
"assignment_rmsd_angstrom": round(rmsd, 3) and "hungarian_rmsd_angstrom":
round(rmsd, 2), producing 4.507 and 4.51 in the emitted report. They are not two
measurements and not two methods agreeing. Nothing in the repository reads the
second key: no test, no script, no page, and the published page does not load the
report at all. The only thing it could do is invite a reader of the artefact to
take 4.507 and 4.51 as independent corroboration.

The committed data/exhaustive_disproof_report.json is deliberately NOT edited. The
paper states the policy for it: that file is left exactly as it was, labels
included, because it is the evidence of what the pipeline emitted, and the gap
between it and what the code would now emit is the correction rather than a defect.
So the fix belongs in the writer and the historical record stands.

This test reads the source rather than running it, because the script imports scipy
and cannot execute in every environment.
"""
from __future__ import annotations

import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
WRITER = ROOT / "scripts" / "run_exhaustive_disproof.py"

# A dict entry whose value is the rmsd variable rounded to some number of places.
ROUNDED_RMSD = re.compile(r'"(?P<key>[A-Za-z0-9_]+)"\s*:\s*round\(\s*rmsd\s*,\s*(?P<places>\d+)\s*\)')


def _source() -> str:
    if not WRITER.exists():
        pytest.skip("scripts/run_exhaustive_disproof.py is not present at this ref")
    return WRITER.read_text(encoding="utf-8")


def test_the_rmsd_is_emitted_under_exactly_one_key() -> None:
    hits = [(m.group("key"), m.group("places")) for m in ROUNDED_RMSD.finditer(_source())]
    assert len(hits) <= 1, (
        "the same RMSD value is emitted under more than one key, which reads as two "
        f"measurements: {hits}"
    )


def test_the_hungarian_alias_is_not_reintroduced() -> None:
    assert "hungarian_rmsd_angstrom" not in _source(), (
        "hungarian_rmsd_angstrom is back in the writer; it duplicated "
        "assignment_rmsd_angstrom at a coarser rounding and was read by nothing"
    )


def test_the_historical_artefact_keeps_its_own_record() -> None:
    """The committed report must keep both keys: it is evidence, not a claim."""
    report = ROOT / "data" / "exhaustive_disproof_report.json"
    if not report.exists():
        pytest.skip("data/exhaustive_disproof_report.json is not present at this ref")
    text = report.read_text(encoding="utf-8")
    assert "hungarian_rmsd_angstrom" in text, (
        "the committed report was edited to remove the duplicate key. The paper states "
        "that this file is left exactly as the pipeline emitted it; correcting the writer "
        "is the fix, and rewriting the evidence is not"
    )
