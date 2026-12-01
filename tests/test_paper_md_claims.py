"""Guards the JOSS software paper against the artefacts it describes.

Four cells in paper/paper.md's candidate table disagreed with
data/contenders_ledger.csv. Two of them, the naive control's amylase score and
its selectivity difference, had already been found and corrected in
FALSIFICATION_BENCHMARK.md earlier in this review, and the test written then
parsed that one file, so the same two figures survived in a document carrying an
author's name. The lesson is in the shape of the guard rather than in the
values: a sweep that asks "does this withdrawn figure appear anywhere" catches
the next copy, and a table test pinned to one path does not.

The table in paper/paper.md is transposed against the one in
FALSIFICATION_BENCHMARK.md: parameters run down the rows and candidates across
the columns, so it needs its own parser rather than the positional one in
tests/test_paper_numbers.py.
"""

import re
import csv
import json
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
JOSS = REPO_ROOT / "paper" / "paper.md"
LEDGER = REPO_ROOT / "data" / "contenders_ledger.csv"
BENCHMARK_JSON = REPO_ROOT / "demo_data" / "results" / "falsification_benchmark.json"

# Row label fragment -> (ledger column, how many numbers in the cell to check).
# "all" means every number in the cell has to be a recorded value, which is what
# makes the test catch a second figure smuggled into a cell. "first" is for the
# cells that carry a threshold or a subscript alongside the value.
TABLE_ROWS = {
    "GTF-SI (3AIC) Vina Affinity": ("vina_3aic_kcal", "all"),
    "Amylase (1SMD) Vina Affinity": ("vina_1smd_kcal", "all"),
    "Host Selectivity": ("selectivity_ddg", "first"),
    "Oral Protease Cleavage Sites": ("protease_sites", "first"),
    "Chitosan Donnan Compatibility": ("q_ph60", "first"),
    "Stephan-Curve pH Switch": ("delta_q_stephan", "first"),
    "Disulfide Bridge Integrity": ("ss_bond_angstrom", "all"),
    "OpenMM Relaxed Potential Energy": ("openmm_relaxed_kj", "all"),
}

# Figures that were published and are in no artefact. Written as the strings a
# document would carry, because the point of the sweep is the textual copy.
WITHDRAWN_FIGURES = {
    "-6.500": "the naive control's amylase score; the ledger records -7.580",
    "-6.50": "the naive control's amylase score; the ledger records -7.580",
    "-1,166.06": "the wild type's relaxed potential energy; both records say -1165.5",
    "-1166.06": "the wild type's relaxed potential energy; both records say -1165.5",
}

# The documents whose job is to record what was withdrawn, so they are the one
# place the withdrawn strings are allowed to appear.
REGISTERS = {
    (REPO_ROOT / "FALSIFICATION_BENCHMARK.md").resolve(),
    (REPO_ROOT / "paper" / "negative_result_GTF-SI.md").resolve(),
    (REPO_ROOT / "paper" / "paper.md").resolve(),
    (REPO_ROOT / "tests" / "test_paper_numbers.py").resolve(),
    Path(__file__).resolve(),
}

SWEPT_SUFFIXES = {".md", ".py", ".json", ".csv", ".html", ".tex", ".ipynb", ".yml", ".txt"}


def _ledger():
    with LEDGER.open(newline="", encoding="utf-8") as fh:
        return {row["sequence"]: row for row in csv.DictReader(fh)}


def _benchmark_json_values(seq, field):
    """Every value the benchmark json records for one sequence and field."""
    if not BENCHMARK_JSON.exists():
        return []
    doc = json.loads(BENCHMARK_JSON.read_text(encoding="utf-8"))
    found = []

    def walk(node):
        if isinstance(node, dict):
            if node.get("sequence") == seq and isinstance(node.get(field), (int, float)):
                found.append(float(node[field]))
            for value in node.values():
                walk(value)
        elif isinstance(node, list):
            for value in node:
                walk(value)

    walk(doc)
    return found


def _numbers(cell):
    """The numbers a table cell states, with the LaTeX wrapping removed.

    \\text{...} goes first because it carries the unit, and the subscript braces
    go next, so that a cell like $Q_{5.2} = +2.75$ does not offer 5.2 as a value.
    """
    text = re.sub(r"\\text\{[^}]*\}", " ", cell)
    text = re.sub(r"_\{[^}]*\}", " ", text)
    text = text.replace("\\mathbf", " ").replace("\\le", " ").replace("\\ge", " ")
    text = text.replace("$", " ").replace("{", " ").replace("}", " ")
    text = text.replace(",", "")
    return [float(m) for m in re.findall(r"[-+]?\d+\.?\d*", text)]


def _joss_table():
    """The candidate table as {sequence: {row label: cell}}."""
    lines = [l for l in JOSS.read_text(encoding="utf-8").splitlines() if l.startswith("|")]
    header = None
    table = {}
    for line in lines:
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        backticked = [re.findall(r"`([A-Z]{5,})`", c) for c in cells]
        if header is None:
            if sum(1 for b in backticked if b) >= 3:
                header = {}
                for idx, b in enumerate(backticked):
                    if b:
                        header[idx] = b[0]
                        table[b[0]] = {}
            continue
        label = cells[0].strip("*").strip()
        for idx, seq in header.items():
            if idx < len(cells):
                table[seq][label] = cells[idx]
    assert header, "the candidate table in paper/paper.md was not found"
    return table


def test_the_joss_table_agrees_with_the_ledger():
    """Every figure in the JOSS table is a figure some artefact records.

    The naive control's amylase score was published as -6.500 and its
    selectivity difference as -1.09 while the ledger recorded -7.580 and -0.006.
    The two were consistent with each other, because -7.586 against -6.500 gives
    -1.086, so only the comparison against the ledger catches them.
    """
    ledger = _ledger()
    table = _joss_table()
    checked = 0
    for seq, row in table.items():
        assert seq in ledger, f"the JOSS table names {seq}, which is not in the ledger"
        for fragment, (column, mode) in TABLE_ROWS.items():
            cell = next((v for k, v in row.items() if fragment in k), None)
            if cell is None:
                continue
            values = _numbers(cell)
            if not values:
                continue
            allowed = [float(ledger[seq][column])] + _benchmark_json_values(seq, column)
            to_check = values if mode == "all" else values[:1]
            for value in to_check:
                assert any(abs(value - a) <= 0.011 for a in allowed), (
                    f"the JOSS table states {value} for {seq} {column} and the "
                    f"recorded values are {allowed}")
                checked += 1
    assert checked >= 20, (
        f"only {checked} cells were compared against the ledger, so this test is "
        "not covering the table it is meant to guard")


def test_no_withdrawn_figure_appears_anywhere_in_the_repository():
    """A figure withdrawn in one document must not survive in another.

    This is the guard the earlier table test should have been. It is a sweep
    rather than a parse, so a copy of the figure in a script, a notebook or a
    page is caught as well as one in a table.
    """
    searched = 0
    for path in sorted(REPO_ROOT.rglob("*")):
        if not path.is_file() or path.suffix not in SWEPT_SUFFIXES:
            continue
        if ".git" in path.parts or path.resolve() in REGISTERS:
            continue
        try:
            text = path.read_text(encoding="utf-8")
        except (UnicodeDecodeError, OSError):
            continue
        searched += 1
        for figure, what in WITHDRAWN_FIGURES.items():
            assert figure not in text, (
                f"{path.relative_to(REPO_ROOT)} carries the withdrawn figure "
                f"{figure}, which is {what}")
    assert searched > 50, (
        f"only {searched} files were swept, so this test is not covering the "
        "repository it is meant to guard")


def test_the_two_batteries_are_not_confused():
    """There are two batteries and a document has to say which one it means.

    falsification_engine.run_falsification_audit builds six gates, named Angle 1
    to Angle 6, and that is the screen reported in FALSIFICATION_BENCHMARK.md.
    scripts/run_exhaustive_disproof.py is a separate twelve-angle battery, and
    data/exhaustive_disproof_report.json is its record. I corrected the JOSS
    paper's "6-angle" to twelve on the strength of the report's length before
    checking which battery the paper described, and had to put it back. So this
    test pins the distinction rather than a count: both numbers have to appear,
    and neither may be stated as the only one.
    """
    engine = (REPO_ROOT / "falsification_engine.py").read_text(encoding="utf-8")
    gates = re.findall(r'"gate(\d+)_[a-z_]+":', engine)
    assert sorted(int(g) for g in gates) == [1, 2, 3, 4, 5, 6], (
        f"the screening engine now builds gates {sorted(set(gates))}, so every "
        "document that states six needs restating")
    report = json.loads((REPO_ROOT / "data" / "exhaustive_disproof_report.json").read_text(encoding="utf-8"))
    assert len(report["angles"]) == 12, (
        f"the disproof report now holds {len(report['angles'])} angles, so every "
        "document that states twelve needs restating")
    text = JOSS.read_text(encoding="utf-8")
    assert "six-gate" in text and "twelve angles" in text, (
        "paper/paper.md no longer names both batteries, so a reader cannot tell "
        "which one a count refers to")

    # "6/6 Gates Cleared" standing alone is the form that reads as validation.
    # The count is right; the engine's own verdict string carries the
    # qualification and so must anything that publishes the count.
    searched = 0
    for path in sorted(REPO_ROOT.rglob("*")):
        if not path.is_file() or path.suffix not in SWEPT_SUFFIXES:
            continue
        if ".git" in path.parts or path.resolve() == Path(__file__).resolve():
            continue
        try:
            body = path.read_text(encoding="utf-8")
        except (UnicodeDecodeError, OSError):
            continue
        searched += 1
        assert "6/6 Gates Cleared" not in body and "6/6 Gates \u00b7" not in body, (
            f"{path.relative_to(REPO_ROOT)} publishes the gate count without "
            "the qualification that clearing an in silico screen is not "
            "evidence of inhibition")
    assert searched > 50, f"only {searched} files were swept"


def test_the_joss_paper_does_not_assert_the_minimisation_ran():
    """The repository cannot say which force field minimised any structure.

    The builder that produced the deposited conformers discarded the return
    value of its MMFF94 call, and RDKit reports an unavailable force field as a
    return code rather than an exception, so a molecule without MMFF94
    parameters proceeded to docking on its embedded geometry and nothing
    recorded it. The paper may say the call is made. It may not say it ran.
    """
    text = JOSS.read_text(encoding="utf-8")
    for claim in ("energy-minimized using the MMFF94 force field",
                  "conformer generation via RDKit MMFF94",
                  "RDKit MMFF94 Engine"):
        assert claim not in text, (
            f"paper/paper.md asserts {claim!r}, which the repository cannot "
            "substantiate for any deposited structure")
    assert "cannot state which force field" in text, (
        "paper/paper.md no longer records that the minimisation outcome is "
        "unrecorded, so a reader cannot tell what the geometries rest on")


def test_the_joss_paper_does_not_present_the_calibration_as_a_pass():
    """Angle 1 is recorded as CALIBRATION_FAILED and the paper has to say so."""
    report = json.loads((REPO_ROOT / "data" / "exhaustive_disproof_report.json").read_text(encoding="utf-8"))
    angle1 = report["angles"][0]
    assert angle1["classification"] == "CALIBRATION_FAILED" and angle1["passed"] is False, (
        "angle 1 is no longer recorded as a failed calibration, so the paper's "
        "wording needs rechecking against it")
    text = JOSS.read_text(encoding="utf-8")
    assert "Calibrated Positive Controls" not in text, (
        "paper/paper.md lists the redocking as a calibrated positive control, "
        "and the recorded classification is CALIBRATION_FAILED")
    rmsd = f"{angle1['assignment_rmsd_angstrom']}"
    assert rmsd in text, (
        f"paper/paper.md does not state the recorded redocking RMSD of {rmsd} "
        "Angstroms, so the failure is not visible to a reader")


def test_the_joss_paper_sources_the_scoring_error():
    """2.85 kcal/mol is Vina's authors' own reported standard error.

    The paper called it unsourced after the source had been read, which
    understates what the constant is and overstates the project's own rigour in
    the same sentence.
    """
    text = JOSS.read_text(encoding="utf-8")
    assert "is not sourced in this work" not in text, (
        "paper/paper.md still calls the 2.85 kcal/mol scoring error unsourced, "
        "and it is the standard error Vina's authors report over their own "
        "190-complex test set")
    window = text[max(0, text.find("2.85") - 400): text.find("2.85") + 400]
    assert "@Trott2010" in window, (
        "the 2.85 kcal/mol figure in paper/paper.md is not cited to Trott2010 "
        "within the surrounding text")
