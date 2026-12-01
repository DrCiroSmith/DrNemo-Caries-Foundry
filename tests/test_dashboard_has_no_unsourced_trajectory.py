"""Guards the removal of the dashboard's Evolution tab.

The tab published a hardcoded JavaScript payload, EVOLUTION_DATA, holding 144
sequences across 20 labelled generations on a score scale running 75.77 to
91.68. No run of this project produced it: the ledger holds 260 rows spanning
generations 0 to 7, and exactly one of the payload's 144 sequences appears in
it. The page carried no wording marking the panel as a demonstration, a
simulation or an example, so a reader saw 20 generations of a search that never
ran.

These tests are pinned to the meaning rather than to the identifier, because
the earlier guard in this suite that was pinned to one file's wording let the
same defect survive in two other files. A payload under any name, declaring any
generation the ledger does not hold, fails here; so does a panel or navigation
entry offering a trajectory the repository cannot source. The check that the
tab count is internally consistent is included because the removal had to
renumber two tab indices and change the indicator's width divisor, and a stale
divisor would have been invisible on the rendered page.
"""
from __future__ import annotations

import csv
import json
import pathlib
import re

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
PAGE = ROOT / "docs" / "index.html"
LEDGER = ROOT / "data" / "contenders_ledger.csv"

# Words a navigation entry or panel heading would use to offer a generational
# trajectory to a reader. Matched case-insensitively against visible text.
TRAJECTORY_WORDS = ("evolution", "trajectory", "generational", "lineage")


def _page() -> str:
    return PAGE.read_text(encoding="utf-8")


def _script_bodies(html: str) -> str:
    return "\n".join(re.findall(r"<script[^>]*>(.*?)</script>", html, re.S))


def _ledger_generations() -> set[int]:
    with LEDGER.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    column = next(c for c in rows[0] if c.strip().lower() == "generation")
    out = set()
    for row in rows:
        value = (row[column] or "").strip()
        if value:
            out.add(int(float(value)))
    return out


def test_the_ledger_still_has_a_generation_column_to_check_against():
    """If this fails the other tests here are not checking anything."""
    generations = _ledger_generations()
    assert generations, "the ledger declares no generations, so the guard below is vacuous"
    assert max(generations) <= 7, (
        f"the ledger now reaches generation {max(generations)}; if a longer search really ran, "
        "update this bound deliberately rather than loosening the guard below"
    )


def _unsourced_generation_payloads() -> list[tuple[str, int]]:
    """Every generation any payload in the page declares that the ledger does not.

    Pinned to the meaning: any JavaScript array-of-objects literal in the page
    whose entries carry a generation field is checked against the ledger,
    whatever the variable is called.
    """
    allowed = _ledger_generations()
    scripts = _script_bodies(_page())
    offenders: list[tuple[str, int]] = []
    examined = 0

    for match in re.finditer(r"(?:const|let|var)\s+([A-Za-z_$][\w$]*)\s*=\s*(\[)", scripts):
        name = match.group(1)
        start = match.end(1)
        start = scripts.index("[", start)
        depth = 0
        end = None
        for index in range(start, len(scripts)):
            char = scripts[index]
            if char in "[{":
                depth += 1
            elif char in "]}":
                depth -= 1
                if depth == 0:
                    end = index + 1
                    break
        if end is None:
            continue
        literal = scripts[start:end]
        if not re.search(r"\bgen(?:eration)?\b\s*:", literal):
            continue
        examined += 1
        try:
            payload = json.loads(re.sub(r"([{,]\s*)([A-Za-z_$][\w$]*)(\s*:)", r'\1"\2"\3', literal))
        except (ValueError, TypeError):
            pytest.fail(
                f"{name} looks like a generation payload but could not be parsed, so it cannot "
                "be checked against the ledger; the earlier defect was exactly such a payload"
            )
        for entry in payload if isinstance(payload, list) else []:
            if not isinstance(entry, dict):
                continue
            for key in ("gen", "generation"):
                if key in entry:
                    try:
                        value = int(float(entry[key]))
                    except (ValueError, TypeError):
                        continue
                    if value not in allowed:
                        offenders.append((name, value))

    assert examined, "no generation payload was examined, so this check is vacuous"
    return sorted(set(offenders))


def test_the_removed_evolution_payload_has_not_returned():
    """The 144-sequence, 20-generation payload and its file are both gone."""
    offenders = _unsourced_generation_payloads()
    returned = [name for name, _ in offenders if "evolution" in name.lower()]
    assert not returned, f"the evolution payload is back in the page as {sorted(set(returned))}"

    stale = sorted(
        path.relative_to(ROOT).as_posix()
        for path in (ROOT / "docs").rglob("*.json")
        if "evolution" in path.name.lower()
    )
    assert not stale, (
        "a standalone copy of the trajectory payload is served from the published docs root: "
        f"{stale}. docs/data/evolution_data.json held the same 144 sequences and generations 1 "
        "to 20, and nothing in the repository referenced it, so removing only the inline payload "
        "left the data fetchable at the site's own URL."
    )


@pytest.mark.xfail(
    strict=True,
    reason=(
        "Known, unfixed, and awaiting a decision. The candidate inspector's LEADS payload "
        "publishes a five-step lineage, badged Gen 5 Lead #5 through Gen 18 Lead #2 and ending "
        "at generation 20. Four of its five sequences (CRRRWFRRRRC, CRRRWWPRRRC, CRRRAWPRRRC, "
        "CRRAGWPRRRC) are in no row of the ledger under any rotation or reverse, and the fifth, "
        "CRRRWWRRRRC, is in the ledger once, as naive_baseline_CRRRWWRRRRC at generation 0 with "
        "status FALSIFIED_ORAL_BARRIER, so the page shows the naive control as the end point of "
        "twenty generations of selection. Its -7.586 kcal/mol agrees with the ledger exactly; the "
        "other four scores do not come from any run record. This test flips to a failure the "
        "moment the payload is corrected, which is the point: do not delete this marker, update "
        "it."
    ),
)
def test_no_payload_in_the_page_declares_a_generation_the_ledger_does_not_hold():
    offenders = _unsourced_generation_payloads()
    allowed = _ledger_generations()
    assert not offenders, (
        "the page publishes generations no run of this project produced: "
        + ", ".join(f"{name} declares generation {value}" for name, value in offenders)
        + f". The ledger holds {min(allowed)} to {max(allowed)}."
    )


def test_the_page_offers_no_trajectory_view_to_a_reader():
    """No navigation entry, heading or tab pane may advertise one."""
    html = _page()
    visible = re.sub(r"<script[^>]*>.*?</script>", " ", html, flags=re.S)
    visible = re.sub(r"<style[^>]*>.*?</style>", " ", visible, flags=re.S)

    found = []
    for element in re.finditer(
        r"<(button|h1|h2|h3|a)\b[^>]*>(.*?)</\1>", visible, re.S | re.I
    ):
        text = re.sub(r"<[^>]+>", " ", element.group(2))
        text = " ".join(text.split())
        lowered = text.lower()
        for word in TRAJECTORY_WORDS:
            if word in lowered:
                found.append(text)
                break

    assert not found, (
        "the page offers a generational trajectory view again: "
        + "; ".join(sorted(set(found)))
        + ". Nothing in this repository can source one."
    )


def test_the_tab_machinery_is_internally_consistent_after_the_removal():
    """Nav buttons, panes, indicator divisor and tab indices must agree.

    The removal cut one of four tabs. Three things had to change together: the
    indicator's width divisor, the index each remaining tab switches to, and the
    pane count. A stale divisor renders wrongly without any error.
    """
    html = _page()

    panes = [
        pane
        for pane in re.findall(r'id="(tab-[\w-]+)"', html)
        if pane != "tab-indicator"  # the sliding indicator, not a pane
    ]
    nav_indices = [int(index) for index in re.findall(r"switchTab\('tab-[\w-]+',\s*(\d+)\)", html)]

    assert len(panes) == len(set(panes)), f"duplicate tab pane ids: {panes}"
    assert len(panes) == len(nav_indices), (
        f"{len(panes)} tab panes but {len(nav_indices)} navigation entries: {panes} vs {nav_indices}"
    )
    assert sorted(nav_indices) == list(range(len(panes))), (
        f"tab indices are not 0..{len(panes) - 1}: {sorted(nav_indices)}"
    )

    divisors = {int(d) for d in re.findall(r"calc\(\(100% - [\d.]+px\) / (\d+)\)", html)}
    assert divisors, "no tab indicator width rule found, so its divisor cannot be checked"
    assert divisors == {len(panes)}, (
        f"the tab indicator divides by {sorted(divisors)} but there are {len(panes)} tabs"
    )
