"""Guards on what FALSIFICATION_BENCHMARK.md says about itself.

The document's status banner now carries two limits: the amylase active-site
triad it docks against was stated with no source, and the reason the project
builds disulfide-closed macrocycles rather than linear peptides is never tested
here. Both of those are claims about artefacts, so they are checked against the
artefacts rather than against the prose that states them.

Nothing here pins the wording of the preprint's two hurdle sentences. Those are
sentences the review is asking to be rewritten, and a guard that failed because
they were rewritten would be a guard against the fix.
"""

from __future__ import annotations

import csv
import re
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
BENCHMARK = REPO / "FALSIFICATION_BENCHMARK.md"
LEDGER = REPO / "data" / "contenders_ledger.csv"
PREPRINT = REPO / "manuscript" / "DrNemo_Preprint.tex"
POSES = REPO / "data" / "poses"

TRIAD = (re.compile(r"\b(?:Asp|D)\s?197\b"),
         re.compile(r"\b(?:Glu|E)\s?233\b"),
         re.compile(r"\b(?:Asp|D)\s?300\b"))
SOURCED = ("Rydberg", "10.1021/bi011821z", "pancreat")
LINEAR_CONTROLS = ("SPHWRPWHS", "AHWRPWH")


def _flat(text: str) -> str:
    """Markdown here is hard wrapped, so a sentence spans lines."""
    return re.sub(r"\s+", " ", text)


def _ledger_rows():
    with LEDGER.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def test_the_benchmark_sources_the_amylase_triad_wherever_it_states_it():
    """Angle 2 docks against a triad this document asserted with no citation.

    The residues are reported by Rydberg et al. 2002 for the pancreatic enzyme,
    not the salivary one this angle uses, so the citation and that limitation
    travel together. If the triad is ever stated again somewhere in this file
    without either, the claim is back to being unsourced.
    """
    lines = BENCHMARK.read_text(encoding="utf-8").splitlines()
    unsourced = []
    for number, line in enumerate(lines, 1):
        if not all(pattern.search(line) for pattern in TRIAD):
            continue
        window = _flat(" ".join(lines[max(0, number - 4):number + 4]))
        if not any(marker.lower() in window.lower() for marker in SOURCED):
            unsourced.append(f"FALSIFICATION_BENCHMARK.md:{number}")
    assert not unsourced, (
        f"these lines state the amylase catalytic triad with no source and no "
        f"note that the available source is for the pancreatic enzyme: {unsourced}")


def test_every_ledger_row_is_cyclic_so_the_premise_is_untested_here():
    """The banner says no linear peptide was ever scored. Recount it.

    Two independent columns record the topology, and the banner's own numbers
    come from them, so if a linear row is ever added the banner stops being
    true and this says so.
    """
    rows = _ledger_rows()
    assert rows, "the ledger is empty, so this guard proves nothing"

    open_chain = [r["sequence"] for r in rows
                  if not (r["sequence"].startswith("C") and r["sequence"].endswith("C"))]
    lengths = [float(r["ss_bond_angstrom"]) for r in rows if r["ss_bond_angstrom"].strip()]
    assert not open_chain, (
        f"{len(open_chain)} ledger rows are not cysteine-closed, so the banner's "
        f"claim that every candidate scored here is cyclic is now false: {open_chain[:5]}")
    assert len(lengths) == len(rows), (
        f"only {len(lengths)} of {len(rows)} rows carry a disulfide length, so the "
        f"second route to the same claim no longer covers every row")

    banner = _flat(BENCHMARK.read_text(encoding="utf-8"))
    assert f"All {len(rows)} rows of" in banner, (
        f"the banner does not state the ledger's own row count of {len(rows)}")
    assert f"between {min(lengths):.3f} and {max(lengths):.3f} Angstroms" in banner, (
        f"the banner does not state the ledger's own disulfide range of "
        f"{min(lengths):.3f} to {max(lengths):.3f} Angstroms")


@pytest.mark.parametrize("sequence", LINEAR_CONTROLS)
def test_no_linear_control_is_docked_against_amylase(sequence):
    """The hurdle is about linear peptides cross-reacting with amylase.

    Neither linear control tests it: both are docked against 3AIC only. The
    check is on the committed poses and the ledger rather than on any summary,
    because a summary is what got this wrong in the first place.
    """
    assert sequence not in {r["sequence"] for r in _ledger_rows()}, (
        f"{sequence} is now a ledger row, so the banner's claim that neither "
        f"linear control appears in the ledger is stale")
    # Bounded, because AHWRPWH is a substring of the lead CAHWRPWHC and an
    # unbounded match made this guard fail on the lead's own amylase poses.
    token = re.compile(rf"(?<![A-Za-z]){sequence}(?![A-Za-z])")
    against_amylase = sorted(p.name for p in POSES.glob("*")
                             if token.search(p.name) and "1smd" in p.name.lower())
    assert not against_amylase, (
        f"{sequence} now has a pose against amylase ({against_amylase}), so the "
        f"banner's claim that no linear peptide was scored against 1SMD is stale")


def test_the_hurdle_items_citation_state_is_what_the_banner_describes():
    """The banner says one hurdle is uncited and the other's citation is wrong.

    Only the citation state is checked, never the sentences themselves, since
    those are what the review asks to be rewritten. A failure here means the
    preprint's citations moved and the banner needs rereading, not that the
    rewrite was wrong.
    """
    text = PREPRINT.read_text(encoding="utf-8")
    blocks = re.findall(r"\\begin\{enumerate\}(.*?)\\end\{enumerate\}", text, re.S)
    assert len(blocks) == 1, (
        f"the preprint now has {len(blocks)} enumerate blocks, so the two hurdle "
        f"items can no longer be located by structure and this guard needs rewriting")

    items = [part for part in re.split(r"\\item\b", blocks[0])[1:]]
    assert len(items) == 2, f"the hurdle list now has {len(items)} items, not two"

    first_citations = re.findall(r"\\cite\{([^}]*)\}", items[0])
    second_citations = re.findall(r"\\cite\{([^}]*)\}", items[1])
    assert not first_citations, (
        f"the first hurdle now cites {first_citations}, so the banner's statement "
        f"that it carries no citation is out of date and needs rereading")
    assert second_citations == ["Ramasubbu1996"], (
        f"the second hurdle now cites {second_citations} rather than Ramasubbu1996, "
        f"so the banner's withdrawal names a citation the body no longer makes")
