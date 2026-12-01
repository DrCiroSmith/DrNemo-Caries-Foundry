"""The redocking RMSD must not be published as a symmetry-corrected quantity.

What the code computes is a minimum over pairings that match each heavy atom to one
of the same element. A symmetry-corrected RMSD is a minimum over the ligand's graph
automorphisms. Every automorphism is an element-preserving pairing and the converse
is false, so the automorphism pairings are a subset and the element-matched minimum
is a LOWER BOUND on the symmetry-corrected value, never equal to it.

Direction matters, which is why this is guarded rather than left to review. The old
label made a failed calibration look better than it is: the true deviation from the
crystallographic pose is at least the published 4.507 A.

The symmetry-corrected value cannot be computed from what this repository ships at
all. The committed reference ligand has 44 HETATM records and no connectivity, no
pose file carries a CONECT record, and no code here derives a bond graph, so the
automorphism group is undefined without re-perceiving the topology first.

Scope note. A character window around each mention was deliberately NOT used here.
The same mistake was made in tests/test_page_discloses_the_null_composition.py and
caught only by mutation: a new mention inserted a few characters from an existing
disclosure passes a proximity test while still being undisclosed. The scope below is
the mention's own source line, widened to its blank-line-delimited block only when
the line alone carries no disclosure.
"""
from __future__ import annotations

import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent

# Documents a reader meets. The LaTeX preprint is excluded on purpose: its source is
# retained unchanged by an explicit decision and its defects are reported, not edited.
PROSE = [
    "paper/negative_result_GTF-SI.md",
    "README.md",
    "FALSIFICATION_BENCHMARK.md",
    "docs/index.html",
    "docs/FORMAL_INVARIANTS.md",
]

# The label, in any spelling a reader would recognise.
LABEL = re.compile(r"symmetry[ _-]?correct(?:ed|ion)?", re.I)

# Identifiers that legitimately carry the old name; the rename is a separate change.
IDENTIFIERS = ("compute_symmetry_corrected_rmsd", "test_prop_symmetry_corrected_rmsd_invariants")

# Any one of these in scope means the mention is being disclaimed rather than asserted.
MARKERS = (
    "lower bound",
    "not a symmetry",
    "not a graph-symmetry",
    "subset of",
    "subset and",
    "are a subset",
    "overstated",
    "stricter name",
    "identifier is wrong",
)


def _read(rel: str) -> str:
    p = ROOT / rel
    if not p.exists():
        pytest.skip(f"{rel} is not present at this ref")
    return p.read_text(encoding="utf-8")


def _in_identifier(text: str, at: int, end: int) -> bool:
    for ident in IDENTIFIERS:
        start = 0
        while True:
            i = text.find(ident, start)
            if i == -1:
                break
            if i <= at and end <= i + len(ident):
                return True
            start = i + 1
    return False


def _scope(text: str, at: int) -> str:
    """The mention's own line, widened to its blank-line block if the line is bare."""
    ls = text.rfind("\n", 0, at) + 1
    le = text.find("\n", at)
    line = text[ls: le if le != -1 else len(text)]
    if any(m in line.lower() for m in MARKERS):
        return line
    bs = text.rfind("\n\n", 0, at)
    bs = 0 if bs == -1 else bs + 2
    be = text.find("\n\n", at)
    be = len(text) if be == -1 else be
    return text[bs:be]


# A length in Angstroms, in any of the four spellings this repository uses.
VALUE = re.compile(r"\d+\.\d+[^.;)]{0,14}?(?:&#8491;|\u00c5|\\AA|\bA\b)")

# Sentence boundaries, including LaTeX and markdown line ends.
SENTENCE = re.compile(r"(?<=[.;:])\s+|\n")

DISCLAIMERS = ("lower bound", "at least", "not a ", "not the ", "overstated", "subset")


def _sentences(text: str):
    pos = 0
    for m in SENTENCE.finditer(text):
        yield pos, text[pos:m.start()]
        pos = m.end()
    yield pos, text[pos:]


@pytest.mark.parametrize("rel", PROSE)
def test_no_number_is_published_under_the_symmetry_corrected_name(rel: str) -> None:
    """The decisive rule: a length may never be attributed to the stricter name.

    Rule A above scopes to a line or block, so in docs/index.html, whose verdict
    paragraph is a single very long line, a new claim inserted beside the existing
    disclosure would satisfy it. This rule does not care where the claim sits: a
    sentence that names the metric AND reports a length in Angstroms must also say
    the figure is a bound rather than the quantity itself.
    """
    text = _read(rel)
    offenders = []
    for base, sentence in _sentences(text):
        hits = [m for m in LABEL.finditer(sentence)
                if not _in_identifier(text, base + m.start(), base + m.end())]
        if not hits or not VALUE.search(sentence):
            continue
        if any(d in sentence.lower() for d in DISCLAIMERS):
            continue
        offenders.append((text[:base].count("\n") + 1, sentence.strip()[:110]))
    assert not offenders, (
        f"{rel} reports a length in Angstroms as a symmetry-corrected quantity, "
        f"at (line, sentence): {offenders}"
    )


@pytest.mark.parametrize("rel", PROSE)
def test_no_undisclaimed_symmetry_correction_claim(rel: str) -> None:
    text = _read(rel)
    offenders = []
    for m in LABEL.finditer(text):
        if _in_identifier(text, m.start(), m.end()):
            continue
        scope = _scope(text, m.start()).lower()
        if not any(mk in scope for mk in MARKERS):
            offenders.append((m.group(0), text[:m.start()].count("\n") + 1))
    assert not offenders, (
        f"{rel} calls the metric symmetry-corrected without saying it is a lower bound, "
        f"at (text, line): {offenders}"
    )


def test_paper_states_the_containment_argument_and_its_direction() -> None:
    """The argument has to survive as an argument, not as scattered vocabulary.

    A first version of this test asserted only that the words element-matched, lower
    bound, automorphism and at least 4.507 appeared somewhere in the file. Mutation
    showed that was not a test: deleting the containment reasoning and replacing it
    with "the two are closely related measures" left every one of those tokens alive
    elsewhere in the paper, and all tests passed. A claim is load-bearing only if the
    step that justifies it is in the same sentence as the thing it justifies.
    """
    text = _read("paper/negative_result_GTF-SI.md")
    low = text.lower()
    for needed in ("element-matched", "lower bound", "at least 4.507"):
        assert needed in low, f"the paper no longer states {needed!r}"

    # The reasoning step: one sentence must tie the automorphisms to the containment.
    carriers = [
        sentence for _, sentence in _sentences(text)
        if "automorphism" in sentence.lower()
        and any(k in sentence.lower() for k in ("subset", "cannot exceed", "converse is false"))
    ]
    assert carriers, (
        "the paper states the lower-bound conclusion but no sentence carries the step "
        "that justifies it: that the automorphism pairings are a subset of the "
        "element-preserving ones, so the minimum over the larger set cannot exceed it"
    )

    # And the direction, in the same sentence as the figure it applies to.
    directed = [
        sentence for _, sentence in _sentences(text)
        if "at least 4.507" in sentence.lower()
        and any(k in sentence.lower() for k in ("calibration", "deviation", "failure"))
    ]
    assert directed, "no sentence ties the at-least-4.507 bound to the calibration verdict"


def test_headline_redocking_figure_is_labelled_element_matched() -> None:
    for rel, token in (
        ("paper/negative_result_GTF-SI.md", "element-matched heavy-atom RMSD of 4.507"),
        ("README.md", "Element-matched heavy-atom RMSD 4.507 A"),
    ):
        assert token in _read(rel), f"{rel} no longer labels 4.507 A as element-matched"


def test_the_computing_script_does_not_assert_the_stricter_name() -> None:
    src = _read("scripts/compute_redocking_rmsd.py")
    assert "which is the symmetry-corrected measure" not in src
    assert "lower bound on the symmetry-corrected RMSD" in src
    assert "(symmetry corrected)" not in src


def test_file_order_rmsd_is_not_offered_as_a_bound() -> None:
    """9.313 A is one arbitrary pairing: the redocked file's atom names are generic."""
    text = _read("FALSIFICATION_BENCHMARK.md")
    if "9.313" in text:
        assert "not an upper bound" in text, (
            "FALSIFICATION_BENCHMARK.md quotes the file-order RMSD without saying it bounds nothing"
        )
