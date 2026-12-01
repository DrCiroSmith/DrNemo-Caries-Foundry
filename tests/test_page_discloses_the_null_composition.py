"""The page may not state the 39-member null without stating what it is matched to.

Section 3.3 of paper/negative_result_GTF-SI.md establishes that all 39 scrambled
controls are permutations of the parent CPHWRPWHC at 86 heavy atoms, that the lead
CAHWRPWHC has 84, and that zero of the 39 are composition-matched to the lead. That
disclosure reached the paper and, until this guard, reached nothing on the published
page, which described the shuffles as "built from the same chemical pieces".

The direction matters and runs against the project's own interest in both ways. An
unmatched null cannot show the lead beats noise, and it equally cannot show the lead
fails to. The page's verdict cites Angle 5 in support of a negative result, so an
undisclosed mismatch there is a claim of a control that does not exist.

The guard is derived from positions, not pinned to strings. It finds every place the
page states the N of 39 null and requires the disclosure inside that mention's own
scope: the same source line, or, for a mention inside one of the plain-English
sanity cells, that cell. A character window was tried first and rejected: a new
mention inserted two cells away from a disclosure passed it, so the window measured
proximity rather than containment.
"""
import re
from pathlib import Path

PAGE = Path(__file__).resolve().parent.parent / "docs" / "index.html"
PAPER = Path(__file__).resolve().parent.parent / "paper" / "negative_result_GTF-SI.md"

DISCLOSURE = "composition-matched to the lead"
NULL_N = re.compile(r"N=39|39 randomly shuffled|39 random shuffles|23 of 39|39 scrambled", re.I)
CELL = '<div class="sanity-cell">'
MAX_CELL = 3000


def _scope(page: str, at: int) -> str:
    """The mention's own line, widened to its sanity cell when one encloses it."""
    start = page.rfind("\n", 0, at) + 1
    end = page.find("\n", at)
    line = page[start:end if end != -1 else len(page)]
    if DISCLOSURE in line:
        return line
    opened = page.rfind(CELL, 0, at)
    if opened == -1:
        return line
    nxt = page.find(CELL, at)
    closed = nxt if nxt != -1 else len(page)
    if closed - opened > MAX_CELL:
        return line
    return page[opened:closed]


def test_every_place_the_page_states_the_39_null_also_states_it_is_not_lead_matched():
    page = PAGE.read_text(encoding="utf-8")
    assert DISCLOSURE in page, (
        f"the page states the 39-member null but never that it is not {DISCLOSURE}"
    )
    markers = list(NULL_N.finditer(page))
    assert markers, "no 39-null mention found on the page; has the markup changed?"
    orphans = [
        (m.group(0), page[:m.start()].count("\n") + 1)
        for m in markers
        if DISCLOSURE not in _scope(page, m.start())
    ]
    assert not orphans, (
        "these places state the 39-member null with no composition disclosure in "
        f"their own line or sanity cell, as (text, line): {orphans}. An unmatched "
        "null supports no conclusion about the lead in either direction, and the "
        "page's verdict cites Angle 5 for a negative one"
    )


def test_the_page_does_not_call_the_shuffles_the_same_chemical_pieces():
    page = PAGE.read_text(encoding="utf-8")
    assert "shuffled versions built from the same chemical pieces" not in page, (
        "that sentence asserts composition matching in the register a lay reader "
        "follows, and all 39 controls are permutations of the parent, not the lead"
    )


def test_the_pages_disclosure_carries_the_papers_own_figures():
    page = PAGE.read_text(encoding="utf-8")
    paper = PAPER.read_text(encoding="utf-8")
    for fact in ("CPHWRPWHC", "CAHWRPWHC", "86 heavy atoms", "84 heavy atoms"):
        assert fact in paper, f"section 3.3 no longer states {fact}; re-derive this guard"
        assert fact in page, (
            f"the page's disclosure has to carry {fact}, which is what makes the "
            "mismatch checkable by a reader rather than asserted"
        )
