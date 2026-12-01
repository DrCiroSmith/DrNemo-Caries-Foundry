"""The vault denominator the page prints must be the size of the payload it queries.

data/contenders_ledger.csv holds 260 rows: 220 designed candidates, 39 scrambled
nulls and one naive baseline control. The sandbox on docs/index.html queries a
VAULT_LOOKUP payload built from the first two groups only, so a reader who types
the naive baseline gets no match. Before these guards the section was headed
"260-Contender Vault" while its own runtime strings said "259-contender vault",
so the heading overstated the payload by the one row it does not serve.

These tests assert the relation, not the number. Adding the naive baseline to the
payload and printing 260 everywhere passes them exactly as 259 everywhere does.
"""

import csv
import json
import re
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
PAGE = REPO / "docs" / "index.html"
LEDGER = REPO / "data" / "contenders_ledger.csv"

# A count the page attaches to the vault: "259-Contender Vault", "259-Vault
# Match", "259-contender vault". Any digits, so a wrong number is caught rather
# than baked in.
VAULT_COUNT = re.compile(r"(\d+)-(?:[Cc]ontender [Vv]ault|[Vv]ault\b)")


def _vault_lookup():
    """The sandbox's own payload, parsed from the page as JSON."""
    text = PAGE.read_text(encoding="utf-8")
    match = re.search(r"const\s+VAULT_LOOKUP\s*=\s*", text)
    assert match, "docs/index.html no longer defines VAULT_LOOKUP"
    start = text.index("{", match.end())
    depth = 0
    for end in range(start, len(text)):
        if text[end] == "{":
            depth += 1
        elif text[end] == "}":
            depth -= 1
            if depth == 0:
                break
    return json.loads(text[start:end + 1])


def _ledger_rows():
    with LEDGER.open(encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def test_every_vault_count_on_the_page_is_the_payload_size():
    served = len(_vault_lookup())
    found = VAULT_COUNT.findall(PAGE.read_text(encoding="utf-8"))
    assert found, "no vault count found on the page; the guard has lost its target"
    wrong = sorted({int(n) for n in found if int(n) != served})
    assert not wrong, (
        "docs/index.html prints vault size "
        + ", ".join(str(n) for n in wrong)
        + f" while VAULT_LOOKUP holds {served} sequences"
    )


def test_the_ledger_accounts_for_every_row_the_payload_omits():
    """260 ledger rows = the payload plus the rows it deliberately leaves out."""
    rows = _ledger_rows()
    served = set(_vault_lookup())
    omitted = [r for r in rows if r["sequence"] not in served]
    assert len(rows) == len(served) + len(omitted)
    # Nothing may be served that the ledger does not record.
    assert served <= {r["sequence"] for r in rows}, (
        "VAULT_LOOKUP serves sequences absent from data/contenders_ledger.csv: "
        + ", ".join(sorted(served - {r["sequence"] for r in rows}))
    )


def test_the_only_omitted_rows_are_the_naive_baseline_controls():
    """The payload may drop the naive control, nothing else.

    A designed candidate or a scrambled null going missing is a published row the
    page silently stops serving, which is what this guard exists to catch.
    """
    served = set(_vault_lookup())
    omitted = [r for r in _ledger_rows() if r["sequence"] not in served]
    unexpected = [
        (r["contender_id"], r["falsification_status"])
        for r in omitted
        if not r["contender_id"].startswith("naive_baseline")
    ]
    assert not unexpected, (
        "the sandbox does not serve these ledger rows, none of them a naive "
        f"baseline control: {unexpected}"
    )


def test_the_page_says_which_rows_the_sandbox_does_not_serve():
    """The gap between 260 and the payload must be stated where it is printed."""
    text = PAGE.read_text(encoding="utf-8")
    omitted = [
        r["sequence"]
        for r in _ledger_rows()
        if r["sequence"] not in set(_vault_lookup())
    ]
    if not omitted:
        return  # payload complete, nothing to disclose
    window = text[text.index('id="sandbox-zone"'):][:4000]
    assert str(len(_ledger_rows())) in window, (
        "the sandbox section does not state the ledger row count, so a reader "
        "cannot see that the payload is smaller"
    )
    for sequence in omitted:
        assert sequence in window, (
            f"the sandbox section does not name {sequence}, a published ledger "
            "row it returns no match for"
        )
