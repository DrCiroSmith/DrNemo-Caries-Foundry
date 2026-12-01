"""The benchmark's champion keys do not hold what their names say.

demo_data/results/falsification_benchmark.json files the wild type CPHWRPWHC
under "lead_champion" and the candidate the campaign pursued, CAHWRPWHC, under
"pareto_champion". The repo's own constants settle which is which:
scripts/compute_paper_numbers.py:65-66 sets WT = "CPHWRPWHC" and
LEAD = "CAHWRPWHC", and scripts/render_figures_svg.py:42-43 and
tests/test_figures.py:32-33 agree. README.md:73 also calls CPHWRPWHC the "WT
lead", so both usages are in circulation, which is why these guards require the
record to say what it holds rather than require the key to be renamed.

"pareto_champion" already carried that disclosure. "lead_champion" did not, and
notebooks/SOP_01 printed its sequence after the word "Lead" while the figure in
the next cell plotted the same number as "WT".

These tests assert the relation, not the sequences. Filing the pursued candidate
under "lead_champion" and the wild type under a differently named key passes them.
"""

import ast
import json
import re
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
BENCH = REPO / "demo_data" / "results" / "falsification_benchmark.json"
GENERATOR = REPO / "scripts" / "run_real_campaign.py"
SOP01 = REPO / "notebooks" / "SOP_01_Biophysical_Falsification_Protocol.ipynb"
PAPER_NUMBERS = REPO / "scripts" / "compute_paper_numbers.py"


def _benchmark():
    return json.loads(BENCH.read_text(encoding="utf-8"))


def _repo_constant(name):
    """WT and LEAD as scripts/compute_paper_numbers.py defines them."""
    tree = ast.parse(PAPER_NUMBERS.read_text(encoding="utf-8"))
    for node in tree.body:
        if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name):
            if node.targets[0].id == name and isinstance(node.value, ast.Constant):
                return node.value.value
    raise AssertionError(f"scripts/compute_paper_numbers.py no longer defines {name}")


def test_a_champion_record_holding_something_other_than_its_name_says_so():
    lead_key = _benchmark()["lead_champion"]
    if lead_key["sequence"] == _repo_constant("LEAD"):
        return  # the key holds what it says; no disclosure needed
    prose = (lead_key.get("role", "") + " " + lead_key.get("note", "")).lower()
    assert prose.strip(), (
        'falsification_benchmark.json files '
        f'{lead_key["sequence"]} under "lead_champion" while the repo\'s LEAD is '
        f'{_repo_constant("LEAD")}, and the record carries no role or note saying so'
    )
    assert _repo_constant("LEAD").lower() in prose, (
        'the "lead_champion" note does not name '
        f'{_repo_constant("LEAD")}, the candidate the campaign pursued'
    )
    assert "pareto_champion" in prose, (
        'the "lead_champion" note does not say which key holds the pursued candidate'
    )


def test_a_pareto_champion_that_is_not_on_the_front_says_so():
    """The key is wrong on its own terms, whichever sequence sits under it."""
    record = _benchmark()["pareto_champion"]
    if record.get("on_pareto_front", True):
        return  # the key holds what it says
    assert record.get("note"), (
        '"pareto_champion" records on_pareto_front false and carries no note '
        "explaining why the key name is kept"
    )


def test_no_notebook_labels_the_wild_type_record_as_the_lead():
    """The f-string that prints lead_champion must not call it the lead.

    The figure two cells later labels the same value "WT CPHWRPWHC", so a "Lead"
    label on the printout contradicts the notebook's own figure.
    """
    text = SOP01.read_text(encoding="utf-8")
    if _benchmark()["lead_champion"]["sequence"] == _repo_constant("LEAD"):
        return
    for match in re.finditer(r"([A-Za-z ]{0,12}):\s*\{benchmark[^}]*lead_champion", text):
        label = match.group(1).strip().lower()
        assert "lead" not in label, (
            f'notebooks/SOP_01 prints lead_champion under the label "{match.group(1).strip()}" '
            "while that record holds the wild type"
        )


def test_the_generator_cannot_silently_drop_the_disclosure():
    """A rerun of the campaign must not strip lead_champion's annotation.

    The committed file's disclosures are hand-added. If the generator rebuilds the
    record from champ_fields alone, the next run publishes the bare, misleading
    version again, which is how this defect reached main.
    """
    tree = ast.parse(GENERATOR.read_text(encoding="utf-8"))
    values = [
        node.values[i]
        for node in ast.walk(tree)
        if isinstance(node, ast.Dict)
        for i, k in enumerate(node.keys)
        if isinstance(k, ast.Constant) and k.value == "lead_champion"
    ]
    assert values, 'scripts/run_real_campaign.py no longer writes a "lead_champion" key'
    for value in values:
        sources = {
            n.id for n in ast.walk(value) if isinstance(n, ast.Name)
        }
        if "wt_rec" not in sources:
            continue  # not built from the wild type, so it needs no disclosure
        assert isinstance(value, ast.Dict) and any(k is None for k in value.keys), (
            'scripts/run_real_campaign.py builds "lead_champion" from the wild type '
            "record without merging an annotation, so a rerun drops the disclosure"
        )
