"""Guards on the docked-complex structures this project commits and serves.

Four defects on origin/main at 96fb3f7 motivated these:

1. demo_data/results/3AIC_docked_complex_CPHWRPWHC.pdb headed itself
   "AUTODOCK VINA ENERGY: -14.03 KCAL/MOL" while the ledger row for that
   sequence records -8.062 and a second committed copy of the same complex,
   docs/data/3AIC_docked_complex_CPHWRPWHC.pdb, also records -8.062. The page
   shows a -8.062 caption beside the -14.03 structure, so a reader sees both.
2. The EMBEDDED_PDBS payload in docs/index.html calls the 3AIC receptor
   "GTFB" in two entries whose own source files call it
   "GTF-SI CATALYTIC DOMAIN (GTFC, UNIPROT P13470)". README.md:35 states the
   project docks against GTF-SI, the gtfC product, so the payload diverged
   from its source toward the wrong answer.
3. Two payload entries name structures no tracked file provides.
4. The carousel loads structures by key, so a key the payload lacks renders
   nothing.

These tests were each checked by mutation: the artefact was altered to create
the defect the test names, the test was required to fail, and the alteration
was reverted. A test that passes on a correct artefact proves nothing on its
own.
"""
import csv
import json
import pathlib
import re

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
PAGE = ROOT / "docs" / "index.html"
LEDGER = ROOT / "data" / "contenders_ledger.csv"
RESULTS = ROOT / "demo_data" / "results"

ENERGY = re.compile(r"AUTODOCK VINA ENERGY:\s*(-?\d+(?:\.\d+)?)\s*KCAL/MOL")
PAYLOAD_ENTRY = re.compile(r'^\s*"([A-Za-z0-9_]+\.pdb)":\s*"((?:[^"\\]|\\.)*)"', re.M)
LEADS_PDB = re.compile(r'pdb:\s*"([A-Za-z0-9_]+\.pdb)"')

# The two entries whose payload header still disagrees with its source file.
# Both sit in a region that an open branch rewrites wholesale, so the fix waits
# on a merge-order decision rather than adding a third edit to a contested
# region. The test below requires the divergent set to be EXACTLY these, so any
# new divergence fails even while these two stand.
KNOWN_HEADER_DIVERGENCE = {
    "3AIC_docked_complex_CHPWPHWAC.pdb",
    "3AIC_docked_complex_CAHWRPWHC.pdb",
}

# Payload entries with no tracked source file anywhere in the repository.
# scripts/crop_and_clean_pdb.py cannot produce them: it hardcodes one input
# path and rewrites that same file in place.
KNOWN_SOURCELESS = {
    "3AIC_docked_complex_CPHWRAWHC.pdb",
    "3AIC_docked_complex_CWPHWRPHC.pdb",
}


def _page():
    if not PAGE.exists():
        pytest.skip("docs/index.html is absent at this ref")
    return PAGE.read_text(encoding="utf-8", errors="replace")


def _payload():
    text = _page()
    start = text.find("const EMBEDDED_PDBS")
    assert start != -1, "the page no longer defines EMBEDDED_PDBS"
    brace = text.find("{", start)
    depth, end = 0, None
    for i in range(brace, len(text)):
        if text[i] == "{":
            depth += 1
        elif text[i] == "}":
            depth -= 1
            if depth == 0:
                end = i + 1
                break
    assert end, "the EMBEDDED_PDBS object is not brace balanced"
    block = text[brace:end]
    out = {}
    for key, raw in PAYLOAD_ENTRY.findall(block):
        out[key] = json.loads('"%s"' % raw)
    assert out, "no payload entries parsed"
    return out


def _ledger():
    if not LEDGER.exists():
        pytest.skip("the ledger is absent at this ref")
    with LEDGER.open(newline="") as fh:
        return {r["sequence"]: r for r in csv.DictReader(fh)}


def _first_header(text):
    for line in text.split("\n"):
        if line.startswith(("HEADER", "COMPND", "TITLE")):
            return line.rstrip()
    return ""


def _sequence_of(name):
    m = re.match(r"3AIC_docked_complex_([A-Z]+)\.pdb$", name)
    return m.group(1) if m else None


def test_a_committed_pose_energy_that_disagrees_with_the_ledger_says_so():
    """A frozen artefact may keep a disputed value; it may not keep it silently."""
    ledger = _ledger()
    checked = 0
    for path in sorted(RESULTS.glob("3AIC_docked_complex_*.pdb")):
        seq = _sequence_of(path.name)
        if seq is None or seq not in ledger:
            continue
        head = "\n".join(path.read_text(errors="replace").split("\n")[:40])
        m = ENERGY.search(head)
        if not m:
            continue
        checked += 1
        stated = float(m.group(1))
        recorded = float(ledger[seq]["vina_3aic_kcal"])
        if round(stated, 2) == round(recorded, 2):
            continue
        assert "DISAGREES WITH THE LEDGER" in head, (
            "%s states %s but the ledger records %s for %s, with no annotation "
            "saying so" % (path.name, stated, recorded, seq)
        )
        assert ("%.3f" % recorded).rstrip("0") in head or str(recorded) in head, (
            "%s annotates a disagreement without naming the ledger's own value "
            "%s" % (path.name, recorded)
        )
    assert checked, "no committed 3AIC complex carried a parsable Vina energy"


def test_no_committed_3aic_complex_calls_its_receptor_gtfb():
    """3AIC is GTF-SI, the gtfC product, per README.md:35. GtfB is a different
    protein this project also has files for, which is how the two got swapped."""
    for path in sorted(RESULTS.glob("3AIC_docked_complex_*.pdb")):
        head = "\n".join(path.read_text(errors="replace").split("\n")[:40])
        banner = "\n".join(l for l in head.split("\n") if l.startswith(("HEADER", "REMARK", "COMPND", "TITLE")))
        assert not re.search(r"\bGTFB\b", banner, re.I), (
            "%s names GTFB as the receptor for a 3AIC complex" % path.name
        )


def test_the_served_payload_header_agrees_with_its_source_file():
    """The page embeds copies of committed structures. A copy that drifts from
    its source is a second, unreviewed version of a published artefact."""
    payload = _payload()
    divergent = set()
    compared = 0
    for key, served in payload.items():
        src = RESULTS / key
        if not src.exists():
            continue
        compared += 1
        if _first_header(served) != _first_header(src.read_text(errors="replace")):
            divergent.add(key)
    assert compared, "no payload entry had a source file to compare against"
    assert divergent == KNOWN_HEADER_DIVERGENCE, (
        "the set of payload headers disagreeing with their source changed.\n"
        "  now:      %s\n  recorded: %s" % (sorted(divergent), sorted(KNOWN_HEADER_DIVERGENCE))
    )


def test_every_structure_the_carousel_loads_is_in_the_payload():
    """The viewer reads EMBEDDED_PDBS[lead.pdb] with no fetch fallback, so a
    LEADS entry naming an absent key renders an empty viewport."""
    text = _page()
    payload = _payload()
    referenced = set(LEADS_PDB.findall(text))
    assert referenced, "no LEADS entry references a structure"
    missing = sorted(referenced - set(payload))
    assert not missing, (
        "the carousel loads keys the payload does not define: %s" % missing
    )


def test_payload_entries_without_a_tracked_source_are_only_the_known_two():
    payload = _payload()
    sourceless = {
        k for k in payload
        if not (RESULTS / k).exists() and not (ROOT / "docs" / "data" / k).exists()
    }
    assert sourceless == KNOWN_SOURCELESS, (
        "the set of served structures with no tracked source file changed.\n"
        "  now:      %s\n  recorded: %s" % (sorted(sourceless), sorted(KNOWN_SOURCELESS))
    )
