#!/usr/bin/env python3
"""Generate notebooks/DrNemo_Oral_Biophysics_SOP.ipynb using verified repository data."""

import hashlib
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
NOTEBOOKS_DIR = REPO_ROOT / "notebooks"
sys.path.insert(0, str(REPO_ROOT))


def make_cell(cell_type: str, source: str) -> dict:
    cid = hashlib.md5(source.encode("utf-8")).hexdigest()[:8]
    cell = {
        "cell_type": cell_type,
        "id": f"cell_{cid}",
        "metadata": {},
        "source": source.splitlines(keepends=True),
    }
    if cell_type == "code":
        cell["execution_count"] = None
        cell["outputs"] = []
    return cell


def generate_notebook() -> Path:
    NOTEBOOKS_DIR.mkdir(parents=True, exist_ok=True)
    header = (
        "# DrNemo Oral Biophysics Standard Operating Procedure (SOP)\n\n"
        "*S. mutans* GTF-SI (`3AIC`, 3.11 A) vs human salivary alpha-amylase (`1SMD`).\n\n"
        "- OpenMM Amber14/GBn2 performs static isolated-ligand energy minimisation (no dynamics, no temperature).\n"
        "- Permutations: 39 parent scrambles (`p = (k+1)/(n+1) = 0.600`, `Z = +0.32`).\n"
        "- Disulfide window: 1.95 to 2.25 A.\n"
    )
    code_load = (
        "import json, sqlite3\n"
        "import pandas as pd\n"
        "from pathlib import Path\n"
        "REPO = Path('..').resolve()\n"
        "conn = sqlite3.connect(REPO / 'data' / 'foundry_contenders.sqlite')\n"
        "df = pd.read_sql_query('SELECT * FROM contenders ORDER BY vina_3aic_kcal ASC', conn)\n"
        "conn.close()\n"
        "print('Total contenders:', len(df))\n"
        "print(df[['sequence', 'vina_3aic_kcal', 'vina_1smd_kcal', 'selectivity_ddg', 'falsification_status']].head(10).to_string(index=False))\n"
    )
    code_disproof = (
        "report = json.loads((REPO / 'data' / 'exhaustive_disproof_report.json').read_text())\n"
        "for a in report['angles']:\n"
        "    print(f\"Angle {a['angle']:2d}: {a['classification']} | {a['name']}\")\n"
    )
    nb = {
        "cells": [
            make_cell("markdown", header),
            make_cell("code", code_load),
            make_cell("code", code_disproof),
        ],
        "metadata": {
            "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
            "language_info": {"name": "python", "version": "3.12.0"},
        },
        "nbformat": 4,
        "nbformat_minor": 5,
    }
    out = NOTEBOOKS_DIR / "DrNemo_Oral_Biophysics_SOP.ipynb"
    out.write_text(json.dumps(nb, indent=2), encoding="utf-8")
    return out


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description=__doc__)
    ap.parse_args()
    print("Generated:", generate_notebook())
