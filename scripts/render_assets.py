#!/usr/bin/env python3
"""Raster asset generator (4-panel composite plate withdrawn; use render_figures_svg.py)."""
from pathlib import Path
import sqlite3
from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parent.parent
ASSETS = ROOT / "assets"
SQLITE = ROOT / "data" / "foundry_contenders.sqlite"


def create_physicochemical_benchmark():
    """Withdrawn: the four-panel plate contradicted the ledger and was retired."""
    raise NotImplementedError(
        "the four-panel plate is withdrawn; run scripts/render_figures_svg.py for the current figures"
    )


def create_social_preview():
    ASSETS.mkdir(parents=True, exist_ok=True)
    img = Image.new("RGB", (1280, 640), "#0B1120")
    draw = ImageDraw.Draw(img)
    f = ImageFont.load_default()
    draw.text((80, 120), "DrNemo Caries Foundry | GTF-SI (3AIC) Negative-Control Benchmark", fill="#F8FAFC", font=f)
    out = ASSETS / "social_preview.png"
    img.save(out)
    return out


if __name__ == "__main__":
    print("OK", create_social_preview())
