#!/usr/bin/env python3
"""
build_readme_visuals.py: Generate dual Light/Dark README figures + social preview PNGs.
"""
import csv
import json
from pathlib import Path
from playwright.sync_api import sync_playwright

REPO = Path(__file__).resolve().parent.parent
ASSETS = REPO / "assets"
DATA = REPO / "data"
DEMO = REPO / "demo_data" / "results"
VENDOR_3DMOL = REPO / "docs" / "vendor" / "3Dmol-min.js"
PDB_CONTENT = (DEMO / "3AIC_docked_complex_CAHWRPWHC.pdb").read_text(encoding="utf-8").replace("`", "\\`").replace("$", "\\$")

FONT_STACK = "'Inter', -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, sans-serif"
MONO = "'JetBrains Mono', 'Fira Code', monospace"
PLAYWRIGHT_ARGS = ["--enable-webgl", "--ignore-gpu-blocklist", "--use-gl=angle", "--use-angle=swiftshader"]


def get_tokens(theme: str = "dark") -> dict:
    if theme == "light":
        return {"theme": "light", "bg": "#f8fafc", "card": "#ffffff", "border": "#cbd5e1", "cyan": "#0284c7", "emerald": "#16a34a", "amber": "#d97706", "coral": "#dc2626", "text1": "#0f172a", "text2": "#475569", "viewer_bg": "#f1f5f9"}
    return {"theme": "dark", "bg": "#0c1017", "card": "#131b28", "border": "#1e293b", "cyan": "#38bdf8", "emerald": "#4ade80", "amber": "#facc15", "coral": "#f87171", "text1": "#f1f5f9", "text2": "#94a3b8", "viewer_bg": "#080c13"}


def _page_shell(t: dict, body_html: str, width: int = 1200, height: int = 640, extra_js: str = "") -> str:
    return (
        f"<!doctype html><html><head><meta charset='utf-8'><style>"
        f"*{{box-sizing:border-box;margin:0;padding:0;}}"
        f"body{{width:{width}px;height:{height}px;background:{t['bg']};color:{t['text1']};font-family:{FONT_STACK};padding:28px;display:flex;flex-direction:column;gap:16px;}}"
        f".card{{background:{t['card']};border:1px solid {t['border']};border-radius:14px;padding:18px;}}"
        f".mono{{font-family:{MONO};}} .muted{{color:{t['text2']};}}"
        f"</style></head><body>{body_html}{extra_js}</body></html>"
    )


def _metric_cards(cards: list, t: dict) -> str:
    items = "".join(
        f"<div class='card' style='flex:1;'><div class='muted' style='font-size:13px;'>{lbl}</div>"
        f"<div class='mono' style='font-size:24px;font-weight:700;color:{t[col]};margin-top:6px;'>{val}</div></div>"
        for lbl, val, col in cards
    )
    return f"<div style='display:flex;gap:14px;'>{items}</div>"


def _header(title: str, subtitle: str, badge: str, t: dict) -> str:
    return (
        f"<div style='display:flex;justify-content:space-between;align-items:center;'>"
        f"<div><h1 style='font-size:32px;font-weight:800;'>{title}</h1><p class='muted' style='font-size:16px;margin-top:4px;'>{subtitle}</p></div>"
        f"<div class='mono card' style='padding:8px 14px;color:{t['cyan']};font-size:14px;'>{badge}</div></div>"
    )


def build_hero_banner(t: dict) -> str:
    cards = [
        ("Vina 3AIC Affinity", "-8.191 kcal/mol", "cyan"),
        ("1SMD Selectivity", "-0.85 kcal/mol", "amber"),
        ("Scrambled Null (N=39)", "p = 0.600 (Z=+0.32)", "coral"),
        ("4-Seed Pose RMSD", "9.11 A (84 atoms)", "coral"),
    ]
    body = _header("DrNemo Caries Foundry", "S. mutans GTF-SI (3AIC, 3.11 A) vs Salivary Amylase (1SMD)", "Negative-Control Benchmark", t)
    body += _metric_cards(cards, t)
    body += f"<div id='v3d' class='card' style='flex:1;position:relative;background:{t['viewer_bg']};'></div>"
    js = (
        f"<script src='file://{VENDOR_3DMOL}'></script><script>"
        f"let v=$3Dmol.createViewer('v3d',{{backgroundColor:'{t['viewer_bg']}'}});"
        f"v.addModel(`{PDB_CONTENT}`,'pdb');v.setStyle({{chain:'A'}},{{cartoon:{{color:'{t['cyan']}',opacity:0.75}}}});"
        f"v.setStyle({{chain:'B'}},{{stick:{{color:'{t['amber']}',radius:0.25}},sphere:{{radius:0.55,color:'{t['emerald']}'}}}});"
        f"v.zoomTo({{chain:'B'}});v.render();window.__RENDER_DONE=true;</script>"
    )
    return _page_shell(t, body, 1200, 620, js)


def build_biological_mechanism(t: dict) -> str:
    body = _header("Biological Target: GTF-SI (gtfC)", "Blocking cariogenic glucan synthesis while sparing commensals", "PDB 3AIC Triad", t)
    body += _metric_cards([("Nucleophile", "Asp477", "coral"), ("Acid/Base", "Glu515", "amber"), ("Transition Stabilizer", "Asp588", "emerald")], t)
    body += "<div class='card'><p style='font-size:18px;line-height:1.5;'>S. mutans GTF-SI polymerizes sucrose into biofilm glucans. Earlier repository labels naming 3AIC as GtfB were corrected to GTF-SI (UniProt P13470).</p></div>"
    return _page_shell(t, body, 1200, 420, "<script>window.__RENDER_DONE=true;</script>")


def build_pipeline_architecture(t: dict) -> str:
    stages = [
        ("1. Cycle Designer", "C-X7-C macrocycles (260 rows)", "cyan"),
        ("2. Oral Chemistry", "Donnan Q <= +4.0, Stephan DQ", "emerald"),
        ("3. Dual Docking", "Vina v1.2.7 + Vinardo 28 A", "amber"),
        ("4. 12-Angle Battery", "0 passes (negative result)", "coral"),
    ]
    body = _header("4-Stage Screening & Disproof Pipeline", "End-to-end provenance-tracked evaluation", "gtfb_orchestrator.py", t)
    body += _metric_cards([(a, b, c) for a, b, c in stages], t)
    return _page_shell(t, body, 1200, 340, "<script>window.__RENDER_DONE=true;</script>")


def build_pocket_and_funnel(t: dict) -> str:
    body = _header("3AIC Pocket & Campaign Attrition", "260 contenders filtered across oral barriers and negative controls", "CAHWRPWHC", t)
    body += _metric_cards([("Vault Total", "260 rows", "cyan"), ("Survived Oral + 1SMD", "18 rows", "emerald"), ("Scrambled Nulls", "39 controls (p=0.600)", "coral")], t)
    return _page_shell(t, body, 1200, 340, "<script>window.__RENDER_DONE=true;</script>")


def build_falsification_plate(t: dict) -> str:
    report = json.loads((DATA / "exhaustive_disproof_report.json").read_text(encoding="utf-8"))
    rows = "".join(
        f"<div style='display:flex;justify-content:space-between;padding:6px 0;border-bottom:1px solid {t['border']};'>"
        f"<span>Angle {a['angle']}: {a['name']}</span><span class='mono' style='color:{t['amber']};'>{a['classification']}</span></div>"
        for a in report.get("angles", [])[:12]
    )
    body = _header("12-Angle Popperian Falsification Summary", "0 passes across calibration, reproducibility, and null controls", "Negative Result", t)
    body += f"<div class='card'>{rows}</div>"
    return _page_shell(t, body, 1200, 720, "<script>window.__RENDER_DONE=true;</script>")


def build_social_preview(t: dict) -> str:
    return build_hero_banner(t)


def render_html_to_png(page, html_str: str, out_path: Path, width: int, height: int):
    page.set_viewport_size({"width": width, "height": height})
    page.set_content(html_str, wait_until="load")
    page.wait_for_function("window.__RENDER_DONE === true", timeout=15000)
    page.screenshot(path=str(out_path))


def main():
    import argparse
    ap = argparse.ArgumentParser(description="Build SVG/PNG visual assets for README via Playwright.")
    ap.parse_args()
    ASSETS.mkdir(parents=True, exist_ok=True)
    builders = [
        ("hero_banner", build_hero_banner, 1200, 620),
        ("fig1_biological_mechanism", build_biological_mechanism, 1200, 420),
        ("fig2_pipeline_architecture", build_pipeline_architecture, 1200, 340),
        ("fig3_pocket_and_funnel", build_pocket_and_funnel, 1200, 340),
        ("fig4_falsification_plate", build_falsification_plate, 1200, 720),
    ]
    with sync_playwright() as pw:
        browser = pw.chromium.launch(headless=True, args=PLAYWRIGHT_ARGS)
        ctx = browser.new_context(device_scale_factor=2)
        page = ctx.new_page()
        for stem, fn, w, h in builders:
            for theme in ("dark", "light"):
                render_html_to_png(page, fn(get_tokens(theme)), ASSETS / f"{stem}_{theme}.png", w, h)
        render_html_to_png(page, build_social_preview(get_tokens("dark")), ASSETS / "social_preview.png", 1200, 620)
        browser.close()


if __name__ == "__main__":
    main()
