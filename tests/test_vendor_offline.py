"""The studio page is self-contained: fonts and the motion library are vendored.

The page is served from GitHub Pages and is also opened straight from disk in
review. A CDN reference would make the type and the motion depend on a third
party that the repository does not pin, so every asset the page loads is a file
in docs/vendor and no element reaches the network.
"""

from __future__ import annotations

import hashlib
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PAGE = ROOT / "docs/index.html"
VENDOR = ROOT / "docs/vendor"
# Anime.js 5.0.1, dist/bundles/anime.umd.min.js from the npm package, unmodified.
ANIME_SHA256 = "4bf5c6f445d2199252d8e2a986d05f3612483485d02d7102fc7046ee70ccd811"


def test_the_page_loads_no_cdn_asset() -> None:
    html = PAGE.read_text(encoding="utf-8")
    assert "fonts.googleapis.com" not in html and "fonts.gstatic.com" not in html
    assert not re.search(r"(?:cdn\.jsdelivr|unpkg\.com|cdnjs|esm\.sh|3Dmol\.org)", html)
    srcs = re.findall(r"<script[^>]*\bsrc=\"([^\"]+)\"", html)
    assert srcs == ["vendor/3Dmol-min.js", "vendor/anime.min.js"], f"script sources: {srcs}"
    for src in srcs:
        assert (PAGE.parent / src).exists(), f"{src} is not vendored"


def test_studio_fonts_are_vendored_woff2_with_ofl() -> None:
    html = PAGE.read_text(encoding="utf-8")
    urls = re.findall(r'url\("(vendor/fonts/[^"]+\.woff2)"\)', html)
    assert len(urls) == 4, f"font sources: {urls}"
    for url in urls:
        blob = (PAGE.parent / url).read_bytes()
        assert blob[:4] == b"wOF2", f"{url} is not a woff2 file"
    for family in ("instrumentsans", "instrumentserif", "jetbrainsmono"):
        licence = (VENDOR / "fonts" / f"OFL-{family}.txt").read_text(encoding="utf-8")
        assert "SIL OPEN FONT LICENSE" in licence.upper()


def test_vendored_anime_is_pinned_and_mit() -> None:
    blob = (VENDOR / "anime.min.js").read_bytes()
    assert hashlib.sha256(blob).hexdigest() == ANIME_SHA256
    head = blob[:400].decode("utf-8")
    assert "Anime.js" in head and "@version v5.0.1" in head and "@license MIT" in head
    licence = (VENDOR / "anime.LICENSE.md").read_text(encoding="utf-8")
    assert licence.startswith("The MIT License") and "Julian Garnier" in licence


def test_motion_respects_reduced_motion_and_the_off_switch() -> None:
    html = PAGE.read_text(encoding="utf-8")
    assert "prefers-reduced-motion: reduce" in html
    assert "get('motion') === 'off'" in html
    # The page must still render if the library is missing: motion is gated on window.anime.
    assert "window.anime || null" in html
