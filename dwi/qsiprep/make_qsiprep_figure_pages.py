#!/usr/bin/env python3
"""
make_qsiprep_figure_pages.py
Build a simple HTML page per subject with all QSIPrep QC figures.

Why: in QSIPrep 0.23.0 the report template (reports-spec.yml) looks for BIDS-style
figure names (e.g. sub-X_desc-summary_T1w.html, *_dseg.svg) but the workflows write
older names (sub-X_summary.html, sub-X_desc-seg_mask.svg, sub-X_t1w2mni.svg, ...),
so sub-X.html ends up with only About/Methods/Errors. The figures themselves are fine.

Only figures from the most recent run are shown (older files, e.g. from the failed
C09 run 106971 that treated the PA b0 as a DWI series, are listed separately).

Usage:
    python3 make_qsiprep_figure_pages.py             # all subjects in qsiprep_pilot
    python3 make_qsiprep_figure_pages.py C09 G22
Output: qsiprep_pilot/sub-XX_figures.html — self-contained (the SVGs are embedded),
so it can be copied anywhere and opened in any browser (~30-40 MB per subject).
"""

import base64
import glob
import html
import os
import re
import sys
from datetime import datetime

TIGER_ROOT = os.environ.get("TIGER_ROOT", "/path/to/Tiger")  # see config/paths.example.sh

OUT_DIR = f"{TIGER_ROOT}/data/derivatives/dwi/qsiprep_pilot"

# Display order (first matching pattern wins) and a short explanation per figure
FIGURES = [
    (r"_summary\.html$", "Summary"),
    (r"_about\.html$", "About this run"),
    (r"_conform\.html$", "T1w conformation"),
    (r"desc-seg_mask\.svg$", "T1w brain mask and tissue segmentation: contours should follow the brain/tissue edges"),
    (r"t1w2mni\.svg$", "T1w to MNI normalisation: hover to flicker; structures should line up"),
    (r"topupsummary\.html$", "TOPUP summary"),
    (r"desc-sdc_b0\.svg$", "Susceptibility distortion correction (TOPUP): hover to flicker before/after; frontal/temporal edges should straighten"),
    (r"_denoising\.svg$", "MP-PCA denoising: before/after and residuals; residuals should look like noise, without anatomy"),
    (r"_unringing\.svg$", "Gibbs ringing removal (RPG): ringing at sharp edges (e.g. ventricles) should be reduced"),
    (r"_coreg\.svg$", "b0 to T1w coregistration: hover to flicker; WM/GM boundaries should line up"),
    (r"_carpetplot\.svg$", "Carpet plot: slice-wise signal per volume with motion; vertical stripes = motion/outlier volumes"),
]


def svg_tag(path):
    """Embed an SVG as a data URI in <object> (keeps the hover/flicker panels),
    with an <img> fallback for viewers that do not render <object>."""
    uri = "data:image/svg+xml;base64," + base64.b64encode(open(path, "rb").read()).decode()
    return (f"<object type='image/svg+xml' data='{uri}'>"
            f"<img src='{uri}' style='width:100%'></object>")


def last_run_start(sub_dir):
    """Start time of the newest run, from sub-X/log/<YYYYmmdd-HHMMSS>_<uuid>."""
    stamps = []
    for d in glob.glob(os.path.join(sub_dir, "log", "*_*")):
        m = re.match(r"(\d{8}-\d{6})_", os.path.basename(d))
        if m:
            stamps.append(datetime.strptime(m.group(1), "%Y%m%d-%H%M%S").timestamp())
    return max(stamps) if stamps else 0


def build(subject):
    sub = f"sub-{subject}"
    sub_dir = os.path.join(OUT_DIR, sub)
    fig_dir = os.path.join(sub_dir, "figures")
    if not os.path.isdir(fig_dir):
        return f"SKIP {sub}: no figures folder"
    cutoff = last_run_start(sub_dir)
    files = sorted(glob.glob(os.path.join(fig_dir, "*")))
    current = [f for f in files if os.path.getmtime(f) >= cutoff]
    stale = [f for f in files if os.path.getmtime(f) < cutoff]

    parts = [f"<!doctype html><html><head><meta charset='utf-8'><title>{sub} QSIPrep figures</title>",
             "<style>body{font-family:sans-serif;max-width:1400px;margin:auto;padding:16px}"
             "h2{border-bottom:1px solid #ccc;padding-top:24px}object,iframe{width:100%;border:0}"
             ".file{color:#777;font-size:12px}.note{background:#fff6d5;padding:8px}</style></head><body>",
             f"<h1>{sub}: QSIPrep QC figures</h1>",
             "<p class='note'>Built from <code>figures/</code> because the QSIPrep 0.23.0 report "
             "(<code>" + sub + ".html</code>) does not embed them. Methods text and citations "
             "are still in <code>" + sub + ".html</code>.</p>"]
    used = set()
    for pattern, caption in FIGURES:
        for f in current:
            if f in used or not re.search(pattern, os.path.basename(f)):
                continue
            used.add(f)
            rel = os.path.relpath(f, OUT_DIR)
            parts.append(f"<h2>{html.escape(caption)}</h2><div class='file'>{html.escape(rel)}</div>")
            if f.endswith(".svg"):
                parts.append(svg_tag(f))
            else:
                parts.append(open(f, encoding="utf-8", errors="replace").read())
    others = [f for f in current if f not in used]
    if others:
        parts.append("<h2>Other figures</h2>")
        for f in others:
            rel = os.path.relpath(f, OUT_DIR)
            parts.append(f"<div class='file'>{html.escape(rel)}</div>")
            if f.endswith(".svg"):
                parts.append(svg_tag(f))
    if stale:
        parts.append("<h2>Older files (from an earlier run, not shown)</h2><ul>")
        parts += [f"<li class='file'>{html.escape(os.path.basename(f))}</li>" for f in stale]
        parts.append("</ul>")
    parts.append("</body></html>")

    out = os.path.join(OUT_DIR, f"{sub}_figures.html")
    with open(out, "w", encoding="utf-8") as fh:
        fh.write("\n".join(parts))
    return f"OK   {sub}: {len(used) + len(others)} figures" + (f", {len(stale)} older files listed" if stale else "")


def main():
    subjects = [s.replace("sub-", "") for s in sys.argv[1:]] or sorted(
        os.path.basename(d)[4:] for d in glob.glob(os.path.join(OUT_DIR, "sub-*")) if os.path.isdir(d))
    for s in subjects:
        print(build(s))


if __name__ == "__main__":
    main()
