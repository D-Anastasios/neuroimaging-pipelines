"""Render a notebook to a self-contained HTML file.

    python render_html.py NOTEBOOK.ipynb              # code + outputs
    python render_html.py NOTEBOOK.ipynb --no-code    # outputs and text only (for presenting)
    python render_html.py NOTEBOOK.ipynb --execute    # re-run the notebook first (kernel crnlenv), then render

Uses the nbconvert Python API, because the `jupyter nbconvert` command is broken in crnlenv
(jupyter_contrib_nbextensions is incompatible with notebook 7).
"""
import argparse
from pathlib import Path

import nbformat
from nbconvert import HTMLExporter

ap = argparse.ArgumentParser()
ap.add_argument('notebook', type=Path)
ap.add_argument('--no-code', action='store_true', help='hide code cells')
ap.add_argument('--execute', action='store_true', help='execute the notebook in place before rendering')
ap.add_argument('--kernel', default='crnlenv')
ap.add_argument('-o', '--output', type=Path, help='default: next to the notebook, .html')
args = ap.parse_args()

nb = nbformat.read(args.notebook, as_version=4)
if args.execute:
    from nbclient import NotebookClient
    NotebookClient(nb, kernel_name=args.kernel, timeout=3600,
                   resources={'metadata': {'path': str(args.notebook.resolve().parent)}}).execute()
    nbformat.write(nb, args.notebook)

exp = HTMLExporter(template_name='lab')
exp.exclude_input = args.no_code
exp.exclude_input_prompt = True
exp.exclude_output_prompt = True
body, _ = exp.from_notebook_node(nb)

out = args.output or args.notebook.with_suffix('.html')
out.write_text(body, encoding='utf-8')
print(f'wrote {out} ({out.stat().st_size / 1e6:.1f} MB)')
