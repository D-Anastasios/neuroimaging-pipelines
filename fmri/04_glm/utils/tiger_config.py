#!/usr/bin/env python3
"""
tiger_config.py -- read an analysis config (e.g. tiger_basic_glms_craving.yml)
and print single values for shell scripts.

Usage
-----
  tiger_config.py <config.yml> subjects [--sample controls] [--prefix|--no-prefix]
      comma list of participants in the sample (from BIDS participants.tsv)
  tiger_config.py <config.yml> option <N> pipeline|confset
  tiger_config.py <config.yml> get <key>            # top-level scalar or list
  tiger_config.py <config.yml> path <key>           # top-level path, made absolute

Paths in the config are relative to the project root, which is taken as the
directory three levels above this file (code/04_glm/utils -> project).
"""
import csv
import sys
from pathlib import Path

import yaml

PROJECT = Path(__file__).resolve().parents[3]


def die(msg):
    print(f"tiger_config.py: {msg}", file=sys.stderr)
    sys.exit(2)


def load(cfg_path):
    p = Path(cfg_path)
    if not p.is_file():
        die(f"config not found: {p}")
    return yaml.safe_load(p.read_text()) or {}


def subjects(cfg, sample=None, prefix=True):
    sample = sample or cfg.get("default_sample")
    spec = (cfg.get("samples") or {}).get(sample)
    if spec is None:
        die(f"sample '{sample}' not defined (have: {', '.join(cfg.get('samples') or {})})")
    tsv = PROJECT / spec["participants_tsv"]
    if not tsv.is_file():
        die(f"participants file not found: {tsv}")
    out = []
    with tsv.open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if str(row.get(spec["column"], "")).strip() == str(spec["value"]):
                pid = row["participant_id"].strip()
                if not pid.startswith("sub-"):
                    pid = "sub-" + pid
                out.append(pid if prefix else pid[len("sub-"):])
    if not out:
        die(f"sample '{sample}' matched no participants in {tsv}")
    return sorted(out)


def main(argv):
    if len(argv) < 3:
        die(__doc__)
    cfg = load(argv[1])
    cmd = argv[2]
    rest = argv[3:]

    if cmd == "subjects":
        sample = None
        prefix = True
        i = 0
        while i < len(rest):
            if rest[i] == "--sample":
                sample = rest[i + 1]; i += 2
            elif rest[i] == "--no-prefix":
                prefix = False; i += 1
            elif rest[i] == "--prefix":
                prefix = True; i += 1
            else:
                die(f"unknown argument {rest[i]}")
        print(",".join(subjects(cfg, sample, prefix)))
    elif cmd == "option":
        if len(rest) != 2:
            die("usage: option <N> pipeline|confset")
        opt = (cfg.get("options") or {}).get(str(rest[0]))
        if opt is None:
            die(f"option '{rest[0]}' not defined (have: {', '.join(cfg.get('options') or {})})")
        if rest[1] not in opt:
            die(f"option {rest[0]} has no '{rest[1]}'")
        print(opt[rest[1]])
    elif cmd in ("get", "path"):
        if len(rest) != 1:
            die(f"usage: {cmd} <key>")
        if rest[0] not in cfg:
            die(f"key '{rest[0]}' not in config")
        v = cfg[rest[0]]
        if cmd == "path":
            print(str((PROJECT / v).resolve()) if v else "")
        elif isinstance(v, list):
            print(",".join(str(x) for x in v))
        else:
            print(v)
    else:
        die(f"unknown command '{cmd}'")


if __name__ == "__main__":
    main(sys.argv)
