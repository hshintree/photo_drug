"""Fetch the PDB entries listed in configs/targets.yaml from RCSB.

Only entries named in the config are fetched. Each lands in data/pdb/<ID>/<ID>.pdb (gitignored);
checksums go to results/targets/fetch_manifest.json (tracked) so the inputs are reproducible.

    .venv/bin/python -I scripts/fetch_pdb.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import yaml

from photodrug.targets.fetch import fetch_pdb

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data" / "pdb"
OUT = ROOT / "results" / "targets" / "fetch_manifest.json"


def main() -> None:
    config = yaml.safe_load((ROOT / "configs" / "targets.yaml").read_text())
    records = []
    for entry in config["targets"]:
        record = fetch_pdb(entry["pdb_id"], DATA_DIR)
        status = "downloaded" if record.retrieved_utc else "already present"
        print(f"{record.pdb_id}: {record.n_bytes:>9,d} bytes  {status}", file=sys.stderr)
        records.append(record.as_dict())
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(records, indent=2) + "\n")
    total = sum(r["n_bytes"] for r in records)
    print(f"total {total:,d} bytes; wrote {OUT.relative_to(ROOT)}", file=sys.stderr)


if __name__ == "__main__":
    main()
