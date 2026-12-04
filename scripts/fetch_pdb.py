"""Fetch the PDB entries listed in configs/targets.yaml from RCSB.

Only entries named in the config are fetched, and only those not already recorded; existing
records are kept as they are (their checksum is verified, never rewritten). Each file lands in
data/pdb/<ID>/<ID>.pdb (gitignored); checksums go to results/targets/fetch_manifest.json (tracked).

    .venv/bin/python -I scripts/fetch_pdb.py
"""

from __future__ import annotations

import hashlib
import json
import sys
from datetime import UTC, datetime
from pathlib import Path

import yaml

from photodrug.targets.fetch import fetch_pdb, pdb_path

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data" / "pdb"
OUT = ROOT / "results" / "targets" / "fetch_manifest.json"


def main() -> None:
    config = yaml.safe_load((ROOT / "configs" / "targets.yaml").read_text())
    recorded = {r["pdb_id"]: r for r in json.loads(OUT.read_text())} if OUT.exists() else {}
    records = []
    for entry in config["targets"]:
        pdb_id = entry["pdb_id"].upper()
        path = pdb_path(DATA_DIR, pdb_id)
        prior = recorded.get(pdb_id)
        if prior and path.exists():
            if hashlib.sha256(path.read_bytes()).hexdigest() != prior["sha256"]:
                sys.exit(f"{pdb_id}: the file on disk no longer matches its recorded checksum")
            records.append(prior)  # keep the original record, timestamp included
            print(
                f"{pdb_id}: {prior['n_bytes']:>9,d} bytes  recorded, checksum verified",
                file=sys.stderr,
            )
            continue
        record = fetch_pdb(pdb_id, DATA_DIR).as_dict()
        if record["retrieved_utc"] is None:  # file was already on disk but never recorded
            mtime = datetime.fromtimestamp(path.stat().st_mtime, UTC)
            record["retrieved_utc"] = mtime.isoformat(timespec="seconds")  # best available time
        records.append(record)
        print(f"{pdb_id}: {record['n_bytes']:>9,d} bytes  added to the record", file=sys.stderr)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(records, indent=2) + "\n")  # entries no longer in the config drop out
    total = sum(r["n_bytes"] for r in records)
    print(f"total {total:,d} bytes; wrote {OUT.relative_to(ROOT)}", file=sys.stderr)


if __name__ == "__main__":
    main()
