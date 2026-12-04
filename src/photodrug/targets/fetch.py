"""Fetch PDB entries from RCSB, one directory per entry, and record checksums.

Downloaded files are untrusted data: each goes in its own directory, is only ever parsed as text
(never executed), and its checksum is recorded so a later run can tell if it changed.
"""

from __future__ import annotations

import hashlib
import re
import urllib.request
from dataclasses import asdict, dataclass
from datetime import UTC, datetime
from pathlib import Path

URL = "https://files.rcsb.org/download/{pdb_id}.pdb"
_ID = re.compile(r"^[0-9][A-Za-z0-9]{3}$")


@dataclass(frozen=True)
class FetchRecord:
    pdb_id: str
    url: str
    path: str  # relative to the data directory
    n_bytes: int
    sha256: str
    retrieved_utc: str | None  # None when the file was already on disk

    def as_dict(self) -> dict[str, str | int | None]:
        return asdict(self)


def pdb_path(data_dir: Path, pdb_id: str) -> Path:
    """Where an entry lives: ``<data_dir>/<ID>/<ID>.pdb``, one directory per entry."""
    pdb_id = pdb_id.upper()
    if not _ID.match(pdb_id):
        raise ValueError(f"not a PDB id: {pdb_id!r}")
    return data_dir / pdb_id / f"{pdb_id}.pdb"


def fetch_pdb(
    pdb_id: str, data_dir: Path, *, force: bool = False, timeout: float = 60
) -> FetchRecord:
    """Download ``pdb_id`` unless it is already present. Sends no identifying information."""
    path = pdb_path(data_dir, pdb_id)
    url = URL.format(pdb_id=pdb_id.upper())
    retrieved: str | None = None
    if force or not path.exists():
        request = urllib.request.Request(url, headers={"User-Agent": "photodrug-fetch"})
        with urllib.request.urlopen(request, timeout=timeout) as response:  # noqa: S310
            data = response.read()
        if not any(line.startswith((b"ATOM", b"HETATM")) for line in data.splitlines()):
            raise ValueError(f"{url} did not return a PDB coordinate file")
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
        retrieved = datetime.now(UTC).isoformat(timespec="seconds")
    data = path.read_bytes()
    return FetchRecord(
        pdb_id=pdb_id.upper(),
        url=url,
        path=str(path.relative_to(data_dir)),
        n_bytes=len(data),
        sha256=hashlib.sha256(data).hexdigest(),
        retrieved_utc=retrieved,
    )
