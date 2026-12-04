"""Minimal fixed-column PDB parsing. Files are treated strictly as text data.

Only what target preparation needs: coordinate records, and the header fields that say what a
structure is (title, resolution, molecules, organism).
"""

from __future__ import annotations

import re
from collections import Counter
from dataclasses import dataclass

WATER = frozenset({"HOH", "WAT", "DOD"})


@dataclass(frozen=True)
class Atom:
    record: str  # "ATOM" or "HETATM"
    serial: int
    name: str
    altloc: str  # " " when there is no alternate location
    resname: str
    chain: str
    resseq: int
    icode: str
    xyz: tuple[float, float, float]
    occupancy: float
    element: str
    line: str  # the original line, so output can pass records through untouched

    @property
    def residue_key(self) -> tuple[str, int, str]:
        return (self.chain, self.resseq, self.icode)

    @property
    def is_hydrogen(self) -> bool:
        return self.element in ("H", "D")


def parse_atoms(text: str) -> list[Atom]:
    """All ATOM/HETATM records of the first model (parsing stops at the first ENDMDL)."""
    atoms: list[Atom] = []
    for line in text.splitlines():
        if line.startswith("ENDMDL"):
            break
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        line = line.ljust(80)
        name = line[12:16].strip()
        element = line[76:78].strip().upper() or re.sub(r"[^A-Za-z]", "", name)[:1].upper()
        atoms.append(
            Atom(
                record=line[0:6].strip(),
                serial=int(line[6:11]),
                name=name,
                altloc=line[16],
                resname=line[17:20].strip(),
                chain=line[21],
                resseq=int(line[22:26]),
                icode=line[26],
                xyz=(float(line[30:38]), float(line[38:46]), float(line[46:54])),
                occupancy=float(line[54:60]) if line[54:60].strip() else 1.0,
                element=element,
                line=line.rstrip(),
            )
        )
    return atoms


@dataclass(frozen=True)
class Header:
    title: str
    resolution: float | None
    molecules: tuple[tuple[str, tuple[str, ...], str], ...]  # (name, chains, organism)


def _joined(text: str, record: str) -> str:
    """Join a possibly multi-line header record (COMPND, SOURCE, TITLE) into one string."""
    parts = []
    for line in text.splitlines():
        if line.startswith(record):
            body = line[10:].rstrip()
            parts.append(body)
    return " ".join(parts)


def _molecule_fields(joined: str) -> dict[str, dict[str, str]]:
    """Split a COMPND/SOURCE string into {mol_id: {KEY: value}}."""
    out: dict[str, dict[str, str]] = {}
    current: dict[str, str] | None = None
    for item in joined.split(";"):
        if ":" not in item:
            continue
        key, value = item.split(":", 1)
        key, value = key.strip().upper(), value.strip()
        if key == "MOL_ID":
            current = out.setdefault(value, {})
        elif current is not None:
            current[key] = value
    return out


def parse_header(text: str) -> Header:
    title = " ".join(_joined(text, "TITLE").split())
    resolution = None
    match = re.search(r"REMARK   2 RESOLUTION\.\s+([\d.]+)\s+ANGSTROMS", text)
    if match:
        resolution = float(match.group(1))

    compnd = _molecule_fields(_joined(text, "COMPND"))
    source = _molecule_fields(_joined(text, "SOURCE"))
    molecules = []
    for mol_id, fields in compnd.items():
        chains = tuple(c.strip() for c in fields.get("CHAIN", "").split(",") if c.strip())
        organism = source.get(mol_id, {}).get("ORGANISM_SCIENTIFIC", "")
        molecules.append((fields.get("MOLECULE", ""), chains, organism))
    return Header(title=title, resolution=resolution, molecules=tuple(molecules))


def hetero_inventory(atoms: list[Atom]) -> list[tuple[str, str, int, int]]:
    """Non-water HETATM residues as (resname, chain, resseq, n_atoms), in file order."""
    counts: Counter[tuple[str, str, int]] = Counter()
    order: list[tuple[str, str, int]] = []
    for atom in atoms:
        if atom.record != "HETATM" or atom.resname in WATER:
            continue
        key = (atom.resname, atom.chain, atom.resseq)
        if key not in counts:
            order.append(key)
        counts[key] += 1
    return [(res, chain, seq, counts[(res, chain, seq)]) for res, chain, seq in order]
