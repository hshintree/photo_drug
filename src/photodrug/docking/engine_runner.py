"""Docking-engine runner. Executed INSIDE the docking conda env (envs/docking.yml), never imported.

The project's own environment talks to this script through files and JSON only (see
``photodrug.docking.engine``), so Vina/Meeko and the project's RDKit never share a process. It uses
the standard library at module level; Meeko, Vina and RDKit are imported inside the commands.

Each command prints exactly one JSON object as the last line of stdout. On failure it prints
``{"error": ...}`` and exits non-zero.

    prep-receptor --pdb IN.pdb --out-prefix P        -> P.pdbqt  (Meeko; repairs truncated residues)
    prep-ligand   --sdf IN.sdf --out OUT.pdbqt       -> PDBQT from the first SDF record
    dock          --receptor R.pdbqt --ligand L.pdbqt --center X Y Z --size X Y Z --seed S ...
    versions                                         -> package versions of this environment
"""

from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
from pathlib import Path

BACKBONE = {"N", "CA", "C", "O", "OXT"}
_BAD_LIST = re.compile(r"Template matching failed for: \[(.*?)\]", re.DOTALL)
_RESIDUE_KEY = re.compile(r"^(.):(-?\d+)(.?)$")


def emit(payload: dict) -> None:
    print(json.dumps(payload))


def fail(message: str) -> None:
    emit({"error": message})
    sys.exit(1)


# --- receptor ---------------------------------------------------------------------------------


def run_meeko_receptor(pdb: Path, prefix: Path) -> tuple[bool, str]:
    script = Path(sys.executable).parent / "mk_prepare_receptor.py"
    proc = subprocess.run(
        [str(script), "--read_pdb", str(pdb), "-o", str(prefix), "-p"],
        capture_output=True,
        text=True,
    )
    return proc.returncode == 0 and prefix.with_suffix(".pdbqt").exists(), proc.stdout + proc.stderr


def rejected_residues(meeko_log: str) -> list[str]:
    match = _BAD_LIST.search(meeko_log)
    return re.findall(r"'([^']+)'", match.group(1)) if match else []


def truncate_to_alanine(pdb_text: str, keys: list[str]) -> tuple[str, list[dict]]:
    """Cut each named residue back to its backbone plus CB and call it ALA (GLY if no CB).

    Meeko only accepts complete residues. The atoms removed were never observed in the crystal
    (the side chain is disordered), so this is a conservative stand-in for the missing density.
    """
    wanted = {}
    for key in keys:
        match = _RESIDUE_KEY.match(key)
        if not match:
            fail(f"cannot parse residue key {key!r}")
        chain, number, icode = match.group(1), int(match.group(2)), match.group(3) or " "
        wanted[(chain, number, icode)] = key

    residues: dict[tuple, list[str]] = {}
    for line in pdb_text.splitlines():
        if line.startswith("ATOM  "):
            rkey = (line[21], int(line[22:26]), line[26])
            if rkey in wanted:
                residues.setdefault(rkey, []).append(line)
    missing = [wanted[k] for k in wanted if k not in residues]
    if missing:
        fail(f"rejected residues are not protein ATOM records and cannot be truncated: {missing}")

    report, replaced = [], {}
    for rkey, lines in residues.items():
        names = {line[12:16].strip() for line in lines}
        if not BACKBONE - {"OXT"} <= names:
            fail(f"residue {wanted[rkey]} lacks backbone atoms, cannot repair")
        keep_cb = "CB" in names
        kept = [
            ln for ln in lines if ln[12:16].strip() in BACKBONE | ({"CB"} if keep_cb else set())
        ]
        new_name = "ALA" if keep_cb else "GLY"
        replaced[rkey] = [ln[:17] + new_name + ln[20:] for ln in kept]
        report.append(
            {
                "residue": wanted[rkey],
                "resname": lines[0][17:20].strip(),
                "new_resname": new_name,
                "atoms_removed": len(lines) - len(kept),
            }
        )

    out, done = [], set()
    for line in pdb_text.splitlines():
        if line.startswith("ATOM  "):
            rkey = (line[21], int(line[22:26]), line[26])
            if rkey in replaced:
                if rkey not in done:
                    out.extend(replaced[rkey])
                    done.add(rkey)
                continue
        out.append(line)
    return "\n".join(out) + "\n", report


def cmd_prep_receptor(args: argparse.Namespace) -> None:
    pdb, prefix = Path(args.pdb), Path(args.out_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    ok, log = run_meeko_receptor(pdb, prefix)
    truncated: list[dict] = []
    source = pdb
    if not ok:
        bad = rejected_residues(log)
        if not bad:
            fail("Meeko failed without a residue list: " + log[-600:])
        text, truncated = truncate_to_alanine(pdb.read_text(), bad)
        source = prefix.with_name(prefix.name + "_truncated.pdb")
        source.write_text(text)
        ok, log = run_meeko_receptor(source, prefix)
        if not ok:
            fail("Meeko still failed after truncating rejected residues: " + log[-600:])
    emit(
        {
            "pdbqt": str(prefix.with_suffix(".pdbqt")),
            "input_pdb": str(source),
            "truncated": truncated,
        }
    )


# --- ligand -----------------------------------------------------------------------------------


def cmd_prep_ligand(args: argparse.Namespace) -> None:
    from meeko import MoleculePreparation, PDBQTWriterLegacy
    from rdkit import Chem

    mol = next(iter(Chem.SDMolSupplier(args.sdf, removeHs=False)), None)
    if mol is None:
        fail(f"no molecule could be read from {args.sdf}")
    setups = MoleculePreparation().prepare(mol)
    if len(setups) != 1:
        fail(f"expected one molecule setup, got {len(setups)}")
    pdbqt, ok, error = PDBQTWriterLegacy.write_string(setups[0])
    if not ok:
        fail(f"Meeko could not write PDBQT: {error}")
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(pdbqt)
    torsions = re.search(r"TORSDOF (\d+)", pdbqt)
    n_atoms = sum(1 for line in pdbqt.splitlines() if line.startswith(("ATOM", "HETATM")))
    emit(
        {
            "pdbqt": str(out),
            "n_torsions": int(torsions.group(1)) if torsions else None,
            "n_pdbqt_atoms": n_atoms,
        }
    )


# --- docking ----------------------------------------------------------------------------------


def poses_to_sdf(poses_pdbqt: Path, sdf: Path, energies: list[list[float]]) -> int:
    from meeko import PDBQTMolecule, RDKitMolCreate
    from rdkit import Chem

    pdbqt_mol = PDBQTMolecule.from_file(str(poses_pdbqt), skip_typing=True)
    mols = RDKitMolCreate.from_pdbqt_mol(pdbqt_mol)
    if len(mols) != 1 or mols[0] is None:
        fail("could not rebuild an RDKit molecule from the docked poses")
    mol = mols[0]
    with Chem.SDWriter(str(sdf)) as writer:
        for index, conf in enumerate(mol.GetConformers()):
            mol.SetIntProp("pose_rank", index + 1)
            if index < len(energies):
                mol.SetDoubleProp("vina_total", energies[index][0])
            writer.write(mol, confId=conf.GetId())
    return mol.GetNumConformers()


def cmd_dock(args: argparse.Namespace) -> None:
    from vina import Vina

    vina = Vina(sf_name="vina", cpu=args.cpu, seed=args.seed, verbosity=0)
    vina.set_receptor(rigid_pdbqt_filename=args.receptor)
    vina.set_ligand_from_file(args.ligand)
    vina.compute_vina_maps(center=list(args.center), box_size=list(args.size))

    if args.score_only:
        score = [float(x) for x in vina.score()]
        minimized = [float(x) for x in vina.optimize()] if args.minimize else None
        emit({"score_only": score, "minimized": minimized})
        return

    vina.dock(exhaustiveness=args.exhaustiveness, n_poses=args.n_poses)
    energies = [[float(x) for x in row] for row in vina.energies(n_poses=args.n_poses)]
    prefix = Path(args.out_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    poses = prefix.with_name(prefix.name + "_poses.pdbqt")
    vina.write_poses(str(poses), n_poses=args.n_poses, overwrite=True)
    sdf = prefix.with_name(prefix.name + "_poses.sdf")
    n_written = poses_to_sdf(poses, sdf, energies)
    emit(
        {
            "poses_pdbqt": str(poses),
            "poses_sdf": str(sdf),
            "energies": energies,
            "n_poses": n_written,
            "seed": args.seed,
            "exhaustiveness": args.exhaustiveness,
        }
    )


def cmd_versions(args: argparse.Namespace) -> None:
    import importlib.metadata as metadata

    emit(
        {
            "python": sys.version.split()[0],
            **{pkg: metadata.version(pkg) for pkg in ("vina", "meeko", "rdkit", "numpy", "scipy")},
        }
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    receptor = sub.add_parser("prep-receptor")
    receptor.add_argument("--pdb", required=True)
    receptor.add_argument("--out-prefix", required=True)
    receptor.set_defaults(func=cmd_prep_receptor)

    ligand = sub.add_parser("prep-ligand")
    ligand.add_argument("--sdf", required=True)
    ligand.add_argument("--out", required=True)
    ligand.set_defaults(func=cmd_prep_ligand)

    dock = sub.add_parser("dock")
    dock.add_argument("--receptor", required=True)
    dock.add_argument("--ligand", required=True)
    dock.add_argument("--center", nargs=3, type=float, required=True)
    dock.add_argument("--size", nargs=3, type=float, required=True)
    dock.add_argument("--seed", type=int, required=True)
    dock.add_argument("--exhaustiveness", type=int, default=16)
    dock.add_argument("--n-poses", type=int, default=9)
    dock.add_argument("--cpu", type=int, default=1)
    dock.add_argument("--out-prefix", default="dock")
    dock.add_argument("--score-only", action="store_true")
    dock.add_argument("--minimize", action="store_true")
    dock.set_defaults(func=cmd_dock)

    sub.add_parser("versions").set_defaults(func=cmd_versions)

    args = parser.parse_args()
    try:
        args.func(args)
    except SystemExit:
        raise
    except Exception as exc:  # noqa: BLE001 - report any engine failure as JSON
        fail(f"{type(exc).__name__}: {exc}")


if __name__ == "__main__":
    main()
