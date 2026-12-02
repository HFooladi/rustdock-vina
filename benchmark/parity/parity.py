#!/usr/bin/env python
"""Docking parity between rustdock-vina and AutoDock Vina on CASF-2016.

Both dockers get identical inputs: the same receptor PDBQT, the same ligand
PDBQT (prepared by Meeko from an RDKit conformer, so the crystal pose never
leaks into the search), the same box, exhaustiveness, mode count, seed and
CPU count. Poses are scored against the crystal ligand by symmetry-aware
heavy-atom RMSD and checked with PoseBusters; the crystal pose is also
rescored by both programs to separate scoring differences from search ones.

Usage (from the repository root):
    benchmark/parity/.venv/bin/python benchmark/parity/parity.py run \\
        --pdbbind /path/to/PDBbind --subset pilot --cpu 16
    benchmark/parity/.venv/bin/python benchmark/parity/parity.py report

Every step caches its outputs under --work, so an interrupted run resumes and
`report` can be rerun without docking again.

With --flex, both dock with flexible side chains: up to three residues whose
side chains touch the crystal ligand, prepared with Meeko.
"""

from __future__ import annotations

import argparse
import json
import multiprocessing as mp
import os
import re
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolAlign

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
VINA = HERE / "bin" / "vina"
RUSTDOCK = REPO / "target" / "release" / "rustdock"
CORESET = HERE / "casf2016_coreset.tsv"

EXHAUSTIVENESS = 8
NUM_MODES = 9
SEED = 42  # RDKit conformer seed, and the docking seed of the main reports
BOX_PADDING = 10.0  # Angstroms added to the crystal ligand's extent per axis
SUCCESS_RMSD = 2.0

# AutoDock's atom types: everything `string_to_ad_type` knows
# (atom_constants.h), plus its one alias `Se` -> `S` and the metals AutoDock 4
# has no parameters for but Vina still accepts (`non_ad_metal_names`).
AD_ATOM_TYPES = frozenset("""
C A N O P S H F I NA OA SA HD Mg Mn Zn Ca Fe Cl Br Si At
G0 G1 G2 G3 CG0 CG1 CG2 CG3 W Se Cu Na K Hg Co U Cd Ni
""".split())


def foreign_atom_types(pdbqt: Path) -> set[str]:
    """Atom types in `pdbqt` that AutoDock has no parameters for.

    A receptor holding one of these cannot be docked by either program:
    Vina 1.2.7 refuses the file ("Atom type Mo is not a valid AutoDock type")
    and so does rustdock. Such a complex says nothing about either docking
    engine, so it is left out of the comparison and listed instead -- but it
    has to be found from the input, since an engine that scored it anyway
    would be reporting numbers for an atom it has no parameters for.
    """
    if not pdbqt.exists():
        return set()
    types = set()
    for line in pdbqt.read_text(errors="replace").splitlines():
        if line.startswith(("ATOM  ", "HETATM")) and len(line) >= 78:
            types.add(line[77:].strip())
    return {t for t in types if t and t not in AD_ATOM_TYPES}


def undockable(work: Path, codes) -> dict[str, str]:
    """Which of `codes` neither engine can read, and why."""
    out = {}
    for code in codes:
        foreign = foreign_atom_types(work / code / "receptor.pdbqt")
        if foreign:
            out[code] = ("receptor contains atom types AutoDock has no "
                         f"parameters for: {', '.join(sorted(foreign))}")
    return out

MK_PREPARE_RECEPTOR = HERE / ".venv" / "bin" / "mk_prepare_receptor.py"
# Flexible residues: up to this many, whose side chains have a heavy atom
# within FLEX_CONTACT of the crystal ligand's heavy atoms, closest first.
FLEX_RESIDUES = 3
FLEX_CONTACT = 4.0
# Side chains with a torsion; Meeko knows their templates.
FLEX_KINDS = {"ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "HIS", "ILE", "LEU", "LYS",
              "MET", "PHE", "SER", "THR", "TRP", "TYR", "VAL"}
BACKBONE = {"N", "CA", "C", "O", "OXT"}

RDLogger.DisableLog("rdApp.*")


# --------------------------------------------------------------------------
# Selection
# --------------------------------------------------------------------------


def select(subset: str, data: Path) -> list[str]:
    """Complex codes for a subset.

    CASF-2016 core set: full is all 285; targets the best-resolved complex of
    each of the 57 targets; pilot those of the odd-numbered targets (29).
    posebusters: every complex directory under `data` (the PoseBusters
    benchmark set).
    """
    if subset == "posebusters":
        return sorted(p.name for p in data.iterdir() if p.is_dir())
    core = pd.read_csv(CORESET, sep="\t", comment="#", header=None,
                       names=["code", "resolution", "year", "target"])
    if subset == "full":
        return sorted(core.code)
    best = (core.sort_values(["target", "resolution", "code"])
                .groupby("target").head(1))
    if subset == "pilot":
        best = best[best.target % 2 == 1]
    return list(best.sort_values("target").code)


def find_entry(pdbbind: Path, code: str) -> Path:
    """The directory holding `<code>_protein.pdb`: `<root>/<code>` (PoseBusters)
    or `<root>/<group>/<code>` (PDBbind)."""
    for d in [pdbbind / code, *sorted(pdbbind.glob(f"*/{code}"))]:
        if d.parent.name != "demo" and (d / f"{code}_protein.pdb").exists():
            return d
    raise FileNotFoundError(f"{code} not found under {pdbbind}")


# --------------------------------------------------------------------------
# Preparation
# --------------------------------------------------------------------------


def load_crystal_ligand(entry: Path, code: str) -> Chem.Mol:
    """The crystal ligand with explicit hydrogens, from SDF or else MOL2."""
    mol = Chem.MolFromMolFile(str(entry / f"{code}_ligand.sdf"), removeHs=False)
    if mol is None:
        mol = Chem.MolFromMol2File(str(entry / f"{code}_ligand.mol2"), removeHs=False)
    if mol is None:
        raise ValueError("RDKit cannot read the crystal ligand")
    return Chem.AddHs(mol, addCoords=True)


def meeko_pdbqt(mol: Chem.Mol) -> str:
    from meeko import MoleculePreparation, PDBQTWriterLegacy

    setups = MoleculePreparation().prepare(mol)
    text, ok, err = PDBQTWriterLegacy.write_string(setups[0])
    if not ok:
        raise ValueError(f"Meeko could not write PDBQT: {err}")
    return text


def prepare(code: str, entry: Path, out: Path) -> dict:
    """Receptor and ligand PDBQTs plus the search box for one complex."""
    meta_path = out / "prep.json"
    if meta_path.exists():
        return json.loads(meta_path.read_text())
    out.mkdir(parents=True, exist_ok=True)

    # Receptor: protein without waters, typed and charged by Open Babel.
    # PDBbind proteins carry hydrogens; PoseBusters' do not, and without
    # polar hydrogens a receptor has no H-bond donors, so add them at pH 7.4.
    protein = out / "protein_dry.pdb"
    lines = (entry / f"{code}_protein.pdb").read_text().splitlines()
    protein.write_text("\n".join(l for l in lines if l[17:20] != "HOH") + "\n")
    atoms = [l for l in lines if l.startswith(("ATOM", "HETATM"))]
    has_h = any(l[76:78].strip() == "H" for l in atoms)
    protonate = [] if has_h else ["-p", "7.4"]
    subprocess.run(["obabel", "-ipdb", str(protein), *protonate, "-opdbqt", "-xr",
                    "-O", str(out / "receptor.pdbqt")],
                   check=True, capture_output=True)

    # Ligand: the crystal pose (for rescoring) and an RDKit conformer of the
    # same molecule (for docking), both with Meeko, so atom order matches.
    xtal = load_crystal_ligand(entry, code)
    Chem.MolToMolFile(xtal, str(out / "ligand_xtal.sdf"))
    (out / "ligand_xtal.pdbqt").write_text(meeko_pdbqt(xtal))

    start = Chem.Mol(xtal)
    start.RemoveAllConformers()
    params = AllChem.ETKDGv3()
    params.randomSeed = SEED
    if AllChem.EmbedMolecule(start, params) != 0:
        raise ValueError("RDKit could not embed a starting conformer")
    AllChem.MMFFOptimizeMolecule(start)
    (out / "ligand_start.pdbqt").write_text(meeko_pdbqt(start))

    heavy = np.array([xtal.GetConformer().GetAtomPosition(a.GetIdx())
                      for a in xtal.GetAtoms() if a.GetAtomicNum() > 1])
    center = heavy.mean(axis=0)
    size = heavy.max(axis=0) - heavy.min(axis=0) + BOX_PADDING
    meta = {
        "code": code,
        "center": [round(float(c), 3) for c in center],
        "size": [round(float(s), 3) for s in size],
        "heavy_atoms": int(len(heavy)),
        "rotatable_bonds": int(Chem.rdMolDescriptors.CalcNumRotatableBonds(xtal)),
    }
    meta_path.write_text(json.dumps(meta, indent=1))
    return meta


def prepare_flex(out: Path) -> dict:
    """Meeko's rigid and flexible receptor (`flex_rigid.pdbqt`, `flex.pdbqt`)
    for the residues next to the crystal ligand, and a box covering the
    ligand and the side chains. Cached in `flex.json`; raises if Meeko fails.
    """
    import gemmi

    meta_path = out / "flex.json"
    if not meta_path.exists():
        meta_path.write_text(json.dumps(_prepare_flex(out, gemmi), indent=1))
    meta = json.loads(meta_path.read_text())
    if "error" in meta:
        raise ValueError(f"flex preparation: {meta['error']}")
    return meta


def _prepare_flex(out: Path, gemmi) -> dict:
    xtal = Chem.MolFromMolFile(str(out / "ligand_xtal.sdf"), removeHs=False)
    ligand = np.array([xtal.GetConformer().GetAtomPosition(a.GetIdx())
                       for a in xtal.GetAtoms() if a.GetAtomicNum() > 1])
    found = []
    for chain in gemmi.read_structure(str(out / "protein_dry.pdb"))[0]:
        for res in chain:
            if res.name not in FLEX_KINDS or res.seqid.icode.strip():
                continue
            side = [np.array(a.pos.tolist()) for a in res
                    if a.name not in BACKBONE and a.element.name != "H"]
            if not side:
                continue
            d = min(np.sqrt(((ligand - p) ** 2).sum(axis=1)).min() for p in side)
            if d < FLEX_CONTACT:
                found.append((d, f"{chain.name}:{res.seqid.num}"))
    residues = [r for _, r in sorted(found)[:FLEX_RESIDUES]]
    if not residues:
        return {"error": "no side chain touches the ligand"}
    base = out / "flex_prep"
    try:
        proc = subprocess.run([str(MK_PREPARE_RECEPTOR), "--read_pdb", str(out / "protein_dry.pdb"),
                               "-o", str(base), "-p", "-a", "--default_altloc", "A",
                               "-f", ",".join(residues)],
                              capture_output=True, text=True, timeout=900)
    except subprocess.TimeoutExpired:
        return {"error": "Meeko timed out", "residues": residues}
    rigid, flex = Path(f"{base}_rigid.pdbqt"), Path(f"{base}_flex.pdbqt")
    if proc.returncode != 0 or not flex.exists():
        tail = (proc.stderr or proc.stdout).strip().splitlines()[-1:] or [""]
        return {"error": f"Meeko failed: {tail[0][:150]}", "residues": residues}
    rigid.rename(out / "flex_rigid.pdbqt")
    flex.rename(out / "flex.pdbqt")
    side = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])]
                     for l in (out / "flex.pdbqt").read_text().splitlines()
                     if l.startswith(("ATOM", "HETATM")) and l[77:79].strip() not in ("H", "HD")])
    points = np.vstack([ligand, side])
    lo, hi = points.min(axis=0), points.max(axis=0)
    return {
        "residues": residues,
        "center": [round(float(c), 3) for c in (lo + hi) / 2],
        "size": [round(float(s), 3) for s in hi - lo + BOX_PADDING],
    }


def strip_flex(text: str) -> str:
    """A docking output without its flexible residues: the ligand alone in
    each model."""
    kept, inside = [], False
    for line in text.splitlines():
        if line.startswith("BEGIN_RES"):
            inside = True
        elif line.startswith("END_RES"):
            inside = False
        elif not inside:
            kept.append(line)
    return "\n".join(kept) + "\n"


# --------------------------------------------------------------------------
# Docking and rescoring
# --------------------------------------------------------------------------


def tag(seed: int) -> str:
    """File-name suffix for a docking seed; seed 42 keeps the original names."""
    return "" if seed == SEED else f"_s{seed}"


def dock(tool: str, out: Path, meta: dict, cpu: int, scoring: str, seed: int,
         flex: dict | None = None) -> dict:
    """Dock with one tool and seed. With `flex` (from `prepare_flex`), dock
    with the flexible side chains in its box; the full output is kept as
    `*_flexout.pdbqt` and `*_out.pdbqt` holds the ligand alone."""
    result_path = out / f"{tool}{tag(seed)}_dock.json"
    if result_path.exists():
        return json.loads(result_path.read_text())
    poses = out / f"{tool}{tag(seed)}_out.pdbqt"
    written = out / f"{tool}{tag(seed)}_flexout.pdbqt" if flex else poses
    c, s = (flex or meta)["center"], (flex or meta)["size"]
    rec, lig = str(out / "receptor.pdbqt"), str(out / "ligand_start.pdbqt")
    extra = []
    if flex:
        rec = str(out / "flex_rigid.pdbqt")
        extra = ["--flex", str(out / "flex.pdbqt")]
    env = None
    if tool == "vina":
        cmd = [str(VINA), "--receptor", rec, *extra, "--ligand", lig,
               "--center_x", str(c[0]), "--center_y", str(c[1]), "--center_z", str(c[2]),
               "--size_x", str(s[0]), "--size_y", str(s[1]), "--size_z", str(s[2]),
               "--exhaustiveness", str(EXHAUSTIVENESS), "--num_modes", str(NUM_MODES),
               "--seed", str(seed), "--cpu", str(cpu), "--scoring", scoring,
               "--out", str(written)]
    else:
        cmd = [str(RUSTDOCK), "dock", "--receptor", rec, *extra, "--ligand", lig,
               # `=` keeps a negative first coordinate from reading as a flag.
               "--center=" + ",".join(map(str, c)), "--size=" + ",".join(map(str, s)),
               "--exhaustiveness", str(EXHAUSTIVENESS), "--num-modes", str(NUM_MODES),
               "--seed", str(seed), "--scoring", scoring, "--out", str(written)]
        env = {"RAYON_NUM_THREADS": str(cpu), "RUST_LOG": "warn",
               "PATH": "/usr/bin:/bin"}
    t0 = time.perf_counter()
    proc = subprocess.run(cmd, capture_output=True, text=True, env=env)
    seconds = time.perf_counter() - t0
    if flex and written.exists():
        poses.write_text(strip_flex(written.read_text()))
    result = {"ok": proc.returncode == 0 and poses.exists(), "seconds": round(seconds, 2)}
    if not result["ok"]:
        result["error"] = (proc.stderr or proc.stdout).strip()[-2000:]
    result_path.write_text(json.dumps(result, indent=1))
    return result


def rescore(tool: str, out: Path, scoring: str) -> dict:
    """Affinity and intermolecular energy the tool assigns to the crystal pose.

    Intermolecular energy compares the scoring functions alone; affinity also
    includes each program's torsional normalization.
    """
    rec, lig = str(out / "receptor.pdbqt"), str(out / "ligand_xtal.pdbqt")
    if tool == "vina":
        cmd = [str(VINA), "--receptor", rec, "--ligand", lig, "--score_only",
               "--autobox", "--cpu", "1", "--scoring", scoring]
        patterns = {"affinity": r"Estimated Free Energy of Binding\s*:\s*(-?[\d.]+)",
                    "inter": r"\(1\) Final Intermolecular Energy\s*:\s*(-?[\d.]+)"}
    else:
        cmd = [str(RUSTDOCK), "score", "--receptor", rec, "--ligand", lig,
               "--scoring", scoring]
        patterns = {"affinity": r"Affinity:\s*(-?[\d.]+)",
                    "inter": r"Intermolecular energy:\s*(-?[\d.]+)"}
    proc = subprocess.run(cmd, capture_output=True, text=True,
                          env={"RUST_LOG": "warn", "PATH": "/usr/bin:/bin"})
    found = {}
    for key, pattern in patterns.items():
        m = re.search(pattern, proc.stdout)
        found[f"{tool}_xtal_{key}"] = float(m.group(1)) if m else None
    return found


# --------------------------------------------------------------------------
# Pose evaluation
# --------------------------------------------------------------------------

ATOM_RE = re.compile(r"^(ATOM  |HETATM)")


def model_coords(pdbqt: str) -> list[tuple[float | None, np.ndarray]]:
    """(reported affinity, atom coordinates) for each MODEL of a docking output."""
    models, coords, energy = [], [], None
    for line in pdbqt.splitlines():
        if line.startswith("MODEL"):
            coords, energy = [], None
        elif line.startswith("REMARK VINA RESULT:"):
            energy = float(line.split()[3])
        elif ATOM_RE.match(line):
            coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        elif line.startswith("ENDMDL"):
            models.append((energy, np.array(coords)))
    return models


def pose_mols(tool: str, out: Path, seed: int) -> list[tuple[float | None, Chem.Mol]]:
    """Docked poses as RDKit molecules with bond orders, best first.

    Both programs' output is read the same way, with Meeko: it keeps the
    ligand's REMARK SMILES and torsion tree, so the file alone rebuilds the
    molecule.
    """
    from meeko import PDBQTMolecule, RDKitMolCreate

    text = (out / f"{tool}{tag(seed)}_out.pdbqt").read_text()
    models = model_coords(text)
    mol = RDKitMolCreate.from_pdbqt_mol(PDBQTMolecule(text, skip_typing=True))[0]
    poses = []
    for i, (energy, _) in enumerate(models):
        single = Chem.Mol(mol)
        conf = Chem.Conformer(mol.GetConformers()[i])
        single.RemoveAllConformers()
        single.AddConformer(conf, assignId=True)
        poses.append((energy, single))
    return poses


def rmsd(pose: Chem.Mol, xtal: Chem.Mol) -> float:
    """Symmetry-aware heavy-atom RMSD, in place (no superposition)."""
    return rdMolAlign.CalcRMS(Chem.RemoveHs(pose), Chem.RemoveHs(xtal))


def posebusters_valid(pose: Chem.Mol, out: Path, seed: int) -> tuple[bool | None, str]:
    """Whether the pose passes every PoseBusters docking check, and which fail."""
    from posebusters import PoseBusters

    pred = out / f"_pb_pose{tag(seed)}.sdf"
    Chem.MolToMolFile(pose, str(pred))
    try:
        frame = PoseBusters(config="dock").bust(
            mol_pred=pred, mol_true=out / "ligand_xtal.sdf",
            mol_cond=out / "protein_dry.pdb", full_report=False)
    except Exception as exc:  # noqa: BLE001 - report, do not abort the table
        return None, f"error: {exc}"[:80]
    checks = frame.iloc[0]
    checks = checks[[c for c in checks.index if isinstance(checks[c], (bool, np.bool_))]]
    failed = [c for c, ok in checks.items() if not ok]
    return not failed, ",".join(failed)


def vina_scores_top_pose(out: Path, scoring: str, seed: int) -> float | None:
    """Vina's affinity for rustdock's top pose, read from rustdock's output.

    Checks both that Vina can read the file and that rustdock reports the
    affinity Vina would.
    """
    lines = (out / f"rustdock{tag(seed)}_out.pdbqt").read_text().splitlines()
    model = []
    for line in lines[1:]:
        if line.startswith("ENDMDL"):
            break
        model.append(line)
    top = out / f"_rustdock_top{tag(seed)}.pdbqt"
    top.write_text("\n".join(model) + "\n")
    proc = subprocess.run([str(VINA), "--receptor", str(out / "receptor.pdbqt"),
                           "--ligand", str(top), "--score_only", "--autobox", "--cpu", "1",
                           "--scoring", scoring],
                          capture_output=True, text=True)
    m = re.search(r"Estimated Free Energy of Binding\s*:\s*(-?[\d.]+)", proc.stdout)
    return float(m.group(1)) if m else None


def evaluate(tool: str, out: Path, docked: dict, scoring: str, seed: int,
             flex: bool = False) -> dict:
    row = {f"{tool}_seconds": docked["seconds"]}
    if not docked["ok"]:
        row[f"{tool}_error"] = docked.get("error", "")[:200]
        return row
    xtal = Chem.MolFromMolFile(str(out / "ligand_xtal.sdf"), removeHs=False)
    try:
        poses = pose_mols(tool, out, seed)
    except Exception as exc:  # noqa: BLE001
        row[f"{tool}_error"] = f"pose export: {exc}"[:200]
        return row
    rmsds = [rmsd(mol, xtal) for _, mol in poses]
    valid, failed = posebusters_valid(poses[0][1], out, seed)
    row.update({
        f"{tool}_affinity": poses[0][0],
        f"{tool}_rmsd_top1": round(rmsds[0], 3),
        f"{tool}_rmsd_best": round(min(rmsds), 3),
        f"{tool}_modes": len(poses),
        f"{tool}_pb_valid": valid,
        f"{tool}_pb_failed": failed,
    })
    # Vina would need the side chains to rescore a flex pose.
    if tool == "rustdock" and not flex:
        row["rustdock_top_vina_score"] = vina_scores_top_pose(out, scoring, seed)
    return row


# --------------------------------------------------------------------------
# Commands
# --------------------------------------------------------------------------


def run_complex(code: str, args: argparse.Namespace) -> dict[int, dict]:
    """Prepare, dock with every seed and evaluate one complex: a row per seed."""
    out = args.work / code
    rows = {seed: {"code": code} for seed in args.seeds}
    try:
        meta = prepare(code, find_entry(args.pdbbind, code), out)
        flex = prepare_flex(out) if args.flex else None
        # The crystal-pose rescoring does not depend on the seed. With side
        # chains it is not compared (tests/parity.rs checks flex scoring).
        rescored = {}
        for tool in ("vina", "rustdock") if not flex else ():
            rescored.update(rescore(tool, out, args.scoring))
        for seed, row in rows.items():
            row.update(heavy_atoms=meta["heavy_atoms"],
                       rotatable_bonds=meta["rotatable_bonds"])
            if flex:
                row["flex_residues"] = " ".join(flex["residues"])
            for tool in ("vina", "rustdock"):
                docked = dock(tool, out, meta, args.cpu, args.scoring, seed, flex)
                row.update(evaluate(tool, out, docked, args.scoring, seed, bool(flex)))
            row.update(rescored)
    except Exception as exc:  # noqa: BLE001 - one bad entry must not stop the run
        for row in rows.values():
            row["prep_error"] = str(exc)[:200]
    return rows


def pin_worker(slots, cpu: int) -> None:
    """Give a worker process its own `cpu` cores, inherited by the dockers."""
    slot = slots.get()
    os.sched_setaffinity(0, range(slot * cpu, (slot + 1) * cpu))


def run(args: argparse.Namespace) -> None:
    if not VINA.exists():
        sys.exit(f"missing {VINA}; see benchmark/parity/README.md")
    subprocess.run(["cargo", "build", "--release", "--quiet"], cwd=REPO, check=True)
    codes = args.codes or select(args.subset, args.pdbbind)
    slots = mp.Queue()
    for slot in range(args.jobs):
        slots.put(slot)
    by_code = {}
    with ProcessPoolExecutor(args.jobs, initializer=pin_worker,
                             initargs=(slots, args.cpu)) as pool:
        futures = {pool.submit(run_complex, code, args): code for code in codes}
        for n, future in enumerate(as_completed(futures), 1):
            code = futures[future]
            by_code[code] = future.result()
            row = by_code[code][args.seeds[0]]
            print(f"[{n}/{len(codes)}] {code}: "
                  f"vina {row.get('vina_rmsd_top1', '-')} A {row.get('vina_seconds', '-')} s | "
                  f"rustdock {row.get('rustdock_rmsd_top1', '-')} A "
                  f"{row.get('rustdock_seconds', '-')} s", flush=True)
    if args.flex:
        # Complexes without side chains to move are left out for both.
        skipped = [c for c in codes if "prep_error" in by_code[c][args.seeds[0]]]
        (args.work / "flex_excluded.tsv").write_text("".join(
            f"{c}\t{by_code[c][args.seeds[0]]['prep_error']}\n" for c in skipped))
        print(f"{len(skipped)} complexes without flexible residues, left out")
        codes = [c for c in codes if c not in skipped]
    record_provenance(args.work)
    for seed in args.seeds:
        frame = pd.DataFrame([by_code[code][seed] for code in codes])
        frame.to_csv(args.work / f"results{tag(seed)}.csv", index=False)
        if seed == SEED:
            write_report(frame, args)
    if len(args.seeds) > 1:
        write_seed_report(args)


def summarize(frame: pd.DataFrame, tool: str) -> dict:
    top1 = frame.get(f"{tool}_rmsd_top1")
    best = frame.get(f"{tool}_rmsd_best")
    docked = top1.notna() if top1 is not None else pd.Series(False, index=frame.index)
    n = len(frame)
    return {
        "docked": f"{int(docked.sum())}/{n}",
        "top1": f"{int((top1 < SUCCESS_RMSD).sum())}/{n}" if top1 is not None else "-",
        "best": f"{int((best < SUCCESS_RMSD).sum())}/{n}" if best is not None else "-",
        "median_rmsd": f"{top1.median():.2f}" if top1 is not None else "-",
        "pb_valid": (f"{int(frame[f'{tool}_pb_valid'].fillna(False).astype(bool).sum())}/{n}"
                     if f"{tool}_pb_valid" in frame else "-"),
        "median_seconds": f"{frame[f'{tool}_seconds'].median():.1f}"
        if f"{tool}_seconds" in frame else "-",
    }


def top_pose_check(frame: pd.DataFrame) -> str:
    if "rustdock_top_vina_score" not in frame:
        return "no complexes (not run)"
    read = frame["rustdock_top_vina_score"].notna()
    d = (frame["rustdock_affinity"] - frame["rustdock_top_vina_score"]).abs()[read]
    text = f"{int(read.sum())}/{len(frame)} complexes"
    if read.any():
        text += (f"; its score differs from rustdock's reported affinity by median "
                 f"{d.median():.3f}, max {d.max():.3f} kcal/mol")
    return text


def fmt(value, digits=2) -> str:
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return "-"
    if isinstance(value, (bool, np.bool_)):
        return "yes" if value else "no"
    if isinstance(value, float):
        return f"{value:.{digits}f}"
    return str(value)


def record_provenance(work: Path) -> None:
    """Note which rustdock produced a run, next to its results.

    A report is read long after the run, and the per-complex numbers belong to
    one build: #27's intra-pair fix, for instance, shifts the search
    trajectory, so the same complex and seed can give a different pose after
    it. Without this the only clue is the file date.
    """
    def run(*cmd: str) -> str:
        try:
            return subprocess.run(cmd, capture_output=True, text=True,
                                  cwd=REPO).stdout.strip()
        except OSError:
            return "unknown"
    (work / "provenance.json").write_text(json.dumps({
        "dated": time.strftime("%Y-%m-%d"),
        "commit": run("git", "rev-parse", "--short", "HEAD"),
        "describe": run("git", "describe", "--tags", "--always", "--dirty"),
        "rustdock": run(str(RUSTDOCK), "--version"),
        "vina": run(str(VINA), "--version").splitlines()[0] if VINA.exists() else "unknown",
    }, indent=1) + "\n")


def provenance_line(work: Path) -> list[str]:
    """One sentence naming the build a run's numbers come from."""
    path = work / "provenance.json"
    if not path.exists():
        return []
    p = json.loads(path.read_text())
    line = (f"Docked on {p['dated']} with rustdock at commit `{p['commit']}`"
            + (f" ({p['describe']})" if p.get("describe") else "")
            + (f" against {p['vina']}" if p.get("vina", "unknown") != "unknown" else "")
            + ".")
    if p.get("note"):
        line += " " + p["note"]
    return [line, ""]


def comparable(frame: pd.DataFrame, args: argparse.Namespace) -> tuple[pd.DataFrame, dict[str, str]]:
    """`frame` without the complexes neither engine can read, and those.

    Keeping them would compare an engine that refuses the file against one
    that does not, which is a fact about the file rather than about either
    search.
    """
    codes = frame["code"] if "code" in frame else frame.index
    left_out = undockable(args.work, list(codes))
    if not left_out:
        return frame, {}
    (args.work / "undockable.tsv").write_text(
        "".join(f"{code}\t{why}\n" for code, why in sorted(left_out.items())))
    keep = ~pd.Series(list(codes), index=frame.index).isin(left_out)
    return frame[keep], left_out


def write_report(frame: pd.DataFrame, args: argparse.Namespace) -> None:
    frame, left_out = comparable(frame, args)
    vina, rust = summarize(frame, "vina"), summarize(frame, "rustdock")
    def gap(key: str) -> str:
        cols = {f"rustdock_xtal_{key}", f"vina_xtal_{key}"}
        if not cols <= set(frame):
            return "unavailable"
        d = frame[f"rustdock_xtal_{key}"] - frame[f"vina_xtal_{key}"]
        if not d.notna().any():
            return "unavailable"
        return (f"median {d.median():+.2f}, median |diff| {d.abs().median():.2f}, "
                f"max |diff| {d.abs().max():.2f} kcal/mol")
    lines = [
        f"# Docking parity: rustdock-vina vs AutoDock Vina 1.2.7 ({args.scoring} scoring)",
        "",
        (f"PoseBusters benchmark set ({len(frame)} complexes). "
         if args.subset == "posebusters" else
         f"CASF-2016 core set, subset `{args.subset}` ({len(frame)} complexes). ")
        +
        f"Identical inputs for both: Meeko-prepared ligand from an RDKit conformer, "
        f"Open Babel receptor, box = crystal ligand extent + {BOX_PADDING:g} A, "
        f"exhaustiveness {EXHAUSTIVENESS}, {NUM_MODES} modes, seed {SEED}, "
        f"{args.cpu} CPUs. Success = top pose within {SUCCESS_RMSD:g} A heavy-atom "
        "RMSD (symmetry-aware) of the crystal ligand.",
        "",
        *provenance_line(args.work),
        *([f"{len(left_out)} complexes are left out of every number here: "
           + ", ".join(f"`{code}` ({why.split(': ')[-1]})"
                       for code, why in sorted(left_out.items()))
           + ". Their prepared receptor holds an atom type AutoDock has no "
           "parameters for, so Vina 1.2.7 refuses the file and so does "
           "rustdock; scoring such an atom as something else would be the "
           "only way to report a result for them.", ""]
          if left_out else []),
        *([FLEX_PROTOCOL, ""] if args.flex else []),
        "| | AutoDock Vina | rustdock-vina |",
        "|---|---|---|",
        f"| Docked without error | {vina['docked']} | {rust['docked']} |",
        f"| Top-1 success (< 2 A) | {vina['top1']} | {rust['top1']} |",
        f"| Any-mode success (< 2 A) | {vina['best']} | {rust['best']} |",
        f"| Median top-1 RMSD (A) | {vina['median_rmsd']} | {rust['median_rmsd']} |",
        f"| Top-1 PoseBusters-valid | {vina['pb_valid']} | {rust['pb_valid']} |",
        f"| Median wall time (s) | {vina['median_seconds']} | {rust['median_seconds']} |",
        "",
        "Crystal-pose rescoring, rustdock minus Vina:",
        "",
        f"- intermolecular energy (scoring function alone): {gap('inter')}",
        f"- affinity (with torsional normalization): {gap('affinity')}",
        "",
        "Output round trip: Vina read rustdock's top pose from its output file in "
        + top_pose_check(frame) + ".",
        "",
        "| Code | Heavy | Rot | Vina RMSD | Rust RMSD | Vina best | Rust best | "
        "Vina aff | Rust aff | Xtal inter Vina | Xtal inter Rust | Vina PB | Rust PB | "
        "Vina s | Rust s |",
        "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for _, r in frame.iterrows():
        g = r.get
        lines.append("| " + " | ".join([
            str(r["code"]), fmt(g("heavy_atoms")), fmt(g("rotatable_bonds")),
            fmt(g("vina_rmsd_top1")), fmt(g("rustdock_rmsd_top1")),
            fmt(g("vina_rmsd_best")), fmt(g("rustdock_rmsd_best")),
            fmt(g("vina_affinity")), fmt(g("rustdock_affinity")),
            fmt(g("vina_xtal_inter")), fmt(g("rustdock_xtal_inter")),
            fmt(g("vina_pb_valid")), fmt(g("rustdock_pb_valid")),
            fmt(g("vina_seconds"), 1), fmt(g("rustdock_seconds"), 1),
        ]) + " |")
    errors = [(r["code"], c, r[c]) for _, r in frame.iterrows()
              for c in frame.columns if c.endswith("error") and isinstance(r[c], str)]
    if errors:
        lines += ["", "## Errors", ""]
        lines += [f"- `{code}` {col}: {msg}" for code, col, msg in errors]
    failures = [(r["code"], t, r[f"{t}_pb_failed"]) for _, r in frame.iterrows()
                for t in ("vina", "rustdock")
                if isinstance(r.get(f"{t}_pb_failed"), str) and r[f"{t}_pb_failed"]]
    if failures:
        lines += ["", "## PoseBusters failures (top pose)", ""]
        lines += [f"- `{code}` {tool}: {checks}" for code, tool, checks in failures]
    suffix = "" if args.scoring == "vina" else f"_{args.scoring}"
    report = args.report or (HERE / f"PARITY_{args.subset}{suffix}.md")
    report.write_text("\n".join(lines) + "\n")
    print(f"wrote {report}")


FLEX_PROTOCOL = (
    f"Flexible side chains: up to {FLEX_RESIDUES} residues whose side chains have a heavy "
    f"atom within {FLEX_CONTACT:g} A of the crystal ligand, closest first, prepared with "
    "Meeko's `mk_prepare_receptor.py --flexres` (rigid part and flexible residues) from "
    "the same protein. The box covers the crystal ligand and the side chains plus "
    f"{BOX_PADDING:g} A. Complexes Meeko cannot prepare are left out for both programs "
    "(`flex_excluded.tsv` in the work directory). PoseBusters checks the top ligand pose "
    "against the protein with its crystal side chains.")


def report(args: argparse.Namespace) -> None:
    write_report(pd.read_csv(args.work / "results.csv"), args)


# --------------------------------------------------------------------------
# Several seeds
# --------------------------------------------------------------------------

TOOLS = (("vina", "AutoDock Vina"), ("rustdock", "rustdock-vina"))
BOOTSTRAP = 10_000


def per_seed(frame: pd.DataFrame, tool: str) -> dict:
    """One seed's summary numbers for one tool, over every complex."""
    top1, best = frame[f"{tool}_rmsd_top1"], frame[f"{tool}_rmsd_best"]
    n = len(frame)
    return {
        "docked": top1.notna().mean() * 100,
        "top1": (top1 < SUCCESS_RMSD).mean() * 100,
        "best": (best < SUCCESS_RMSD).mean() * 100,
        "median_rmsd": top1.median(),
        "pb_valid": frame[f"{tool}_pb_valid"].fillna(False).astype(bool).sum() / n * 100,
        "median_seconds": frame[f"{tool}_seconds"].median(),
    }


def write_seed_report(args: argparse.Namespace) -> None:
    """Success rates over several docking seeds, and a paired comparison.

    Each complex's top-1 success rate over the seeds is the unit of the paired
    comparison, so a complex counts once however many seeds it has.
    """
    from scipy import stats

    frames = {seed: comparable(pd.read_csv(args.work / f"results{tag(seed)}.csv"),
                               args)[0].set_index("code")
              for seed in args.seeds}
    codes = frames[args.seeds[0]].index
    n, k = len(codes), len(args.seeds)
    seed_rows = {tool: pd.DataFrame({seed: per_seed(f, tool) for seed, f in frames.items()}).T
                 for tool, _ in TOOLS}

    # Per-complex success over seeds, on the complexes both tools docked with
    # every seed.
    success = {tool: pd.DataFrame({seed: f[f"{tool}_rmsd_top1"] for seed, f in frames.items()})
               for tool, _ in TOOLS}
    common = success["vina"].notna().all(axis=1) & success["rustdock"].notna().all(axis=1)
    rate = {tool: (success[tool][common] < SUCCESS_RMSD).mean(axis=1) for tool, _ in TOOLS}
    diff = (rate["rustdock"] - rate["vina"]).to_numpy()
    rng = np.random.default_rng(0)
    boots = diff[rng.integers(0, len(diff), (BOOTSTRAP, len(diff)))].mean(axis=1) * 100
    lo, hi = np.percentile(boots, [2.5, 97.5])
    wilcoxon = stats.wilcoxon(diff).pvalue if np.any(diff) else 1.0
    unstable = {tool: ((rate[tool] > 0) & (rate[tool] < 1)).sum() for tool, _ in TOOLS}

    affinity = pd.DataFrame({seed: f["rustdock_affinity"] - f["vina_affinity"]
                             for seed, f in frames.items()})[common]

    def mean_sd(tool: str, key: str, digits: int = 1, unit: str = "") -> str:
        col = seed_rows[tool][key]
        return f"{col.mean():.{digits}f}{unit} ± {col.std(ddof=1):.{digits}f}"

    dataset = ("PoseBusters benchmark set" if args.subset == "posebusters"
               else f"CASF-2016 core set, subset `{args.subset}`")
    lines = [
        f"# Docking parity over {k} seeds: rustdock-vina vs AutoDock Vina 1.2.7 "
        f"({args.scoring} scoring)",
        "",
        f"{dataset} ({n} complexes), docked with seeds {', '.join(map(str, args.seeds))}; "
        f"otherwise the protocol of the single-seed report. Rates are over all {n} "
        "complexes, as mean ± standard deviation over the seeds.",
        "",
        *provenance_line(args.work),
        *([FLEX_PROTOCOL, ""] if args.flex else []),
        "| | AutoDock Vina | rustdock-vina |",
        "|---|---|---|",
        f"| Docked without error (%) | {mean_sd('vina', 'docked')} | {mean_sd('rustdock', 'docked')} |",
        f"| Top-1 success (< 2 A, %) | {mean_sd('vina', 'top1')} | {mean_sd('rustdock', 'top1')} |",
        f"| Any-mode success (< 2 A, %) | {mean_sd('vina', 'best')} | {mean_sd('rustdock', 'best')} |",
        f"| Median top-1 RMSD (A) | {mean_sd('vina', 'median_rmsd', 2)} | "
        f"{mean_sd('rustdock', 'median_rmsd', 2)} |",
        f"| Top-1 PoseBusters-valid (%) | {mean_sd('vina', 'pb_valid')} | "
        f"{mean_sd('rustdock', 'pb_valid')} |",
        f"| Median wall time (s) | {mean_sd('vina', 'median_seconds')} | "
        f"{mean_sd('rustdock', 'median_seconds')} |",
        f"| Complexes whose top-1 outcome changes with the seed | {unstable['vina']} | "
        f"{unstable['rustdock']} |",
        "",
        f"## Paired comparison ({int(common.sum())} complexes both docked with every seed)",
        "",
        f"- Top-1 success, rustdock minus Vina: {diff.mean() * 100:+.1f} percentage points "
        f"(95% bootstrap CI {lo:+.1f} to {hi:+.1f}; Wilcoxon signed-rank p = {wilcoxon:.2f} "
        "on each complex's success rate over the seeds).",
        f"- Top-1 affinity, rustdock minus Vina: median {np.nanmedian(affinity):+.3f} "
        "kcal/mol over all complexes and seeds; rustdock's is lower (better) in "
        f"{(affinity < -0.05).to_numpy().mean() * 100:.0f}% and higher in "
        f"{(affinity > 0.05).to_numpy().mean() * 100:.0f}% of docks (by more than "
        "0.05 kcal/mol).",
        "",
        "## Per seed",
        "",
        "Top-1 successes, and McNemar's exact test on the complexes only one tool "
        "solved with that seed.",
        "",
        "| Seed | Vina | rustdock | Only Vina | Only rustdock | McNemar p |",
        "|---|---|---|---|---|---|",
    ]
    for seed, f in frames.items():
        v, r = f["vina_rmsd_top1"] < SUCCESS_RMSD, f["rustdock_rmsd_top1"] < SUCCESS_RMSD
        only_v, only_r = int((v & ~r).sum()), int((r & ~v).sum())
        p = stats.binomtest(only_r, only_v + only_r).pvalue if only_v + only_r else 1.0
        lines.append(f"| {seed} | {int(v.sum())}/{n} | {int(r.sum())}/{n} | {only_v} | "
                     f"{only_r} | {p:.2f} |")
    suffix = "" if args.scoring == "vina" else f"_{args.scoring}"
    path = (args.report.with_name(f"{args.report.stem}_seeds.md") if args.report
            else HERE / f"PARITY_{args.subset}_seeds{suffix}.md")
    path.write_text("\n".join(lines) + "\n")
    print(f"wrote {path}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    for name, func in (("run", run), ("report", report), ("seeds", write_seed_report)):
        p = sub.add_parser(name)
        p.set_defaults(func=func)
        p.add_argument("--work", type=Path,
                       help="work directory (default: work, or work-<scoring>)")
        p.add_argument("--scoring", choices=["vina", "vinardo"], default="vina")
        p.add_argument("--subset", choices=["pilot", "targets", "full", "posebusters"],
                       default="pilot")
        p.add_argument("--cpu", type=int, default=16)
        p.add_argument("--report", type=Path)
        p.add_argument("--seeds", type=int, nargs="+", default=[SEED],
                       help="docking seeds; the main report uses seed 42")
        p.add_argument("--flex", action="store_true",
                       help="dock with flexible side chains next to the ligand")
    sub.choices["run"].add_argument("--pdbbind", "--data", type=Path, required=True,
                                    help="dataset root: PDBbind (<group>/<code>/) or "
                                         "the PoseBusters benchmark set (<code>/)")
    sub.choices["run"].add_argument("--codes", nargs="*", help="override the subset")
    sub.choices["run"].add_argument("--jobs", type=int, default=1,
                                    help="complexes docked at once, each on its own "
                                         "--cpu cores (pinned)")
    args = parser.parse_args()
    if args.work is None:
        name = "work" if args.subset != "posebusters" else "work-posebusters"
        if args.flex:
            name += "-flex"
        if args.scoring != "vina":
            name += f"-{args.scoring}"
        args.work = HERE / name
    args.work.mkdir(parents=True, exist_ok=True)
    args.func(args)


if __name__ == "__main__":
    main()
