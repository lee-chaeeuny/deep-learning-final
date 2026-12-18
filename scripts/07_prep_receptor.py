# -*- coding: utf-8 -*-
"""도킹 준비 — PDB 2HYY 에서 수용체와 공결정 리간드를 분리하고 탐색 상자를 정한다.

교안 17장 "수용체와 리간드 준비" 에 해당한다.
  수용체 : 사슬 하나의 단백질 원자만. 물과 그 밖의 HETATM 은 뺀다.
  리간드 : 공결정 리간드 STI(이매티닙). 결정 좌표를 그대로 보존한다.
  상자   : 공결정 리간드의 실제 결합 좌표를 기준으로 잡는다. 임의 좌표를 찍지 않는다.

결정 구조의 리간드는 PDB 에 결합 차수가 없으므로, 확인된 이매티닙 SMILES 를 틀로 써서
결합 차수를 입힌다. 원자 수가 맞지 않으면 중단한다.
"""
import argparse, json, sys, urllib.request
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")
IMATINIB = "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1"
PDB_ID = "2HYY"
LIG = "STI"
PAD = 8.0          # 상자 여유 (Å)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pdb", default=PDB_ID)
    ap.add_argument("--lig", default=LIG)
    ap.add_argument("--chain", default=None, help="비우면 리간드가 있는 첫 사슬을 쓴다")
    ap.add_argument("--out", default="experiment/docking")
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)

    # ---------- 내려받기 ----------
    raw = out / f"{a.pdb}.pdb"
    if not raw.exists():
        url = f"https://files.rcsb.org/download/{a.pdb}.pdb"
        print(f"내려받기 {url}")
        urllib.request.urlretrieve(url, raw)
    lines = raw.read_text(errors="ignore").splitlines()
    print(f"{raw} · {len(lines)}줄")

    # ---------- 사슬 정하기 ----------
    lig_chains = sorted({l[21] for l in lines
                         if l.startswith("HETATM") and l[17:20].strip() == a.lig})
    if not lig_chains:
        het = sorted({l[17:20].strip() for l in lines if l.startswith("HETATM")})
        sys.exit(f"[중단] 리간드 {a.lig} 가 없다. 이 구조의 HETATM 종류: {het}")
    chain = a.chain or lig_chains[0]
    if chain not in lig_chains:
        sys.exit(f"[중단] 사슬 {chain} 에 {a.lig} 가 없다. 있는 사슬: {lig_chains}")
    print(f"리간드 {a.lig} 가 있는 사슬: {lig_chains} → 사슬 {chain} 사용")

    # ---------- 수용체 ----------
    rec = [l for l in lines if l.startswith("ATOM") and l[21] == chain]
    if not rec:
        sys.exit(f"[중단] 사슬 {chain} 에 단백질 원자가 없다")
    resn = sorted({int(l[22:26]) for l in rec})
    rec_p = out / "receptor.pdb"
    rec_p.write_text("\n".join(rec) + "\nEND\n")
    print(f"수용체 : 원자 {len(rec)} · 잔기 {len(resn)} ({resn[0]}~{resn[-1]}) → {rec_p}")

    # 뺀 것 기록
    waters = sum(1 for l in lines if l.startswith("HETATM") and l[17:20].strip() == "HOH")
    other = sorted({l[17:20].strip() for l in lines
                    if l.startswith("HETATM") and l[17:20].strip() not in ("HOH", a.lig)})
    print(f"  제외: 물 {waters}개 · 다른 사슬 · 그 밖의 HETATM {other}")

    # ---------- 공결정 리간드 ----------
    lig_lines = [l for l in lines if l.startswith("HETATM")
                 and l[17:20].strip() == a.lig and l[21] == chain]
    lig_p = out / "ref_ligand.pdb"
    lig_p.write_text("\n".join(lig_lines) + "\nEND\n")

    mol = Chem.MolFromPDBBlock("\n".join(lig_lines) + "\nEND\n", removeHs=True, sanitize=False)
    if mol is None:
        sys.exit("[중단] 리간드를 읽지 못했다")
    tmpl = Chem.MolFromSmiles(IMATINIB)
    print(f"리간드 : 결정 원자 {mol.GetNumAtoms()} · 이매티닙 틀 {tmpl.GetNumAtoms()}")
    if mol.GetNumAtoms() != tmpl.GetNumAtoms():
        sys.exit(f"[중단] 원자 수가 다르다. 리간드가 이매티닙이 아니거나 일부가 빠졌다")

    try:
        mol = AllChem.AssignBondOrdersFromTemplate(tmpl, mol)
    except Exception as e:
        sys.exit(f"[중단] 결합 차수를 입히지 못했다: {e}")
    mol.SetProp("_Name", f"{a.pdb}_{a.lig}_crystal")
    sdf = out / "ref_ligand.sdf"
    w = Chem.SDWriter(str(sdf)); w.write(mol); w.close()
    print(f"  결합 차수 입힘 → {sdf}")

    # ---------- 탐색 상자 ----------
    pos = mol.GetConformer().GetPositions()
    lo, hi = pos.min(axis=0), pos.max(axis=0)
    center = (lo + hi) / 2
    size = (hi - lo) + 2 * PAD
    box = {"pdb_id": a.pdb, "chain": chain, "ligand": a.lig,
           "center_x": round(float(center[0]), 3), "center_y": round(float(center[1]), 3),
           "center_z": round(float(center[2]), 3),
           "size_x": round(float(size[0]), 3), "size_y": round(float(size[1]), 3),
           "size_z": round(float(size[2]), 3), "padding_A": PAD,
           "rule": "공결정 리간드의 실제 좌표 범위에 각 변 8 Å 여유",
           "receptor_atoms": len(rec), "receptor_residues": len(resn),
           "residue_range": [resn[0], resn[-1]],
           "ligand_heavy_atoms": mol.GetNumAtoms(),
           "excluded_waters": waters, "excluded_hetatm": other}
    (out / "docking_box.json").write_text(
        json.dumps(box, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"\n탐색 상자 중심 ({box['center_x']}, {box['center_y']}, {box['center_z']})")
    print(f"         크기 ({box['size_x']}, {box['size_y']}, {box['size_z']}) Å")

    # ---------- 검산 ----------
    chk = [("수용체 원자 1000개 이상", len(rec) >= 1000),
           ("리간드 무거운 원자 = 이매티닙 37개", mol.GetNumAtoms() == 37),
           ("수용체에 리간드 원자가 섞이지 않음",
            all(not l.startswith("HETATM") for l in rec)),
           ("상자 한 변이 모두 20~40 Å", all(20 <= box[f"size_{x}"] <= 40 for x in "xyz")),
           ("상자가 리간드를 전부 포함",
            bool((pos >= lo - 0.01).all() and (pos <= hi + 0.01).all()))]
    print("\n검산")
    bad = 0
    for n, ok in chk:
        print(f"  {'통과' if ok else '실패'}  {n}")
        bad += not ok
    print(f"\n저장 : {out}/  receptor.pdb · ref_ligand.sdf · docking_box.json")
    print(f"검산 실패 {bad}개")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
