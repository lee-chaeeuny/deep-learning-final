# -*- coding: utf-8 -*-
"""재도킹 검증 — 공결정 리간드를 다시 도킹해 원래 자세를 되찾는지 본다. (교안 17장)

왜 하는가
  수용체 준비·탐색 상자·도킹 설정이 틀렸어도 숫자는 나온다.
  이미 정답(결정 구조의 자세)을 아는 리간드로 먼저 시험해, 그 정답을 되찾지 못하면
  후보 도킹 결과도 믿을 수 없다. 통과 못 하면 후보 도킹을 하지 않는다.

판정
  RMSD <= 2.0 Å 이면 통과. 도킹 분야에서 널리 쓰는 기준이다.
  RMSD 는 대칭을 고려해 계산한다(벤젠 고리를 180도 돌려도 같은 분자다).
"""
import argparse, json, re, shutil, subprocess, sys, time
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolAlign

RDLogger.DisableLog("rdApp.*")
RMSD_CUT = 2.0


def run_gnina(gnina, rec, lig, box, out_sdf, exh, seed, cnn):
    cmd = [gnina, "-r", str(rec), "-l", str(lig),
           "--center_x", str(box["center_x"]), "--center_y", str(box["center_y"]),
           "--center_z", str(box["center_z"]),
           "--size_x", str(box["size_x"]), "--size_y", str(box["size_y"]),
           "--size_z", str(box["size_z"]),
           "--exhaustiveness", str(exh), "--num_modes", "9",
           "--cnn", cnn, "--seed", str(seed), "-o", str(out_sdf)]
    t0 = time.time()
    p = subprocess.run(cmd, capture_output=True, text=True)
    return p, time.time() - t0, cmd


def parse_table(stdout):
    """gnina 출력 표에서 mode 별 점수를 읽는다."""
    rows = []
    for line in stdout.splitlines():
        m = re.match(r"\s*(\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s*$", line)
        if m:
            rows.append({"mode": int(m.group(1)), "affinity": float(m.group(2)),
                         "intramol": float(m.group(3)), "cnn_pose_score": float(m.group(4)),
                         "cnn_affinity": float(m.group(5))})
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default="experiment/docking")
    ap.add_argument("--gnina", default="tools/gnina")
    ap.add_argument("--exhaustiveness", type=int, default=16)
    ap.add_argument("--seed", type=int, default=13)
    ap.add_argument("--cnn", default="fast")
    a = ap.parse_args()

    d = Path(a.dir)
    rec, ref = d / "receptor.pdb", d / "ref_ligand.sdf"
    boxp = d / "docking_box.json"
    for p in (rec, ref, boxp):
        if not p.exists():
            sys.exit(f"[중단] {p} 가 없다. 07_prep_receptor.py 를 먼저 돌린다.")
    gnina = shutil.which(a.gnina) or str(Path(a.gnina).resolve())
    box = json.loads(boxp.read_text(encoding="utf-8"))

    print(f"수용체 {rec} · 리간드 {ref}")
    print(f"상자 중심 ({box['center_x']}, {box['center_y']}, {box['center_z']}) "
          f"크기 ({box['size_x']}, {box['size_y']}, {box['size_z']})")
    print(f"설정 exhaustiveness={a.exhaustiveness} · cnn={a.cnn} · seed={a.seed}\n")

    out_sdf = d / "redocked.sdf"
    p, sec, cmd = run_gnina(gnina, rec, ref, box, out_sdf, a.exhaustiveness, a.seed, a.cnn)
    if p.returncode != 0 or not out_sdf.exists():
        print(p.stdout[-2000:]); print(p.stderr[-2000:])
        sys.exit(f"[중단] gnina 실패 (종료코드 {p.returncode})")

    modes = parse_table(p.stdout)
    print(f"도킹 완료 {sec:.1f}초 · 자세 {len(modes)}개")

    crystal = Chem.RemoveHs(Chem.SDMolSupplier(str(ref), removeHs=False)[0])
    poses = [m for m in Chem.SDMolSupplier(str(out_sdf), removeHs=False) if m is not None]
    if not poses:
        sys.exit("[중단] 도킹 자세를 읽지 못했다")

    def rmsd(pose):
        q = Chem.RemoveHs(pose)
        try:
            return float(rdMolAlign.CalcRMS(q, crystal))     # 겹쳐 놓지 않고 그대로 비교
        except Exception:
            return float(rdMolAlign.GetBestRMS(q, crystal))  # 없으면 정렬 후 비교

    rl = [rmsd(m) for m in poses]
    print(f"\n{'자세':>4} {'affinity':>10} {'CNN pose':>10} {'CNN affinity':>13} {'RMSD(Å)':>9}")
    for i, (m, r) in enumerate(zip(modes, rl), 1):
        mark = "  ← 결정 자세 재현" if r <= RMSD_CUT else ""
        print(f"{i:>4} {m['affinity']:>10.2f} {m['cnn_pose_score']:>10.4f} "
              f"{m['cnn_affinity']:>13.3f} {r:>9.2f}{mark}")

    top_rmsd = rl[0]
    best_rmsd = min(rl)
    best_i = rl.index(best_rmsd) + 1

    res = {"pdb_id": box.get("pdb_id"), "ligand": box.get("ligand"),
           "gnina_version": subprocess.run([gnina, "--version"], capture_output=True,
                                           text=True).stdout.strip(),
           "command": " ".join(cmd), "seconds": round(sec, 1),
           "exhaustiveness": a.exhaustiveness, "cnn": a.cnn, "seed": a.seed,
           "n_poses": len(poses), "rmsd_cutoff_A": RMSD_CUT,
           "top_pose_rmsd_A": round(top_rmsd, 3),
           "best_pose_rmsd_A": round(best_rmsd, 3), "best_pose_index": best_i,
           "top_pose_affinity": modes[0]["affinity"] if modes else None,
           "top_pose_cnn_pose_score": modes[0]["cnn_pose_score"] if modes else None,
           "modes": modes, "rmsd_list": [round(x, 3) for x in rl],
           "passed": bool(top_rmsd <= RMSD_CUT),
           "note": ("affinity 는 낮을수록, CNN pose score 는 높을수록 선호한다. "
                    "두 지표는 의미가 다르므로 더하거나 같은 축에서 비교하지 않는다.")}
    (d / "redock_validation.json").write_text(
        json.dumps(res, ensure_ascii=False, indent=2), encoding="utf-8")

    print(f"\n1순위 자세 RMSD {top_rmsd:.2f} Å · 가장 가까운 자세 {best_rmsd:.2f} Å ({best_i}순위)")
    chk = [(f"1순위 자세가 결정 구조와 {RMSD_CUT} Å 이내", top_rmsd <= RMSD_CUT),
           ("자세를 하나 이상 냈다", len(poses) >= 1),
           ("점수 표를 읽었다", len(modes) == len(poses))]
    print("\n검산")
    bad = 0
    for n, ok in chk:
        print(f"  {'통과' if ok else '실패'}  {n}")
        bad += not ok
    print(f"\n저장 : {d}/redocked.sdf · {d}/redock_validation.json")
    if bad:
        print("\n[경고] 재도킹이 결정 자세를 되찾지 못했다.")
        print("       exhaustiveness 를 올리거나 상자·수용체 준비를 다시 본다.")
        print("       통과하기 전에는 후보 도킹 결과를 믿을 수 없다.")
    print(f"검산 실패 {bad}개")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
