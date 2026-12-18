# -*- coding: utf-8 -*-
"""후보 도킹 — ADMET 까지 통과한 후보를 2HYY 에 도킹한다.

교안 19~20장의 병렬 처리를 위해 --workers 로 작업자 수를 바꿀 수 있다.
작업자마다 gnina 에 --cpu 1 을 주어, 작업자 수와 쓰는 코어 수가 같아지게 한다.
같은 입력·같은 seed 면 작업자 수와 상관없이 같은 점수가 나와야 한다.

통과 조건 (교안 19장)
  입력 ID 집합 = 성공 ID + 실패 ID, 중복 0
"""
import argparse, csv, json, re, shutil, subprocess, sys, time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")


def make_3d(smi, seed):
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return None
    m = Chem.AddHs(m)
    p = AllChem.ETKDGv3(); p.randomSeed = seed
    if AllChem.EmbedMolecule(m, p) != 0:
        p.useRandomCoords = True
        if AllChem.EmbedMolecule(m, p) != 0:
            return None
    try:
        AllChem.MMFFOptimizeMolecule(m, maxIters=2000)
    except Exception:
        pass
    return m


def parse_table(stdout):
    rows = []
    for line in stdout.splitlines():
        m = re.match(r"\s*(\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s*$", line)
        if m:
            rows.append({"mode": int(m.group(1)), "affinity": float(m.group(2)),
                         "cnn_pose_score": float(m.group(4)),
                         "cnn_affinity": float(m.group(5))})
    return rows


def dock_one(job):
    cid, smi, gnina, rec, box, outdir, exh, seed, cnn = job
    t0 = time.time()
    lig = Path(outdir) / "ligands" / f"{cid}.sdf"
    pose = Path(outdir) / "poses" / f"{cid}_docked.sdf"
    lig.parent.mkdir(parents=True, exist_ok=True)
    pose.parent.mkdir(parents=True, exist_ok=True)

    m = make_3d(smi, seed)
    if m is None:
        return {"id": cid, "ok": False, "reason": "3D 좌표 생성 실패",
                "seconds": round(time.time() - t0, 1)}
    w = Chem.SDWriter(str(lig)); w.write(m); w.close()

    cmd = [gnina, "-r", rec, "-l", str(lig),
           "--center_x", str(box["center_x"]), "--center_y", str(box["center_y"]),
           "--center_z", str(box["center_z"]),
           "--size_x", str(box["size_x"]), "--size_y", str(box["size_y"]),
           "--size_z", str(box["size_z"]),
           "--exhaustiveness", str(exh), "--num_modes", "5",
           "--cnn", cnn, "--seed", str(seed), "--cpu", "1", "-o", str(pose)]
    p = subprocess.run(cmd, capture_output=True, text=True)
    sec = round(time.time() - t0, 1)
    if p.returncode != 0:
        return {"id": cid, "ok": False, "reason": f"gnina 종료코드 {p.returncode}", "seconds": sec}
    modes = parse_table(p.stdout)
    if not modes:
        return {"id": cid, "ok": False, "reason": "점수를 읽지 못함", "seconds": sec}
    best_aff = min(modes, key=lambda r: r["affinity"])
    best_cnn = max(modes, key=lambda r: r["cnn_pose_score"])
    return {"id": cid, "ok": True, "smiles": smi, "n_modes": len(modes),
            "best_affinity": best_aff["affinity"],
            "affinity_top_pose": modes[0]["affinity"],
            "best_cnn_pose_score": best_cnn["cnn_pose_score"],
            "cnn_pose_score_top_pose": modes[0]["cnn_pose_score"],
            "cnn_affinity_top_pose": modes[0]["cnn_affinity"],
            "seconds": sec}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cand", default="experiment/admet.csv")
    ap.add_argument("--dir", default="experiment/docking")
    ap.add_argument("--gnina", default="tools/gnina")
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--exhaustiveness", type=int, default=8)
    ap.add_argument("--seed", type=int, default=13)
    ap.add_argument("--cnn", default="fast")
    ap.add_argument("--n", type=int, default=0, help="앞에서 N 개만 (시험용)")
    ap.add_argument("--tag", default="", help="결과 파일 이름 꼬리표")
    a = ap.parse_args()

    d = Path(a.dir)
    rec = str((d / "receptor.pdb").resolve())
    box = json.loads((d / "docking_box.json").read_text(encoding="utf-8"))
    gnina = shutil.which(a.gnina) or str(Path(a.gnina).resolve())

    rows = list(csv.DictReader(Path(a.cand).open(encoding="utf-8-sig")))
    if "keep_admet" in (rows[0] if rows else {}):
        rows = [r for r in rows if r["keep_admet"] == "1"]
    if a.n:
        rows = rows[:a.n]
    ids = [r["id"] for r in rows]
    if len(set(ids)) != len(ids):
        sys.exit("[중단] 입력에 중복 ID 가 있다")

    print(f"후보 {len(rows)}개 · 작업자 {a.workers}명 · exhaustiveness {a.exhaustiveness} "
          f"· cnn {a.cnn} · seed {a.seed}")
    print(f"gnina {gnina}\n")

    jobs = [(r["id"], r["smiles"], gnina, rec, box, str(d),
             a.exhaustiveness, a.seed, a.cnn) for r in rows]

    t0 = time.time()
    out = []
    if a.workers <= 1:
        for i, j in enumerate(jobs, 1):
            r = dock_one(j); out.append(r)
            print(f"  [{i}/{len(jobs)}] {r['id']:16} {r['seconds']:>6.1f}초  "
                  f"{'affinity ' + format(r['best_affinity'], '.2f') if r['ok'] else r['reason']}")
    else:
        with ProcessPoolExecutor(max_workers=a.workers) as ex:
            for i, r in enumerate(ex.map(dock_one, jobs), 1):
                out.append(r)
                print(f"  [{i}/{len(jobs)}] {r['id']:16} {r['seconds']:>6.1f}초  "
                      f"{'affinity ' + format(r['best_affinity'], '.2f') if r['ok'] else r['reason']}")
    wall = time.time() - t0

    ok = [r for r in out if r["ok"]]
    bad = [r for r in out if not r["ok"]]
    tag = f"_{a.tag}" if a.tag else ""
    csv_p = d / f"docking_results{tag}.csv"
    if ok:
        cols = ["id", "smiles", "best_affinity", "affinity_top_pose",
                "best_cnn_pose_score", "cnn_pose_score_top_pose",
                "cnn_affinity_top_pose", "n_modes", "seconds"]
        with csv_p.open("w", newline="", encoding="utf-8-sig") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
            w.writeheader()
            w.writerows(sorted(ok, key=lambda r: r["best_affinity"]))

    summ = {"n_input": len(rows), "n_success": len(ok), "n_failed": len(bad),
            "failed": [{"id": r["id"], "reason": r["reason"]} for r in bad],
            "workers": a.workers, "exhaustiveness": a.exhaustiveness,
            "cnn": a.cnn, "seed": a.seed, "cpu_per_worker": 1,
            "wall_seconds": round(wall, 1),
            "sum_worker_seconds": round(sum(r["seconds"] for r in out), 1),
            "receptor": "2HYY chain " + str(box.get("chain")),
            "note": ("affinity(kcal/mol) 는 낮을수록, CNN pose score 는 높을수록 선호한다. "
                     "두 지표는 정의가 달라 더하지 않는다. 도킹 점수는 실험 결합력이 아니다.")}
    (d / f"docking_summary{tag}.json").write_text(
        json.dumps(summ, ensure_ascii=False, indent=2), encoding="utf-8")

    print(f"\n전체 경과 {wall:.1f}초 · 작업자 시간 합 {summ['sum_worker_seconds']}초")
    print(f"성공 {len(ok)} · 실패 {len(bad)}")
    if ok:
        best = sorted(ok, key=lambda r: r["best_affinity"])[:5]
        print(f"\n상위 5개 (affinity 낮은 순)")
        print(f"  {'ID':16} {'affinity':>9} {'CNN pose':>10}")
        for r in best:
            print(f"  {r['id']:16} {r['best_affinity']:>9.2f} {r['best_cnn_pose_score']:>10.4f}")

    got = [r["id"] for r in out]
    chk = [("입력 ID = 성공 + 실패", set(ids) == set(got) and len(got) == len(ids)),
           ("중복 0개", len(set(got)) == len(got)),
           ("성공이 하나 이상", len(ok) >= 1)]
    print("\n검산")
    nbad = 0
    for n, okk in chk:
        print(f"  {'통과' if okk else '실패'}  {n}")
        nbad += not okk
    print(f"\n저장 : {csv_p} · {d}/docking_summary{tag}.json · {d}/poses/")
    print(f"검산 실패 {nbad}개")
    return 1 if nbad else 0


if __name__ == "__main__":
    sys.exit(main())
