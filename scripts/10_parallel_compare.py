# -*- coding: utf-8 -*-
"""직렬 처리와 병렬 처리 비교 (교안 19~20장)

같은 후보 12개를 작업자 1명과 2명으로 각각 도킹하고 아래를 비교한다.
  전체 경과 시간 · 최대 메모리 · 실패 수 · 예측값 일치 여부

교안 20장의 통과 조건
  1) 12개 입력 = 성공 ID + 실패 ID, 중복 0
  2) 같은 환경의 예측값이 허용 오차 안에서 일치
  "속도만 빨라진 것은 성공이 아니다."
"""
import argparse, csv, json, resource, subprocess, sys, time
from pathlib import Path

TOL = 0.01      # affinity 허용 오차 (kcal/mol)


def peak_mb():
    return resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1024


def run(workers, n, tag, exh, seed):
    before = peak_mb()
    t0 = time.time()
    p = subprocess.run([sys.executable, "scripts/09_dock.py", "--n", str(n),
                        "--workers", str(workers), "--tag", tag,
                        "--exhaustiveness", str(exh), "--seed", str(seed)],
                       capture_output=True, text=True)
    wall = time.time() - t0
    after = peak_mb()
    if p.returncode != 0:
        print(p.stdout[-1500:]); print(p.stderr[-1500:])
        sys.exit(f"[중단] 작업자 {workers}명 실행 실패")
    return {"workers": workers, "wall_seconds": round(wall, 1),
            "peak_child_rss_mb": round(max(after, before), 1)}


def read(tag, d):
    s = json.loads((d / f"docking_summary_{tag}.json").read_text(encoding="utf-8"))
    rows = list((d / f"docking_results_{tag}.csv").open(encoding="utf-8-sig"))
    recs = list(csv.DictReader((d / f"docking_results_{tag}.csv").open(encoding="utf-8-sig")))
    return s, {r["id"]: r for r in recs}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default="experiment/docking")
    ap.add_argument("--n", type=int, default=12)
    ap.add_argument("--exhaustiveness", type=int, default=8)
    ap.add_argument("--seed", type=int, default=13)
    a = ap.parse_args()
    d = Path(a.dir)

    print(f"후보 {a.n}개를 작업자 1명과 2명으로 각각 도킹한다 "
          f"(exhaustiveness {a.exhaustiveness}, seed {a.seed})\n")

    print("── 직렬 (작업자 1명) ──")
    r1 = run(1, a.n, "serial", a.exhaustiveness, a.seed)
    print(f"   {r1['wall_seconds']}초 · 최대 메모리 {r1['peak_child_rss_mb']} MB\n")

    print("── 병렬 (작업자 2명) ──")
    r2 = run(2, a.n, "w2", a.exhaustiveness, a.seed)
    print(f"   {r2['wall_seconds']}초 · 최대 메모리 {r2['peak_child_rss_mb']} MB\n")

    s1, m1 = read("serial", d)
    s2, m2 = read("w2", d)

    ids1, ids2 = set(m1), set(m2)
    speedup = r1["wall_seconds"] / r2["wall_seconds"] if r2["wall_seconds"] else 0
    eff = speedup / 2 * 100

    # 예측값 일치
    diffs = []
    for i in sorted(ids1 & ids2):
        da = abs(float(m1[i]["best_affinity"]) - float(m2[i]["best_affinity"]))
        dc = abs(float(m1[i]["best_cnn_pose_score"]) - float(m2[i]["best_cnn_pose_score"]))
        if da > TOL or dc > TOL:
            diffs.append({"id": i, "d_affinity": round(da, 4), "d_cnn": round(dc, 4)})

    print(f"{'':12}{'직렬':>10}{'병렬(2명)':>12}")
    print(f"{'경과 시간':12}{r1['wall_seconds']:>9.1f}초{r2['wall_seconds']:>11.1f}초")
    print(f"{'최대 메모리':12}{r1['peak_child_rss_mb']:>9.1f}MB{r2['peak_child_rss_mb']:>11.1f}MB")
    print(f"{'성공':12}{s1['n_success']:>10}{s2['n_success']:>12}")
    print(f"{'실패':12}{s1['n_failed']:>10}{s2['n_failed']:>12}")
    print(f"\n속도 향상 {speedup:.2f}배 · 병렬 효율 {eff:.0f}% (이상적 2배 = 100%)")
    print(f"예측값이 다른 후보 {len(diffs)}개 (허용 오차 {TOL})")

    res = {"n_candidates": a.n, "exhaustiveness": a.exhaustiveness, "seed": a.seed,
           "cpu_per_worker": 1,
           "serial": {**r1, "n_success": s1["n_success"], "n_failed": s1["n_failed"]},
           "parallel": {**r2, "n_success": s2["n_success"], "n_failed": s2["n_failed"]},
           "speedup": round(speedup, 3), "parallel_efficiency_pct": round(eff, 1),
           "tolerance": TOL, "n_mismatched": len(diffs), "mismatches": diffs,
           "same_id_set": sorted(ids1) == sorted(ids2),
           "note": ("이상적인 2배가 나오지 않는 이유는 3D 좌표 생성·파일 입출력·프로세스 시작처럼 "
                    "병렬로 나눌 수 없는 부분이 있고, 두 작업자가 같은 디스크와 메모리를 함께 쓰기 때문이다. "
                    "속도만 빨라진 것은 성공이 아니며, 예측값이 같아야 한다.")}
    (d / "parallel_comparison.json").write_text(
        json.dumps(res, ensure_ascii=False, indent=2), encoding="utf-8")

    chk = [(f"입력 {a.n}개 = 성공 + 실패 (직렬)", s1["n_success"] + s1["n_failed"] == a.n),
           (f"입력 {a.n}개 = 성공 + 실패 (병렬)", s2["n_success"] + s2["n_failed"] == a.n),
           ("두 실행의 ID 집합이 같다", ids1 == ids2),
           ("중복 0개", len(ids1) == s1["n_success"] and len(ids2) == s2["n_success"]),
           (f"예측값이 허용 오차 {TOL} 안에서 일치", len(diffs) == 0),
           ("병렬이 직렬보다 빠르다", r2["wall_seconds"] < r1["wall_seconds"])]
    print("\n검산 (교안 20장 통과 조건)")
    bad = 0
    for n, ok in chk:
        print(f"  {'통과' if ok else '실패'}  {n}")
        bad += not ok
    print(f"\n저장 : {d}/parallel_comparison.json")
    print(f"검산 실패 {bad}개")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
