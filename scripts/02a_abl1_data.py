#!/usr/bin/env python
"""
ABL1(CHEMBL1862) 활성 데이터를 ChEMBL 웹 API에서 내려받는다.

두 군데 쓰인다.
  ① 02_screen.py 의 유사도 기준 화합물
  ② 04_activity.py 의 활성 예측 모델 학습 데이터

실행:
    conda activate rxn-env
    cd ~/dl_project/scripts
    python 02a_abl1_data.py

출력:
    ../data/raw/abl1_bioactivity.csv   전체 활성 기록
    ../data/raw/abl1_actives.smi       유사도 기준 화합물 (강한 순)
    ../experiment/abl1_data_metadata.json
"""
import os
import csv
import json
import math
import time
import argparse
import platform
import urllib.request
import urllib.error

BASE = "https://www.ebi.ac.uk/chembl/api/data"
TARGET = "CHEMBL1862"          # Tyrosine-protein kinase ABL1 (human, P00519)

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))
RAW = os.path.join(ROOT, "data", "raw")
EXP = os.path.join(ROOT, "experiment")
os.makedirs(RAW, exist_ok=True)
os.makedirs(EXP, exist_ok=True)


def get(url, tries=4):
    for i in range(tries):
        try:
            req = urllib.request.Request(
                url, headers={"User-Agent": "dl-project/1.0", "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=120) as r:
                return json.loads(r.read().decode())
        except Exception as e:
            if i == tries - 1:
                raise
            wait = 3 * (i + 1)
            print(f"    재시도 {i+1}/{tries-1} ({type(e).__name__}) {wait}초 대기")
            time.sleep(wait)


def check_target():
    d = get(f"{BASE}/target/{TARGET}.json")
    name = d.get("pref_name", "")
    org = d.get("organism", "")
    ttype = d.get("target_type", "")
    print(f"타겟 확인 : {TARGET}  {name}  ({org}, {ttype})")
    if "ABL" not in name.upper():
        raise SystemExit(f"타겟 이름이 예상과 다름: {name}. 스크립트를 멈춘다.")
    return {"chembl_id": TARGET, "pref_name": name,
            "organism": org, "target_type": ttype}


def fetch_activities():
    rows = []
    for stype in ("IC50", "Ki"):
        offset, limit = 0, 1000
        print(f"\n  {stype} 내려받는 중")
        while True:
            url = (f"{BASE}/activity.json?target_chembl_id={TARGET}"
                   f"&standard_type={stype}&limit={limit}&offset={offset}")
            d = get(url)
            batch = d.get("activities", [])
            rows.extend(batch)
            total = d.get("page_meta", {}).get("total_count", 0)
            offset += limit
            print(f"    {min(offset, total):>6,} / {total:,}")
            if offset >= total or not batch:
                break
            time.sleep(0.2)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-reference", type=int, default=200,
                    help="유사도 기준으로 쓸 강한 활성 화합물 수")
    ap.add_argument("--active-pchembl", type=float, default=6.0,
                    help="활성 판정 기준 pChEMBL (6.0 = IC50 1uM)")
    args = ap.parse_args()

    t0 = time.time()
    print("=" * 72)
    tgt = check_target()
    print("=" * 72)

    raw = fetch_activities()
    print(f"\n내려받은 기록 : {len(raw):,}")

    # 정제: nM 단위, 등호 관계, 양수, 구조 있는 것만
    clean, dropped = {}, 0
    for a in raw:
        smi = a.get("canonical_smiles")
        cid = a.get("molecule_chembl_id")
        val = a.get("standard_value")
        unit = a.get("standard_units")
        rel = a.get("standard_relation")
        if not (smi and cid and val and unit == "nM" and rel == "="):
            dropped += 1
            continue
        try:
            v = float(val)
        except (TypeError, ValueError):
            dropped += 1
            continue
        if v <= 0:
            dropped += 1
            continue
        p = 9.0 - math.log10(v)
        # 같은 화합물이 여러 번 나오면 기하평균 대신 중앙값용으로 모아둔다
        clean.setdefault(cid, {"smiles": smi, "p": []})["p"].append(p)

    merged = []
    for cid, d in clean.items():
        ps = sorted(d["p"])
        n = len(ps)
        med = ps[n // 2] if n % 2 else (ps[n // 2 - 1] + ps[n // 2]) / 2
        merged.append((cid, d["smiles"], round(med, 3), n))
    merged.sort(key=lambda r: -r[2])

    n_active = sum(1 for r in merged if r[2] >= args.active_pchembl)

    out_csv = os.path.join(RAW, "abl1_bioactivity.csv")
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["chembl_id", "smiles", "pchembl_median",
                    "n_measurements", "label"])
        for cid, smi, p, n in merged:
            w.writerow([cid, smi, p, n,
                        "active" if p >= args.active_pchembl else "inactive"])

    ref = merged[:args.n_reference]
    out_smi = os.path.join(RAW, "abl1_actives.smi")
    with open(out_smi, "w", encoding="utf-8") as f:
        for cid, smi, p, n in ref:
            f.write(f"{smi}\t{cid}\t{p}\n")

    meta = {
        "target": tgt,
        "source": "ChEMBL REST API",
        "standard_types": ["IC50", "Ki"],
        "filters": "standard_units=nM, standard_relation='=', value>0",
        "aggregation": "화합물별 pChEMBL 중앙값",
        "active_threshold_pchembl": args.active_pchembl,
        "n_raw_records": len(raw),
        "n_dropped": dropped,
        "n_unique_compounds": len(merged),
        "n_active": n_active,
        "n_inactive": len(merged) - n_active,
        "n_reference_for_similarity": len(ref),
        "python": platform.python_version(),
        "fetched_at": time.strftime("%Y-%m-%d %H:%M:%S"),
        "elapsed_sec": round(time.time() - t0, 1),
    }
    json.dump(meta, open(os.path.join(EXP, "abl1_data_metadata.json"), "w"),
              ensure_ascii=False, indent=2)

    print("=" * 72)
    print(f"원본 기록          : {len(raw):>8,}")
    print(f"조건 미달로 버림   : {dropped:>8,}")
    print(f"고유 화합물        : {len(merged):>8,}")
    print(f"  활성 (pChEMBL≥{args.active_pchembl}) : {n_active:>8,}")
    print(f"  비활성           : {len(merged)-n_active:>8,}")
    print(f"유사도 기준 화합물 : {len(ref):>8,}")
    if merged:
        print(f"가장 강한 활성     : {merged[0][0]}  pChEMBL {merged[0][2]}")
    print(f"소요 시간          : {time.time()-t0:.0f}초")
    print("=" * 72)
    print(f"저장: {out_csv}")
    print(f"      {out_smi}")
    print(f"      {EXP}/abl1_data_metadata.json")


if __name__ == "__main__":
    main()
