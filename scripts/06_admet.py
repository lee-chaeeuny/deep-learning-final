# -*- coding: utf-8 -*-
"""ADMET-AI 로 후보의 흡수·대사·독성을 예측하고, 승인 약과 비교해 거른다.

판정 방식
  임의의 확률 0.5 를 쓰지 않는다. ADMET-AI 가 함께 주는 "DrugBank 승인 약 대비 백분위"를 쓴다.
  위험 지표에서 승인 약 상위 10% 안에 드는 항목을 위반 1개로 세고, 위반 1개 이하만 남긴다.
  (교안 9장의 Ro5 위반 세기와 같은 방식)
  이매티닙도 같은 방식으로 평가해 기준자로 둔다.

사용법
  python 06_admet.py                 # keep_chemotype=1 인 후보
  python 06_admet.py --all           # 후보 100개 전부
  python 06_admet.py --nref 300      # 기지 활성 참조 표본 수
"""
import argparse, csv, json, random, sys
from pathlib import Path

IMATINIB = "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1"

# 열 이름은 ADMET-AI 출력의 TDC 데이터셋 코드명이다 (표시용 이름과 다르다)
# 위험 지표 : 값이 클수록 나쁘다
RISK = ["hERG", "DILI", "AMES", "ClinTox", "Carcinogens_Lagunin"]
# 이로운 지표 : 값이 클수록 좋다 (참고로만 기록)
GOOD = ["HIA_Hou", "Bioavailability_Ma"]
KO = {"hERG": "hERG 차단 (심장)", "DILI": "약물유발 간손상", "AMES": "변이원성",
      "ClinTox": "임상 독성", "Carcinogens_Lagunin": "발암성",
      "HIA_Hou": "장 흡수", "Bioavailability_Ma": "경구 생체이용률"}
WORST_PCT = 90.0      # 승인 약 대비 상위 10% 안이면 위반
MAX_VIOL = 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cand", default="experiment/solubility.csv")
    ap.add_argument("--actives", default="data/raw/abl1_bioactivity.csv")
    ap.add_argument("--out", default="experiment")
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--nref", type=int, default=300)
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)

    try:
        from admet_ai import ADMETModel
    except ImportError:
        sys.exit("[중단] admet-ai 가 없다. conda create -n admet-env python=3.11 -y && "
                 "conda run -n admet-env pip install admet-ai")

    # ---------------- 입력 ----------------
    cp = Path(a.cand)
    if not cp.exists():
        sys.exit(f"[중단] {cp} 가 없다. 05_solubility.py 를 먼저 돌린다.")
    rows = list(csv.DictReader(cp.open(encoding="utf-8-sig")))
    if not a.all and "keep_chemotype" in rows[0]:
        rows = [r for r in rows if r["keep_chemotype"] == "1"]
    cand = [(r["id"], r["smiles"]) for r in rows]
    print(f"후보 {len(cand)}개 ({'전체' if a.all else '계열 기준 통과분'})")

    # 참조 : 기지 활성 표본
    ref = []
    apath = Path(a.actives)
    if apath.exists():
        seen = set()
        for r in csv.DictReader(apath.open(encoding="utf-8-sig")):
            s = next((r[c] for c in r if "smiles" in c.lower() and r[c]), None)
            if s and s not in seen:
                seen.add(s); ref.append(s.strip())
        random.Random(13).shuffle(ref)
        ref = ref[:a.nref]
    print(f"참조 기지 활성 {len(ref)}개 · 이매티닙 1개")

    smis = [s for _, s in cand] + ref + [IMATINIB]
    print(f"\n총 {len(smis)}개 예측 시작 (CPU 에서 몇 분 걸린다)")

    model = ADMETModel()
    df = model.predict(smiles=smis)
    print(f"예측 완료 · 열 {len(df.columns)}개")

    cols = list(df.columns)
    miss_cols = [p for p in RISK + GOOD if p not in cols]
    if miss_cols:
        print(f"\n[중단] 출력에 없는 열 {miss_cols}")
        print(f"       있는 열 일부 : {cols[:25]}")
        sys.exit(1)
    import math
    nan_cols = [p for p in RISK if df[p].isna().any()]
    if nan_cols:
        sys.exit(f"[중단] 예측값에 NaN 이 있는 지표 {nan_cols}. 조용히 통과시키지 않는다.")
    pct = {p: f"{p}_drugbank_approved_percentile" for p in RISK + GOOD}
    missing = [p for p, c in pct.items() if c not in cols]
    use_pct = not missing
    if missing:
        print(f"[주의] 백분위 열이 없는 지표 {missing} → 확률 0.5 기준으로 대체")

    def viol(smi):
        """위반 수와 항목별 값"""
        if smi not in df.index:
            return None, {}
        row = df.loc[smi]
        if hasattr(row, "iloc") and getattr(row, "ndim", 1) > 1:
            row = row.iloc[0]
        n, det = 0, {}
        for p in RISK:
            raw = float(row[p]) if p in cols else float("nan")
            if use_pct:
                v = float(row[pct[p]]); bad = v > WORST_PCT
                det[p] = {"prob": round(raw, 4), "drugbank_pct": round(v, 1), "violation": int(bad)}
            else:
                bad = raw > 0.5
                det[p] = {"prob": round(raw, 4), "violation": int(bad)}
            n += bad
        for p in GOOD:
            if p in cols:
                det[p] = {"prob": round(float(row[p]), 4)}
        return n, det

    iv, idet = viol(IMATINIB)
    print(f"\n기준자 이매티닙 : 위반 {iv}개")
    for p, d in idet.items():
        if p in RISK:
            print(f"    {KO.get(p,p):18} 확률 {d['prob']:.3f}" +
                  (f" · 승인약 대비 {d['drugbank_pct']:>5.1f}%" if use_pct else "") +
                  ("  ← 위반" if d["violation"] else ""))

    ref_v = [viol(s)[0] for s in ref]
    ref_v = [v for v in ref_v if v is not None]
    if ref_v:
        ok_ref = sum(v <= MAX_VIOL for v in ref_v) / len(ref_v) * 100
        print(f"\n기지 활성 {len(ref_v)}개 : 위반 {MAX_VIOL}개 이하 비율 {ok_ref:.1f}%")
    else:
        ok_ref = None

    # ---------------- 후보 판정 ----------------
    recs, npass = [], 0
    for cid, smi in cand:
        n, det = viol(smi)
        if n is None:
            continue
        keep = int(n <= MAX_VIOL)
        npass += keep
        rec = {"id": cid, "smiles": smi, "admet_violations": n, "keep_admet": keep}
        for p in RISK:
            rec[p] = det[p]["prob"]
            if use_pct:
                rec[p + "_pct"] = det[p]["drugbank_pct"]
        for p in GOOD:
            if p in det:
                rec[p] = det[p]["prob"]
        recs.append(rec)

    with (out / "admet.csv").open("w", newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=list(recs[0].keys()))
        w.writeheader(); w.writerows(recs)

    dist = {}
    for r in recs:
        dist[r["admet_violations"]] = dist.get(r["admet_violations"], 0) + 1

    summ = {"model": "ADMET-AI (Chemprop multitask, DrugBank 승인 약 참조 포함)",
            "rule": f"위험 지표 5종에서 승인 약 대비 상위 {100-WORST_PCT:.0f}% 안이면 위반 1개, "
                    f"위반 {MAX_VIOL}개 이하만 남긴다",
            "risk_endpoints": RISK, "reference_endpoints": GOOD,
            "used_drugbank_percentile": use_pct,
            "n_candidates": len(recs), "n_pass": npass, "violation_distribution": dist,
            "imatinib_violations": iv, "imatinib_detail": idet,
            "n_reference_actives": len(ref_v),
            "reference_actives_pass_rate_pct": None if ok_ref is None else round(ok_ref, 1),
            "limit": "ADMET 예측은 실험 측정이 아니며, 양성이 유해를 뜻하는지 흡수를 뜻하는지 "
                     "지표마다 다르다. 여기서는 위험 지표만 탈락 근거로 썼다."}
    (out / "admet_summary.json").write_text(
        json.dumps(summ, ensure_ascii=False, indent=2), encoding="utf-8")

    print(f"\n후보 {len(recs)}개 → 위반 {MAX_VIOL}개 이하 통과 {npass}개")
    print(f"  위반 수 분포 : {dict(sorted(dist.items()))}")

    allv = [r["admet_violations"] for r in recs]
    chk = [("예측값에 NaN 없음", all(isinstance(v, int) for v in allv)),
           ("입력 후보 수 = 판정 수", len(cand) == len(recs)),
           ("이매티닙도 같은 기준으로 평가됨", iv is not None),
           ("통과가 0도 전체도 아니다", 0 < npass < len(recs)),
           ("기지 활성 참조군 100개 이상", len(ref_v) >= 100)]
    print("\n검산")
    bad = 0
    for n_, ok in chk:
        print(f"  {'통과' if ok else '실패'}  {n_}")
        bad += not ok
    print(f"\n저장 : {out/'admet.csv'} · {out/'admet_summary.json'}")
    print(f"검산 실패 {bad}개")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
