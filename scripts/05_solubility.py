# -*- coding: utf-8 -*-
"""용해도 예측 모델 — ESOL(Delaney) 자료로 학습해 후보에 적용한다.

교안 predict.py 와 같은 구성(입력 특성 6개, MLP 32-16, 골격 분할)을 쓰되
아래를 더한다.
  - 평균 예측 대조군 : 모델이 평균보다 나은지 확인
  - 라벨 섞기 대조군 : 구조를 보고 배웠는지 확인
  - 결정계수 R^2 와 기준선 근처 불확실 구간 집계
  - 검산 4개

사용법
  python 05_solubility.py
  python 05_solubility.py --delaney /경로/delaney-processed.csv
"""
import argparse, csv, json, sys
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors as D, Lipinski as L
from rdkit.Chem.Scaffolds import MurckoScaffold as M
from sklearn.metrics import mean_absolute_error, r2_score
from sklearn.model_selection import GroupShuffleSplit
from sklearn.neural_network import MLPRegressor
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

RDLogger.DisableLog("rdApp.*")
SEED = 13
CUT = -4.0
FEATS = ["분자량", "cLogP", "HBD", "HBA", "TPSA", "회전결합수"]


def feat(m):
    return [D.MolWt(m), Crippen.MolLogP(m), L.NumHDonors(m),
            L.NumHAcceptors(m), D.TPSA(m), L.NumRotatableBonds(m)]


def find_delaney(given):
    if given:
        p = Path(given).expanduser()
        if p.exists():
            return p
        sys.exit(f"[중단] 파일이 없다: {p}")
    for c in [Path("delaney-processed.csv"), Path("data/delaney-processed.csv"),
              Path("experiment/delaney-processed.csv")]:
        if c.exists():
            return c
    hits = sorted(Path.home().rglob("delaney-processed.csv"))
    if hits:
        return hits[0]
    sys.exit("[중단] delaney-processed.csv 를 찾지 못했다. --delaney 로 경로를 준다.")


def pick(cols, *names):
    low = {c.lower().strip(): c for c in cols}
    for n in names:
        if n in low:
            return low[n]
    for c in cols:
        for n in names:
            if n in c.lower():
                return c
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--delaney")
    ap.add_argument("--cand", default="experiment/library_top100_final.csv")
    ap.add_argument("--out", default="experiment")
    a = ap.parse_args()

    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)

    # ---------------- 학습 자료 ----------------
    dp = find_delaney(a.delaney)
    rows = list(csv.DictReader(dp.open(encoding="utf-8-sig")))
    ycol = pick(rows[0].keys(), "measured log solubility in mols per litre", "measured")
    scol = pick(rows[0].keys(), "smiles")
    if not ycol or not scol:
        sys.exit(f"[중단] 열을 못 찾음. 있는 열: {list(rows[0].keys())}")

    X, y, grp, bad = [], [], [], 0
    for r in rows:
        m = Chem.MolFromSmiles((r[scol] or "").strip())
        if m is None:
            bad += 1; continue
        X.append(feat(m)); y.append(float(r[ycol]))
        grp.append(M.MurckoScaffoldSmiles(mol=m))
    X = np.array(X); y = np.array(y); grp = np.array(grp)
    print(f"학습 자료 {dp}")
    print(f"  행 {len(rows)} · 읽기 실패 {bad} · 사용 {len(y)} · 골격 {len(set(grp))}종")

    # ---------------- 골격 분할 ----------------
    tr, te = next(GroupShuffleSplit(n_splits=1, test_size=0.2,
                                    random_state=SEED).split(X, y, grp))
    overlap = len(set(grp[tr]) & set(grp[te]))

    def fit(yy):
        mdl = make_pipeline(StandardScaler(),
                            MLPRegressor(hidden_layer_sizes=(32, 16), early_stopping=True,
                                         max_iter=1000, random_state=SEED))
        mdl.fit(X[tr], yy[tr]); return mdl

    model = fit(y)
    pt = model.predict(X[te])
    mae, r2 = mean_absolute_error(y[te], pt), r2_score(y[te], pt)

    base = float(np.mean(np.abs(y[te] - y[tr].mean())))           # 평균 예측 대조군
    rng = np.random.default_rng(SEED)
    ysh = y.copy(); ysh[tr] = rng.permutation(ysh[tr])            # 라벨 섞기 대조군
    sh = fit(ysh); mae_sh = mean_absolute_error(y[te], sh.predict(X[te]))

    print(f"\n학습 {len(tr)} / 시험 {len(te)} · 겹친 골격 {overlap}종")
    print(f"  모델        MAE {mae:.3f}  R² {r2:.3f}")
    print(f"  평균 예측    MAE {base:.3f}   ← 모델이 이보다 나아야 한다")
    print(f"  라벨 섞기    MAE {mae_sh:.3f}   ← 평균 예측과 비슷해야 정상")

    # ---------------- 후보 적용 ----------------
    cp = Path(a.cand)
    if not cp.exists():
        sys.exit(f"[중단] 후보 파일이 없다: {cp}")
    cand = list(csv.DictReader(cp.open(encoding="utf-8-sig")))
    icol = pick(cand[0].keys(), "chembl_id", "id", "molecule_chembl_id")
    cscol = pick(cand[0].keys(), "smiles", "canonical_smiles")
    if not icol or not cscol:
        sys.exit(f"[중단] 후보 열을 못 찾음. 있는 열: {list(cand[0].keys())}")

    keep, fail = [], []
    for r in cand:
        m = Chem.MolFromSmiles((r[cscol] or "").strip())
        if m is None:
            fail.append(r[icol]); continue
        keep.append((r[icol], r[cscol], feat(m), r))
    pred = model.predict(np.array([k[2] for k in keep])) if keep else np.array([])

    recs = []
    for (cid, smi, f, r), p in sorted(zip(keep, pred), key=lambda t: -t[1]):
        recs.append({"id": cid, "smiles": smi, "pred_logS": round(float(p), 4),
                     "keep_logS_ge_neg4": int(p >= CUT),
                     "near_cutoff": int(abs(p - CUT) <= mae),
                     "MW": round(f[0], 2), "cLogP": round(f[1], 2), "TPSA": round(f[4], 2)})

    with (out / "solubility.csv").open("w", newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=list(recs[0].keys()))
        w.writeheader(); w.writerows(recs)

    npass = sum(r["keep_logS_ge_neg4"] for r in recs)
    nnear = sum(r["near_cutoff"] for r in recs)
    met = {"train_file": str(dp), "n_train_rows": len(rows), "n_used": int(len(y)),
           "n_scaffolds": int(len(set(grp))), "split": "Bemis-Murcko 골격 분할",
           "n_fit": int(len(tr)), "n_test": int(len(te)), "scaffold_overlap": int(overlap),
           "mae": round(float(mae), 4), "r2": round(float(r2), 4),
           "mae_mean_baseline": round(base, 4), "mae_label_shuffled": round(float(mae_sh), 4),
           "cutoff_logS": CUT, "n_candidates": len(recs), "n_pass": int(npass),
           "n_fail_parse": len(fail), "n_near_cutoff": int(nnear),
           "pred_min": round(float(min(r["pred_logS"] for r in recs)), 4),
           "pred_max": round(float(max(r["pred_logS"] for r in recs)), 4),
           "pred_median": round(float(np.median([r["pred_logS"] for r in recs])), 4),
           "model": "sklearn MLPRegressor(32,16) + StandardScaler, early_stopping, seed 13",
           "features": FEATS, "unit": "logS = log10(mol/L), 클수록 잘 녹는다"}
    (out / "solubility_metrics.json").write_text(
        json.dumps(met, ensure_ascii=False, indent=2), encoding="utf-8")

    print(f"\n후보 {len(cand)}개 → 예측 {len(recs)}개 (읽기 실패 {len(fail)})")
    print(f"  logS 범위 {met['pred_min']} ~ {met['pred_max']} · 중앙값 {met['pred_median']}")
    print(f"  logS ≥ {CUT} 통과 : {npass}개 / 탈락 {len(recs)-npass}개")
    print(f"  기준선 ±MAE({mae:.2f}) 안이라 판정이 바뀔 수 있는 후보 : {nnear}개")

    # ---------------- 검산 ----------------
    chk = [("입력 수 = 예측 + 실패", len(cand) == len(recs) + len(fail)),
           ("골격 겹침 0", overlap == 0),
           ("모델이 평균 예측보다 낫다", mae < base),
           ("라벨 섞기가 평균 예측 수준으로 나빠진다", mae_sh > mae),
           ("통과 수가 0도 전체도 아니다", 0 < npass < len(recs))]
    print("\n검산")
    bad_n = 0
    for name, ok in chk:
        print(f"  {'통과' if ok else '실패'}  {name}")
        bad_n += not ok
    print(f"\n저장 : {out/'solubility.csv'} · {out/'solubility_metrics.json'}")
    print(f"검산 실패 {bad_n}개")
    return 1 if bad_n else 0


if __name__ == "__main__":
    sys.exit(main())
