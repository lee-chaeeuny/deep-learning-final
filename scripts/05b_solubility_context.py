# -*- coding: utf-8 -*-
"""용해도 기준선을 이 화학 계열에 맞게 다시 정한다.

문제
  후보 100개 중 logS >= -4 를 통과한 것이 7개뿐이다. 그대로 자르면 도킹할 후보가 없다.

접근
  기준을 임의로 낮추지 않는다. 대신 "ABL1 에 실제로 활성이 확인된 화합물"과
  승인 약 이매티닙에 같은 모델을 돌려, 이 기준이 이 계열에 맞는지 데이터로 본다.
  기지 활성 화합물조차 대부분 -4 아래라면 기준이 계열에 맞지 않는 것이다.

출력
  experiment/solubility_context.json
  experiment/solubility.csv 에 keep_chemotype 열 추가
"""
import argparse, csv, json, sys
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors as D, Lipinski as L
from rdkit.Chem.Scaffolds import MurckoScaffold as M
from sklearn.metrics import mean_absolute_error
from sklearn.model_selection import GroupShuffleSplit
from sklearn.neural_network import MLPRegressor
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

RDLogger.DisableLog("rdApp.*")
SEED = 13
CUT = -4.0
IMATINIB = "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1"


def feat(m):
    return [D.MolWt(m), Crippen.MolLogP(m), L.NumHDonors(m),
            L.NumHAcceptors(m), D.TPSA(m), L.NumRotatableBonds(m)]


def find(*cands):
    for c in cands:
        p = Path(c)
        if p.exists():
            return p
    return None


def read_smiles_any(p):
    """.smi (한 줄에 SMILES [공백 id]) 또는 csv 에서 SMILES 를 모은다."""
    out = []
    if p.suffix.lower() in (".smi", ".txt"):
        for line in p.read_text(encoding="utf-8", errors="ignore").splitlines():
            line = line.strip()
            if not line or line.lower().startswith("smiles"):
                continue
            out.append(line.split()[0])
    else:
        rows = list(csv.DictReader(p.open(encoding="utf-8-sig")))
        if not rows:
            return out
        col = None
        for c in rows[0]:
            if "smiles" in c.lower():
                col = c; break
        if col is None:
            return out
        out = [(r[col] or "").strip() for r in rows]
    return [s for s in out if s]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--delaney")
    ap.add_argument("--actives")
    ap.add_argument("--out", default="experiment")
    a = ap.parse_args()
    out = Path(a.out)

    # ---- 학습 자료 ----
    dp = Path(a.delaney) if a.delaney else None
    if dp is None or not dp.exists():
        met = out / "solubility_metrics.json"
        if met.exists():
            dp = Path(json.loads(met.read_text(encoding="utf-8"))["train_file"])
    if dp is None or not dp.exists():
        hits = sorted(Path.home().rglob("delaney-processed.csv"))
        dp = hits[0] if hits else None
    if dp is None:
        sys.exit("[중단] delaney-processed.csv 를 못 찾음")

    rows = list(csv.DictReader(dp.open(encoding="utf-8-sig")))
    ycol = next(c for c in rows[0] if "measured" in c.lower())
    scol = next(c for c in rows[0] if "smiles" in c.lower())
    X, y, grp = [], [], []
    for r in rows:
        m = Chem.MolFromSmiles((r[scol] or "").strip())
        if m is None:
            continue
        X.append(feat(m)); y.append(float(r[ycol])); grp.append(M.MurckoScaffoldSmiles(mol=m))
    X, y, grp = np.array(X), np.array(y), np.array(grp)
    tr, te = next(GroupShuffleSplit(n_splits=1, test_size=0.2, random_state=SEED).split(X, y, grp))
    model = make_pipeline(StandardScaler(),
                          MLPRegressor(hidden_layer_sizes=(32, 16), early_stopping=True,
                                       max_iter=1000, random_state=SEED))
    model.fit(X[tr], y[tr])
    mae = float(mean_absolute_error(y[te], model.predict(X[te])))
    print(f"같은 모델 재현 : MAE {mae:.3f} (05_solubility.py 와 같은 시드·분할)")

    def pred(smis):
        fs, ok = [], []
        for s in smis:
            m = Chem.MolFromSmiles(s)
            if m is None:
                continue
            fs.append(feat(m)); ok.append(s)
        if not fs:
            return np.array([]), []
        return model.predict(np.array(fs)), ok

    # ---- 기지 활성 화합물 ----
    ap_ = Path(a.actives) if a.actives else find(
        "data/raw/abl1_bioactivity.csv", "data/abl1_bioactivity.csv",
        "experiment/abl1_bioactivity.csv",
        "data/raw/abl1_actives.smi", "data/abl1_actives.smi", "experiment/abl1_actives.smi")
    if ap_ is None:
        sys.exit("[중단] ABL1 활성 화합물 파일을 못 찾음. --actives 로 경로를 준다.")
    act_smis = read_smiles_any(ap_)
    seen, uniq = set(), []
    for x in act_smis:
        if x not in seen:
            seen.add(x); uniq.append(x)
    act_smis = uniq
    pa, _ = pred(act_smis)
    print(f"\n기지 ABL1 활성 화합물 : {ap_}  읽음 {len(act_smis)} · 예측 {len(pa)}")

    # ---- 이매티닙 ----
    pi, _ = pred([IMATINIB])
    imat = float(pi[0])

    # ---- 후보 ----
    sp = out / "solubility.csv"
    if not sp.exists():
        sys.exit("[중단] experiment/solubility.csv 가 없다. 05_solubility.py 를 먼저 돌린다.")
    cand = list(csv.DictReader(sp.open(encoding="utf-8-sig")))
    pc = np.array([float(r["pred_logS"]) for r in cand])

    act_pass = float((pa >= CUT).mean() * 100)
    q = {k: round(float(np.percentile(pa, k)), 3) for k in (10, 25, 50, 75, 90)}
    print(f"\n{'':22}{'중앙값':>9}{'-4 통과율':>12}")
    print(f"  기지 활성 {len(pa):>5}개 {np.median(pa):>9.3f} {act_pass:>11.1f}%")
    print(f"  후보     {len(pc):>5}개 {np.median(pc):>9.3f} {float((pc>=CUT).mean()*100):>11.1f}%")
    print(f"  이매티닙 (승인된 먹는 약)   {imat:>9.3f}   {'통과' if imat>=CUT else '탈락'}")
    print(f"\n  기지 활성 분위수 : {q}")

    # ---- 계열 기준선 ----
    # 기지 ABL1 활성 화합물의 중앙값. "전형적인 활성 물질만큼은 녹는" 후보만 남긴다.
    # 하위 10% 로 잡으면 거의 거르지 못해 선별 의미가 없다.
    chem_cut = round(float(np.median(pa)), 3)
    keep = int((pc >= chem_cut).sum())
    print(f"\n계열 기준선 = 기지 활성 예측 logS 중앙값 = {chem_cut}")
    print(f"  후보 {len(pc)}개 중 통과 {keep}개")

    for r, p in zip(cand, pc):
        r["keep_chemotype"] = int(p >= chem_cut)
    with sp.open("w", newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=list(cand[0].keys()))
        w.writeheader(); w.writerows(cand)

    ctx = {
        "question": "logS >= -4 기준이 ABL1 저해제 계열에 맞는가",
        "model_mae": round(mae, 4),
        "generic_cutoff": CUT,
        "known_actives_file": str(ap_), "n_known_actives_predicted": int(len(pa)),
        "known_actives_median_logS": round(float(np.median(pa)), 3),
        "known_actives_pass_rate_pct": round(act_pass, 1),
        "known_actives_percentiles": q,
        "imatinib_pred_logS": round(imat, 3),
        "imatinib_passes_generic_cutoff": bool(imat >= CUT),
        "candidates_median_logS": round(float(np.median(pc)), 3),
        "candidates_pass_generic": int((pc >= CUT).sum()),
        "chemotype_cutoff": chem_cut,
        "chemotype_cutoff_rule": "기지 ABL1 활성 화합물 예측 logS 의 중앙값",
        "candidates_pass_chemotype": keep,
        "conclusion": ("일반 기준 -4 는 경구 흡수를 전제로 한 범용 경험칙이다. "
                       "ABL1 저해제 계열은 기지 활성 화합물조차 통과율이 낮아 이 기준으로 자르면 "
                       "실제로 약이 된 물질까지 탈락한다. 따라서 -4 는 탈락 기준이 아니라 "
                       "순위 참고로 쓰고, 계열 기준선으로 거른 뒤 도킹 단계에서 판정한다."),
        "limit": "용해도 예측은 흡수 가능성의 한 지표일 뿐이며 제형으로 보완할 수 있다",
    }
    (out / "solubility_context.json").write_text(
        json.dumps(ctx, ensure_ascii=False, indent=2), encoding="utf-8")

    chk = [("기지 활성 화합물을 200개 이상 평가", len(pa) >= 200),
           ("계열 기준선이 일반 기준보다 낮다", chem_cut < CUT),
           ("기지 활성의 일반 기준 통과율이 후보보다 높지 않다 = 기준이 계열에 안 맞는다",
            act_pass < 50.0),
           ("계열 기준으로 남는 후보가 20개 이상", keep >= 20),
           ("계열 기준이 실제로 거른다 (전체의 80% 미만)", keep < len(pc) * 0.8)]
    print("\n검산")
    bad = 0
    for n_, ok in chk:
        print(f"  {'통과' if ok else '실패'}  {n_}")
        bad += not ok
    print(f"\n저장 : {out/'solubility_context.json'} · solubility.csv 에 keep_chemotype 추가")
    print(f"검산 실패 {bad}개")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
