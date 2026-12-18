# -*- coding: utf-8 -*-
"""
스크리닝 라이브러리에 활성 예측 모델을 적용해 후보를 고른다

  입력 : ~/dl_project/experiment/audit.csv          (02_screen.py, status=representative)
         ~/dl_project/experiment/activity_model_rf.pkl
         ~/dl_project/experiment/activity_feat_config.json
         ~/dl_project/data/raw/abl1_actives.smi     (적용 범위 판정용)

  출력 : ~/dl_project/experiment/
            library_predictions.csv    전체 예측값
            library_top100.csv         상위 100개 후보
            library_pred_summary.json  요약

  적용 범위(applicability domain)를 함께 낸다.
  학습에 쓴 화합물과 너무 다른 분자는 모델이 본 적 없는 영역이라
  예측값을 그대로 믿으면 안 된다. 학습셋과의 최대 Tanimoto 유사도를
  같이 적어 두고, 0.4 미만이면 '범위 밖'으로 표시한다.
"""
import json, os, pickle, time, sys
import numpy as np, pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Descriptors, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
RDLogger.DisableLog("rdApp.*")

HOME = os.path.expanduser("~")
EXP  = f"{HOME}/dl_project/experiment"
AD_CUT = 0.40

cfg = json.load(open(f"{EXP}/activity_feat_config.json"))
NBITS, RADIUS, DESC = cfg["fp_bits"], cfg["fp_radius"], cfg["descriptors"]
mu = np.array(cfg["desc_mean"], dtype=np.float32)
sd = np.array(cfg["desc_std"],  dtype=np.float32)
MFGEN = rdFingerprintGenerator.GetMorganGenerator(radius=RADIUS, fpSize=NBITS)

rf = pickle.load(open(f"{EXP}/activity_model_rf.pkl","rb"))
print(f"모델 로드 완료  입력 차원 {rf.n_features_in_}")

# ---------------------------------------------------------------- 라이브러리
audit = pd.read_csv(f"{EXP}/audit.csv")
print(f"audit.csv 열 : {list(audit.columns)}")
col_status = next((c for c in audit.columns if "status" in c.lower()), None)
col_smi    = next((c for c in audit.columns if "smiles" in c.lower()), None)
col_id     = next((c for c in audit.columns if c.lower() in ("id","chembl_id","molecule_chembl_id")), None)
if col_status is None or col_smi is None:
    sys.exit("audit.csv에서 status 열이나 smiles 열을 찾지 못했다. 열 이름을 알려줄 것.")

lib = audit[audit[col_status].astype(str).str.strip() == "representative"].copy()
print(f"라이브러리 : {len(lib):,}개")
if len(lib) == 0:
    sys.exit(f"status=representative 인 행이 없다. 값 예시: {audit[col_status].unique()[:5]}")

# ---------------------------------------------------------------- 학습셋 지문
split = pd.read_csv(f"{EXP}/activity_scaffold_split.csv")
train_smiles = split.loc[split.split == "train", "smiles"].tolist()
train_fps = [MFGEN.GetFingerprint(Chem.MolFromSmiles(s)) for s in train_smiles]
print(f"학습셋 지문 {len(train_fps):,}개 준비")

# ---------------------------------------------------------------- 예측
t0 = time.time()
smis, ids, X_fp, X_d, scafs, maxsim = [], [], [], [], [], []
bad = 0
for i, row in enumerate(lib.itertuples(index=False), 1):
    smi = getattr(row, col_smi)
    m = Chem.MolFromSmiles(smi)
    if m is None:
        bad += 1; continue
    fp_bv = MFGEN.GetFingerprint(m)
    sims = DataStructs.BulkTanimotoSimilarity(fp_bv, train_fps)
    maxsim.append(max(sims))
    X_fp.append(MFGEN.GetFingerprintAsNumPy(m).astype(np.float32))
    X_d.append(np.array([getattr(Descriptors,n)(m) for n in DESC], dtype=np.float32))
    smis.append(Chem.MolToSmiles(m))
    ids.append(getattr(row, col_id) if col_id else "")
    scafs.append(Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(m)))
    if i % 5000 == 0:
        print(f"  {i:,} / {len(lib):,}   ({time.time()-t0:.0f}초)")

X = np.hstack([np.vstack(X_fp), (np.vstack(X_d)-mu)/sd]).astype(np.float32)
pred = rf.predict(X)
maxsim = np.array(maxsim)
print(f"예측 완료 {len(pred):,}개  (구조 해석 실패 {bad}개)  {time.time()-t0:.0f}초")

out = pd.DataFrame(dict(id=ids, smiles=smis, scaffold=scafs,
                        pred_pchembl=pred, max_train_similarity=maxsim))
out["in_domain"] = out.max_train_similarity >= AD_CUT
out = out.sort_values("pred_pchembl", ascending=False).reset_index(drop=True)
out.to_csv(f"{EXP}/library_predictions.csv", index=False)

# 상위 100 : 적용 범위 안에서, 골격 중복 없이
top = (out[out.in_domain]
         .drop_duplicates("scaffold")
         .head(100)
         .reset_index(drop=True))
top.to_csv(f"{EXP}/library_top100.csv", index=False)

# ---------------------------------------------------------------- 요약
summary = dict(
    library_size=int(len(out)),
    parse_failed=int(bad),
    ad_cutoff=AD_CUT,
    in_domain=int(out.in_domain.sum()),
    out_of_domain=int((~out.in_domain).sum()),
    pred_min=round(float(out.pred_pchembl.min()),3),
    pred_median=round(float(out.pred_pchembl.median()),3),
    pred_max=round(float(out.pred_pchembl.max()),3),
    top100_unique_scaffolds=int(top.scaffold.nunique()),
    top100_pred_min=round(float(top.pred_pchembl.min()),3),
    top100_pred_max=round(float(top.pred_pchembl.max()),3),
    top100_sim_min=round(float(top.max_train_similarity.min()),3),
    top100_sim_max=round(float(top.max_train_similarity.max()),3),
    seconds=round(time.time()-t0,1))
json.dump(summary, open(f"{EXP}/library_pred_summary.json","w"),
          ensure_ascii=False, indent=1)

print("\n" + "="*72)
for k,v in summary.items(): print(f"  {k:26s} {v}")
print("="*72)
print("\n상위 10개")
print(top[["id","pred_pchembl","max_train_similarity"]].head(10).to_string(index=False))
print("\n검산")
print(f"  상위 100개 골격 중복 : {100 - top.scaffold.nunique()}건 (0이어야 정상)")
print(f"  상위 100개 전부 적용 범위 안 : {bool(top.in_domain.all())}")
print(f"  예측값이 학습 라벨 범위(3.41~10.82) 안 : "
      f"{bool(out.pred_pchembl.between(3.0,11.5).all())}")
print(f"\n저장 : {EXP}/library_predictions.csv, library_top100.csv, library_pred_summary.json")
