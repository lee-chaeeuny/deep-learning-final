# -*- coding: utf-8 -*-
"""
라이브러리 활성 예측 (수정판)

  04_predict_library.py의 결과는 상위권이 전부 학습셋과 동일한 분자였다.
  교수님이 준 ChEMBL 배포 파일 안에 ABL1 활성 측정 화합물이 이미 들어 있어
  모델이 외운 값을 다시 찾아낸 것이다. 신약 후보 발굴이 아니다.

  이 판에서는 ABL1 활성이 이미 측정된 화합물 전체(학습·검증·시험 3,047개)를
  라이브러리에서 뺀 뒤 순위를 매긴다. 남은 것은 ABL1에 대해 측정된 적 없는
  분자뿐이므로, 모델이 내놓는 값은 외운 답이 아니라 예측이다.

  출력 : ~/dl_project/experiment/
            library_predictions_v2.csv
            library_top100_v2.csv
            library_pred_summary_v2.json
            known_overlap.csv            라이브러리에 섞여 있던 기지 화합물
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

# ---------------------------------------------------------------- 기지 화합물
split = pd.read_csv(f"{EXP}/activity_scaffold_split.csv")
known = {}                         # 정규화 SMILES -> (측정 pChEMBL, 분할)
for r in split.itertuples(index=False):
    known[r.smiles] = (float(r.y), r.split)
print(f"ABL1 활성이 이미 측정된 화합물 : {len(known):,}개")

train_smiles = split.loc[split.split=="train","smiles"].tolist()
train_fps = [MFGEN.GetFingerprint(Chem.MolFromSmiles(s)) for s in train_smiles]
print(f"학습셋 지문 {len(train_fps):,}개")

# ---------------------------------------------------------------- 라이브러리
audit = pd.read_csv(f"{EXP}/audit.csv")
lib = audit[audit["status"].astype(str).str.strip()=="representative"].copy()
print(f"스크리닝 라이브러리 : {len(lib):,}개")

t0 = time.time()
recs, overlap = [], []
X_fp, X_d = [], []
bad = 0
for i, row in enumerate(lib.itertuples(index=False), 1):
    m = Chem.MolFromSmiles(row.smiles)
    if m is None:
        bad += 1; continue
    can = Chem.MolToSmiles(m)
    if can in known:                       # 기지 화합물 -> 후보에서 제외
        y, sp = known[can]
        overlap.append(dict(id=row.id, smiles=can, measured_pchembl=y, split=sp))
        continue
    fp_bv = MFGEN.GetFingerprint(m)
    sims  = DataStructs.BulkTanimotoSimilarity(fp_bv, train_fps)
    j = int(np.argmax(sims))
    recs.append(dict(id=row.id, smiles=can,
                     scaffold=Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(m)),
                     max_train_similarity=float(sims[j]),
                     nearest_train_smiles=train_smiles[j]))
    X_fp.append(MFGEN.GetFingerprintAsNumPy(m).astype(np.float32))
    X_d.append(np.array([getattr(Descriptors,n)(m) for n in DESC], dtype=np.float32))
    if i % 5000 == 0:
        print(f"  {i:,} / {len(lib):,}   ({time.time()-t0:.0f}초)")

print(f"\n기지 화합물로 제외 : {len(overlap):,}개")
print(f"남은 후보 대상     : {len(recs):,}개   (구조 해석 실패 {bad}개)")
if not recs:
    sys.exit("남은 화합물이 없다. 중단한다.")

X = np.hstack([np.vstack(X_fp), (np.vstack(X_d)-mu)/sd]).astype(np.float32)
out = pd.DataFrame(recs)
out["pred_pchembl"] = rf.predict(X)
out["in_domain"] = out.max_train_similarity >= AD_CUT
out = out.sort_values("pred_pchembl", ascending=False).reset_index(drop=True)
out.to_csv(f"{EXP}/library_predictions_v2.csv", index=False)
pd.DataFrame(overlap).to_csv(f"{EXP}/known_overlap.csv", index=False)

top = (out[out.in_domain].drop_duplicates("scaffold").head(100).reset_index(drop=True))
top.to_csv(f"{EXP}/library_top100_v2.csv", index=False)

summary = dict(
    library_size=int(len(lib)),
    removed_known=len(overlap),
    candidates=int(len(out)),
    ad_cutoff=AD_CUT,
    in_domain=int(out.in_domain.sum()),
    out_of_domain=int((~out.in_domain).sum()),
    pred_min=round(float(out.pred_pchembl.min()),3),
    pred_median=round(float(out.pred_pchembl.median()),3),
    pred_max=round(float(out.pred_pchembl.max()),3),
    top100_pred_min=round(float(top.pred_pchembl.min()),3),
    top100_pred_max=round(float(top.pred_pchembl.max()),3),
    top100_sim_min=round(float(top.max_train_similarity.min()),3),
    top100_sim_max=round(float(top.max_train_similarity.max()),3),
    top100_unique_scaffolds=int(top.scaffold.nunique()),
    seconds=round(time.time()-t0,1))
json.dump(summary, open(f"{EXP}/library_pred_summary_v2.json","w"),
          ensure_ascii=False, indent=1)

print("\n"+"="*72)
for k,v in summary.items(): print(f"  {k:26s} {v}")
print("="*72)
print("\n상위 10개")
print(top[["id","pred_pchembl","max_train_similarity"]].head(10).to_string(index=False))

print("\n검산")
ok1 = float(top.max_train_similarity.max()) < 1.0
ok2 = top.scaffold.nunique() == len(top)
ok3 = bool(top.in_domain.all())
ok4 = not set(top.smiles) & set(known)
print(f"  상위 100개에 유사도 1.0 없음        : {ok1}")
print(f"  상위 100개 골격 중복 없음           : {ok2}")
print(f"  상위 100개 전부 적용 범위 안        : {ok3}")
print(f"  상위 100개에 기지 화합물 없음       : {ok4}")
if not all([ok1,ok2,ok3,ok4]):
    print("  경고: 검산 실패 항목이 있다. 결과를 쓰지 말 것.")
else:
    print("  검산 전부 통과")
print(f"\n저장 : {EXP}/library_predictions_v2.csv, library_top100_v2.csv,")
print(f"       library_pred_summary_v2.json, known_overlap.csv")
