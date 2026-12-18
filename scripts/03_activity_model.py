# -*- coding: utf-8 -*-
"""
ABL1 활성 예측 모델 학습
  입력 : ~/dl_project/data/raw/abl1_bioactivity.csv   (02a_abl1_data.py 산출)
  출력 : ~/dl_project/experiment/
            activity_metrics.json      성능 지표
            activity_test_pred.csv     시험셋 예측값
            activity_scaffold_split.csv 분할 내역
            activity_model_rf.pkl      랜덤포레스트
            activity_model_mlp.pt      신경망 가중치
            activity_feat_config.json  특성 설정(재현용)

  모델 두 가지를 같은 분할로 학습해 비교한다.
    - 랜덤포레스트 : 비교 기준
    - MLP (PyTorch): 신경망

  분할은 골격(Bemis-Murcko) 기준이다. 무작위로 나누면 같은 골격이
  학습셋과 시험셋에 같이 들어가 성능이 부풀려진다.

  라벨 섞기 대조군을 함께 돌린다. 섞은 라벨로 학습한 모델의 R²가
  0 근처가 아니면 어딘가에서 정보가 새고 있다는 뜻이다.
"""
import json, os, sys, time, pickle, random
import numpy as np
import pandas as pd

from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
RDLogger.DisableLog("rdApp.*")

from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score

import torch
import torch.nn as nn

SEED = 20261217
random.seed(SEED); np.random.seed(SEED); torch.manual_seed(SEED)

HOME = os.path.expanduser("~")
RAW  = f"{HOME}/dl_project/data/raw/abl1_bioactivity.csv"
OUT  = f"{HOME}/dl_project/experiment"
os.makedirs(OUT, exist_ok=True)

NBITS, RADIUS = 2048, 2
DESC = ["MolWt", "MolLogP", "TPSA", "NumHDonors", "NumHAcceptors", "NumRotatableBonds"]
MFGEN = rdFingerprintGenerator.GetMorganGenerator(radius=RADIUS, fpSize=NBITS)

def murcko(mol):
    return Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(mol))

def featurize(mol):
    fp = np.zeros(NBITS, dtype=np.float32)
    arr = MFGEN.GetFingerprintAsNumPy(mol).astype(np.float32)
    fp[:len(arr)] = arr
    d = np.array([getattr(Descriptors, n)(mol) for n in DESC], dtype=np.float32)
    return fp, d

# ---------------------------------------------------------------- 자가 점검
print("=" * 74)
print("자가 점검")
probes = ["CCO", "c1ccccc1CCN", "CC(=O)Oc1ccccc1C(=O)O",
          "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1"]
scafs = []
for s in probes:
    m = Chem.MolFromSmiles(s)
    if m is None:
        sys.exit(f"  구조 해석 실패: {s}")
    sc = murcko(m)          # 예외를 삼키지 않는다
    fp, d = featurize(m)
    scafs.append(sc)
    print(f"  {s[:38]:40s} 골격={sc[:28]:30s} 지문합={int(fp.sum()):3d}")
if len(set(scafs)) < 3:
    sys.exit("  골격이 서로 구분되지 않는다. 중단한다.")
print("자가 점검 통과")
print("=" * 74)

# ---------------------------------------------------------------- 데이터
t0 = time.time()
df = pd.read_csv(RAW)
col_smi = "canonical_smiles" if "canonical_smiles" in df.columns else \
          [c for c in df.columns if "smiles" in c.lower()][0]
col_y   = "pchembl_value" if "pchembl_value" in df.columns else \
          [c for c in df.columns if "pchembl" in c.lower()][0]
print(f"원본 : {len(df):,}행   구조열={col_smi}   라벨열={col_y}")

df = df[[col_smi, col_y]].dropna()
rows = []
for smi, y in df.itertuples(index=False):
    m = Chem.MolFromSmiles(smi)
    if m is None:
        continue
    rows.append((Chem.MolToSmiles(m), float(y), murcko(m)))
d = pd.DataFrame(rows, columns=["smiles", "y", "scaffold"])
# 같은 구조가 여러 번 측정됐으면 중앙값으로 합친다
d = d.groupby("smiles", as_index=False).agg(y=("y", "median"),
                                            scaffold=("scaffold", "first"))
print(f"고유 화합물 : {len(d):,}   고유 골격 : {d.scaffold.nunique():,}")
print(f"라벨 범위 : {d.y.min():.2f} ~ {d.y.max():.2f}  (평균 {d.y.mean():.2f})")

# ---------------------------------------------------------------- 골격 분할
groups = d.groupby("scaffold").indices
order  = sorted(groups, key=lambda s: (-len(groups[s]), s))   # 큰 골격부터
n = len(d); n_tr, n_va = int(n * 0.8), int(n * 0.1)
split = np.empty(n, dtype=object)
c_tr = c_va = 0
for s in order:
    idx = groups[s]
    if c_tr < n_tr:
        split[idx] = "train"; c_tr += len(idx)
    elif c_va < n_va:
        split[idx] = "valid"; c_va += len(idx)
    else:
        split[idx] = "test"
d["split"] = split
for k in ("train", "valid", "test"):
    sub = d[d.split == k]
    print(f"  {k:5s} {len(sub):5,}개  골격 {sub.scaffold.nunique():5,}개")

overlap = (set(d[d.split=='train'].scaffold) & set(d[d.split=='test'].scaffold))
if overlap:
    sys.exit(f"학습셋과 시험셋에 같은 골격이 {len(overlap)}개 있다. 중단한다.")
print("  골격 겹침 0건")

# ---------------------------------------------------------------- 특성
X_fp, X_d = [], []
for smi in d.smiles:
    fp, dd = featurize(Chem.MolFromSmiles(smi))
    X_fp.append(fp); X_d.append(dd)
X_fp = np.vstack(X_fp); X_d = np.vstack(X_d)
mu, sd = X_d.mean(0), X_d.std(0) + 1e-8
X = np.hstack([X_fp, (X_d - mu) / sd]).astype(np.float32)
y = d.y.values.astype(np.float32)
m_tr, m_va, m_te = (d.split == "train").values, (d.split == "valid").values, (d.split == "test").values
print(f"특성 차원 : {X.shape[1]}  (지문 {NBITS} + 기술자 {len(DESC)})")

def report(name, yt, yp):
    return dict(model=name,
                MAE=float(mean_absolute_error(yt, yp)),
                RMSE=float(np.sqrt(mean_squared_error(yt, yp))),
                R2=float(r2_score(yt, yp)))

results = {}

# ---------------------------------------------------------------- 랜덤포레스트
print("\n랜덤포레스트 학습 중...")
rf = RandomForestRegressor(n_estimators=500, n_jobs=-1, random_state=SEED,
                           min_samples_leaf=2)
rf.fit(X[m_tr], y[m_tr])
rf_pred = rf.predict(X[m_te])
results["rf"] = report("RandomForest", y[m_te], rf_pred)
print("  ", results["rf"])

# ---------------------------------------------------------------- MLP
class MLP(nn.Module):
    def __init__(self, nin):
        super().__init__()
        self.net = nn.Sequential(
            nn.Linear(nin, 512), nn.ReLU(), nn.Dropout(0.3),
            nn.Linear(512, 128), nn.ReLU(), nn.Dropout(0.2),
            nn.Linear(128, 1))
    def forward(self, x): return self.net(x).squeeze(-1)

def train_mlp(Xtr, ytr, Xva, yva, epochs=200, tag=""):
    net = MLP(Xtr.shape[1])
    opt = torch.optim.Adam(net.parameters(), lr=1e-3, weight_decay=1e-5)
    lossf = nn.MSELoss()
    Xtr_t, ytr_t = torch.tensor(Xtr), torch.tensor(ytr)
    Xva_t, yva_t = torch.tensor(Xva), torch.tensor(yva)
    best, best_state, patience = 1e9, None, 0
    for ep in range(epochs):
        net.train()
        perm = torch.randperm(len(Xtr_t))
        for i in range(0, len(perm), 64):
            b = perm[i:i+64]
            opt.zero_grad()
            loss = lossf(net(Xtr_t[b]), ytr_t[b])
            loss.backward(); opt.step()
        net.eval()
        with torch.no_grad():
            vl = lossf(net(Xva_t), yva_t).item()
        if vl < best - 1e-4:
            best, best_state, patience = vl, {k: v.clone() for k, v in net.state_dict().items()}, 0
        else:
            patience += 1
            if patience >= 20:
                print(f"  {tag}조기 종료 epoch {ep}  valid MSE {best:.4f}")
                break
    net.load_state_dict(best_state)
    net.eval()
    return net

print("\nMLP 학습 중...")
mlp = train_mlp(X[m_tr], y[m_tr], X[m_va], y[m_va], tag="")
with torch.no_grad():
    mlp_pred = mlp(torch.tensor(X[m_te])).numpy()
results["mlp"] = report("MLP", y[m_te], mlp_pred)
print("  ", results["mlp"])

# ---------------------------------------------------------------- 대조군
print("\n대조군 1: 평균만 내놓는 모델")
results["baseline_mean"] = report("평균", y[m_te], np.full(m_te.sum(), y[m_tr].mean()))
print("  ", results["baseline_mean"])

print("대조군 2: 라벨을 섞어 학습 (R²가 0 근처여야 정상)")
y_shuf = y.copy()
rng = np.random.default_rng(SEED)
y_shuf[m_tr] = rng.permutation(y_shuf[m_tr])
y_shuf[m_va] = rng.permutation(y_shuf[m_va])
rf_s = RandomForestRegressor(n_estimators=200, n_jobs=-1, random_state=SEED, min_samples_leaf=2)
rf_s.fit(X[m_tr], y_shuf[m_tr])
results["label_shuffled_rf"] = report("라벨섞기 RF", y[m_te], rf_s.predict(X[m_te]))
print("  ", results["label_shuffled_rf"])

# ---------------------------------------------------------------- 저장
pd.DataFrame({"smiles": d.smiles[m_te].values,
              "scaffold": d.scaffold[m_te].values,
              "y_true": y[m_te],
              "pred_rf": rf_pred,
              "pred_mlp": mlp_pred}).to_csv(f"{OUT}/activity_test_pred.csv", index=False)
d.to_csv(f"{OUT}/activity_scaffold_split.csv", index=False)
with open(f"{OUT}/activity_model_rf.pkl", "wb") as f:
    pickle.dump(rf, f)
torch.save(mlp.state_dict(), f"{OUT}/activity_model_mlp.pt")
json.dump(dict(fp_bits=NBITS, fp_radius=RADIUS, descriptors=DESC,
               desc_mean=mu.tolist(), desc_std=sd.tolist(), seed=SEED),
          open(f"{OUT}/activity_feat_config.json", "w"), indent=1)
json.dump(dict(n_compounds=int(len(d)), n_scaffolds=int(d.scaffold.nunique()),
               split={k: int((d.split == k).sum()) for k in ("train","valid","test")},
               results=results, seconds=round(time.time() - t0, 1)),
          open(f"{OUT}/activity_metrics.json", "w"), ensure_ascii=False, indent=1)

# ---------------------------------------------------------------- 요약
print("\n" + "=" * 74)
print(f"{'모델':18s} {'MAE':>8s} {'RMSE':>8s} {'R²':>8s}")
for k in ("rf", "mlp", "baseline_mean", "label_shuffled_rf"):
    r = results[k]
    print(f"{r['model']:18s} {r['MAE']:8.3f} {r['RMSE']:8.3f} {r['R2']:8.3f}")
print("=" * 74)
best = "rf" if results["rf"]["R2"] >= results["mlp"]["R2"] else "mlp"
print(f"시험셋 R² 기준 우수 모델 : {results[best]['model']}")
if results["label_shuffled_rf"]["R2"] > 0.1:
    print("경고: 라벨섞기 대조군의 R²가 0.1을 넘는다. 분할을 다시 확인할 것.")
else:
    print("라벨섞기 대조군 정상 (정보 누출 없음)")
print(f"소요 시간 : {time.time()-t0:.0f}초")
print(f"저장 : {OUT}/")
