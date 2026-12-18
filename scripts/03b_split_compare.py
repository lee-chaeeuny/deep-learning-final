# -*- coding: utf-8 -*-
"""
분할 방식 비교 — 같은 데이터, 같은 모델, 나누는 방법만 다르게

  무작위 분할 : 화합물을 섞어서 8:1:1
  골격 분할   : 골격(Bemis-Murcko) 단위로 8:1:1  (03_activity_model.py와 동일)

  무작위로 나누면 같은 골격이 학습셋과 시험셋에 같이 들어간다.
  모델이 그 골격을 외운 뒤 시험셋에서 다시 만나므로 성능이 부풀려진다.
  신약 탐색에서는 학습에 없던 새 골격을 맞혀야 하므로 골격 분할이 맞다.

  출력 : ~/dl_project/experiment/split_comparison.json
         ~/dl_project/experiment/split_comparison.csv
"""
import json, os, time, random
import numpy as np, pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
RDLogger.DisableLog("rdApp.*")
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score

SEED = 20261217
random.seed(SEED); np.random.seed(SEED)
HOME = os.path.expanduser("~")
OUT  = f"{HOME}/dl_project/experiment"
RAW  = f"{HOME}/dl_project/data/raw/abl1_bioactivity.csv"

NBITS, RADIUS = 2048, 2
DESC = ["MolWt","MolLogP","TPSA","NumHDonors","NumHAcceptors","NumRotatableBonds"]
MFGEN = rdFingerprintGenerator.GetMorganGenerator(radius=RADIUS, fpSize=NBITS)

def feats(mol):
    fp = MFGEN.GetFingerprintAsNumPy(mol).astype(np.float32)
    d  = np.array([getattr(Descriptors,n)(mol) for n in DESC], dtype=np.float32)
    return fp, d

t0 = time.time()
df = pd.read_csv(RAW)
col_smi = "smiles" if "smiles" in df.columns else \
          [c for c in df.columns if "smiles" in c.lower()][0]
col_y   = [c for c in df.columns if "pchembl" in c.lower()][0]
rows=[]
for smi,y in df[[col_smi,col_y]].dropna().itertuples(index=False):
    m = Chem.MolFromSmiles(smi)
    if m is None: continue
    rows.append((Chem.MolToSmiles(m), float(y),
                 Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(m))))
d = pd.DataFrame(rows, columns=["smiles","y","scaffold"]) \
      .groupby("smiles", as_index=False).agg(y=("y","median"), scaffold=("scaffold","first"))
print(f"화합물 {len(d):,}개   골격 {d.scaffold.nunique():,}개")

X_fp, X_d = [], []
for s in d.smiles:
    a,b = feats(Chem.MolFromSmiles(s)); X_fp.append(a); X_d.append(b)
X_fp = np.vstack(X_fp); X_d = np.vstack(X_d)
mu, sd = X_d.mean(0), X_d.std(0)+1e-8
X = np.hstack([X_fp,(X_d-mu)/sd]).astype(np.float32)
y = d.y.values.astype(np.float32)
n = len(d)

def scaffold_split():
    groups = d.groupby("scaffold").indices
    order = sorted(groups, key=lambda s:(-len(groups[s]), s))
    n_tr, n_va = int(n*0.8), int(n*0.1)
    sp = np.empty(n, dtype=object); c_tr=c_va=0
    for s in order:
        idx = groups[s]
        if c_tr < n_tr: sp[idx]="train"; c_tr+=len(idx)
        elif c_va < n_va: sp[idx]="valid"; c_va+=len(idx)
        else: sp[idx]="test"
    return sp

def random_split():
    rng = np.random.default_rng(SEED)
    perm = rng.permutation(n)
    sp = np.empty(n, dtype=object)
    n_tr, n_va = int(n*0.8), int(n*0.1)
    sp[perm[:n_tr]]="train"; sp[perm[n_tr:n_tr+n_va]]="valid"; sp[perm[n_tr+n_va:]]="test"
    return sp

res = {}
for name, sp in (("무작위 분할", random_split()), ("골격 분할", scaffold_split())):
    m_tr, m_te = (sp=="train"), (sp=="test")
    tr_sc, te_sc = set(d.scaffold[m_tr]), set(d.scaffold[m_te])
    shared = len(tr_sc & te_sc)
    rf = RandomForestRegressor(n_estimators=500, n_jobs=-1,
                               random_state=SEED, min_samples_leaf=2)
    rf.fit(X[m_tr], y[m_tr])
    p = rf.predict(X[m_te])
    res[name] = dict(
        n_train=int(m_tr.sum()), n_test=int(m_te.sum()),
        test_scaffolds=len(te_sc),
        shared_scaffolds=shared,
        shared_ratio=round(shared/len(te_sc), 4),
        MAE=round(float(mean_absolute_error(y[m_te],p)),4),
        RMSE=round(float(np.sqrt(mean_squared_error(y[m_te],p))),4),
        R2=round(float(r2_score(y[m_te],p)),4))
    print(f"\n{name}")
    for k,v in res[name].items(): print(f"  {k:18s} {v}")

a, b = res["무작위 분할"], res["골격 분할"]
print("\n" + "="*72)
print(f"{'분할':12s} {'학습셋과 겹친 골격':>18s} {'MAE':>8s} {'RMSE':>8s} {'R²':>8s}")
for k,v in res.items():
    print(f"{k:12s} {v['shared_scaffolds']:>6d}/{v['test_scaffolds']:<5d}({v['shared_ratio']*100:4.1f}%) "
          f"{v['MAE']:8.3f} {v['RMSE']:8.3f} {v['R2']:8.3f}")
print("="*72)
print(f"R² 차이 : {a['R2']-b['R2']:+.3f}  (무작위 − 골격)")
print(f"MAE 차이 : {a['MAE']-b['MAE']:+.3f}")
print("무작위 분할은 시험셋 골격의 "
      f"{a['shared_ratio']*100:.1f}%를 학습 때 이미 봤다. 골격 분할은 {b['shared_ratio']*100:.1f}%다.")

json.dump(dict(seed=SEED, n_compounds=int(n), results=res,
               seconds=round(time.time()-t0,1)),
          open(f"{OUT}/split_comparison.json","w"), ensure_ascii=False, indent=1)
pd.DataFrame(res).T.to_csv(f"{OUT}/split_comparison.csv")
print(f"\n저장 : {OUT}/split_comparison.json, split_comparison.csv")
print(f"소요 시간 : {time.time()-t0:.0f}초")
