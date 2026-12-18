# -*- coding: utf-8 -*-
"""
상위 후보 재선정 — 지문이 동일한 분자 제외

  04b에서 기지 화합물을 SMILES 기준으로 제외했으나, 상위권에
  max_train_similarity = 1.0 인 분자가 남았다. 정규화 SMILES는 다른데
  ECFP4 지문이 같은 경우로, 입체이성질체처럼 지문이 구분하지 못하는
  차이만 있는 분자다. 모델 입력이 학습 화합물과 완전히 같으므로
  예측값은 외운 값이고 후보로 볼 수 없다.

  유사도 0.99 이상을 '지문 동일'로 보고 후보에서 뺀다.
  다시 계산하지 않고 04b가 남긴 예측 파일만 다시 거른다.

  출력 : ~/dl_project/experiment/
            library_top100_final.csv
            library_excluded_identical.csv
            library_pred_summary_final.json
"""
import json, os
import pandas as pd

HOME = os.path.expanduser("~")
EXP  = f"{HOME}/dl_project/experiment"
AD_CUT, IDENTICAL_CUT = 0.40, 0.99

pred = pd.read_csv(f"{EXP}/library_predictions_v2.csv")
print(f"04b 후보 : {len(pred):,}개")

identical = pred[pred.max_train_similarity >= IDENTICAL_CUT].copy()
identical.sort_values("pred_pchembl", ascending=False) \
         .to_csv(f"{EXP}/library_excluded_identical.csv", index=False)
print(f"지문 동일(유사도 ≥ {IDENTICAL_CUT})로 제외 : {len(identical):,}개")

cand = pred[(pred.max_train_similarity < IDENTICAL_CUT) &
            (pred.max_train_similarity >= AD_CUT)].copy()
print(f"적용 범위 안 & 지문 다름 : {len(cand):,}개")

top = (cand.sort_values("pred_pchembl", ascending=False)
            .drop_duplicates("scaffold")
            .head(100).reset_index(drop=True))
top.insert(0, "rank", range(1, len(top) + 1))
top.to_csv(f"{EXP}/library_top100_final.csv", index=False)

summary = dict(
    candidates_v2=int(len(pred)),
    excluded_identical=int(len(identical)),
    ad_cutoff=AD_CUT, identical_cutoff=IDENTICAL_CUT,
    eligible=int(len(cand)),
    top_n=int(len(top)),
    top_pred_min=round(float(top.pred_pchembl.min()), 3),
    top_pred_max=round(float(top.pred_pchembl.max()), 3),
    top_sim_min=round(float(top.max_train_similarity.min()), 3),
    top_sim_max=round(float(top.max_train_similarity.max()), 3),
    top_unique_scaffolds=int(top.scaffold.nunique()))
json.dump(summary, open(f"{EXP}/library_pred_summary_final.json", "w"),
          ensure_ascii=False, indent=1)

print("\n" + "=" * 72)
for k, v in summary.items():
    print(f"  {k:22s} {v}")
print("=" * 72)
print("\n상위 15개")
print(top[["rank", "id", "pred_pchembl", "max_train_similarity"]]
      .head(15).to_string(index=False))

print("\n검산")
c1 = float(top.max_train_similarity.max()) < IDENTICAL_CUT
c2 = float(top.max_train_similarity.min()) >= AD_CUT
c3 = top.scaffold.nunique() == len(top)
c4 = len(top) == 100
print(f"  유사도 최대가 {IDENTICAL_CUT} 미만      : {c1}  (최대 {top.max_train_similarity.max():.3f})")
print(f"  유사도 최소가 {AD_CUT} 이상       : {c2}  (최소 {top.max_train_similarity.min():.3f})")
print(f"  골격 100개 전부 다름           : {c3}")
print(f"  후보 100개 채움                : {c4}")
print("  검산 전부 통과" if all([c1, c2, c3, c4]) else "  경고: 검산 실패. 결과를 쓰지 말 것.")
print(f"\n저장 : {EXP}/library_top100_final.csv")
print(f"       {EXP}/library_excluded_identical.csv")
print(f"       {EXP}/library_pred_summary_final.json")
