#!/usr/bin/env python
"""
ChEMBL 에서 ABL1(BCR-ABL) 관련 데이터를 받는다.

준비:
    conda activate rxn-env
    pip install chembl_webresource_client

실행:
    python 01_fetch_chembl.py

출력 (data/raw/):
    abl1_actives.csv     ABL1 에 대한 활성 데이터가 있는 화합물 (양성 대조군 + SAR)
    screening_library.csv 스크리닝 대상 라이브러리 (드럭라이크 필터 전)
    target_info.json     선택한 타겟 정보
"""
import os
import json
import sys
import pandas as pd

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "raw")
OUT = os.path.abspath(OUT)
os.makedirs(OUT, exist_ok=True)

N_LIBRARY = 20000   # 스크리닝 라이브러리 크기. 계산 자원에 맞춰 조절


def main():
    try:
        from chembl_webresource_client.new_client import new_client
    except ImportError:
        sys.exit("chembl_webresource_client 가 없다.\n"
                 "  pip install chembl_webresource_client")

    # ---------- 1. 타겟 찾기 ----------
    print("=" * 70)
    print("ABL1 타겟 검색 중...")
    target = new_client.target
    hits = target.search("ABL1")
    rows = []
    for t in hits:
        if t.get("organism") != "Homo sapiens":
            continue
        if t.get("target_type") != "SINGLE PROTEIN":
            continue
        rows.append({
            "chembl_id": t["target_chembl_id"],
            "name": t["pref_name"],
            "type": t["target_type"],
            "organism": t["organism"],
        })
    if not rows:
        sys.exit("ABL1 단일 단백질 타겟을 찾지 못했다.")

    print(f"\n후보 타겟 {len(rows)}개:")
    for r in rows[:10]:
        print(f"  {r['chembl_id']:>14}  {r['name']}")

    # ABL1 본체를 고른다 (이름에 ABL1 이 들어가고 fusion 이 아닌 것 우선)
    pick = None
    for r in rows:
        n = (r["name"] or "").lower()
        if "abl1" in n or ("tyrosine-protein kinase abl" in n):
            if "bcr" not in n:
                pick = r
                break
    if pick is None:
        pick = rows[0]
    print(f"\n선택: {pick['chembl_id']}  {pick['name']}")
    json.dump(pick, open(os.path.join(OUT, "target_info.json"), "w"),
              ensure_ascii=False, indent=2)

    # ---------- 2. 활성 데이터 ----------
    print("\n활성 데이터 수집 중... (수 분 걸릴 수 있음)")
    activity = new_client.activity
    acts = activity.filter(
        target_chembl_id=pick["chembl_id"],
        standard_type__in=["IC50", "Ki", "Kd"],
        standard_relation="=",
        assay_type="B",
    ).only([
        "molecule_chembl_id", "canonical_smiles", "standard_type",
        "standard_value", "standard_units", "pchembl_value",
        "assay_chembl_id", "target_chembl_id",
    ])

    recs = []
    for i, a in enumerate(acts):
        if a.get("canonical_smiles") and a.get("standard_value"):
            recs.append(a)
        if (i + 1) % 2000 == 0:
            print(f"  ... {i + 1}건 처리")
    df = pd.DataFrame(recs)
    if df.empty:
        sys.exit("활성 데이터를 받지 못했다.")

    df["standard_value"] = pd.to_numeric(df["standard_value"], errors="coerce")
    df["pchembl_value"] = pd.to_numeric(df["pchembl_value"], errors="coerce")
    df = df.dropna(subset=["standard_value"])

    # 화합물 단위로 집약 (중앙값)
    agg = (df.groupby(["molecule_chembl_id", "canonical_smiles"])
             .agg(n_records=("standard_value", "size"),
                  median_nM=("standard_value", "median"),
                  median_pchembl=("pchembl_value", "median"))
             .reset_index()
             .sort_values("median_nM"))
    agg.to_csv(os.path.join(OUT, "abl1_actives.csv"), index=False)
    print(f"\nabl1_actives.csv 저장 — 화합물 {len(agg)}종 (활성 기록 {len(df)}건)")
    print(f"  가장 강한 것: {agg.iloc[0]['median_nM']:.2f} nM")
    print(f"  pChEMBL >= 6 (1uM 이하): {(agg['median_pchembl'] >= 6).sum()}종")

    # ---------- 3. 스크리닝 라이브러리 ----------
    print(f"\n스크리닝 라이브러리 수집 중... (최대 {N_LIBRARY:,}종)")
    molecule = new_client.molecule
    mols = molecule.filter(
        molecule_properties__mw_freebase__lte=500,
        molecule_properties__alogp__lte=5,
        molecule_properties__hba__lte=10,
        molecule_properties__hbd__lte=5,
        molecule_properties__num_ro5_violations=0,
        molecule_type="Small molecule",
        max_phase__isnull=False,          # 임상 단계가 기록된 화합물 (품질 필터)
    ).only(["molecule_chembl_id", "molecule_structures",
            "molecule_properties", "max_phase", "pref_name"])

    lib = []
    for i, m in enumerate(mols):
        st = m.get("molecule_structures") or {}
        smi = st.get("canonical_smiles")
        if not smi:
            continue
        p = m.get("molecule_properties") or {}
        lib.append({
            "molecule_chembl_id": m["molecule_chembl_id"],
            "pref_name": m.get("pref_name"),
            "canonical_smiles": smi,
            "max_phase": m.get("max_phase"),
            "mw": p.get("mw_freebase"),
            "alogp": p.get("alogp"),
            "hba": p.get("hba"),
            "hbd": p.get("hbd"),
            "psa": p.get("psa"),
            "rtb": p.get("rtb"),
        })
        if len(lib) >= N_LIBRARY:
            break
        if len(lib) % 2000 == 0 and lib:
            print(f"  ... {len(lib):,}종 수집")

    ldf = pd.DataFrame(lib)
    ldf.to_csv(os.path.join(OUT, "screening_library.csv"), index=False)
    print(f"\nscreening_library.csv 저장 — {len(ldf):,}종")

    print("\n" + "=" * 70)
    print(f"저장 위치: {OUT}")
    print("다음 단계: 02_filter.py (드럭라이크 필터 + 다양성 선별)")


if __name__ == "__main__":
    main()
