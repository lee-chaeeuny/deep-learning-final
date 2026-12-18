#!/usr/bin/env python
"""
ChEMBL 37 전체 목록(289만 종)에서 드럭라이크 화합물을 걸러낸다.

입력:  data/raw/chembl_37_id_smiles.txt   (chembl_id <TAB> smiles)
출력:  data/processed/druglike.csv        (필터 통과 화합물 + 물성)
       data/processed/filter_stats.json   (단계별 통과 수 — 보고서용)

실행:
    conda activate rxn-env
    cd ~/dl_project/scripts
    python 02_filter_library.py

M4 8코어 기준 15~25분 예상.
"""
import os
import sys
import json
import time
import multiprocessing as mp

from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, Crippen, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))
IN = os.path.join(ROOT, "data", "raw", "chembl_37_id_smiles.txt")
OUTDIR = os.path.join(ROOT, "data", "processed")
os.makedirs(OUTDIR, exist_ok=True)

# 1차: SMILES 문자열 길이로 거대 분자를 즉시 제외 (파싱 비용 절감)
MAX_SMILES_LEN = 150

# 2차: Lipinski Rule of Five + Veber
RULES = {
    "mw_max": 500.0,
    "logp_max": 5.0,
    "hbd_max": 5,
    "hba_max": 10,
    "tpsa_max": 140.0,    # Veber
    "rotb_max": 10,       # Veber
    "heavy_min": 12,      # 너무 작은 조각 제외
    "rings_min": 1,       # 고리 없는 선형 분자 제외
}


def process_chunk(lines):
    """한 덩어리를 처리해 통과한 행과 단계별 카운트를 돌려준다."""
    passed = []
    n_len, n_parse, n_rule = 0, 0, 0
    for line in lines:
        parts = line.rstrip("\n").split("\t")
        if len(parts) != 2:
            continue
        cid, smi = parts
        if len(smi) > MAX_SMILES_LEN:
            continue
        n_len += 1

        m = Chem.MolFromSmiles(smi)
        if m is None:
            continue
        n_parse += 1

        mw = Descriptors.MolWt(m)
        if mw > RULES["mw_max"]:
            continue
        logp = Crippen.MolLogP(m)
        if logp > RULES["logp_max"]:
            continue
        hbd = rdMolDescriptors.CalcNumHBD(m)
        if hbd > RULES["hbd_max"]:
            continue
        hba = rdMolDescriptors.CalcNumHBA(m)
        if hba > RULES["hba_max"]:
            continue
        tpsa = rdMolDescriptors.CalcTPSA(m)
        if tpsa > RULES["tpsa_max"]:
            continue
        rotb = rdMolDescriptors.CalcNumRotatableBonds(m)
        if rotb > RULES["rotb_max"]:
            continue
        heavy = m.GetNumHeavyAtoms()
        if heavy < RULES["heavy_min"]:
            continue
        rings = rdMolDescriptors.CalcNumRings(m)
        if rings < RULES["rings_min"]:
            continue

        n_rule += 1
        passed.append(
            f"{cid},{smi},{mw:.2f},{logp:.2f},{hbd},{hba},"
            f"{tpsa:.1f},{rotb},{heavy},{rings}"
        )
    return passed, n_len, n_parse, n_rule


def chunks(path, size=20000):
    buf = []
    with open(path, encoding="utf-8", errors="replace") as f:
        next(f)                      # 헤더
        for line in f:
            buf.append(line)
            if len(buf) >= size:
                yield buf
                buf = []
    if buf:
        yield buf


def main():
    if not os.path.exists(IN):
        sys.exit(f"입력 파일이 없다: {IN}\n"
                 f"chembl_37_id_smiles.txt 를 data/raw/ 에 두어라.")

    n_cpu = max(1, mp.cpu_count() - 1)
    print("=" * 70)
    print(f"입력: {IN}")
    print(f"코어 {n_cpu}개 사용")
    print("=" * 70)

    out_path = os.path.join(OUTDIR, "druglike.csv")
    t0 = time.time()
    total = tot_len = tot_parse = tot_rule = 0

    with open(out_path, "w", encoding="utf-8") as out, \
         mp.Pool(n_cpu) as pool:
        out.write("chembl_id,smiles,mw,logp,hbd,hba,tpsa,rotb,heavy,rings\n")
        for passed, a, b, c in pool.imap_unordered(process_chunk,
                                                   chunks(IN), chunksize=1):
            total += 20000
            tot_len += a
            tot_parse += b
            tot_rule += c
            for row in passed:
                out.write(row + "\n")
            if total % 200000 < 20000:
                el = time.time() - t0
                print(f"  {total:>9,}줄 처리  통과 {tot_rule:>8,}  "
                      f"({el:.0f}초)")

    el = time.time() - t0
    stats = {
        "input_file": os.path.basename(IN),
        "rules": RULES,
        "max_smiles_len": MAX_SMILES_LEN,
        "step1_length_filter_passed": tot_len,
        "step2_rdkit_parsed": tot_parse,
        "step3_druglike_passed": tot_rule,
        "elapsed_sec": round(el, 1),
    }
    json.dump(stats, open(os.path.join(OUTDIR, "filter_stats.json"), "w"),
              ensure_ascii=False, indent=2)

    print("=" * 70)
    print(f"1차 길이 필터 통과   : {tot_len:>9,}")
    print(f"2차 RDKit 파싱 성공  : {tot_parse:>9,}")
    print(f"3차 드럭라이크 통과  : {tot_rule:>9,}")
    print(f"소요 시간            : {el/60:.1f}분")
    print(f"\n저장: {out_path}")
    print(f"      {os.path.join(OUTDIR, 'filter_stats.json')}")
    print("\n다음 단계: 03_similarity.py (알려진 ABL1 저해제와의 구조 유사도)")


if __name__ == "__main__":
    main()
