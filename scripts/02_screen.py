#!/usr/bin/env python
"""
W13 교안 기준 후보 거르기 + ABL1 타겟 관련성 선별.

단계
  ① Ro5 위반 수를 세어 위반 1개 이하만 남긴다        (교안 W13 9장)
  ② 알려진 ABL1 저해제와의 구조 유사도 상위만 남긴다  (타겟 관련성, 추가 단계)
  ③ Bemis-Murcko 골격별 대표 K개만 남긴다            (교안 W13 10장)

교안 예시는 512개 고정 해시 표본으로 시작하지만, 8장에 "2,897,819개를
전부 계산해도 된다"고 되어 있어 전체를 처리한다.

먼저 02a_abl1_data.py 를 실행해 ../data/raw/abl1_actives.smi 를 만들어야 한다.

실행:
    conda activate rxn-env
    cd ~/dl_project/scripts
    python 02_screen.py
    python 02_screen.py --top-sim 30000 --per-scaffold 3

출력:
    ../experiment/counts.csv            단계별 수
    ../experiment/audit.csv             최종 대표 후보 (교안과 같은 열)
    ../experiment/ro5_pass.csv          1단계 통과 전체 (다음 스크립트 입력)
    ../experiment/excluded_sample.csv   제외 사례 표본 + 사유
    ../experiment/similarity_hist.csv   유사도 분포 (그림용)
    ../experiment/run_metadata.json     버전·규칙·실행 기록
"""
import os
import sys
import csv
import json
import time
import heapq
import argparse
import platform
import hashlib
import traceback
import multiprocessing as mp

import rdkit
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Descriptors, Crippen, Lipinski
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))
IN = os.path.join(ROOT, "data", "raw", "chembl_37_id_smiles.txt")
REF = os.path.join(ROOT, "data", "raw", "abl1_actives.smi")
EXP = os.path.join(ROOT, "experiment")
os.makedirs(EXP, exist_ok=True)

# 교안 W13 9장: 초과한 항목마다 위반 1개
RO5 = {"MW": 500.0, "cLogP": 5.0, "HBD": 5, "HBA": 10}
MAX_VIOLATIONS = 1
NBINS = 100

_GEN = None
_REFFPS = None


# --------------------------------------------------------------------------
def make_gen():
    return rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)


def murcko(m):
    """Murcko 골격 SMILES. 실패 사유를 숨기지 않는다."""
    return MurckoScaffold.MurckoScaffoldSmiles(mol=m)


def selftest():
    """골격 계산이 실제로 작동하는지 먼저 확인한다. 안 되면 멈춘다."""
    probes = [
        "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1",  # 이매티닙
        "c1ccccc1",
        "c1ccc2ccccc2c1",
        "C1CCNCC1",
        "Cc1cc(-c2csc(N=C(N)N)n2)cn1C",
    ]
    got = []
    for s in probes:
        m = Chem.MolFromSmiles(s)
        try:
            got.append(murcko(m))
        except Exception:
            print("골격 계산이 예외로 실패했다. 아래 내용을 그대로 보고할 것:")
            traceback.print_exc()
            sys.exit(1)
    uniq = set(got)
    print("자가 점검 : 시험 분자 5개의 골격")
    for s, g in zip(probes, got):
        print(f"   {g!r}")
    if len(uniq) < 4 or all(g == "" for g in got):
        print("\n골격이 전부 같거나 비어 있다. 이대로 돌리면 의미가 없으므로 멈춘다.")
        sys.exit(1)
    print("자가 점검 통과\n")


def load_reference():
    if not os.path.exists(REF):
        sys.exit(f"기준 화합물 파일이 없음: {REF}\n"
                 f"먼저 'python 02a_abl1_data.py' 를 실행할 것.")
    smis = []
    with open(REF, encoding="utf-8") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if p and p[0]:
                smis.append(p[0])
    if not smis:
        sys.exit(f"기준 화합물이 비어 있음: {REF}")
    return smis


# --------------------------------------------------------------------------
def init_worker(ref_smiles):
    """spawn 방식에서도 각 일꾼이 자기 몫을 따로 준비하게 한다."""
    global _GEN, _REFFPS
    RDLogger.DisableLog("rdApp.*")
    _GEN = make_gen()
    fps = []
    for s in ref_smiles:
        m = Chem.MolFromSmiles(s)
        if m is not None:
            fps.append(_GEN.GetFingerprint(m))
    _REFFPS = fps


def work(lines):
    out_pass, out_excl = [], []
    n_invalid = n_malformed = 0
    scaf_err = None
    for line in lines:
        parts = line.rstrip("\n").split("\t")
        if len(parts) != 2:
            n_malformed += 1
            continue
        cid, smi = parts
        m = Chem.MolFromSmiles(smi)
        if m is None:
            n_invalid += 1
            continue

        mw = Descriptors.MolWt(m)
        clogp = Crippen.MolLogP(m)
        hbd = Lipinski.NumHDonors(m)
        hba = Lipinski.NumHAcceptors(m)

        v = 0
        if mw > RO5["MW"]:
            v += 1
        if clogp > RO5["cLogP"]:
            v += 1
        if hbd > RO5["HBD"]:
            v += 1
        if hba > RO5["HBA"]:
            v += 1

        if v > MAX_VIOLATIONS:
            out_excl.append((cid, smi, mw, clogp, hbd, hba, v))
            continue

        canon = Chem.MolToSmiles(m)
        try:
            scaf = murcko(m)
        except Exception as e:
            if scaf_err is None:
                scaf_err = f"{type(e).__name__}: {e}"
            scaf = ""

        fp = _GEN.GetFingerprint(m)
        sim = max(DataStructs.BulkTanimotoSimilarity(fp, _REFFPS))

        out_pass.append((cid, smi, round(mw, 2), round(clogp, 2), hbd, hba,
                         v, canon, scaf, round(sim, 4)))
    return out_pass, out_excl, n_invalid, n_malformed, scaf_err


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


# --------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--per-scaffold", type=int, default=2,
                    help="골격당 남길 대표 수 (과제 권장 2~3)")
    ap.add_argument("--top-sim", type=int, default=50000,
                    help="ABL1 저해제 유사도 상위 몇 개를 다음 단계로 보낼지")
    args = ap.parse_args()
    K, TOPN = args.per_scaffold, args.top_sim

    if not os.path.exists(IN):
        sys.exit(f"입력 파일 없음: {IN}")

    print("=" * 72)
    selftest()
    ref_smiles = load_reference()
    n_cpu = max(1, mp.cpu_count() - 1)
    t0 = time.time()
    print(f"입력      : {IN}")
    print(f"기준 화합물: {REF}  ({len(ref_smiles)}개)")
    print(f"규칙      : Ro5 위반 ≤ {MAX_VIOLATIONS} → 유사도 상위 {TOPN:,} → 골격당 {K}개")
    print(f"코어      : {n_cpu}    RDKit: {rdkit.__version__}")
    print("=" * 72)

    total = n_invalid = n_malformed = n_ro5_excluded = n_duplicate = 0
    n_scaf_empty = 0
    scaf_err_seen = None
    seen_canon = set()
    hist = [0] * NBINS
    heap = []                       # (sim, cid, row) 상위 TOPN
    excl_sample = []

    ro5_path = os.path.join(EXP, "ro5_pass.csv")
    fh = open(ro5_path, "w", newline="", encoding="utf-8")
    wro5 = csv.writer(fh)
    wro5.writerow(["id", "smiles", "MW", "cLogP", "HBD", "HBA",
                   "violations", "scaffold", "max_sim_abl1"])

    with mp.Pool(n_cpu, initializer=init_worker, initargs=(ref_smiles,)) as pool:
        for passed, excluded, n_inv, n_mal, scaf_err in pool.imap_unordered(
                work, chunks(IN), chunksize=1):
            total += 20000
            n_invalid += n_inv
            n_malformed += n_mal
            if scaf_err and scaf_err_seen is None:
                scaf_err_seen = scaf_err

            n_ro5_excluded += len(excluded)
            for row in excluded:
                if len(excl_sample) < 2000:
                    excl_sample.append(row)

            for r in passed:
                cid, smi, mw, clogp, hbd, hba, v, canon, scaf, sim = r
                if canon in seen_canon:
                    n_duplicate += 1
                    continue
                seen_canon.add(canon)
                if not scaf:
                    n_scaf_empty += 1

                wro5.writerow([cid, smi, mw, clogp, hbd, hba, v, scaf, sim])
                b = min(NBINS - 1, int(sim * NBINS))
                hist[b] += 1

                item = (sim, cid, (smi, mw, clogp, hbd, hba, v, scaf))
                if len(heap) < TOPN:
                    heapq.heappush(heap, item)
                elif sim > heap[0][0]:
                    heapq.heapreplace(heap, item)

            if total % 400000 < 20000:
                print(f"  {total:>9,}줄  통과 {len(seen_canon):>9,}  "
                      f"({time.time()-t0:.0f}초)")

    fh.close()
    n_ro5_pass = len(seen_canon)

    if scaf_err_seen:
        print(f"\n[경고] 골격 계산에서 예외 발생: {scaf_err_seen}")
    if n_scaf_empty:
        print(f"[참고] 고리가 없어 골격이 빈 화합물: {n_scaf_empty:,}")

    # ---- 유사도 상위 → 골격별 대표 ----
    top = sorted(heap, key=lambda x: -x[0])
    n_top = len(top)
    per = {}
    reps = []
    for sim, cid, (smi, mw, clogp, hbd, hba, v, scaf) in top:
        key = scaf if scaf else f"__acyclic__{cid}"
        if per.get(key, 0) >= K:
            continue
        per[key] = per.get(key, 0) + 1
        reps.append((cid, smi, mw, clogp, hbd, hba, v, scaf, sim))
    n_scaffolds = len(per)
    n_rep = len(reps)

    # ---- audit.csv (교안과 같은 열 + 유사도) ----
    with open(os.path.join(EXP, "audit.csv"), "w", newline="",
              encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["id", "smiles", "MW", "cLogP", "HBD", "HBA",
                    "violations", "scaffold", "status", "max_sim_abl1"])
        for cid, smi, mw, clogp, hbd, hba, v, scaf, sim in reps:
            w.writerow([cid, smi, mw, clogp, hbd, hba, v, scaf,
                        "representative", sim])

    # ---- counts.csv ----
    with open(os.path.join(EXP, "counts.csv"), "w", newline="",
              encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["stage", "n"])
        w.writerow(["배포 파일 전체 행", 2897819])
        w.writerow(["구조 해석 실패", n_invalid + n_malformed])
        w.writerow(["Ro5 위반 2개 이상 제외", n_ro5_excluded])
        w.writerow(["중복 구조 제외", n_duplicate])
        w.writerow([f"Ro5 위반 ≤ {MAX_VIOLATIONS}", n_ro5_pass])
        w.writerow([f"ABL1 저해제 유사도 상위", n_top])
        w.writerow(["고유 골격 수", n_scaffolds])
        w.writerow([f"골격별 대표 (K={K})", n_rep])

    # ---- excluded_sample.csv ----
    with open(os.path.join(EXP, "excluded_sample.csv"), "w", newline="",
              encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["id", "smiles", "MW", "cLogP", "HBD", "HBA",
                    "violations", "reason"])
        for cid, smi, mw, clogp, hbd, hba, v in excl_sample:
            w.writerow([cid, smi, f"{mw:.2f}", f"{clogp:.2f}", hbd, hba, v,
                        f"Ro5 위반 {v}개 (> {MAX_VIOLATIONS})"])

    # ---- similarity_hist.csv ----
    with open(os.path.join(EXP, "similarity_hist.csv"), "w", newline="",
              encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["bin_low", "bin_high", "n"])
        for i, c in enumerate(hist):
            w.writerow([round(i / NBINS, 2), round((i + 1) / NBINS, 2), c])

    cutoff = top[-1][0] if top else None
    meta = {
        "script": os.path.basename(__file__),
        "input_file": os.path.basename(IN),
        "input_sha256_first_1MB": hashlib.sha256(
            open(IN, "rb").read(1024 * 1024)).hexdigest(),
        "sampling": "없음 (전체 행 처리). 교안 8장 '전부 계산해도 된다'에 따름",
        "ro5_thresholds": RO5,
        "max_violations": MAX_VIOLATIONS,
        "similarity": {
            "fingerprint": "Morgan radius=2, 2048 bit (ECFP4)",
            "metric": "Tanimoto, 기준 화합물에 대한 최댓값",
            "reference_file": os.path.basename(REF),
            "n_reference": len(ref_smiles),
            "top_n_kept": n_top,
            "cutoff_similarity": cutoff,
        },
        "scaffold_method": "RDKit MurckoScaffold.MurckoScaffoldSmiles",
        "representatives_per_scaffold": K,
        "representative_rule": "유사도 내림차순으로 골격당 K개",
        "deduplication": "canonical SMILES 기준",
        "n_scaffold_empty_acyclic": n_scaf_empty,
        "scaffold_exception_first": scaf_err_seen,
        "versions": {
            "python": platform.python_version(),
            "rdkit": rdkit.__version__,
            "platform": platform.platform(),
        },
        "elapsed_sec": round(time.time() - t0, 1),
    }
    json.dump(meta, open(os.path.join(EXP, "run_metadata.json"), "w"),
              ensure_ascii=False, indent=2)

    print("=" * 72)
    print(f"배포 파일 전체 행          : {2897819:>10,}")
    print(f"구조 해석 실패             : {n_invalid + n_malformed:>10,}")
    print(f"Ro5 위반 2개 이상 제외     : {n_ro5_excluded:>10,}")
    print(f"중복 구조 제외             : {n_duplicate:>10,}")
    print(f"Ro5 위반 ≤ {MAX_VIOLATIONS}              : {n_ro5_pass:>10,}")
    print(f"ABL1 유사도 상위           : {n_top:>10,}"
          + (f"   (Tanimoto ≥ {cutoff:.3f})" if cutoff is not None else ""))
    print(f"고유 골격 수               : {n_scaffolds:>10,}")
    print(f"골격별 대표 (K={K})          : {n_rep:>10,}")
    print(f"소요 시간                  : {(time.time()-t0)/60:.1f}분")
    print("=" * 72)
    print(f"저장: {EXP}/")
    print("      counts.csv  audit.csv  ro5_pass.csv")
    print("      excluded_sample.csv  similarity_hist.csv  run_metadata.json")
    print(f"\n검산: audit.csv의 status=representative 수 = {n_rep} "
          f"= counts.csv 마지막 단계")


if __name__ == "__main__":
    main()
