# -*- coding: utf-8 -*-
"""조각 재조합으로 탐색 범위를 넓힌다 (BRICS)

왜 하는가
  스크리닝에서 이매티닙과의 구조 유사도로 후보를 골랐기 때문에, 후보가 이매티닙 유사체로
  치우쳐 있다. ChEMBL 안에서 고르는 한 이 치우침은 사라지지 않는다.
  도킹 상위 후보를 조각으로 쪼갠 뒤 서로 바꿔 끼워, ChEMBL 에 없는 구조를 새로 만든다.

방법
  1. 도킹 affinity 상위 N 개를 BRICS 규칙으로 분해한다.
     BRICS 는 실제 합성에서 흔히 끊고 잇는 결합만 끊으므로, 만들어진 분자가
     합성 가능성 면에서 터무니없어지지 않는다.
  2. 조각들을 다시 조립해 새 분자를 만든다.
  3. 거른다 : 유효 구조 · 분자량 · Ro5 위반 1개 이하 · 원래 후보와 다름 ·
     기지 활성 화합물과 다름 · ChEMBL 전체에 없음 · 골격당 2개까지
  4. 남은 것은 기존 후보와 같은 깔때기(용해도 → ADMET → 도킹)에 넣는다.
"""
import argparse, csv, json, random, sys
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import BRICS, Crippen, Descriptors as D, Lipinski as L
from rdkit.Chem.Scaffolds import MurckoScaffold as M

RDLogger.DisableLog("rdApp.*")
SEED = 13
MW_LO, MW_HI = 250.0, 600.0
MAX_PER_SCAFFOLD = 2


def ro5_violations(m):
    n = 0
    n += D.MolWt(m) > 500
    n += Crippen.MolLogP(m) > 5
    n += L.NumHDonors(m) > 5
    n += L.NumHAcceptors(m) > 10
    return int(n)


def canon(smi):
    m = Chem.MolFromSmiles(smi)
    return Chem.MolToSmiles(m) if m else None


def load_known(paths):
    known = set()
    for p in paths:
        p = Path(p)
        if not p.exists():
            continue
        n0 = len(known)
        if p.suffix.lower() in (".smi", ".txt"):
            for line in p.open(encoding="utf-8", errors="ignore"):
                line = line.strip()
                if not line or line.lower().startswith(("smiles", "chembl_id")):
                    continue
                parts = line.replace("\t", " ").split()
                for tok in parts:
                    if tok.upper().startswith("CHEMBL"):
                        continue
                    c = canon(tok)
                    if c:
                        known.add(c)
                    break
        else:
            try:
                rows = list(csv.DictReader(p.open(encoding="utf-8-sig")))
            except Exception:
                continue
            if not rows:
                continue
            col = next((c for c in rows[0] if "smiles" in c.lower()), None)
            if not col:
                continue
            for r in rows:
                c = canon((r[col] or "").strip())
                if c:
                    known.add(c)
        print(f"  {p} → 누적 {len(known)} (+{len(known)-n0})")
    return known


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--docking", default="experiment/docking/docking_results.csv")
    ap.add_argument("--top", type=int, default=10, help="분해할 상위 후보 수")
    ap.add_argument("--target", type=int, default=300, help="최종 목표 분자 수")
    ap.add_argument("--attempts", type=int, default=60000, help="조립 시도 상한")
    ap.add_argument("--maxdepth", type=int, default=2, help="조각을 몇 번까지 이어붙일지")
    ap.add_argument("--max-frag-atoms", type=int, default=24, help="너무 큰 조각은 뺀다")
    ap.add_argument("--mw", nargs=2, type=float, default=[250.0, 600.0])
    ap.add_argument("--out", default="experiment/generated")
    ap.add_argument("--known", nargs="*", default=[
        "data/raw/abl1_bioactivity.csv", "data/raw/chembl_37_id_smiles.txt",
        "experiment/library_top100_final.csv"])
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    random.seed(SEED)

    dp = Path(a.docking)
    if not dp.exists():
        sys.exit(f"[중단] {dp} 가 없다. 09_dock.py 를 먼저 돌린다.")
    rows = list(csv.DictReader(dp.open(encoding="utf-8-sig")))
    rows.sort(key=lambda r: float(r["best_affinity"]))
    parents = rows[:a.top]
    print(f"분해할 상위 후보 {len(parents)}개 "
          f"(affinity {parents[0]['best_affinity']} ~ {parents[-1]['best_affinity']})")

    # ---------- 1. 분해 ----------
    frags, pmols = set(), []
    for r in parents:
        m = Chem.MolFromSmiles(r["smiles"])
        if m is None:
            continue
        pmols.append(m)
        frags |= set(BRICS.BRICSDecompose(m))
    print(f"조각 {len(frags)}개")
    if len(frags) < 4:
        sys.exit("[중단] 조각이 너무 적다. --top 을 늘린다.")

    # ---------- 2. 조립 ----------
    print(f"조립 시도 (상한 {a.attempts}회, 목표 {a.target}개) ...")
    frag_mols = [Chem.MolFromSmiles(f) for f in frags]
    frag_mols = [f for f in frag_mols if f is not None]
    big = [f for f in frag_mols if f.GetNumHeavyAtoms() > a.max_frag_atoms]
    frag_mols = [f for f in frag_mols if f.GetNumHeavyAtoms() <= a.max_frag_atoms]
    print(f"  너무 큰 조각 {len(big)}개 제외 → 쓰는 조각 {len(frag_mols)}개")
    if len(frag_mols) < 4:
        sys.exit("[중단] 쓸 조각이 너무 적다. --max-frag-atoms 를 올린다.")
    built, seen = [], set()
    gen = BRICS.BRICSBuild(frag_mols, scrambleReagents=True, maxDepth=a.maxdepth)
    for i, m in enumerate(gen):
        if i >= a.attempts or len(built) >= a.target * 40:
            break
        try:
            m.UpdatePropertyCache(strict=False)
            Chem.SanitizeMol(m)
        except Exception:
            continue
        s = Chem.MolToSmiles(m)
        if s in seen:
            continue
        seen.add(s); built.append((s, m))
    print(f"유효한 서로 다른 분자 {len(built)}개 생성")
    if built:
        import statistics as st
        mws = [D.MolWt(m) for _, m in built]
        lps = [Crippen.MolLogP(m) for _, m in built]
        print(f"  생성물 분자량 중앙값 {st.median(mws):.0f} "
              f"({min(mws):.0f}~{max(mws):.0f}) · cLogP 중앙값 {st.median(lps):.1f}")
    if not built:
        sys.exit("[중단] 생성된 분자가 없다")

    # ---------- 3. 거르기 ----------
    print("\n기지 구조 목록 읽는 중 (새 구조인지 보려고)")
    known = load_known(a.known)
    known |= {Chem.MolToSmiles(m) for m in pmols}

    kept, drop = [], {"분자량": 0, "Ro5": 0, "이미 있는 구조": 0, "골격 과다": 0}
    per_scaf = {}
    for s, m in built:
        mw = D.MolWt(m)
        if not (a.mw[0] <= mw <= a.mw[1]):
            drop["분자량"] += 1; continue
        v = ro5_violations(m)
        if v > 1:
            drop["Ro5"] += 1; continue
        if s in known:
            drop["이미 있는 구조"] += 1; continue
        try:
            scaf = M.MurckoScaffoldSmiles(mol=m)
        except Exception:
            scaf = ""
        if per_scaf.get(scaf, 0) >= MAX_PER_SCAFFOLD:
            drop["골격 과다"] += 1; continue
        per_scaf[scaf] = per_scaf.get(scaf, 0) + 1
        kept.append({"id": f"BRICS{len(kept)+1:04d}", "smiles": s,
                     "MW": round(mw, 2), "cLogP": round(Crippen.MolLogP(m), 2),
                     "HBD": L.NumHDonors(m), "HBA": L.NumHAcceptors(m),
                     "TPSA": round(D.TPSA(m), 2), "ro5_violations": v, "scaffold": scaf})
        if len(kept) >= a.target:
            break

    with (out / "brics_candidates.csv").open("w", newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=list(kept[0].keys()))
        w.writeheader(); w.writerows(kept)

    parent_scafs = {M.MurckoScaffoldSmiles(mol=m) for m in pmols}
    new_scafs = {k["scaffold"] for k in kept}
    summ = {"method": "BRICS 분해 후 재조합 (RDKit)",
            "why": "스크리닝이 이매티닙 유사도 기준이어서 후보가 한 계열로 치우쳤다. "
                   "ChEMBL 밖의 구조를 만들어 탐색 범위를 넓힌다.",
            "parents_from": str(dp), "n_parents": len(parents),
            "parent_affinity_range": [float(parents[0]["best_affinity"]),
                                      float(parents[-1]["best_affinity"])],
            "n_fragments": len(frags), "n_built_unique": len(built),
            "filters": {"MW": list(a.mw), "maxDepth": a.maxdepth, "ro5_violations_max": 1,
                        "novel_vs": a.known, "max_per_scaffold": MAX_PER_SCAFFOLD},
            "dropped": drop, "n_kept": len(kept),
            "n_new_scaffolds": len(new_scafs),
            "n_scaffolds_shared_with_parents": len(new_scafs & parent_scafs),
            "seed": SEED,
            "limit": "BRICS 는 흔히 쓰는 결합만 끊고 잇지만, 만들어진 분자의 합성 가능성과 "
                     "활성은 보장되지 않는다. 기존 후보와 같은 기준으로 다시 걸러야 한다."}
    (out / "brics_summary.json").write_text(
        json.dumps(summ, ensure_ascii=False, indent=2), encoding="utf-8")

    print(f"\n제외 : {drop}")
    print(f"남은 새 분자 {len(kept)}개 · 서로 다른 골격 {len(new_scafs)}개")
    print(f"그중 원래 후보와 골격이 같은 것 {len(new_scafs & parent_scafs)}개")
    print(f"\n{'ID':12} {'MW':>7} {'cLogP':>7} {'Ro5':>4}  SMILES")
    for k in kept[:5]:
        print(f"{k['id']:12} {k['MW']:>7.1f} {k['cLogP']:>7.2f} {k['ro5_violations']:>4}  {k['smiles'][:52]}")

    chk = [("새 분자가 50개 이상", len(kept) >= 50),
           ("남은 분자 중 기지 구조와 겹치는 것 0개",
            not any(k["smiles"] in known for k in kept)),
           ("골격이 원래 후보와 대부분 다르다",
            len(new_scafs & parent_scafs) < max(1, len(new_scafs) * 0.5)),
           ("Ro5 위반 1개 이하만 남음", all(k["ro5_violations"] <= 1 for k in kept))]
    print("\n검산")
    bad = 0
    for n, ok in chk:
        print(f"  {'통과' if ok else '실패'}  {n}")
        bad += not ok
    print(f"\n저장 : {out}/brics_candidates.csv · {out}/brics_summary.json")
    print(f"검산 실패 {bad}개")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
