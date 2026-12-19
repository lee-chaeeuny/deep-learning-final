#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""15_target_selection.py — 질병·타겟·구조 선정 근거를 문서로 남긴다 (공지 필수 1번).

  experiment/target_selection.md    사람이 읽는 근거 문서
  experiment/target_selection.json  기계가 읽는 같은 내용

문서에 적은 PDB ID 가 실제 도킹에 쓴 수용체와 같은지 검산한다.
"""
import json, re, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
EXP = ROOT / "experiment"
EXP.mkdir(exist_ok=True)

PDB_ID = "2HYY"

DATA = {
    "disease": {
        "name": "만성골수성백혈병 (chronic myeloid leukemia, CML)",
        "mechanism": "9번과 22번 염색체의 상호 전좌 t(9;22)로 BCR::ABL1 융합 유전자가 생기고, "
                     "여기서 만들어진 BCR-ABL1 단백질이 신호 없이도 항상 켜져 있는 "
                     "티로신 인산화효소로 작동해 백혈구가 과다 증식한다.",
        "why": "단일 driver 유전자가 질병을 정의하는 드문 암이라 타겟이 명확하고, "
               "이매티닙이라는 승인 약이 있어 계산 결과를 견줄 기준자를 쓸 수 있다.",
        "sources": [
            "https://medlineplus.gov/genetics/gene/abl1/",
            "https://www.uniprot.org/uniprotkb/P00519/entry",
        ],
    },
    "target": {
        "name": "Tyrosine-protein kinase ABL1",
        "chembl_id": "CHEMBL1862",
        "uniprot": "P00519",
        "organism": "Homo sapiens",
        "direction": "저해 (inhibition). 항시 활성인 인산화효소 활성을 낮추는 방향이다.",
        "sources": ["https://www.uniprot.org/uniprotkb/P00519/entry"],
    },
    "structure": {
        "pdb_id": PDB_ID,
        "title": "Human Abl kinase domain in complex with imatinib (STI571, Glivec)",
        "organism": "Homo sapiens",
        "mutations": 0,
        "wild_type": True,
        "resolution_A": 2.40,
        "method": "X-RAY DIFFRACTION",
        "chains": "A, B, C, D",
        "cocrystal_ligand": "STI (imatinib)",
        "uniprot": "P00519",
        "sources": ["https://www.rcsb.org/structure/2HYY"],
    },
    "rejected": [
        {
            "pdb_id": "1IEP",
            "title": "Crystal structure of the c-Abl kinase domain in complex with STI-571",
            "organism": "Mus musculus",
            "uniprot": "P00520",
            "resolution_A": 2.10,
            "reason": "생쥐 단백질이다. 사람 ABL1(P00519)이 아니라 생쥐 Abl1(P00520)이므로 "
                      "사람 질병의 타겟 구조로 쓸 수 없다. 해상도가 2HYY보다 좋지만 종이 다르다.",
            "sources": ["https://www.rcsb.org/structure/1IEP"],
        },
        {
            "pdb_id": "3QRJ",
            "title": "Human ABL1 kinase domain T315I mutant in complex with DCC-2036",
            "organism": "Homo sapiens",
            "uniprot": "P00519",
            "resolution_A": 1.82,
            "reason": "사람 단백질이지만 T315I 관문(gatekeeper) 변이체다. 변이형을 쓰려면 "
                      "그 변이를 노린다는 근거가 따로 있어야 하는데 이번 과제에는 없다. "
                      "공결정 리간드도 이매티닙이 아닌 DCC-2036이라 재도킹 기준자로도 맞지 않다.",
            "sources": ["https://www.rcsb.org/structure/3QRJ"],
        },
    ],
    "validation": {
        "method": "공결정 리간드(이매티닙)를 수용체에서 떼어내 같은 상자에 다시 도킹하고 "
                  "원래 자세와의 RMSD를 쟀다 (교안 17장).",
        "file": "experiment/docking/redock_validation.json",
    },
}

def src(urls):
    return "".join(f"\n  - {u}" for u in urls)

st, tg, ds = DATA["structure"], DATA["target"], DATA["disease"]
md = f"""# 질병 · 타겟 단백질 · 구조 선정 근거

## 1. 질병

**{ds['name']}**

{ds['mechanism']}

고른 이유: {ds['why']}

근거:{src(ds['sources'])}

## 2. 타겟 단백질

| 항목 | 값 |
| --- | --- |
| 이름 | {tg['name']} |
| ChEMBL ID | {tg['chembl_id']} |
| UniProt | {tg['uniprot']} |
| 생물종 | {tg['organism']} |
| 조절 방향 | {tg['direction']} |

근거:{src(tg['sources'])}

## 3. 구조 (PDB)

**{st['pdb_id']} — {st['title']}**

| 항목 | 값 |
| --- | --- |
| 생물종 | {st['organism']} |
| 변이 수 | {st['mutations']} → **wild type** |
| 실험 방법 | {st['method']} |
| 해상도 | {st['resolution_A']} Å |
| 사슬 | {st['chains']} |
| 공결정 리간드 | {st['cocrystal_ligand']} |
| UniProt | {st['uniprot']} |

wild type(야생형)은 변이가 없는 기준 형태를 말한다. 이 과제는 특정 내성 변이를 노리는 것이
아니므로 야생형 구조를 쓴다. 공결정 리간드가 이매티닙이어서, 결합 자리를 리간드의 실제 좌표로
정할 수 있고 재도킹 검증의 기준자로도 그대로 쓸 수 있다.

근거:{src(st['sources'])}

## 4. 검토했으나 쓰지 않은 구조

"""
for r in DATA["rejected"]:
    md += (f"### {r['pdb_id']} — {r['title']}\n\n"
           f"생물종 {r['organism']} · UniProt {r['uniprot']} · 해상도 {r['resolution_A']} Å\n\n"
           f"**쓰지 않은 이유.** {r['reason']}\n\n"
           f"근거:{src(r['sources'])}\n\n")

md += f"""## 5. 고른 구조가 맞는지 확인한 방법

{DATA['validation']['method']}

결과는 `{DATA['validation']['file']}` 에 있다. RMSD 가 2.0 Å 이하이면 이 상자와 설정으로
원래 자세를 되찾을 수 있다는 뜻이다.
"""

(EXP / "target_selection.md").write_text(md, encoding="utf-8")
(EXP / "target_selection.json").write_text(
    json.dumps(DATA, ensure_ascii=False, indent=2), encoding="utf-8")

# ------------------------------------------------------------------ 검산
checks = [("파일 2개가 만들어졌다",
           (EXP / "target_selection.md").exists() and (EXP / "target_selection.json").exists()),
          ("wild type 임을 밝혔다", "wild type" in md and st["mutations"] == 0),
          ("배제한 구조가 2개 이상이고 각각 이유가 있다",
           len(DATA["rejected"]) >= 2 and all(r["reason"] for r in DATA["rejected"])),
          ("근거 URL 이 5개 이상이다",
           len(re.findall(r"https?://", md)) >= 5)]

# 문서가 말하는 PDB 와 실제 도킹에 쓴 수용체가 같은가
rec = EXP / "docking" / "receptor.pdb"
box = EXP / "docking" / "docking_box.json"
used = None
if rec.exists():
    head = rec.read_text(errors="ignore")[:4000].upper()
    m = re.search(r"^HEADER.*?(\b[0-9][A-Z0-9]{3}\b)\s*$", head, re.M)
    if m:
        used = m.group(1)
    elif PDB_ID in head:
        used = PDB_ID
if used is None and box.exists():
    try:
        b = json.loads(box.read_text(encoding="utf-8"))
        used = str(b.get("pdb_id") or b.get("pdb") or "") or None
    except Exception:
        used = None
if used:
    checks.append((f"도킹에 쓴 수용체와 문서의 PDB 가 같다 (문서 {PDB_ID} · 실제 {used})",
                   used.upper() == PDB_ID))
else:
    checks.append(("도킹 수용체에서 PDB ID 를 찾지 못했다 (직접 확인 필요)", False))

rv = EXP / "docking" / "redock_validation.json"
if rv.exists():
    try:
        d = json.loads(rv.read_text(encoding="utf-8"))
        BAN = ("thresh", "cutoff", "criteri", "limit", "max", "기준")
        rms = next((v for k, v in d.items()
                    if "rmsd" in k.lower() and isinstance(v, (int, float))
                    and not isinstance(v, bool)
                    and not any(b in k.lower() for b in BAN)), None)
        cut = next((v for k, v in d.items()
                    if isinstance(v, (int, float)) and not isinstance(v, bool)
                    and any(b in k.lower() for b in BAN)), 2.0)
        # 측정값과 기준값이 같은 수면 기준값을 잘못 집은 것이다
        same = rms is not None and abs(rms - cut) < 1e-9
        checks.append((f"재도킹 RMSD 측정값을 찾았다 (RMSD {rms} Å · 기준 {cut} Å)",
                       rms is not None and not same))
        checks.append((f"재도킹 RMSD 가 기준 이하다", rms is not None and not same and rms <= cut))
    except Exception:
        pass

print(f"\n  썼음  experiment/target_selection.md   ({len(md):,}자)")
print(f"  썼음  experiment/target_selection.json")
print("\n검산")
bad = 0
for name, ok in checks:
    print(f"  {'통과' if ok else '실패'}  {name}")
    bad += (not ok)
print(f"\n검산 실패 {bad}개")
sys.exit(1 if bad else 0)
