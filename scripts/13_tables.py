#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""13_tables.py — 보고서용 표 3개를 만든다.

  experiment/tables/counts.csv   단계별 후보 수 (깔때기)      <- 공지 필수 4번
  experiment/tables/models.csv   사용한 모델 한눈에 보기       <- 공지 필수 2번
  experiment/tables/file_manifest.csv  산출 파일 지문 (재현성 증거)

없는 파일은 건너뛰고, 무엇이 없었는지 끝에 알려준다.
숫자는 전부 실제 파일에서 읽는다. 손으로 적은 값은 '선정 이유' 글뿐이다.
"""
import csv, hashlib, json, os, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
EXP = ROOT / "experiment"
OUT = EXP / "tables"
OUT.mkdir(parents=True, exist_ok=True)

missing, notes = [], []


TRUE = {"true", "1", "yes", "y", "t", "참"}


def rows(p, keep=True):
    """CSV 행 수. keep* 열이 있으면 그 열이 참인 행만 센다. 없으면 None."""
    if not p.exists():
        missing.append(str(p.relative_to(ROOT)))
        return None
    with p.open(newline="", encoding="utf-8-sig") as f:
        rdr = csv.DictReader(f)
        cols = rdr.fieldnames or []
        cand = [c for c in cols if c and c.lower().startswith("keep")] if keep else []
        # keep 열이 여럿이면 우리가 채택한 기준 하나만 쓴다 (범용 기준 열은 쓰지 않는다)
        kc = None
        for want in ("chemotype", "family", "admet", "dock"):
            hit = [c for c in cand if want in c.lower()]
            if hit:
                kc = hit[0]
                break
        if kc is None and cand:
            kc = cand[0]
        n = 0
        for r in rdr:
            if kc and str(r.get(kc, "")).strip().lower() not in TRUE:
                continue
            n += 1
    if kc:
        notes.append(f"{p.name}: {kc} 기준 (후보 열 {len(cand)}개 중)")
    return n


def jload(*names):
    """후보 이름들 중 먼저 찾아지는 json을 읽는다."""
    for n in names:
        p = EXP / n if not str(n).startswith("docking/") else EXP / n
        if p.exists():
            try:
                return json.loads(p.read_text(encoding="utf-8")), p
            except Exception as e:
                notes.append(f"{n} 읽기 실패: {e}")
    missing.append(" 또는 ".join(str(n) for n in names))
    return None, None


def dig(d, *keys, default=None):
    """중첩 dict에서 키 이름이 뭐든 처음 걸리는 값을 찾는다."""
    if d is None:
        return default
    stack = [d]
    while stack:
        cur = stack.pop()
        if isinstance(cur, dict):
            for k, v in cur.items():
                if k in keys and not isinstance(v, (dict, list)):
                    return v
                if isinstance(v, (dict, list)):
                    stack.append(v)
        elif isinstance(cur, list):
            stack.extend(x for x in cur if isinstance(x, (dict, list)))
    return default


def flat(d, prefix=""):
    """중첩 dict/list 안의 스칼라를 {경로: 값} 으로 펼친다."""
    out = {}
    if isinstance(d, dict):
        for k, v in d.items():
            out.update(flat(v, f"{prefix}.{k}" if prefix else str(k)))
    elif isinstance(d, list):
        for i, v in enumerate(d):
            out.update(flat(v, f"{prefix}[{i}]"))
    elif isinstance(d, (int, float, str, bool)) and d is not None:
        out[prefix] = d
    return out


def like(d, *musts, avoid=(), numeric=True):
    """키 경로에 musts 조각이 모두 들어간 첫 값. avoid 조각이 있으면 건너뛴다."""
    if d is None:
        return None
    for path, v in flat(d).items():
        low = path.lower()
        if any(a in low for a in avoid):
            continue
        if all(m in low for m in musts):
            if numeric and not isinstance(v, (int, float)):
                continue
            if isinstance(v, bool):
                continue
            return v
    return None


def num(v, nd=3):
    if v is None:
        return ""
    try:
        f = float(v)
        return f"{f:.{nd}f}".rstrip("0").rstrip(".") if nd else str(int(f))
    except (TypeError, ValueError):
        return str(v)


# ---------------------------------------------------------------- counts.csv
sol_ctx, _ = jload("solubility_context.json")
adm_sum, _ = jload("admet_summary.json")
dock_sum, _ = jload("docking/docking_summary.json", "docking_summary.json")
brics_sum, _ = jload("generated/brics_summary.json", "brics_summary.json")

n_lib = rows(EXP / "library_top100_final.csv")
n_sol = rows(EXP / "solubility.csv")
n_adm = rows(EXP / "admet.csv")
n_dock = rows(EXP / "docking/docking_results.csv")
n_bri = rows(EXP / "generated/brics_candidates.csv")
n_bsol = rows(EXP / "generated/solubility.csv")
n_badm = rows(EXP / "generated/admet.csv")
n_bdock = rows(EXP / "docking/docking_results_brics.csv")

CHEMBL_ANNOUNCED = 2921148   # 공지에 적힌 ChEMBL 화합물 수 (배포 파일 행 수와 다름)
# 채택한 기준은 계열 기준선(chemotype)이다. 버린 범용 기준(-4)을 집지 않도록 순서를 둔다.
sol_cut = (like(sol_ctx, "chemotype", "cutoff") or like(sol_ctx, "family", "cutoff")
           or like(sol_ctx, "median", "cutoff")
           or like(sol_ctx, "cutoff", avoid=("neg4", "ge_neg4", "generic", "default")))

# 02_screen.py 가 남긴 초반 깔때기를 그대로 이어 붙인다 (숫자를 다시 적지 않는다)
EARLY = [
    ("배포 파일 전체", "ChEMBL 배포 파일 전체", "교수님 배포 파일의 행 수", "experiment/counts.csv"),
    ("Ro5 위반 ≤ 1", "약물유사성 선별 (Ro5 위반 ≤ 1)", "Lipinski 규칙, 구조 해석 실패·중복 제외 포함", "experiment/ro5_pass.csv"),
    ("유사도 상위", "ABL1 저해제와 유사도 상위", "기지 활성 200개에 대한 Tanimoto 최댓값", "experiment/counts.csv"),
    ("골격별 대표", "골격 다양성 확보 (골격당 2개)", "Bemis-Murcko 골격", "experiment/library_predictions_v2.csv"),
]
early_stages, early_src = [], EXP / "counts.csv"
if early_src.exists():
    seen = {}
    with early_src.open(newline="", encoding="utf-8-sig") as f:
        for row in csv.reader(f):
            if len(row) >= 2 and row[1].strip().isdigit():
                seen[row[0].strip()] = int(row[1])
    for key, label, basis, src in EARLY:
        hit = next((v for k, v in seen.items() if key in k), None)
        if hit is not None:
            early_stages.append((str(len(early_stages)), label, hit, basis, src))
    if early_stages:
        notes.append(f"초반 {len(early_stages)}단계는 experiment/counts.csv 에서 읽음")
else:
    missing.append("experiment/counts.csv (02_screen.py 산출)")

stages = early_stages + [
    (str(len(early_stages)), "활성 예측 상위 + 기지 화합물 제외", n_lib,
     "ABL1 pChEMBL 회귀 예측 상위", "library_top100_final.csv"),
    (str(len(early_stages) + 1),
     f"수용해도 계열 기준선 (logS ≥ {num(sol_cut)})" if sol_cut is not None else "수용해도 선별",
     n_sol, "기지 ABL1 활성 화합물 중앙값을 기준선으로", "solubility.csv"),
    (str(len(early_stages) + 2), "ADMET 위반 ≤ 1", n_adm,
     "DrugBank 승인약 백분위 90% 초과를 위반으로", "admet.csv"),
    (str(len(early_stages) + 3), "도킹 성공", n_dock, "GNINA, 실패 0건",
     "docking/docking_results.csv"),
]
brics_stages = [
    ("B1", "BRICS 조각 재조합 생성", n_bri, "도킹 상위 구조를 분해·재조합", "generated/brics_candidates.csv"),
    ("B2", "수용해도 선별", n_bsol, "기존 후보와 같은 기준", "generated/solubility.csv"),
    ("B3", "ADMET 위반 ≤ 1", n_badm, "기존 후보와 같은 기준", "generated/admet.csv"),
    ("B4", "도킹 성공", n_bdock, "기존 후보와 같은 설정", "docking/docking_results_brics.csv"),
]

def write_counts(path, items):
    out, prev = [], None
    for sid, name, n, basis, src in items:
        if n is None:
            continue
        removed = "" if prev is None else prev - n
        rate = "" if prev in (None, 0) else f"{100.0 * n / prev:.1f}%"
        out.append({"단계": sid, "내용": name, "남은 수": n,
                    "제거된 수": removed, "통과율": rate, "기준": basis, "근거 파일": src})
        prev = n
    with path.open("w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=["단계", "내용", "남은 수", "제거된 수", "통과율", "기준", "근거 파일"])
        w.writeheader(); w.writerows(out)
    return out

main_rows = write_counts(OUT / "counts.csv", stages)
brics_rows = write_counts(OUT / "counts_brics.csv", brics_stages) if any(
    x[2] is not None for x in brics_stages) else []

# ---------------------------------------------------------------- models.csv
act, _ = jload("activity_metrics.json", "activity_model.json", "model_metrics.json")
split, _ = jload("split_comparison.json", "scaffold_split.json")
sol_m, _ = jload("solubility_metrics.json", "solubility_context.json")
redock, _ = jload("docking/redock_validation.json", "redock_validation.json")
par, _ = jload("docking/parallel_comparison.json", "parallel_comparison.json")

def perf(*pairs):
    out = [f"{lab} {num(v)}" for lab, v in pairs if v is not None and num(v) != ""]
    return " · ".join(out)

models = [
    {
        "역할": "① 활성 예측",
        "모델 / 방법": "ABL1 pChEMBL 회귀 (Morgan 지문 + 트리 앙상블)",
        "입력": "SMILES → Morgan 지문",
        "출력": "pChEMBL 예측값",
        "단위": "pChEMBL (-log M)",
        "좋은 방향": "높을수록 좋음",
        "성능 / 검증": perf(
            ("무작위 분할 R²", like(split, "r2", "random") or like(act, "r2", "random")),
            ("골격 분할 R²", like(split, "r2", "scaffold") or like(act, "r2", "scaffold")),
            ("MAE", like(act, "mae", avoid=("shuffl", "baseline", "mean_")))),
        "선정 이유": "GPU 없이 수백만 건을 훑어야 해 가장 가벼운 모델을 1차 거름망으로 두었다. "
                 "골격 분할에서 성능이 떨어지는 것을 확인해 순위 매기기 용도로만 쓰고 "
                 "최종 판단에는 쓰지 않았다.",
    },
    {
        "역할": "② 수용해도",
        "모델 / 방법": "logS 회귀 모델",
        "입력": "SMILES",
        "출력": "logS 예측값",
        "단위": "log mol/L",
        "좋은 방향": "높을수록 좋음",
        "성능 / 검증": perf(
            ("MAE", like(sol_m, "mae", avoid=("shuffl", "baseline", "mean_", "random"))),
            ("R²", like(sol_m, "r2", avoid=("shuffl", "baseline", "mean_"))),
            ("평균 예측 대조군 MAE", like(sol_m, "mae", "mean") or like(sol_m, "mae", "baseline")),
            ("라벨 섞기 대조군 MAE", like(sol_m, "mae", "shuffl"))),
        "선정 이유": "범용 기준(logS ≥ -4)을 쓰면 승인약 이매티닙조차 탈락한다. "
                 f"기지 ABL1 활성 화합물의 중앙값(logS {num(sol_cut)})을 계열 기준선으로 바꿔 적용했다.",
    },
    {
        "역할": "③ ADMET",
        "모델 / 방법": "ADMET-AI (TDC 다중 과제)",
        "입력": "SMILES",
        "출력": "과제별 확률 + DrugBank 승인약 백분위",
        "단위": "확률 / 백분위",
        "좋은 방향": "백분위 낮을수록 좋음",
        "성능 / 검증": perf(
            ("검사 과제 수", like(adm_sum, "endpoint") or like(adm_sum, "task") or like(adm_sum, "n_prop")),
            ("이매티닙 위반 수", like(adm_sum, "imatinib", "viol")),
            ("기지 활성 통과율(%)", like(adm_sum, "known", "rate") or like(adm_sum, "reference", "rate"))),
        "선정 이유": "임의의 확률 0.5 대신 '승인약 중 위험 상위 10%'를 위반으로 정의해 "
                 "실제 약과 같은 잣대로 걸렀다.",
    },
    {
        "역할": "④ 결합 강도 (도킹)",
        "모델 / 방법": "GNINA v1.3.3 (CNN 재채점)",
        "입력": "수용체 PDB 2HYY + 리간드 3D",
        "출력": "affinity, CNN pose score",
        "단위": "kcal/mol, 점수",
        "좋은 방향": "affinity 낮을수록 · CNN 높을수록",
        "성능 / 검증": perf(
            ("재도킹 RMSD(Å)", like(redock, "rmsd", avoid=("threshold", "cutoff", "criteri"))),
            ("기준(Å)", like(redock, "rmsd", "thresh") or like(redock, "thresh") or like(redock, "cutoff")),
            ("병렬 일치 오차", like(par, "tol") or like(par, "max_diff") or like(par, "diff"))),
        "선정 이유": "Docker 이미지 22GB는 받을 수 없어 공식 정적 바이너리 1.9GB에 "
                 "CUDA 런타임을 보충해 CPU로 돌렸다. GPU가 없어 --cnn fast 를 썼다.",
    },
    {
        "역할": "⑤ 구조 생성",
        "모델 / 방법": "BRICS 조각 재조합 (RDKit)",
        "입력": "도킹 상위 구조",
        "출력": "새 SMILES",
        "단위": "-",
        "좋은 방향": "-",
        "성능 / 검증": perf(
            ("생성 수", like(brics_sum, "generated") or like(brics_sum, "n_candidate") or like(brics_sum, "n_kept")),
            ("골격 종류", like(brics_sum, "scaffold", avoid=("overlap", "shared"))),
            ("기지 구조와 골격 겹침", like(brics_sum, "overlap") or like(brics_sum, "shared"))),
        "선정 이유": "REINVENT는 학습에 GPU가 필요해 쓸 수 없었다. 실제 합성에서 흔히 "
                 "끊고 잇는 결합만 끊는 BRICS로 대체해, 만들 수 있는 구조만 생성했다.",
    },
]
FIELDS = ["역할", "모델 / 방법", "입력", "출력", "단위", "좋은 방향", "성능 / 검증", "선정 이유"]
with (OUT / "models.csv").open("w", newline="", encoding="utf-8-sig") as f:
    w = csv.DictWriter(f, fieldnames=FIELDS); w.writeheader(); w.writerows(models)

# ---------------------------------------------------------- file_manifest.csv
audit = []
for p in sorted(EXP.rglob("*")):
    if not p.is_file() or p.suffix.lower() not in (".csv", ".json", ".sdf", ".smi", ".md"):
        continue
    if OUT in p.parents:
        continue
    h = hashlib.sha256(p.read_bytes()).hexdigest()[:12]
    n = rows(p) if p.suffix.lower() == ".csv" else ""
    audit.append({"파일": str(p.relative_to(EXP)), "행 수": n if n is not None else "",
                  "크기(바이트)": p.stat().st_size, "sha256 앞 12자": h})
with (OUT / "file_manifest.csv").open("w", newline="", encoding="utf-8-sig") as f:
    w = csv.DictWriter(f, fieldnames=["파일", "행 수", "크기(바이트)", "sha256 앞 12자"])
    w.writeheader(); w.writerows(audit)

# ---------------------------------------------------------------- 보고
print()
if early_stages:
    diff = CHEMBL_ANNOUNCED - early_stages[0][2]
    print(f"※ 공지 기재 {CHEMBL_ANNOUNCED:,}개 · 배포 파일 {early_stages[0][2]:,}행 (차이 {diff:,})")
print(f"counts.csv        단계 {len(main_rows)}개")
for r in main_rows:
    print(f"  {r['단계']:>2}  {r['내용'][:34]:<34} {r['남은 수']:>9,}  {r['통과율']:>6}")
if brics_rows:
    print(f"counts_brics.csv  단계 {len(brics_rows)}개")
    for r in brics_rows:
        print(f"  {r['단계']:>2}  {r['내용'][:34]:<34} {r['남은 수']:>9,}  {r['통과율']:>6}")
print(f"models.csv        모델 {len(models)}개")
print(f"file_manifest.csv 파일 {len(audit)}개")

checks = []
checks.append(("counts 단계 6개 이상", len(main_rows) >= 6))
vals = [r["남은 수"] for r in main_rows]
checks.append(("깔때기가 단조 감소한다", all(vals[i] >= vals[i + 1] for i in range(len(vals) - 1))))
checks.append(("models 5개 전부 성능칸이 비지 않음",
               all(m["성능 / 검증"].strip() for m in models)))
checks.append(("파일 지문 10개 이상", len(audit) >= 10))
checks.append(("표 3개 모두 생성됨",
               all((OUT / n).exists() for n in ("counts.csv", "models.csv", "file_manifest.csv"))))

print("\n검산")
bad = 0
for name, ok in checks:
    print(f"  {'통과' if ok else '실패'}  {name}")
    bad += (not ok)

empty = [m["역할"] for m in models if not m["성능 / 검증"].strip()]
if empty:
    print(f"\n성능칸이 빈 모델: {', '.join(empty)}")
    print("아래는 읽어들인 json 안의 숫자 키 목록입니다 (이걸 주시면 바로 맞춥니다)")
    for label, obj in (("활성", act), ("분할비교", split), ("용해도", sol_m),
                       ("ADMET", adm_sum), ("재도킹", redock), ("병렬", par), ("BRICS", brics_sum)):
        if obj is None:
            continue
        ks = [k for k, v in flat(obj).items() if isinstance(v, (int, float)) and not isinstance(v, bool)]
        if ks:
            print(f"  [{label}] " + ", ".join(ks[:24]))

if missing:
    print(f"\n못 찾은 파일 {len(missing)}개 (있으면 표가 더 채워집니다)")
    for m in dict.fromkeys(missing):
        print(f"  - {m}")
for n in notes:
    print(f"  ! {n}")

print(f"\n저장 : {OUT.relative_to(ROOT)}/")
print(f"검산 실패 {bad}개")
sys.exit(1 if bad else 0)
