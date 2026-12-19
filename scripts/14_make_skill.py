#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""14_make_skill.py — 교안 21·22·26장 형식에 맞춰 skill/ 과 opencode.json 을 만든다.

  opencode.json                                   (저장소 루트)
  skill/screening-report/SKILL.md                 원본
  .opencode/skills/screening-report/SKILL.md      OpenCode 등록본
  .agents/skills/screening-report/SKILL.md        다른 에이전트용 등록본

세 사본은 항상 같은 내용이어야 한다. 검산에서 직접 대조한다.
"""
import json, re, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
NAME = "screening-report"

SKILL_MD = """---
name: screening-report
description: ABL1(만성골수성백혈병) 가상 스크리닝 기말 보고서 작성 또는 결과 감사 요청에 사용한다. experiment 폴더의 실측 파일만 읽어 후보 흐름과 근거를 재현한다.
---

저장소 루트 기준으로 작업한다. 숫자를 새로 계산하지 않는다. 모든 수치는 experiment/ 안에
이미 계산되어 있으므로 표를 그대로 옮긴다.

## 0. 작성 모델과 호출 설정

최종 보고서를 쓰는 모델은 **Solar Pro 4**다. 다른 모델로 초안을 만들지 않는다.

| 항목 | 값 |
| --- | --- |
| 모델 | `solar-pro4` |
| 엔드포인트 | `https://api.upstage.ai/v1/chat/completions` |
| 실행 환경 | OpenCode. 저장소 루트의 `opencode.json` 이 `skills.paths` 를 `./skill` 로 둔다 |
| API 키 | `/connect` 에만 입력한다. 스킬·GitHub·스크린샷에 넣지 않는다 |
| `reasoning_effort` | `max` |

이 스킬의 입력은 2만 토큰 이하이므로 분할하지 않는다.

## 1. 먼저 검산한다 (보고서보다 먼저)

experiment/counts.csv 와 experiment/audit.csv 를 직접 읽는다.
audit.csv 의 status=representative 행 수가 counts.csv 의 마지막 단계 수와 같은지 확인한다.
이어서 experiment/tables/counts.csv 를 읽어 단계별 남은 수를 확인한다.
마지막 단계의 수는 experiment/docking/docking_results.csv 의 행 수와 같아야 한다.

하나라도 다르거나 파일이 없으면 보고서를 쓰지 말고 어긋난 파일명과 두 숫자를 반환한다.

## 2. 읽을 파일

experiment/target_selection.md        질병·타겟·PDB 선정 근거와 배제한 구조
experiment/tables/counts.csv          단계별 후보 수 (기존 경로)
experiment/tables/counts_brics.csv    단계별 후보 수 (BRICS 확장 경로)
experiment/tables/models.csv          모델별 입력·출력·단위·판정 방향·성능·선정 이유
experiment/tables/file_manifest.csv   산출 파일 목록과 지문
experiment/figures/                   matplotlib 그림과 figures_index.json
experiment/docking/redock_validation.json    재도킹 검증 RMSD
experiment/docking/parallel_comparison.json  직렬·병렬 비교
experiment/generated/brics_summary.json      구조 생성 결과

experiment 안에 실제 예측 결과 파일이 없고 전처리 파일만 있으면
'예측 결과 부족'이라고 알리고 중단한다.

## 3. 보고서에 반드시 넣을 네 가지

1. 질병과 타겟 단백질 선정 설명 — target_selection.md 의 근거와 URL을 쓴다.
   선택한 구조가 wild type 인지 변이형인지 밝히고, 배제한 구조와 그 이유도 적는다.
2. virtual screening 에 포함된 모델 선정 설명 — tables/models.csv 를 표로 그대로 옮긴다.
   계산 자원의 한계를 어떻게 고려해 모델을 골랐는지 '선정 이유' 열을 본문에 녹인다.
3. 최종 후보 물질의 구조 설명 — 상위 후보의 ID·구조 그림·점수를 쓴다.
4. 분자 구조 탐색 범위를 넓힌 방법 — BRICS 조각 재조합과 화학 공간 그림을 쓴다.

## 4. 쓰는 방식

### 글자 크기는 양보하지 않는다

본문 글자 크기 11pt 는 공지가 고정한 값이며 이 지침에서 가장 우선한다.
쪽수와 부딪히면 **언제나 글을 줄이고, 글자 크기는 그대로 둔다.**

python-docx 로 만들 경우 `doc.styles["Normal"].font.size = Pt(11)` 을 설정한다.
본문 문단과 표 안의 글자에 그보다 작은 크기를 따로 지정하지 않는다. 제목은 더 커도 된다.

저장하기 직전에 만든 파일을 다시 열어 확인한다. word/styles.xml 의 Normal 스타일 w:sz 가
22(=11pt) 이고, word/document.xml 안에 22 보다 작은 w:sz 값이 본문에 없어야 한다.
다르면 고쳐서 다시 저장한다.

### 분량

최대 20쪽이다. 14쪽 안쪽이면 충분하다. 짧은 보고서에 가산점이 있지만,
그것은 글을 줄여서 얻는 것이지 글자를 작게 만들어 얻는 것이 아니다.
주장마다 그림이나 표로 뒷받침하고, 같은 내용을 글과 표로 두 번 쓰지 않는다.
그림은 experiment/figures/ 의 PNG 를 그대로 넣고, 그림마다 상대경로를 밝힌다.
새로 그리지 않는다.
용어는 처음 나올 때 풀어 쓰고, ID 나열은 표나 부록으로 뺀다.

## 5. 넘지 말아야 할 선

예측은 실험 증명이 아니다. 결합 점수를 실제 결합력이나 약효로 바꿔 쓰지 않는다.
affinity(낮을수록 선호)와 CNN pose score(높을수록 선호)는 방향이 반대이므로 합치지 않는다.
제외된 후보와 실패한 계산을 빠뜨리지 않는다.
근거 파일에 없는 수치는 쓰지 않는다. 모르면 모른다고 적는다.

## 6. 저장

report/final.docx 로 저장한다. 저장 뒤 쪽수와 핵심 수치를 다시 확인해 보고한다.
문장이 어색하면 본문을 직접 고치지 말고 이 지침을 고친 뒤 새 세션에서 다시 생성한다.
"""

OPENCODE = {"$schema": "https://opencode.ai/config.json", "skills": {"paths": ["./skill"]}}

targets = [
    ROOT / "skill" / NAME / "SKILL.md",
    ROOT / ".opencode" / "skills" / NAME / "SKILL.md",
    ROOT / ".agents" / "skills" / NAME / "SKILL.md",
]
for t in targets:
    t.parent.mkdir(parents=True, exist_ok=True)
    t.write_text(SKILL_MD, encoding="utf-8")

cfg = ROOT / "opencode.json"
cfg.write_text(json.dumps(OPENCODE, ensure_ascii=False), encoding="utf-8")

(ROOT / "report").mkdir(exist_ok=True)
keep = ROOT / "report" / ".gitkeep"
if not any(p for p in (ROOT / "report").iterdir() if p.name != ".gitkeep"):
    keep.touch()

# ------------------------------------------------------------------ 검산
print()
for t in targets:
    print(f"  썼음  {t.relative_to(ROOT)}  ({t.stat().st_size:,} 바이트)")
print(f"  썼음  opencode.json")

body = SKILL_MD
checks = []
checks.append(("사본 3개가 모두 있다", all(t.exists() for t in targets)))
checks.append(("사본 3개 내용이 같다",
               len({t.read_text(encoding='utf-8') for t in targets}) == 1))
checks.append(("표지에 --- 경계와 name 이 있다",
               body.startswith("---\n") and "\nname: " in body[:200]))
checks.append(("표지에 description 이 있다", "\ndescription: " in body[:600]))
checks.append(("본문에 중단 조건이 있다", "중단" in body and "보고서를 쓰지 말고" in body))
checks.append(("본문에 검산 규칙이 있다", "counts.csv" in body and "audit.csv" in body))
checks.append(("보고서 필수 4항목이 모두 적혔다",
               all(k in body for k in ("질병과 타겟", "모델 선정", "최종 후보", "탐색 범위"))))
checks.append(("11pt 와 쪽수 상한이 적혔다", "11pt" in body and "20쪽" in body))
checks.append(("글자 크기가 쪽수보다 우선한다고 적혔다",
               "가장 우선한다" in body and "글자 크기는 그대로" in body))
checks.append(("작성 모델과 엔드포인트가 적혔다",
               "solar-pro4" in body and "api.upstage.ai" in body))
checks.append(("API 키를 스킬에 적지 않았다",
               not re.search(r"(sk-|up_[A-Za-z0-9]{12}|Bearer\s+[A-Za-z0-9]{12})", body)))
checks.append(("파일 이름이 SKILL.md 다 (SKILL.md.txt 아님)",
               all(t.name == "SKILL.md" for t in targets)))
try:
    loaded = json.loads(cfg.read_text(encoding="utf-8"))
    ok_cfg = loaded.get("skills", {}).get("paths") == ["./skill"]
except Exception:
    ok_cfg = False
checks.append(("opencode.json 의 skills.paths 가 ./skill 이다", ok_cfg))

missing_refs = []
for line in body.splitlines():
    line = line.strip()
    if line.startswith("experiment/") and " " in line:
        rel = line.split()[0]
        if not (ROOT / rel).exists():
            missing_refs.append(rel)
checks.append(("스킬이 가리키는 파일이 모두 있다", not missing_refs))

print("\n검산")
bad = 0
for name, ok in checks:
    print(f"  {'통과' if ok else '실패'}  {name}")
    bad += (not ok)
if missing_refs:
    print("\n아직 없는 파일 (만들고 나면 통과합니다)")
    for m in missing_refs:
        print(f"  - {m}")

print(f"\n검산 실패 {bad}개")
sys.exit(1 if bad else 0)
