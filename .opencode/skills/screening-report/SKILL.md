---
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
