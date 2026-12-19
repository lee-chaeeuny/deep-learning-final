# ABL1 가상 스크리닝 — 딥러닝 기말 프로젝트

만성골수성백혈병(CML)의 타겟 단백질 **ABL1**에 대해 ChEMBL 2,897,819개 화합물을
8단계로 걸러 최종 후보 27개를 도출하고, BRICS 조각 재조합으로 탐색 범위를 넓힌 기록이다.

| | |
| --- | --- |
| 타겟 | ABL1 (UniProt P00519) · PDB **2HYY** (wild type, 공결정 리간드 imatinib) |
| 도킹 | GNINA v1.3.3 · 재도킹 검증 RMSD **0.928 Å** (기준 2.0 Å) |
| 보고서 작성 | **Solar Pro 4** (Upstage) 가 `skill/` 을 읽고 생성 |

## 폴더

```
experiment/   계산 결과. 표 3개(tables/), matplotlib 그림 9장(figures/),
              도킹 결과(docking/), BRICS 생성물(generated/), 타겟 선정 근거
skill/        screening-report/SKILL.md — 보고서 작성 지침
report/       final.docx (15쪽, 본문 11pt) · final.pdf
scripts/      계산 스크립트 02~16번
```

## 다시 만들어 보려면

```bash
git clone https://github.com/lee-chaeeuny/deep-learning-final
cd deep-learning-final
opencode                      # 저장소 루트에서 실행
```

OpenCode 안에서:

1. `/skills` → `screening-report` 가 보이는지 확인 (`opencode.json` 이 `./skill` 을 가리킨다)
2. `/models` → **Solar Pro 4**, variant **max**
3. 아래를 그대로 입력

```
skill/screening-report/SKILL.md 를 열고 그대로 수행해. experiment 폴더의 실제 결과 파일만
읽고, 필요한 파일이 없으면 생성을 중단하고 어떤 파일이 없는지 알려줘. 숫자는
experiment/tables/ 의 표를 그대로 옮기고 새로 계산하지 마. 그림은 experiment/figures/ 의
PNG 를 그대로 문서에 넣고 그림마다 상대경로를 밝혀. 본문 11pt, 12쪽 이하.
report/final.docx 로 저장해.
```

생성된 보고서는 다음으로 검사한다. 12개 항목이 나온다.

```bash
python scripts/16_audit_report.py report/final.docx
```

문장은 매번 달라지지만 **단계별 수와 후보 ID는 같게 나온다.**
빈 폴더에 clone 해 새 세션으로 돌린 결과도 같았다.

## 단계별 후보 수

| 단계 | 남은 수 | 통과율 |
| --- | ---: | ---: |
| ChEMBL 배포 파일 전체 | 2,897,819 | |
| 약물유사성 (Ro5 위반 ≤ 1) | 2,501,910 | 86.3% |
| ABL1 저해제와 유사도 상위 | 50,000 | 2.0% |
| 골격 다양성 확보 (골격당 2개) | 29,668 | 59.3% |
| 활성 예측 상위 + 기지 화합물 제외 | 100 | 0.3% |
| 수용해도 (logS ≥ −5.224) | 48 | 48.0% |
| ADMET 위반 ≤ 1 | 27 | 56.2% |
| 도킹 성공 | 27 | 100.0% |

BRICS 확장: 생성 300 → 수용해도 262 → ADMET 90 → 도킹 90.
새 골격 241종, 기존 후보와 골격 겹침 0.

## 쓴 모델

| 역할 | 모델 |
| --- | --- |
| 활성 예측 | ABL1 pChEMBL 회귀 (Morgan 지문 + 트리 앙상블) |
| 수용해도 | logS 회귀 (MAE 0.700 · R² 0.846) |
| ADMET | ADMET-AI 2.0.1 (DrugBank 승인약 백분위 기준) |
| 결합 강도 | GNINA v1.3.3 (CNN 재채점, CPU) |
| 구조 생성 | BRICS 조각 재조합 (RDKit) |

GPU 가 없어 REINVENT 대신 BRICS 를 썼고, GNINA 는 Docker 이미지(22GB) 대신
공식 정적 바이너리(1.9GB)에 CUDA 런타임을 보충해 CPU 로 돌렸다.
자세한 선정 이유는 `experiment/tables/models.csv` 에 있다.

## 한계

예측값이며 실험으로 확인한 결합력이 아니다.
affinity(낮을수록 선호)와 CNN pose score(높을수록 선호)는 방향이 반대이므로 합치지 않았다.
