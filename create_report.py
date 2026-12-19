#!/usr/bin/env python3
"""ABL1 가상 스크리닝 기말 보고서 생성 (SKILL.md 준수, 12쪽 이하 목표)"""

from docx import Document
from docx.shared import Pt, Inches, Cm, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml.ns import qn
from docx.oxml import OxmlElement
import os

BASE = "/Users/leechaeeun/dl_project"
EXPERIMENT = os.path.join(BASE, "experiment")
REPORT_DIR = os.path.join(BASE, "report")
FIGURES = os.path.join(EXPERIMENT, "figures")

doc = Document()

# ---- 스타일: 본문 11pt 고정 ----
style = doc.styles["Normal"]
style.font.name = "맑은 고딕"
style.font.size = Pt(11)
style.paragraph_format.space_after = Pt(4)
style.paragraph_format.line_spacing = 1.10

def add_table(doc, headers, rows, col_widths=None):
    table = doc.add_table(rows=1 + len(rows), cols=len(headers))
    table.style = "Table Grid"
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    hdr = table.rows[0].cells
    for i, h in enumerate(headers):
        hdr[i].text = h
        for p in hdr[i].paragraphs:
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            for run in p.runs:
                run.bold = True
                run.font.size = Pt(10)
    for ri, row in enumerate(rows):
        cells = table.rows[ri + 1].cells
        for ci, val in enumerate(row):
            cells[ci].text = str(val)
            for p in cells[ci].paragraphs:
                for run in p.runs:
                    run.font.size = Pt(10)
    if col_widths:
        for i, w in enumerate(col_widths):
            for row in table.rows:
                row.cells[i].width = Cm(w)
    return table

def add_image(doc, path, caption, width_inches=3.8):
    if os.path.exists(path):
        p = doc.add_paragraph()
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        run = p.add_run()
        run.add_picture(path, width=Inches(width_inches))
        cap = doc.add_paragraph(caption)
        cap.alignment = WD_ALIGN_PARAGRAPH.CENTER
        for run in cap.runs:
            run.font.size = Pt(9)
            run.italic = True
    else:
        doc.add_paragraph(f"[그림 없음: {path}]")

# ==================== 표지 ====================
doc.add_paragraph()
title = doc.add_paragraph()
title.alignment = WD_ALIGN_PARAGRAPH.CENTER
run = title.add_run("ABL1(만성골수성백혈병) 가상 스크리닝 기말 보고서")
run.bold = True
run.font.size = Pt(15)
doc.add_paragraph()

meta = doc.add_paragraph()
meta.alignment = WD_ALIGN_PARAGRAPH.CENTER
meta.add_run(
    "질병: 만성골수성백혈병(CML) / 타겟: ABL1 티로신 인산화효소 (CHEMBL1862, UniProt P00519)\n"
    "수용체 구조: PDB 2HYY (wild type, X-RAY, 2.4 Å) / 도킹: GNINA v1.3.3 (CPU)\n"
    "구조 생성: BRICS (RDKit)"
).font.size = Pt(10)
doc.add_paragraph()

# ==================== 1. 질병과 타겟 단백질 선정 ====================
doc.add_heading("1. 질병과 타겟 단백질 선정", level=1)

doc.add_paragraph(
    "만성골수성백혈병(CML)은 t(9;22) 전좌로 BCR::ABL1 융합 유전자가 생기고, BCR-ABL1 단백질이 "
    "항시 활성인 티로신 인산화효소로 작동해 백혈구가 과다 증식하는 질환이다. 단일 driver 유전자가 "
    "질병을 정의하는 드문 암이라 타겟이 명확하고, 승인 약 이매티닙이 있어 계산 결과를 견줄 기준자를 "
    "쓸 수 있어 이 질병을 골랐다(근거: https://medlineplus.gov/genetics/gene/abl1/)."
)

doc.add_heading("1.1 선택한 구조와 검증", level=2)
doc.add_paragraph(
    "PDB 2HYY — Human Abl kinase domain + imatinib (wild type, 해상도 2.4 Å). "
    "야생형을 쓴 이유는 특정 내성 변이를 노리는 과제가 아니기 때문이다. "
    "공결정 리간드가 이매티닙이어서 결합 자리를 리간드 실제 좌표로 정할 수 있고 재도킹 기준자로도 쓴다 "
    "(근거: https://www.rcsb.org/structure/2HYY)."
)

doc.add_paragraph(
    "검토했으나 배제한 구조: (1) 1IEP — 생쥐(Mus musculus, P00520) 단백질이라 사람 타겟으로 부적합. "
    "(2) 3QRJ — 사람 T315I 관문 변이체, 과제 목적에 맞지 않고 공결정 리간드도 DCC-2036이라 기준자로 부적합 "
    "(근거: https://www.rcsb.org/structure/1IEP, https://www.rcsb.org/structure/3QRJ)."
)

doc.add_paragraph(
    "재도킹 검증: 공결정 리간드(이매티닙)를 떼어내 동일 상자에 재도킹. "
    "top/best pose RMSD 0.928 Å (기준 2.0 Å 이하) → 통과. "
    "top pose affinity -13.1 kcal/mol, CNN pose score 0.9491 "
    "(근거: experiment/docking/redock_validation.json)."
)

# ==================== 2. 가상 스크리닝 파이프라인 ====================
doc.add_heading("2. 가상 스크리닝 파이프라인", level=1)

doc.add_paragraph(
    "ChEMBL 배포 파일 2,897,819행에서 약물유사성·유사도·골격 다양성·활성 예측·수용해도·ADMET·도킹의 "
    "7단계를 거쳐 최종 27개 후보를 도출했다."
)

add_table(doc,
    ["단계", "내용", "남은 수", "제거", "통과율", "기준"],
    [
        ["0", "ChEMBL 배포 파일 전체", "2,897,819", "—", "—", "배포 파일 행 수"],
        ["1", "Ro5 위반 ≤ 1 (약물유사성)", "2,501,910", "395,909", "86.3%", "Lipinski 규칙"],
        ["2", "ABL1 저해제 유사도 상위", "50,000", "2,451,910", "2.0%", "Tanimoto 최댓값 (기지 200개)"],
        ["3", "골격당 2개 (다양성)", "29,668", "20,332", "59.3%", "Bemis-Murcko 골격"],
        ["4", "활성 예측 상위 + 기지 제외", "100", "29,568", "0.3%", "pChEMBL 회귀 예측"],
        ["5", "logS ≥ -5.224 (계열 기준선)", "48", "52", "48.0%", "기지 ABL1 활성 중앙값"],
        ["6", "ADMET 위반 ≤ 1", "27", "21", "56.2%", "DrugBank 승인약 상위 10%"],
        ["7", "도킹 성공", "27", "0", "100.0%", "GNINA, 실패 0건"],
    ],
    col_widths=[0.8, 3.5, 1.4, 1.2, 1.2, 4.5]
)
doc.add_paragraph("근거: experiment/counts.csv, experiment/tables/counts.csv")

add_image(doc, os.path.join(FIGURES, "fig1_funnel.png"),
    "그림 1. 가상 스크리닝 파이프라인 (experiment/figures/fig1_funnel.png)")

# ==================== 3. 모델 선정 ====================
doc.add_heading("3. 사용한 모델", level=1)

doc.add_paragraph(
    "GPU 없이 돌릴 수 있는 가장 가벼운 모델을 1차 거름망으로 쓰고, 결합 강도 평가에는 공식 정적 바이너리 "
    "GNINA를 CPU로 돌렸다. REINVENT는 GPU 학습이 필요해 RDKit BRICS로 대체했다."
)

add_table(doc,
    ["역할", "모델 / 방법", "입력 → 출력", "단위 / 방향", "성능 / 검증", "선정 이유"],
    [
        ["① 활성 예측",
         "ABL1 pChEMBL 회귀\n(Morgan 지문 + 트리 앙상블)",
         "SMILES → pChEMBL",
         "pChEMBL (-log M)\n높을수록 좋음",
         "MAE 0.793",
         "GPU 없이 수백만 건을 훑어야 해 가장 가벼운 모델을 1차 거름망으로 사용. 골격 분할 성능 저하로 순위 매기기 용도로만 사용."],
        ["② 수용해도",
         "logS 회귀 모델",
         "SMILES → logS",
         "log mol/L\n높을수록 좋음",
         "MAE 0.7, R² 0.846\n대조군 MAE: 평균 1.89, 라벨섞기 2.141",
         "범용 기준(logS≥-4)은 이매티닙도 탈락시킴. 기지 ABL1 활성 중앙값(-5.224)을 계열 기준선으로 적용."],
        ["③ ADMET",
         "ADMET-AI (TDC 다중과제)",
         "SMILES → 확률+백분위",
         "백분위\n낮을수록 좋음",
         "이매티닙 위반 2건\n기지 활성 통과율 59.7%",
         "임의 확률 0.5 대신 '승인약 위험 상위 10%'를 위반으로 정의해 실제 약과 같은 잣대로 평가."],
        ["④ 결합 강도",
         "GNINA v1.3.3 (CNN 재채점)",
         "PDB 2HYY + 리간드 3D\n→ affinity, CNN score",
         "kcal/mol, 점수\naffinity↓ · CNN↑",
         "재도킹 RMSD 0.928 Å\n병렬 일치 오차 0.01",
         "Docker 22GB 불가 → 정적 바이너리 1.9GB + CUDA 런타임, CPU. GPU 없어 --cnn fast 사용."],
        ["⑤ 구조 생성",
         "BRICS 조각 재조합 (RDKit)",
         "도킹 상위 구조 → 새 SMILES",
         "-",
         "생성 300 · 골격 2종\n기지 골격 겹침 0",
         "REINVENT는 GPU 학습 필요 → 사용 불가. 실제 합성에서 흔한 결합만 끊는 BRICS로 대체."],
    ],
    col_widths=[1.3, 2.5, 2.3, 1.7, 2.3, 3.5]
)

p = doc.add_paragraph()
run = p.add_run("주의: ")
run.bold = True
run.font.size = Pt(11)
p.add_run(
    "affinity(낮을수록 선호)와 CNN pose score(높을수록 선호)는 방향이 반대이므로 합치지 않는다 "
    "(experiment/docking/redock_validation.json)."
).font.size = Pt(11)

# ==================== 4. 최종 후보 물질 ====================
doc.add_heading("4. 최종 후보 물질", level=1)

doc.add_paragraph(
    "도킹 결과 27개 후보 중 affinity 상위 10개를 표로 옮긴다(전체 27개는 부록 참조). "
    "affinity가 가장 낮은 CHEMBL5820938(-11.03 kcal/mol)과 CNN pose score가 가장 높은 "
    "CHEMBL2289492(0.9681)를 함께 주목한다."
)

add_table(doc,
    ["ID", "best_affinity\n(kcal/mol)", "affinity\ntop_pose", "best_cnn\npose_score", "cnn_affinity\ntop_pose"],
    [
        ["CHEMBL5820938", "-11.03", "-10.13", "0.9629", "7.531"],
        ["CHEMBL2335871", "-10.73", "-10.65", "0.9499", "8.163"],
        ["CHEMBL2335867", "-10.59", "-10.52", "0.9533", "8.316"],
        ["CHEMBL5907296", "-10.55", "-10.16", "0.807", "7.555"],
        ["CHEMBL5995007", "-10.5", "-9.53", "0.9123", "7.242"],
        ["CHEMBL5832397", "-10.42", "-10.27", "0.8888", "7.695"],
        ["CHEMBL4297220", "-10.31", "-10.05", "0.5542", "7.465"],
        ["CHEMBL4112551", "-10.3", "-7.57", "0.5236", "6.652"],
        ["CHEMBL5909802", "-10.28", "-10.07", "0.7975", "7.293"],
        ["CHEMBL4217472", "-10.27", "-9.51", "0.6874", "7.39"],
    ],
    col_widths=[3.0, 2.0, 2.0, 2.0, 2.0]
)
doc.add_paragraph("근거: experiment/docking/docking_results.csv")

add_image(doc, os.path.join(FIGURES, "fig9_top_structures.png"),
    "그림 2. 상위 6개 후보 구조 (BRICS 6개 포함). 골격 강조, 무거운 원자 26~34개, LE 병기 "
    "(experiment/figures/fig9_top_structures.png)")

# ==================== 5. BRICS 구조 생성 ====================
doc.add_heading("5. 분자 구조 탐색 범위 확장: BRICS", level=1)

doc.add_paragraph(
    "스크리닝이 이매티닙 유사도 기준이어서 후보가 한 계열로 치우쳤다. ChEMBL 밖 구조를 만들어 탐색 범위를 "
    "넓히기 위해 도킹 상위 10개 구조를 RDKit으로 분해·재조합하는 BRICS를 썼다."
)

add_table(doc,
    ["항목", "값"],
    [
        ["방법 / 목적", "BRICS 분해 후 재조합 (RDKit) — 이매티닙 유사도로 치우친 후보 보완, ChEMBL 밖 구조 생성"],
        ["부모 구조", "docking_results.csv 상위 10개 (affinity 범위 -11.03 ~ -10.27 kcal/mol)"],
        ["조각 / 생성", "28개 조각 → 고유 구조 12,000개 생성"],
        ["필터", "분자량 250~600, Ro5 위반 ≤ 1, 최대 깊이 2, 신규성 비교 (abl1_bioactivity, chembl_37, library_top100_final), 골격당 최대 2"],
        ["결과", "300개 유지, 신규 골격 241개, 부모와 골격 겹침 0, seed 13"],
    ],
    col_widths=[3.5, 12]
)
doc.add_paragraph("근거: experiment/generated/brics_summary.json")
doc.add_paragraph(
    "한계: BRICS는 흔히 쓰는 결합만 끊고 잇지만, 만들어진 분자의 합성 가능성과 활성은 보장되지 않는다. "
    "기존 후보와 같은 기준으로 다시 걸렀다."
)

add_table(doc,
    ["단계", "내용", "남은 수", "제거", "통과율", "근거"],
    [
        ["B1", "BRICS 재조합 생성", "300", "—", "—", "generated/brics_candidates.csv"],
        ["B2", "수용해도 선별", "262", "38", "87.3%", "generated/solubility.csv"],
        ["B3", "ADMET 위반 ≤ 1", "90", "172", "34.4%", "generated/admet.csv"],
        ["B4", "도킹 성공", "90", "0", "100.0%", "docking/docking_results_brics.csv"],
    ],
    col_widths=[0.8, 3.0, 1.2, 1.0, 1.2, 4.5]
)

add_image(doc, os.path.join(FIGURES, "fig7_chemical_space.png"),
    "그림 3. t-SNE 화학 공간: 기지 600개, 기존 후보 27개, BRICS 90개 "
    "(experiment/figures/fig7_chemical_space.png)")

# ==================== 6. 수용해도·ADMET·도킹 ====================
doc.add_heading("6. 수용해도, ADMET, 도킹 결과", level=1)

doc.add_paragraph(
    "수용해도는 범용 기준(logS ≥ -4) 대신 기지 ABL1 활성 중앙값(logS -5.224)을 계열 기준선으로 썼다 "
    "(이매티닙도 이 기준으로 통과). ADMET는 DrugBank 승인약 백분위 90% 초과를 위반으로 정의했다."
)

add_image(doc, os.path.join(FIGURES, "fig2_solubility.png"),
    "그림 4. 수용해도 분포: 후보 100 / BRICS 300 (experiment/figures/fig2_solubility.png)")
add_image(doc, os.path.join(FIGURES, "fig3_admet.png"),
    "그림 5. ADMET 결과: 후보 48 / BRICS 262 (experiment/figures/fig3_admet.png)")

doc.add_paragraph(
    "affinity와 CNN pose score는 방향이 반대이므로 합치지 않는다(fig5). "
    "도킹 결과 후보 27개, BRICS 90개 모두 성공(실패 0건)했다(fig4)."
)

add_image(doc, os.path.join(FIGURES, "fig5_affinity_vs_cnn.png"),
    "그림 6. affinity vs CNN pose score (실험/실험 아님 주의) (experiment/figures/fig5_affinity_vs_cnn.png)")
add_image(doc, os.path.join(FIGURES, "fig4_docking.png"),
    "그림 7. 도킹 결과: 후보 27 / BRICS 90 (experiment/figures/fig4_docking.png)")

doc.add_paragraph(
    "예측 활성과 도킹 점수의 관계: n=27, r=0.30으로 약한 양의 상관. "
    "활성이 높다고 도킹 점수가 반드시 높지는 않다."
)
add_image(doc, os.path.join(FIGURES, "fig6_activity_vs_docking.png"),
    "그림 8. 활성 vs 도킹 (n=27, r=0.30) (experiment/figures/fig6_activity_vs_docking.png)")

# ==================== 7. 병렬 도킹 성능 ====================
doc.add_heading("7. 병렬 도킹 성능", level=1)

doc.add_paragraph(
    "GNINA 도킹을 직렬(worker 1)과 병렬(worker 2)로 비교. "
    "이상적 2배가 안 되는 이유는 3D 좌표 생성·파일 입출력·프로세스 시작 등 병렬화 불가 부분과 "
    "두 작업자가 디스크·메모리를 공유하기 때문이다."
)

add_table(doc,
    ["항목", "직렬 (worker 1)", "병렬 (worker 2)"],
    [
        ["벽시계 시간 (초)", "405.1", "317.0"],
        ["최대 RSS (MB)", "488.4", "488.4"],
        ["성공 / 실패", "12 / 0", "12 / 0"],
        ["속도 향상", "—", "1.278배 (효율 63.9%)"],
        ["불일치", "—", "0건 (동일 ID 집합)"],
    ],
    col_widths=[3.5, 4, 4]
)
doc.add_paragraph("근거: experiment/docking/parallel_comparison.json (n=12, exhaustiveness=8, seed=13)")

add_image(doc, os.path.join(FIGURES, "fig8_parallel.png"),
    "그림 9. 직렬·병렬 도킹 비교: 1.28배 (experiment/figures/fig8_parallel.png)")

doc.add_paragraph(
    "속도만 빨라진 것은 성공이 아니며 예측값이 같아야 한다. 이 비교에서 불일치 0건, 동일 ID 집합 확인."
)

# ==================== 8. 결론 ====================
doc.add_heading("8. 결론", level=1)

doc.add_paragraph(
    "CML의 driver 타겟 ABL1 야생형(PDB 2HYY)을 대상으로 가상 스크리닝을 수행했다. "
    "재도킹 RMSD 0.928 Å로 도킹 환경을 검증했고, 2,897,819개 ChEMBL 화합물에서 7단계를 거쳐 "
    "최종 27개 후보를 도출했다. 계산 자원 제한으로 GPU 없이 CPU로 돌릴 수 있는 모델을 선택했고, "
    "REINVENT 대신 RDKit BRICS로 300개 신규 구조를 생성해 90개 도킹 성공 후보를 추가 확보했다."
)

p = doc.add_paragraph()
run = p.add_run("한계: ")
run.bold = True
p.add_run(
    "예측은 실험 증명이 아니다. 결합 점수를 실제 결합력이나 약효로 해석할 수 없다. "
    "BRICS로 생성된 분자의 합성 가능성과 활성은 보장되지 않는다."
)

# ==================== 부록 ====================
doc.add_heading("부록 A. 도킹 결과 전체 (27개)", level=1)

docking_rows = [
    ["CHEMBL5820938", "-11.03", "-10.13", "0.9629", "7.531"],
    ["CHEMBL2335871", "-10.73", "-10.65", "0.9499", "8.163"],
    ["CHEMBL2335867", "-10.59", "-10.52", "0.9533", "8.316"],
    ["CHEMBL5907296", "-10.55", "-10.16", "0.807", "7.555"],
    ["CHEMBL5995007", "-10.5", "-9.53", "0.9123", "7.242"],
    ["CHEMBL5832397", "-10.42", "-10.27", "0.8888", "7.695"],
    ["CHEMBL4297220", "-10.31", "-10.05", "0.5542", "7.465"],
    ["CHEMBL4112551", "-10.3", "-7.57", "0.5236", "6.652"],
    ["CHEMBL5909802", "-10.28", "-10.07", "0.7975", "7.293"],
    ["CHEMBL4217472", "-10.27", "-9.51", "0.6874", "7.39"],
    ["CHEMBL4206811", "-10.22", "-8.6", "0.7227", "6.739"],
    ["CHEMBL2289492", "-10.07", "-9.74", "0.9681", "7.304"],
    ["CHEMBL5201070", "-10.07", "-9.3", "0.7333", "7.318"],
    ["CHEMBL4860931", "-9.93", "-9.93", "0.8398", "6.476"],
    ["CHEMBL5950926", "-9.9", "-8.95", "0.8958", "6.777"],
    ["CHEMBL4475341", "-9.79", "-9.34", "0.9236", "6.218"],
    ["CHEMBL4205589", "-9.78", "-9.21", "0.9315", "7.35"],
    ["CHEMBL4206576", "-9.66", "-7.68", "0.7603", "6.158"],
    ["CHEMBL4902200", "-9.61", "-9.61", "0.6855", "6.504"],
    ["CHEMBL325589", "-9.38", "-9.24", "0.447", "7.512"],
    ["CHEMBL3694400", "-9.31", "-6.95", "0.807", "6.12"],
    ["CHEMBL3403742", "-9.25", "-8.74", "0.8315", "7.164"],
    ["CHEMBL104779", "-9.22", "-9.2", "0.302", "7.346"],
    ["CHEMBL1824537", "-9.04", "-8.25", "0.7216", "7.285"],
    ["CHEMBL4787396", "-8.94", "-6.5", "0.7649", "6.34"],
    ["CHEMBL4078780", "-8.84", "-8.84", "0.9532", "6.084"],
    ["CHEMBL3360343", "-8.76", "-8.74", "0.7419", "6.646"],
]

add_table(doc,
    ["ID", "best_affinity\n(kcal/mol)", "affinity\ntop_pose", "best_cnn\npose_score", "cnn_affinity\ntop_pose"],
    docking_rows,
    col_widths=[3.5, 2.0, 2.0, 2.0, 2.0]
)

doc.add_heading("부록 B. 주요 산출 파일", level=1)

manifest_rows = [
    ["audit.csv", "29,668", "4,359,809", "a2e4d154325e", "골격별 대표 29,668개"],
    ["counts.csv", "8", "252", "86201c2d026c", "단계별 후보 수"],
    ["docking_results.csv", "27", "2,786", "f2f3ca1fa4c2", "도킹 결과 (기존 경로)"],
    ["docking_results_brics.csv", "90", "9,262", "dacc31491457", "도킹 결과 (BRICS 경로)"],
    ["redock_validation.json", "—", "2,253", "78b51a73064e", "재도킹 RMSD 0.928 Å"],
    ["parallel_comparison.json", "—", "822", "149775f7b53d", "직렬·병렬 비교 1.278배"],
    ["brics_summary.json", "—", "1,104", "9395ebb18bd5", "BRICS 생성 요약"],
    ["target_selection.md", "—", "3,095", "03c0027a2317", "질병·타겟·PDB 선정 근거"],
]

add_table(doc,
    ["파일", "행 수", "크기(바이트)", "sha256 앞 12자", "설명"],
    manifest_rows,
    col_widths=[3.0, 1.5, 2.0, 2.0, 5.0]
)

# ---- 저장 ----
os.makedirs(REPORT_DIR, exist_ok=True)
out_path = os.path.join(REPORT_DIR, "final.docx")
doc.save(out_path)
print(f"저장 완료: {out_path}")
print(f"파일 크기: {os.path.getsize(out_path)} 바이트")
