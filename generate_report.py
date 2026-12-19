#!/usr/bin/env python3
"""ABL1 가상 스크리닝 기말 보고서 생성 (experiment 파일 기반)"""

from docx import Document
from docx.shared import Pt, Inches, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml.ns import qn
from docx.oxml import OxmlElement
import os

ROOT = "/Users/leechaeeun/dl_project"
REPORT_PATH = os.path.join(ROOT, "report/final.docx")
FIG_DIR = os.path.join(ROOT, "experiment/figures")

doc = Document()

# --- 기본 스타일: 본문 11pt ---
style = doc.styles['Normal']
style.font.name = '맑은 고딕'
style.font.size = Pt(11)
style.element.rPr.rFonts.set(qn('w:eastAsia'), '맑은 고딕')

# 여백 설정
for section in doc.sections:
    section.top_margin = Inches(1.0)
    section.bottom_margin = Inches(1.0)
    section.left_margin = Inches(1.0)
    section.right_margin = Inches(1.0)

def add_heading(text, level=1):
    h = doc.add_heading(text, level=level)
    for run in h.runs:
        run.font.name = '맑은 고딕'
        run.element.rPr.rFonts.set(qn('w:eastAsia'), '맑은 고딕')
    return h

def add_para(text, bold=False, italic=False, size=11):
    p = doc.add_paragraph()
    run = p.add_run(text)
    run.font.size = Pt(size)
    run.font.name = '맑은 고딕'
    run.element.rPr.rFonts.set(qn('w:eastAsia'), '맑은 고딕')
    run.bold = bold
    run.italic = italic
    return p

def add_figure(filename, caption, width_inches=5.5):
    """PNG 삽입 + 상대경로 캡션"""
    path = os.path.join(FIG_DIR, filename)
    if os.path.exists(path):
        p = doc.add_paragraph()
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        run = p.add_run()
        run.add_picture(path, width=Inches(width_inches))
        cap = doc.add_paragraph()
        cap.alignment = WD_ALIGN_PARAGRAPH.CENTER
        r = cap.add_run(f"[그림] {caption}")
        r.font.size = Pt(9)
        r.italic = True
        r.font.name = '맑은 고딕'
        r.element.rPr.rFonts.set(qn('w:eastAsia'), '맑은 고딕')
        # 상대경로 명시
        r2 = cap.add_run(f"  (source: experiment/figures/{filename})")
        r2.font.size = Pt(8)
        r2.italic = True
        r2.font.color.rgb = RGBColor(100, 100, 100)
        r2.font.name = '맑은 고딕'
        r2.element.rPr.rFonts.set(qn('w:eastAsia'), '맑은 고딕')
    else:
        add_para(f"[그림 누락] {filename} not found", italic=True)

def set_cell_font(cell, text, bold=False, size=9):
    cell.text = ""
    p = cell.paragraphs[0]
    run = p.add_run(str(text))
    run.font.size = Pt(size)
    run.font.name = '맑은 고딕'
    run.element.rPr.rFonts.set(qn('w:eastAsia'), '맑은 고딕')
    run.bold = bold

def add_table(headers, rows, col_widths=None):
    """표 추가 (headers: 리스트, rows: 리스트 of 리스트)"""
    table = doc.add_table(rows=1 + len(rows), cols=len(headers))
    table.style = 'Table Grid'
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    # 헤더
    for i, h in enumerate(headers):
        set_cell_font(table.rows[0].cells[i], h, bold=True, size=9)
        # 헤더 음영
        shd = OxmlElement('w:shd')
        shd.set(qn('w:fill'), 'D9E2F3')
        table.rows[0].cells[i]._tc.get_or_add_tcPr().append(shd)
    # 데이터
    for r, row in enumerate(rows):
        for c, val in enumerate(row):
            set_cell_font(table.rows[r+1].cells[c], val, size=9)
    return table

# ============================================================
# 제목
# ============================================================
title = doc.add_paragraph()
title.alignment = WD_ALIGN_PARAGRAPH.CENTER
r = title.add_run("ABL1(만성골수성백혈병) 가상 스크리닝 기말 보고서")
r.bold = True
r.font.size = Pt(16)
r.font.name = '맑은 고딕'
r.element.rPr.rFonts.set(qn('w:eastAsia'), '맑은 고딕')

subtitle = doc.add_paragraph()
subtitle.alignment = WD_ALIGN_PARAGRAPH.CENTER
r = subtitle.add_run("Virtual Screening Report for BCR-ABL1 Tyrosine Kinase")
r.font.size = Pt(11)
r.italic = True
r.font.name = '맑은 고딕'
r.element.rPr.rFonts.set(qn('w:eastAsia'), '맑은 고딕')

doc.add_paragraph()

# ============================================================
# 1. 질병 · 타겟 · 구조 선정
# ============================================================
add_heading("1. 질병 · 타겟 단백질 · 구조 선정", level=1)

add_para("1.1 질병: 만성골수성백혈병 (Chronic Myeloid Leukemia, CML)")
add_para(
    "9번과 22번 염색체의 상호 전좌 t(9;22)로 BCR::ABL1 융합 유전자가 생기고, "
    "여기서 만들어진 BCR-ABL1 단백질이 신호 없이도 항상 켜져 있는 티로신 인산화효소로 작동해 "
    "백혈구가 과다 증식한다. 단일 driver 유전자가 질병을 정의하는 드문 암이라 타겟이 명확하고, "
    "이매티닙(imatinib)이라는 승인 약이 있어 계산 결과를 견줄 기준자를 쓸 수 있다."
)
add_para("근거: https://medlineplus.gov/genetics/gene/abl1/ · https://www.uniprot.org/uniprotkb/P00519/entry")

add_para("1.2 타겟 단백질")
add_table(
    ["항목", "값"],
    [
        ["이름", "Tyrosine-protein kinase ABL1"],
        ["ChEMBL ID", "CHEMBL1862"],
        ["UniProt", "P00519"],
        ["생물종", "Homo sapiens"],
        ["조절 방향", "저해 (inhibition) — 항시 활성인 인산화효소 활성을 낮추는 방향"],
    ]
)
add_para("근거: https://www.uniprot.org/uniprotkb/P00519/entry")

add_para("1.3 구조 (PDB) — 2HYY")
add_table(
    ["항목", "값"],
    [
        ["PDB ID", "2HYY"],
        ["내용", "Human Abl kinase domain in complex with imatinib (STI571, Glivec)"],
        ["생물종", "Homo sapiens"],
        ["변이 수", "0 → wild type (야생형)"],
        ["실험 방법", "X-RAY DIFFRACTION"],
        ["해상도", "2.4 Å"],
        ["사슬", "A, B, C, D"],
        ["공결정 리간드", "STI (imatinib)"],
    ]
)
add_para(
    "wild type(야생형)은 변이가 없는 기준 형태를 말한다. 이 과제는 특정 내성 변이를 노리는 것이 "
    "아니므로 야생형 구조를 쓴다. 공결정 리간드가 이매티닙이어서, 결합 자리를 리간드의 실제 좌표로 "
    "정할 수 있고 재도킹 검증의 기준자로도 그대로 쓸 수 있다."
)
add_para("근거: https://www.rcsb.org/structure/2HYY")

add_para("1.4 검토했으나 쓰지 않은 구조")
add_table(
    ["PDB ID", "내용", "배제 이유"],
    [
        ["1IEP", "Crystal structure of the c-Abl kinase domain in complex with STI-571\n(생물종: Mus musculus · UniProt P00520 · 해상도 2.1 Å)",
         "생쥐 단백질이다. 사람 ABL1(P00519)이 아니라 생쥐 Abl1(P00520)이므로 사람 질병의 타겟 구조로 쓸 수 없다. 해상도가 2HYY보다 좋지만 종이 다르다."],
        ["3QRJ", "Human ABL1 kinase domain T315I mutant in complex with DCC-2036\n(생물종: Homo sapiens · UniProt P00519 · 해상도 1.82 Å)",
         "사람 단백질이지만 T315I 관문(gatekeeper) 변이체다. 변이형을 쓰려면 그 변이를 노린다는 근거가 따로 있어야 하는데 이번 과제에는 없다. 공결정 리간드도 이매티닙이 아닌 DCC-2036이라 재도킹 기준자로도 맞지 않다."],
    ]
)

add_para("1.5 구조 검증: 재도킹 (redock validation)")
add_para(
    "공결정 리간드(이매티닙)를 수용체에서 떼어내 같은 상자에 다시 도킹하고 원래 자세와의 RMSD를 쟀다 "
    "(교안 17장). RMSD가 2.0 Å 이하이면 이 상자와 설정으로 원래 자세를 되찾을 수 있다는 뜻이다."
)
add_table(
    ["항목", "값"],
    [
        ["PDB ID", "2HYY"],
        ["리간드", "STI (imatinib)"],
        ["GNINA 버전", "gnina v1.3.3 master:6fe1ce2 Built Jun 30 2026."],
        ["상위 자세 RMSD", "0.928 Å"],
        ["기준 RMSD", "2.0 Å"],
        ["통과 여부", "통과 (passed: true)"],
        ["상위 자세 affinity", "-13.1 kcal/mol"],
        ["상위 자세 CNN pose score", "0.9491"],
    ]
)
add_para("결과 파일: experiment/docking/redock_validation.json")

add_figure("fig4_docking.png", "도킹 결과 요약 — 후보 27개 / BRICS 90개", width_inches=5.0)

# ============================================================
# 2. 모델 선정
# ============================================================
add_heading("2. Virtual Screening 포함 모델 선정", level=1)

add_para(
    "계산 자원의 한계를 고려해 가장 가벼운 모델을 1차 거름망으로 두고, GPU가 필요한 작업은 "
    "공식 정적 바이너리와 CPU 런타임으로 대체했다. 아래 표의 '선정 이유' 열에 각 선택의 근거를 정리했다."
)

add_table(
    ["역할", "모델 / 방법", "입력", "출력", "단위", "좋은 방향", "성능 / 검증", "선정 이유"],
    [
        ["① 활성 예측",
         "ABL1 pChEMBL 회귀\n(Morgan 지문 + 트리 앙상블)",
         "SMILES → Morgan 지문",
         "pChEMBL 예측값",
         "pChEMBL\n(-log M)",
         "높을수록 좋음",
         "MAE 0.793",
         "GPU 없이 수백만 건을 훑어야 해 가장 가벼운 모델을 1차 거름망으로 두었다. 골격 분할에서 성능이 떨어지는 것을 확인해 순위 매기기 용도로만 쓰고 최종 판단에는 쓰지 않았다."],
        ["② 수용해도",
         "logS 회귀 모델",
         "SMILES",
         "logS 예측값",
         "log mol/L",
         "높을수록 좋음",
         "MAE 0.7 · R² 0.846\n평균 예측 대조군 MAE 1.89\n라벨 섞기 대조군 MAE 2.141",
         "범용 기준(logS ≥ -4)을 쓰면 승인약 이매티닙조차 탈락한다. 기지 ABL1 활성 화합물의 중앙값(logS -5.224)을 계열 기준선으로 바꿔 적용했다."],
        ["③ ADMET",
         "ADMET-AI\n(TDC 다중 과제)",
         "SMILES",
         "과제별 확률\n+ DrugBank 승인약 백분위",
         "확률 / 백분위",
         "백분위 낮을수록 좋음",
         "이매티닙 위반 수 2\n기지 활성 통과율(%) 59.7",
         "임의의 확률 0.5 대신 '승인약 중 위험 상위 10%'를 위반으로 정의해 실제 약과 같은 잣대로 걸렀다."],
        ["④ 결합 강도 (도킹)",
         "GNINA v1.3.3\n(CNN 재채점)",
         "수용체 PDB 2HYY\n+ 리간드 3D",
         "affinity,\nCNN pose score",
         "kcal/mol\n점수",
         "affinity 낮을수록\nCNN 높을수록",
         "재도킹 RMSD(Å) 0.928\n기준(Å) 2\n병렬 일치 오차 0.01",
         "Docker 이미지 22GB는 받을 수 없어 공식 정적 바이너리 1.9GB에 CUDA 런타임을 보충해 CPU로 돌렸다. GPU가 없어 --cnn fast를 썼다."],
        ["⑤ 구조 생성",
         "BRICS 조각 재조합\n(RDKit)",
         "도킹 상위 구조",
         "새 SMILES",
         "-",
         "-",
         "생성 수 300\n골격 종류 2\n기지 구조와 골격 겹침 0",
         "REINVENT는 학습에 GPU가 필요해 쓸 수 없었다. 실제 합성에서 흔히 끊고 잇는 결합만 끊는 BRICS로 대체해, 만들 수 있는 구조만 생성했다."],
    ]
)
add_para("출처: experiment/tables/models.csv")

# ============================================================
# 3. 단계별 후보 수 (기존 경로)
# ============================================================
add_heading("3. 단계별 후보 수 — 기존 경로", level=1)

add_para("ChEMBL 배포 파일에서 시작해 도킹 성공까지 8단계를 거쳤다. 각 단계의 남은 수는 아래 표와 같다.")

add_table(
    ["단계", "내용", "남은 수", "제거된 수", "통과율", "기준", "근거 파일"],
    [
        ["0", "ChEMBL 배포 파일 전체", "2,897,819", "-", "-", "교수님 배포 파일의 행 수", "experiment/counts.csv"],
        ["1", "약물유사성 선별\n(Ro5 위반 ≤ 1)", "2,501,910", "395,909", "86.3%", "Lipinski 규칙,\n구조 해석 실패·중복 제외 포함", "experiment/ro5_pass.csv"],
        ["2", "ABL1 저해제와\n유사도 상위", "50,000", "2,451,910", "2.0%", "기지 활성 200개에 대한\nTanimoto 최댓값", "experiment/counts.csv"],
        ["3", "골격 다양성 확보\n(골격당 2개)", "29,668", "20,332", "59.3%", "Bemis-Murcko 골격", "experiment/library_predictions_v2.csv"],
        ["4", "활성 예측 상위 +\n기지 화합물 제외", "100", "29,568", "0.3%", "ABL1 pChEMBL\n회귀 예측 상위", "library_top100_final.csv"],
        ["5", "수용해도 계열 기준선\n(logS ≥ -5.224)", "48", "52", "48.0%", "기지 ABL1 활성 화합물\n중앙값을 기준선으로", "solubility.csv"],
        ["6", "ADMET 위반 ≤ 1", "27", "21", "56.2%", "DrugBank 승인약 백분위\n90% 초과를 위반으로", "admet.csv"],
        ["7", "도킹 성공", "27", "0", "100.0%", "GNINA, 실패 0건", "docking/docking_results.csv"],
    ]
)
add_para("출처: experiment/tables/counts.csv")

add_figure("fig1_funnel.png", "가상 스크리닝_funnel — 8단계 진행", width_inches=5.0)

# ============================================================
# 4. 최종 후보 물질
# ============================================================
add_heading("4. 최종 후보 물질 (도킹 상위 27개 중 상위 10개)", level=1)

add_para(
    "도킹 성공 27개 중 결합 친화도(affinity, 낮을수록 선호) 기준 상위 10개다. "
    "affinity와 CNN pose score는 방향이 반대이므로 합치지 않고 각각 표로 보여준다."
)

add_para("4.1 Affinity 기준 상위 10개 (낮을수록 선호)")
add_table(
    ["순위", "ID", "best_affinity\n(kcal/mol)", "affinity_top_pose\n(kcal/mol)", "best_cnn_pose_score", "CNN score\n(top pose)", "n_modes", "소요시간\n(초)"],
    [
        ["1", "CHEMBL5820938", "-11.03", "-10.13", "0.9629", "0.9629", "5", "41.3"],
        ["2", "CHEMBL2335871", "-10.73", "-10.65", "0.9499", "0.9499", "5", "85.1"],
        ["3", "CHEMBL2335867", "-10.59", "-10.52", "0.9533", "0.9533", "5", "86.8"],
        ["4", "CHEMBL5907296", "-10.55", "-10.16", "0.8070", "0.8070", "5", "54.1"],
        ["5", "CHEMBL5995007", "-10.50", "-9.53", "0.9123", "0.9123", "5", "59.9"],
        ["6", "CHEMBL5832397", "-10.42", "-10.27", "0.8888", "0.8888", "5", "61.2"],
        ["7", "CHEMBL4297220", "-10.31", "-10.05", "0.5542", "0.5542", "5", "82.4"],
        ["8", "CHEMBL4112551", "-10.30", "-7.57", "0.5236", "0.5236", "5", "105.0"],
        ["9", "CHEMBL5909802", "-10.28", "-10.07", "0.7975", "0.7975", "5", "52.0"],
        ["10", "CHEMBL4217472", "-10.27", "-9.51", "0.6874", "0.6874", "5", "51.3"],
    ]
)
add_para("출처: experiment/docking/docking_results.csv")

add_figure("fig9_top_structures.png", "상위 6개 구조 (BRICS 6개 포함) — 골격 강조 · 무거운 원자 26~34개 · LE 병기", width_inches=5.5)

add_para("4.2 CNN pose score 기준 상위 (높을수록 선호)")
add_para(
    "CNN pose score는 결합 자세의 신뢰도를 나타낸다. affinity가 낮더라도 CNN score가 낮으면 "
    "자세가 불안정할 수 있으므로 두 지표를 함께 봐야 한다. 아래 표는 affinity 상위 10개 중 "
    "CNN score가 높은 순서다."
)
add_table(
    ["ID", "best_affinity", "best_cnn_pose_score", "CNN 방향 해석"],
    [
        ["CHEMBL5820938", "-11.03", "0.9629", "affinity 최상 + CNN 최상 → 가장 균형 잡힌 후보"],
        ["CHEMBL2335871", "-10.73", "0.9499", "affinity 2위 + CNN 2위"],
        ["CHEMBL2335867", "-10.59", "0.9533", "affinity 3위 + CNN 3위"],
        ["CHEMBL5995007", "-10.50", "0.9123", "affinity 5위, CNN도 0.9 이상"],
        ["CHEMBL5832397", "-10.42", "0.8888", "CNN 0.88 이상, 안정적 자세"],
        ["CHEMBL5907296", "-10.55", "0.8070", "affinity 4위, CNN 0.8 이상"],
        ["CHEMBL4217472", "-10.27", "0.6874", "CNN 0.68, 중간 수준"],
        ["CHEMBL5909802", "-10.28", "0.7975", "CNN 0.79, 중간 이상"],
        ["CHEMBL4206811", "-10.22", "0.7227", "affinity 12위, CNN 0.72"],
        ["CHEMBL4205589", "-9.78", "0.9315", "affinity는 18위지만 CNN 0.93으로 자세 신뢰도 높음"],
    ]
)
add_para("출처: experiment/docking/docking_results.csv")

add_figure("fig5_affinity_vs_cnn.png", "affinity vs CNN pose score — 두 지표 비교 (방향이 반대임에 주의)", width_inches=5.0)

# ============================================================
# 5. 분자 구조 탐색 범위 확장 (BRICS)
# ============================================================
add_heading("5. 분자 구조 탐색 범위 확장 — BRICS 조각 재조합", level=1)

add_para(
    "기존 경로는 ABL1 저해제와의 유사도 기준으로 후보를 골라, 결과적으로 한 계열에 치우친 구조가 "
    "많았다. 이를 보완하기 위해 도킹 상위 구조의 BRICS 조각을 재조합해 새로운 구조를 만들고, "
    "기존 후보와 같은 기준으로 다시 걸렀다."
)

add_para("5.1 BRICS 생성 개요")
add_table(
    ["항목", "값"],
    [
        ["방법", "BRICS 분해 후 재조합 (RDKit)"],
        ["목적", "스크리닝이 이매티닙 유사도 기준이어서 후보가 한 계열로 치우쳤다. ChEMBL 밖의 구조를 만들어 탐색 범위를 넓힌다."],
        ["부모 구조 출처", "experiment/docking/docking_results.csv"],
        ["부모 수 (n_parents)", "10"],
        ["부모 affinity 범위", "-11.03 ~ -10.27 kcal/mol"],
        ["조각 수 (n_fragments)", "28"],
        ["생성된 고유 구조 (n_built_unique)", "12,000"],
        ["유지된 수 (n_kept)", "300"],
        ["신규 골격 수 (n_new_scaffolds)", "241"],
        ["부모와 공유 골격 수", "0"],
        ["시드", "13"],
    ]
)
add_para("출처: experiment/generated/brics_summary.json")

add_para("5.2 BRICS 경로 단계별 후보 수")
add_table(
    ["단계", "내용", "남은 수", "제거된 수", "통과율", "기준", "근거 파일"],
    [
        ["B1", "BRICS 조각 재조합 생성", "300", "-", "-", "도킹 상위 구조를 분해·재조합", "generated/brics_candidates.csv"],
        ["B2", "수용해도 선별", "262", "38", "87.3%", "기존 후보와 같은 기준", "generated/solubility.csv"],
        ["B3", "ADMET 위반 ≤ 1", "90", "172", "34.4%", "기존 후보와 같은 기준", "generated/admet.csv"],
        ["B4", "도킹 성공", "90", "0", "100.0%", "기존 후보와 같은 설정", "docking/docking_results_brics.csv"],
    ]
)
add_para("출처: experiment/tables/counts_brics.csv")

add_para("5.3 필터 상세")
add_table(
    ["필터", "기준", "제거된 수"],
    [
        ["분자량 (MW)", "250.0 ~ 600.0 Da", "21"],
        ["Ro5 위반", "≤ 1", "0"],
        ["이미 있는 구조", "기존 라이브러리·후보와 중복 제외", "0"],
        ["골격 과다", "골격당 최대 2개 초과 제외", "101"],
    ]
)
add_para("출처: experiment/generated/brics_summary.json")

add_para(
    "BRICS는 흔히 쓰는 결합만 끊고 잇지만, 만들어진 분자의 합성 가능성과 활성은 보장되지 않는다. "
    "기존 후보와 같은 기준으로 다시 걸러야 한다."
)

add_figure("fig7_chemical_space.png", "t-SNE 화학 공간 — 기지 600 / 후보 27 / BRICS 90", width_inches=5.0)
add_figure("fig2_solubility.png", "수용해도 분포 — 후보 100 / BRICS 300", width_inches=5.0)
add_figure("fig3_admet.png", "ADMET 프로파일 — 후보 48 / BRICS 262", width_inches=5.0)

# ============================================================
# 6. 병렬 처리 비교
# ============================================================
add_heading("6. 도킹 병렬 처리 비교", level=1)

add_para(
    "12개 후보에 대해 직렬(worker 1)과 병렬(worker 2) 실행을 비교했다. "
    "속도만 빨라진 것은 성공이 아니며, 예측값이 같아야 한다."
)

add_table(
    ["항목", "값"],
    [
        ["후보 수 (n_candidates)", "12"],
        ["exhaustiveness", "8"],
        ["seed", "13"],
        ["CPU per worker", "1"],
        ["직렬: worker 수", "1"],
        ["직렬: wall 시간 (초)", "405.1"],
        ["직렬: peak RSS (MB)", "488.4"],
        ["직렬: 성공/실패", "12 / 0"],
        ["병렬: worker 수", "2"],
        ["병렬: wall 시간 (초)", "317.0"],
        ["병렬: peak RSS (MB)", "488.4"],
        ["병렬: 성공/실패", "12 / 0"],
        ["속도 향상 (speedup)", "1.278배"],
        ["병렬 효율", "63.9%"],
        ["허용 오차 (tolerance)", "0.01"],
        ["불일치 개수 (n_mismatched)", "0"],
        ["동일 ID 집합", "true"],
    ]
)
add_para(
    "이상적인 2배가 나오지 않는 이유는 3D 좌표 생성·파일 입출력·프로세스 시작처럼 병렬로 나눌 수 없는 부분이 있고, "
    "두 작업자가 같은 디스크와 메모리를 함께 쓰기 때문이다."
)
add_para("출처: experiment/docking/parallel_comparison.json")

add_figure("fig8_parallel.png", "직렬 vs 병렬 도킹 시간 비교 — 1.28배 속도 향상", width_inches=4.5)

# ============================================================
# 7. 활동도-도킹 상관관계
# ============================================================
add_heading("7. 활성도 예측과 도킹 결과의 관계", level=1)

add_para(
    "ABL1 pChEMBL 회귀 예측값(활성 예측)과 도킹 affinity 사이의 상관관계를 확인했다. "
    "n=27, r=0.30으로 약한 양의 상관관계가 있다."
)
add_para("출처: experiment/figures/fig6_activity_vs_docking.png (n=27, r=0.30)")
add_figure("fig6_activity_vs_docking.png", "활성도 예측값 vs 도킹 affinity — n=27, r=0.30", width_inches=5.0)

# ============================================================
# 부록: 산출 파일 목록
# ============================================================
add_heading("부록: 산출 파일 목록 (file manifest)", level=1)

add_para("주요 산출 파일의 행 수, 크기, SHA256 지문 앞 12자다.")
add_para("출처: experiment/tables/file_manifest.csv")

manifest_rows = [
    ["abl1_data_metadata.json", "-", "640 B", "307d9a82e806"],
    ["activity_metrics.json", "-", "686 B", "19891edf2736"],
    ["activity_scaffold_split.csv", "3,047", "331,184 B", "043420da3f31"],
    ["activity_test_pred.csv", "306", "36,347 B", "f26beb381508"],
    ["admet.csv", "27", "6,935 B", "f8bef9f8e649"],
    ["audit.csv", "29,668", "4,359,809 B", "a2e4d154325e"],
    ["counts.csv", "8", "252 B", "86201c2d026c"],
    ["docking/docking_results.csv", "27", "2,786 B", "f2f3ca1fa4c2"],
    ["docking/docking_results_brics.csv", "90", "9,262 B", "dacc31491457"],
    ["docking/redock_validation.json", "-", "2,253 B", "78b51a73064e"],
    ["docking/parallel_comparison.json", "-", "822 B", "149775f7b53d"],
    ["generated/brics_summary.json", "-", "1,104 B", "9395ebb18bd5"],
    ["generated/brics_candidates.csv", "300", "40,584 B", "1faada4f9295"],
    ["library_top100_final.csv", "100", "20,394 B", "1793ca30521d"],
    ["library_predictions.csv", "29,668", "4,402,721 B", "4438223f83c4"],
    ["solubility.csv", "48", "10,190 B", "b649f7fc0bd5"],
    ["target_selection.md", "-", "3,095 B", "03c0027a2317"],
]
add_table(
    ["파일", "행 수", "크기", "SHA256 앞 12자"],
    manifest_rows
)

# ============================================================
# 저장
# ============================================================
doc.save(REPORT_PATH)
print(f"저장 완료: {REPORT_PATH}")
