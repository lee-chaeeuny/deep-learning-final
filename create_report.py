#!/usr/bin/env python3
"""ABL1 가상 스크리닝 기말 보고서 생성"""

from docx import Document
from docx.shared import Pt, Inches, Cm, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml.ns import qn
from docx.oxml import OxmlElement
import os

BASE = "/Users/leechaeeun/dl_project"
FIG_DIR = os.path.join(BASE, "experiment/figures")
REPORT_PATH = os.path.join(BASE, "report/final.docx")

doc = Document()

# === 스타일 설정: 본문 11pt ===
style = doc.styles["Normal"]
style.font.size = Pt(11)
style.font.name = "Calibri"
style.paragraph_format.space_after = Pt(6)
style.paragraph_format.line_spacing = 1.15

# 헤딩 스타일도 조정
for i in range(1, 4):
    heading_style = doc.styles[f"Heading {i}"]
    heading_style.font.name = "Calibri"
    if i == 1:
        heading_style.font.size = Pt(16)
        heading_style.font.bold = True
    elif i == 2:
        heading_style.font.size = Pt(13)
        heading_style.font.bold = True
    elif i == 3:
        heading_style.font.size = Pt(11.5)
        heading_style.font.bold = True

# 페이지 여백 설정 (A4)
for section in doc.sections:
    section.page_width = Cm(21.0)
    section.page_height = Cm(29.7)
    section.top_margin = Cm(2.0)
    section.bottom_margin = Cm(2.0)
    section.left_margin = Cm(2.5)
    section.right_margin = Cm(2.5)

# === 헬퍼 함수 ===
def add_para(text, style_name="Normal", bold=False, italic=False, size=None):
    p = doc.add_paragraph(style=style_name)
    run = p.add_run(text)
    run.bold = bold
    run.italic = italic
    if size:
        run.font.size = Pt(size)
    return p

def add_table(headers, rows, col_widths=None):
    table = doc.add_table(rows=1 + len(rows), cols=len(headers))
    table.style = "Table Grid"
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    # 헤더
    hdr_cells = table.rows[0].cells
    for i, h in enumerate(headers):
        hdr_cells[i].text = h
        for p in hdr_cells[i].paragraphs:
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            for run in p.runs:
                run.bold = True
                run.font.size = Pt(11)
    # 데이터
    for r, row in enumerate(rows):
        row_cells = table.rows[r + 1].cells
        for c, val in enumerate(row):
            row_cells[c].text = str(val)
            for p in row_cells[c].paragraphs:
                for run in p.runs:
                    run.font.size = Pt(11)
    doc.add_paragraph()
    return table

def add_figure(filename, caption, width_inches=5.5):
    """PNG 삽입 + 캡션"""
    path = os.path.join(FIG_DIR, filename)
    if os.path.exists(path):
        p = doc.add_paragraph()
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        run = p.add_run()
        run.add_picture(path, width=Inches(width_inches))
        cap = doc.add_paragraph()
        cap.alignment = WD_ALIGN_PARAGRAPH.CENTER
        cap_run = cap.add_run(caption)
        cap_run.italic = True
        cap_run.font.size = Pt(11)
        # 상대경로 명시
        rel = doc.add_paragraph()
        rel.alignment = WD_ALIGN_PARAGRAPH.CENTER
        rel_run = rel.add_run(f"[출처: experiment/figures/{filename}]")
        rel_run.font.size = Pt(11)
        rel_run.italic = True
        doc.add_paragraph()

# ============================================================
# 문서 시작
# ============================================================

# 제목
title = doc.add_paragraph()
title.alignment = WD_ALIGN_PARAGRAPH.CENTER
title_run = title.add_run("ABL1 만성골수성백혈병 가상 스크리닝 기말 보고서")
title_run.bold = True
title_run.font.size = Pt(16)

subtitle = doc.add_paragraph()
subtitle.alignment = WD_ALIGN_PARAGRAPH.CENTER
sub_run = subtitle.add_run("Virtual Screening for ABL1 Inhibitors in Chronic Myeloid Leukemia")
sub_run.italic = True
sub_run.font.size = Pt(11)

doc.add_paragraph()

# 메타데이터 줄
meta = doc.add_paragraph()
meta.alignment = WD_ALIGN_PARAGRAPH.CENTER
meta_run = meta.add_run("PDB: 2HYY (wild type, Human Abl kinase domain)  |  도킹: GNINA v1.3.3  |  BRICS 재조합: RDKit")
meta_run.font.size = Pt(11)

doc.add_paragraph()

# ============================================================
# 1. 질병과 타겟 단백질 선정
# ============================================================
doc.add_heading("1. 질병·타겟 단백질·구조 선정 근거", level=1)

doc.add_heading("1.1 질병: 만성골수성백혈병 (CML)", level=2)
add_para(
    "만성골수성백혈병(chronic myeloid leukemia, CML)은 9번과 22번 염색체의 상호 전좌 t(9;22)로 "
    "BCR::ABL1 융합 유전자가 생기고, 여기서 만들어진 BCR-ABL1 단백질이 신호 없이도 항상 켜져 있는 "
    "티로신 인산화효소로 작동해 백혈구가 과다 증식하는 질환이다. 단일 driver 유전자가 질병을 정의하는 "
    "드문 암이라 타겟이 명확하고, 이매티닙(imatinib)이라는 승인 약이 있어 계산 결과를 견줄 기준자를 쓸 수 있어 "
    "이 과제의 질병으로 선택했다."
)
add_para("근거: https://medlineplus.gov/genetics/gene/abl1/")
add_para("근거: https://www.uniprot.org/uniprotkb/P00519/entry")

doc.add_heading("1.2 타겟 단백질: Tyrosine-protein kinase ABL1", level=2)
add_table(
    ["항목", "값"],
    [
        ["이름", "Tyrosine-protein kinase ABL1"],
        ["ChEMBL ID", "CHEMBL1862"],
        ["UniProt", "P00519"],
        ["생물종", "Homo sapiens"],
        ["조절 방향", "저해 (inhibition). 항시 활성인 인산화효소 활성을 낮추는 방향"],
    ]
)
add_para("근거: https://www.uniprot.org/uniprotkb/P00519/entry")

doc.add_heading("1.3 선정 구조: PDB 2HYY", level=2)
add_para(
    "2HYY — Human Abl kinase domain in complex with imatinib (STI571, Glivec). "
    "생물종은 Homo sapiens, 변이 수 0개로 wild type(야생형)이며, 실험 방법은 X-RAY DIFFRACTION, "
    "해상도는 2.4 Å이다. 사슬은 A, B, C, D 네 개이고 공결정 리간드는 STI(이매티닙)이다. "
    "Wild type은 변이가 없는 기준 형태를 말한다. 이 과제는 특정 내성 변이를 노리는 것이 아니므로 "
    "야생형 구조를 쓴다. 공결정 리간드가 이매티닙이어서 결합 자리를 리간드의 실제 좌표로 정할 수 있고 "
    "재도킹 검증의 기준자로도 그대로 쓸 수 있다."
)
add_table(
    ["항목", "값"],
    [
        ["PDB ID", "2HYY"],
        ["생물종", "Homo sapiens"],
        ["변이 수", "0 → wild type"],
        ["실험 방법", "X-RAY DIFFRACTION"],
        ["해상도", "2.4 Å"],
        ["사슬", "A, B, C, D"],
        ["공결정 리간드", "STI (imatinib)"],
        ["UniProt", "P00519"],
    ]
)
add_para("근거: https://www.rcsb.org/structure/2HYY")

doc.add_heading("1.4 검토했으나 쓰지 않은 구조", level=2)

add_para("1IEP — Crystal structure of the c-Abl kinase domain in complex with STI-571", bold=True)
add_para(
    "생물종 Mus musculus · UniProt P00520 · 해상도 2.1 Å. "
    "쓰지 않은 이유: 생쥐 단백질이다. 사람 ABL1(P00519)이 아니라 생쥐 Abl1(P00520)이므로 "
    "사람 질병의 타겟 구조로 쓸 수 없다. 해상도가 2HYY보다 좋지만 종이 다르다."
)
add_para("근거: https://www.rcsb.org/structure/1IEP")

add_para("3QRJ — Human ABL1 kinase domain T315I mutant in complex with DCC-2036", bold=True)
add_para(
    "생물종 Homo sapiens · UniProt P00519 · 해상도 1.82 Å. "
    "쓰지 않은 이유: 사람 단백질이지만 T315I 관문(gatekeeper) 변이체다. 변이형을 쓰려면 "
    "그 변이를 노린다는 근거가 따로 있어야 하는데 이번 과제에는 없다. 공결정 리간드도 이매티닙이 아닌 "
    "DCC-2036이라 재도킹 기준자로도 맞지 않다."
)
add_para("근거: https://www.rcsb.org/structure/3QRJ")

doc.add_heading("1.5 구조 확인 방법: 재도킹 검증", level=2)
add_para(
    "공결정 리간드(이매티닙)를 수용체에서 떼어내 같은 상자에 다시 도킹하고 원래 자세와의 RMSD를 쟀다. "
    "결과는 experiment/docking/redock_validation.json에 있다. RMSD가 2.0 Å 이하이면 이 상자와 설정으로 "
    "원래 자세를 되찾을 수 있다는 뜻이다."
)
add_table(
    ["항목", "값"],
    [
        ["PDB ID", "2HYY"],
        ["리간드", "STI (imatinib)"],
        ["GNINA 버전", "gnina v1.3.3 master:6fe1ce2"],
        ["top_pose_rmsd_A", "0.928"],
        ["best_pose_rmsd_A", "0.928"],
        ["rmsd_cutoff_A", "2.0"],
        ["통과 여부", "통과 (passed: true)"],
        ["top_pose_affinity", "-13.1 kcal/mol"],
        ["top_pose_cnn_pose_score", "0.9491"],
    ]
)
add_para(
    "주의: affinity는 낮을수록, CNN pose score는 높을수록 선호한다. 두 지표는 의미가 다르므로 "
    "더하거나 같은 축에서 비교하지 않는다."
)

# ============================================================
# 2. Virtual screening 모델 선정
# ============================================================
doc.add_heading("2. Virtual Screening에 포함된 모델", level=1)
add_para(
    "계산 자원의 한계를 고려해 모델을 골랐다. GPU가 없는 환경에서 수백만 건을 훑어야 하므로 "
    "가장 가벼운 모델을 1차 거름망으로 두고, 최종 결합 판단에는 CNN 도킹을 썼다. "
    "아래 표는 experiment/tables/models.csv의 내용을 그대로 옮긴 것이다."
)

add_table(
    ["역할", "모델 / 방법", "입력", "출력", "단위", "좋은 방향", "성능 / 검증", "선정 이유"],
    [
        [
            "① 활성 예측",
            "ABL1 pChEMBL 회귀\n(Morgan 지문 + 트리 앙상블)",
            "SMILES →\nMorgan 지문",
            "pChEMBL\n예측값",
            "pChEMBL\n(-log M)",
            "높을수록 좋음",
            "MAE 0.793",
            "GPU 없이 수백만 건을 훑어야 해 가장 가벼운 모델을 1차 거름망으로 두었다. 골격 분할에서 성능이 떨어지는 것을 확인해 순위 매기기 용도로만 쓰고 최종 판단에는 쓰지 않았다.",
        ],
        [
            "② 수용해도",
            "logS 회귀 모델",
            "SMILES",
            "logS 예측값",
            "log mol/L",
            "높을수록 좋음",
            "MAE 0.7 · R² 0.846\n평균 예측 대조군 MAE 1.89\n라벨 섞기 대조군 MAE 2.141",
            "범용 기준(logS ≥ -4)을 쓰면 승인약 이매티닙조차 탈락한다. 기지 ABL1 활성 화합물의 중앙값(logS -5.224)을 계열 기준선으로 바꿔 적용했다.",
        ],
        [
            "③ ADMET",
            "ADMET-AI\n(TDC 다중 과제)",
            "SMILES",
            "과제별 확률\n+ DrugBank\n승인약 백분위",
            "확률 /\n백분위",
            "백분위\n낮을수록 좋음",
            "이매티닙 위반 수 2\n기지 활성 통과율(%) 59.7",
            "임의의 확률 0.5 대신 '승인약 중 위험 상위 10%'를 위반으로 정의해 실제 약과 같은 잣대로 걸렀다.",
        ],
        [
            "④ 결합 강도\n(도킹)",
            "GNINA v1.3.3\n(CNN 재채점)",
            "수용체 PDB 2HYY\n+ 리간드 3D",
            "affinity,\nCNN pose score",
            "kcal/mol,\n점수",
            "affinity 낮을수록\nCNN 높을수록",
            "재도킹 RMSD(Å) 0.928\n기준(Å) 2\n병렬 일치 오차 0.01",
            "Docker 이미지 22GB는 받을 수 없어 공식 정적 바이너리 1.9GB에 CUDA 런타임을 보충해 CPU로 돌렸다. GPU가 없어 --cnn fast를 썼다.",
        ],
        [
            "⑤ 구조 생성",
            "BRICS 조각 재조합\n(RDKit)",
            "도킹 상위 구조",
            "새 SMILES",
            "-",
            "-",
            "생성 수 300\n골격 종류 2\n기지 구조와 골격 겹침 0",
            "REINVENT는 학습에 GPU가 필요해 쓸 수 없었다. 실제 합성에서 흔히 끊고 잇는 결합만 끊는 BRICS로 대체해, 만들 수 있는 구조만 생성했다.",
        ],
    ]
)

# ============================================================
# 3. 단계별 후보 수 (표)
# ============================================================
doc.add_heading("3. 단계별 후보 수 — 기존 경로", level=1)
add_para(
    "아래 표는 experiment/tables/counts.csv의 내용을 그대로 옮긴 것이다. "
    "ChEMBL 배포 파일 2,897,819개에서 시작해 도킹 성공 27개까지 걸러졌다."
)

add_table(
    ["단계", "내용", "남은 수", "제거된 수", "통과율", "기준", "근거 파일"],
    [
        ["0", "ChEMBL 배포 파일 전체", "2,897,819", "-", "-", "교수님 배포 파일의 행 수", "experiment/counts.csv"],
        ["1", "약물유사성 선별\n(Ro5 위반 ≤ 1)", "2,501,910", "395,909", "86.3%", "Lipinski 규칙,\n구조 해석 실패·중복 제외 포함", "experiment/ro5_pass.csv"],
        ["2", "ABL1 저해제와\n유사도 상위", "50,000", "2,451,910", "2.0%", "기지 활성 200개에 대한\nTanimoto 최댓값", "experiment/counts.csv"],
        ["3", "골격 다양성 확보\n(골격당 2개)", "29,668", "20,332", "59.3%", "Bemis-Murcko 골격", "experiment/library_predictions_v2.csv"],
        ["4", "활성 예측 상위 +\n기지 화합물 제외", "100", "29,568", "0.3%", "ABL1 pChEMBL\n회귀 예측 상위", "library_top100_final.csv"],
        ["5", "수용해도 계열 기준선\n(logS ≥ -5.224)", "48", "52", "48.0%", "기지 ABL1 활성 화합물\n중앙값을 기준선으로", "solubility.csv"],
        ["6", "ADMET 위반 ≤ 1", "27", "21", "56.2%", "DrugBank 승인약\n백분위 90% 초과를\n위반으로", "admet.csv"],
        ["7", "도킹 성공", "27", "0", "100.0%", "GNINA, 실패 0건", "docking/docking_results.csv"],
    ]
)

add_para(
    "검산: experiment/audit.csv의 status=representative 행 수(29,668)는 counts.csv의 마지막 단계 수(29,668)와 "
    "같고, experiment/tables/counts.csv의 단계 3 남은 수(29,668)와도 일치한다. "
    "도킹 결과 파일(docking/docking_results.csv)의 행 수(27)는 단계 7의 남은 수(27)와 같다."
)

# ============================================================
# 4. BRICS 확장 경로
# ============================================================
doc.add_heading("4. 분자 구조 탐색 범위를 넓힌 방법 — BRICS 조각 재조합", level=1)
add_para(
    "스크리닝이 이매티닙 유사도 기준이어서 후보가 한 계열로 치우쳤다. ChEMBL 밖의 구조를 만들어 "
    "탐색 범위를 넓히기 위해 BRICS 조각 재조합을 썼다. 자세한 내용은 experiment/generated/brics_summary.json에 있다."
)

add_table(
    ["단계", "내용", "남은 수", "제거된 수", "통과율", "기준", "근거 파일"],
    [
        ["B1", "BRICS 조각 재조합 생성", "300", "-", "-", "도킹 상위 구조를 분해·재조합", "generated/brics_candidates.csv"],
        ["B2", "수용해도 선별", "262", "38", "87.3%", "기존 후보와 같은 기준", "generated/solubility.csv"],
        ["B3", "ADMET 위반 ≤ 1", "90", "172", "34.4%", "기존 후보와 같은 기준", "generated/admet.csv"],
        ["B4", "도킹 성공", "90", "0", "100.0%", "기존 후보와 같은 설정", "docking/docking_results_brics.csv"],
    ]
)

add_para(
    "BRICS 분해·재조합 요약 (experiment/generated/brics_summary.json):"
)
add_table(
    ["항목", "값"],
    [
        ["방법", "BRICS 분해 후 재조합 (RDKit)"],
        ["부모 구조 출처", "experiment/docking/docking_results.csv"],
        ["부모 수", "10"],
        ["부모 affinity 범위", "-11.03 ~ -10.27 kcal/mol"],
        ["조각 수", "28"],
        ["생성된 고유 구조", "12,000"],
        ["필터", "MW 250~600, maxDepth 2, Ro5 위반 ≤ 1,\n기존 구조·골격과 중복 제외, 골격당 최대 2개"],
        ["제거: 분자량", "21"],
        ["제거: Ro5", "0"],
        ["제거: 이미 있는 구조", "0"],
        ["제거: 골격 과다", "101"],
        ["최종 선별", "300"],
        ["새 골격 수", "241"],
        ["부모와 골격 겹침", "0"],
    ]
)
add_para(
    "제한: BRICS는 흔히 쓰는 결합만 끊고 잇지만, 만들어진 분자의 합성 가능성과 활성은 보장되지 않는다. "
    "기존 후보와 같은 기준으로 다시 걸러야 한다."
)

# 그림: 화학 공간
add_figure(
    "fig7_chemical_space.png",
    "그림 1. t-SNE 화학 공간: 기지 화합물 600개, 기존 후보 27개, BRICS 생성물 90개. "
    "BRICS 생성물이 기존 후보와 다른 영역을 탐색했음을 보여준다.",
    width_inches=5.0
)

# ============================================================
# 5. 최종 후보 물질
# ============================================================
doc.add_heading("5. 최종 후보 물질 (도킹 결과)", level=1)
add_para(
    "도킹을 통과한 27개 후보의 도킹 결과는 experiment/docking/docking_results.csv에 있다. "
    "아래 표는 affinity가 높은(더 음의 값) 순으로 상위 10개를 보여준다. "
    "affinity(kcal/mol, 낮을수록 좋음)와 CNN pose score(높을수록 좋음)는 방향이 반대이므로 "
    "합치지 않고 따로 본다."
)

# 상위 10개
add_table(
    ["순위", "ID", "best_affinity\n(kcal/mol)", "affinity\ntop_pose", "best_cnn\npose_score", "cnn\ntop_pose", "cnn_affinity\ntop_pose", "n_modes", "seconds"],
    [
        ["1", "CHEMBL5820938", "-11.03", "-10.13", "0.9629", "0.9629", "7.531", "5", "41.3"],
        ["2", "CHEMBL2335871", "-10.73", "-10.65", "0.9499", "0.9499", "8.163", "5", "85.1"],
        ["3", "CHEMBL2335867", "-10.59", "-10.52", "0.9533", "0.9533", "8.316", "5", "86.8"],
        ["4", "CHEMBL5907296", "-10.55", "-10.16", "0.8070", "0.8070", "7.555", "5", "54.1"],
        ["5", "CHEMBL5995007", "-10.50", "-9.53", "0.9123", "0.9123", "7.242", "5", "59.9"],
        ["6", "CHEMBL5832397", "-10.42", "-10.27", "0.8888", "0.8888", "7.695", "5", "61.2"],
        ["7", "CHEMBL4297220", "-10.31", "-10.05", "0.5542", "0.5542", "7.465", "5", "82.4"],
        ["8", "CHEMBL4112551", "-10.30", "-7.57", "0.5236", "0.5236", "6.652", "5", "105.0"],
        ["9", "CHEMBL5909802", "-10.28", "-10.07", "0.7975", "0.7975", "7.293", "5", "52.0"],
        ["10", "CHEMBL4217472", "-10.27", "-9.51", "0.6874", "0.6874", "7.390", "5", "51.3"],
    ]
)

add_para(
    "전체 27개 후보의 affinity 범위는 -11.03 ~ -8.76 kcal/mol이다. "
    "상위 후보 CHEMBL5820938은 best_affinity -11.03 kcal/mol, best_cnn_pose_score 0.9629로 "
    "두 지표 모두 우수한 편이다."
)

# 그림: top structures
add_figure(
    "fig9_top_structures.png",
    "그림 2. 상위 6개 구조 (BRICS 6개 포함). 골격 강조, 무거운 원자 26~34개, LE 병기.",
    width_inches=5.5
)

# ============================================================
# 6. 도킹 지표 비교
# ============================================================
doc.add_heading("6. 도킹 지표 비교: affinity vs CNN pose score", level=1)
add_para(
    "affinity(낮을수록 선호)와 CNN pose score(높을수록 선호)는 방향이 반대이므로 합치지 않는다. "
    "그림 3은 두 지표를 separately 보여준다."
)
add_figure(
    "fig5_affinity_vs_cnn.png",
    "그림 3. 도킹 27개 후보의 affinity와 CNN pose score 비교. 두 지표는 의미가 다르므로 더하지 않는다.",
    width_inches=5.0
)

# ============================================================
# 7. 활성 예측과 도킹의 관계
# ============================================================
doc.add_heading("7. 활성 예측 점수와 도킹 결과의 관계", level=1)
add_para(
    "그림 4는 ABL1 pChEMBL 회귀 예측값(활동성)과 도킹 affinity의 관계를 보여준다. "
    "n=27, r=0.30으로 약한 양의 상관관계가 있다. 활성 예측 상위가 반드시 도킹 affinity가 높은 것은 아니며, "
    "이는 두 모델이 서로 다른 근거를 보기 때문이다. 이 때문에 최종 판단은 도킹 결과에 더 비중을 두었다."
)
add_figure(
    "fig6_activity_vs_docking.png",
    "그림 4. 활성 예측 pChEMBL 값과 도킹 affinity의 산점도. n=27, r=0.30.",
    width_inches=5.0
)

# ============================================================
# 8. 직렬·병렬 비교
# ============================================================
doc.add_heading("8. 도킹 병렬화 검증", level=1)
add_para(
    "도킹의 병렬 실행이 직렬 실행과 같은 결과를 내는지 검증했다. "
    "자세한 내용은 experiment/docking/parallel_comparison.json에 있다."
)
add_table(
    ["항목", "값"],
    [
        ["후보 수", "12"],
        ["exhaustiveness", "8"],
        ["seed", "13"],
        ["CPU per worker", "1"],
        ["직렬: 작업자 수", "1"],
        ["직렬: wall_seconds", "405.1"],
        ["직렬: peak_child_rss_mb", "488.4"],
        ["직렬: 성공/실패", "12 / 0"],
        ["병렬: 작업자 수", "2"],
        ["병렬: wall_seconds", "317.0"],
        ["병렬: peak_child_rss_mb", "488.4"],
        ["병렬: 성공/실패", "12 / 0"],
        ["속도 향상 (speedup)", "1.278"],
        ["병렬 효율", "63.9%"],
        ["허용 오차", "0.01"],
        ["불일치 수", "0"],
        ["동일 ID 집합", "true"],
    ]
)
add_para(
    "이상적인 2배가 나오지 않는 이유는 3D 좌표 생성·파일 입출력·프로세스 시작처럼 병렬로 나눌 수 없는 부분이 있고, "
    "두 작업자가 같은 디스크와 메모리를 함께 쓰기 때문이다. 속도만 빨라진 것은 성공이 아니며, 예측값이 같아야 한다."
)
add_figure(
    "fig8_parallel.png",
    "그림 5. 직렬·병렬 도킹 비교 (speedup 1.28배).",
    width_inches=4.5
)

# ============================================================
# 9. 단계별 그림
# ============================================================
doc.add_heading("9. 단계별 선별 과정 시각화", level=1)

add_figure(
    "fig1_funnel.png",
    "그림 6. 8단계 선별 funnel: ChEMBL 2,897,819개 → 도킹 성공 27개.",
    width_inches=5.0
)

add_figure(
    "fig2_solubility.png",
    "그림 7. 수용해도 선별: 후보 100개 / BRICS 300개.",
    width_inches=4.5
)

add_figure(
    "fig3_admet.png",
    "그림 8. ADMET 선별: 후보 48개 / BRICS 262개.",
    width_inches=4.5
)

add_figure(
    "fig4_docking.png",
    "그림 9. 도킹 결과: 후보 27개 / BRICS 90개.",
    width_inches=4.5
)

# ============================================================
# 10. 결론
# ============================================================
doc.add_heading("10. 결론", level=1)
add_para(
    "이 과제에서는 만성골수성백혈병(CML)의 타겟 단백질인 ABL1(P00519)에 대해 "
    "wild type 구조인 PDB 2HYY를 사용하여 가상 스크리닝을 수행했다. "
    "ChEMBL의 2,897,819개 화합물에서 시작해 약물유사성·유사도·골격 다양성·활성 예측·수용해도·ADMET·도킹의 "
    "8단계를 거쳐 27개 최종 후보를 도출했다."
)
add_para(
    "또한 이매티닙 유사도에 치우친 탐색을 보완하기 위해 BRICS 조각 재조합으로 300개의 새 구조를 생성했고, "
    "이 중 90개가 도킹을 통과했다. 두 경로는 서로 겹치지 않는 골격을 가지며, BRICS 경로가 241개의 새 골격을 "
    "추가로 탐색했다."
)
add_para(
    "도킹 상위 후보는 CHEMBL5820938(best_affinity -11.03 kcal/mol, best_cnn_pose_score 0.9629)이다. "
    "재도킹 검증 결과 RMSD 0.928 Å로 2.0 Å 기준을 통과하여 도킹 설정의 신뢰도를 확인했다."
)
add_para(
    "주의: 이 보고서의 수치는 모두 experiment/ 폴더에 있는 실측 파일에서 그대로 옮긴 것이며, "
    "새로 계산하지 않았다. 예측은 실험 증명이 아니며, 결합 점수를 실제 결합력이나 약효로 해석해서는 안 된다."
)

# ============================================================
# 저장
# ============================================================
os.makedirs(os.path.dirname(REPORT_PATH), exist_ok=True)
doc.save(REPORT_PATH)
print(f"저장 완료: {REPORT_PATH}")
