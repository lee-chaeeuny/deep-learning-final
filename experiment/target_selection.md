# 질병 · 타겟 단백질 · 구조 선정 근거

## 1. 질병

**만성골수성백혈병 (chronic myeloid leukemia, CML)**

9번과 22번 염색체의 상호 전좌 t(9;22)로 BCR::ABL1 융합 유전자가 생기고, 여기서 만들어진 BCR-ABL1 단백질이 신호 없이도 항상 켜져 있는 티로신 인산화효소로 작동해 백혈구가 과다 증식한다.

고른 이유: 단일 driver 유전자가 질병을 정의하는 드문 암이라 타겟이 명확하고, 이매티닙이라는 승인 약이 있어 계산 결과를 견줄 기준자를 쓸 수 있다.

근거:
  - https://medlineplus.gov/genetics/gene/abl1/
  - https://www.uniprot.org/uniprotkb/P00519/entry

## 2. 타겟 단백질

| 항목 | 값 |
| --- | --- |
| 이름 | Tyrosine-protein kinase ABL1 |
| ChEMBL ID | CHEMBL1862 |
| UniProt | P00519 |
| 생물종 | Homo sapiens |
| 조절 방향 | 저해 (inhibition). 항시 활성인 인산화효소 활성을 낮추는 방향이다. |

근거:
  - https://www.uniprot.org/uniprotkb/P00519/entry

## 3. 구조 (PDB)

**2HYY — Human Abl kinase domain in complex with imatinib (STI571, Glivec)**

| 항목 | 값 |
| --- | --- |
| 생물종 | Homo sapiens |
| 변이 수 | 0 → **wild type** |
| 실험 방법 | X-RAY DIFFRACTION |
| 해상도 | 2.4 Å |
| 사슬 | A, B, C, D |
| 공결정 리간드 | STI (imatinib) |
| UniProt | P00519 |

wild type(야생형)은 변이가 없는 기준 형태를 말한다. 이 과제는 특정 내성 변이를 노리는 것이
아니므로 야생형 구조를 쓴다. 공결정 리간드가 이매티닙이어서, 결합 자리를 리간드의 실제 좌표로
정할 수 있고 재도킹 검증의 기준자로도 그대로 쓸 수 있다.

근거:
  - https://www.rcsb.org/structure/2HYY

## 4. 검토했으나 쓰지 않은 구조

### 1IEP — Crystal structure of the c-Abl kinase domain in complex with STI-571

생물종 Mus musculus · UniProt P00520 · 해상도 2.1 Å

**쓰지 않은 이유.** 생쥐 단백질이다. 사람 ABL1(P00519)이 아니라 생쥐 Abl1(P00520)이므로 사람 질병의 타겟 구조로 쓸 수 없다. 해상도가 2HYY보다 좋지만 종이 다르다.

근거:
  - https://www.rcsb.org/structure/1IEP

### 3QRJ — Human ABL1 kinase domain T315I mutant in complex with DCC-2036

생물종 Homo sapiens · UniProt P00519 · 해상도 1.82 Å

**쓰지 않은 이유.** 사람 단백질이지만 T315I 관문(gatekeeper) 변이체다. 변이형을 쓰려면 그 변이를 노린다는 근거가 따로 있어야 하는데 이번 과제에는 없다. 공결정 리간드도 이매티닙이 아닌 DCC-2036이라 재도킹 기준자로도 맞지 않다.

근거:
  - https://www.rcsb.org/structure/3QRJ

## 5. 고른 구조가 맞는지 확인한 방법

공결정 리간드(이매티닙)를 수용체에서 떼어내 같은 상자에 다시 도킹하고 원래 자세와의 RMSD를 쟀다 (교안 17장).

결과는 `experiment/docking/redock_validation.json` 에 있다. RMSD 가 2.0 Å 이하이면 이 상자와 설정으로
원래 자세를 되찾을 수 있다는 뜻이다.
