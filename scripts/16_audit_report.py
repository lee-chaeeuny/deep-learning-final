#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""16_audit_report.py — 생성된 보고서를 공지 기준으로 채점한다.

  python scripts/16_audit_report.py                 report/ 에서 알아서 찾는다
  python scripts/16_audit_report.py report/final.docx

바깥 라이브러리를 쓰지 않는다 (docx 는 zip 이고 안에 XML 이 들어 있다).
한 항목이라도 실패하면 종료 코드 1 이다.
"""
import csv, json, re, sys, zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parent.parent
EXP, REP = ROOT / "experiment", ROOT / "report"
W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"


def find_report(argv):
    if len(argv) > 1:
        return Path(argv[1]).expanduser().resolve()
    cands = sorted(list(REP.glob("*.docx")) + list(REP.glob("*.pdf")),
                   key=lambda p: p.stat().st_mtime, reverse=True)
    return cands[0] if cands else None


def docx_text_and_sizes(p):
    """본문 글자와 (글자 크기 pt → 글자 수) 를 돌려준다."""
    with zipfile.ZipFile(p) as z:
        xml = z.read("word/document.xml")
        styles = z.read("word/styles.xml") if "word/styles.xml" in z.namelist() else b""
    # 기본 글자 크기. Normal 스타일이 docDefaults 를 덮어쓰므로 Normal 을 먼저 본다.
    base = None
    if styles:
        m = re.search(rb'<w:style [^>]*w:styleId="Normal".*?</w:style>', styles, re.S)
        if m:
            m2 = re.search(rb'<w:sz w:val="(\d+)"', m.group(0))
            if m2:
                base = int(m2.group(1)) / 2
        if base is None:
            m3 = re.search(rb'<w:docDefaults>.*?<w:sz w:val="(\d+)"', styles, re.S)
            if m3:
                base = int(m3.group(1)) / 2
    root = ET.fromstring(xml)
    text, sizes = [], {}
    for para in root.iter(f"{W}p"):
        # 제목 문단은 글자 크기 검사에서 뺀다
        st = para.find(f"./{W}pPr/{W}pStyle")
        is_head = st is not None and "ead" in (st.get(f"{W}val") or "")
        for run in para.iter(f"{W}r"):
            t = "".join(n.text or "" for n in run.iter(f"{W}t"))
            if not t:
                continue
            text.append(t)
            if is_head:
                continue
            szn = run.find(f"./{W}rPr/{W}sz")
            pt = int(szn.get(f"{W}val")) / 2 if szn is not None else base
            if pt:
                sizes[pt] = sizes.get(pt, 0) + len(t)
        text.append("\n")
    return "".join(text), sizes


def pdf_text_and_pages(p):
    raw = p.read_bytes()
    pages = len(re.findall(rb"/Type\s*/Page[^s]", raw)) or None
    try:
        from pypdf import PdfReader
        r = PdfReader(str(p))
        return "\n".join((pg.extract_text() or "") for pg in r.pages), len(r.pages)
    except Exception:
        return "", pages


def has_num(flat, v):
    """공백을 뺀 본문에 그 수가 있는가. 쉼표가 있든 없든 찾는다."""
    return f"{v:,}" in flat or str(v) in flat


def main():
    rp = find_report(sys.argv)
    if rp is None or not rp.exists():
        print("report/ 안에 docx 나 pdf 가 없습니다. 보고서를 먼저 생성하세요.")
        return 1

    try:
        shown = rp.relative_to(ROOT)
    except ValueError:
        shown = rp
    print(f"\n검사 대상 : {shown}  ({rp.stat().st_size:,} 바이트)")
    pages, sizes = None, {}
    if rp.suffix.lower() == ".docx":
        body, sizes = docx_text_and_sizes(rp)
        pdf = rp.with_suffix(".pdf")
        if pdf.exists():
            _, pages = pdf_text_and_pages(pdf)
    else:
        body, pages = pdf_text_and_pages(rp)

    flat = body.replace(" ", "")
    checks, warn = [], []

    # ---------- 공지가 요구한 네 가지 ----------
    need = {
        "① 질병·타겟 선정 설명": ("ABL1", "CML", "만성골수성백혈병", "2HYY"),
        "② 모델 선정 설명": ("GNINA", "ADMET", "용해도", "BRICS"),
        "③ 최종 후보 구조 설명": ("affinity", "구조", "후보"),
        "④ 탐색 범위 넓힌 방법": ("BRICS", "조각", "화학 공간", "t-SNE"),
    }
    for name, keys in need.items():
        hit = [k for k in keys if k.replace(" ", "") in flat]
        checks.append((f"{name} (찾은 낱말 {len(hit)}/{len(keys)})", len(hit) >= 2))

    # ---------- 분량과 글자 크기 ----------
    if pages:
        checks.append((f"20쪽 이하다 ({pages}쪽)", pages <= 20))
        if pages > 13:
            warn.append(f"{pages}쪽입니다. 짧을수록 가산점이니 12쪽 안쪽을 목표로 하세요.")
    else:
        warn.append("쪽수를 세지 못했습니다. PDF 로도 저장하면 셀 수 있습니다.")

    if sizes:
        main_pt = max(sizes, key=sizes.get)
        checks.append((f"본문 글자 크기가 11pt 다 (가장 많이 쓰인 크기 {main_pt}pt)",
                       abs(main_pt - 11.0) < 0.01))
    else:
        warn.append("글자 크기를 읽지 못했습니다 (docx 로 저장하면 확인됩니다).")

    # ---------- 숫자가 계산 결과와 맞는가 ----------
    rows = []
    cp = EXP / "tables" / "counts.csv"
    if cp.exists():
        rows = list(csv.DictReader(cp.open(encoding="utf-8-sig")))
    key_nums = []
    for r in rows:
        raw = (r.get("남은 수") or "").replace(",", "")
        if raw.isdigit():
            lab = (r.get("내용", "") or "").split(" (")[0].strip()
            key_nums.append((lab, int(raw)))

    missing = [f"{lab} {v:,}" for lab, v in key_nums if not has_num(flat, v)]
    checks.append((f"깔때기 숫자가 보고서에 있다 (빠진 것 {len(missing)}개)", not missing))

    # 틀린 값이 섞이지 않았는가
    banned = {"2,921,148": "공지에 적힌 값이며 배포 파일 행 수가 아니다",
              "2,500,000": "반올림한 값이다"}
    wrong = [f"{b} ({why})" for b, why in banned.items()
             if b in flat or b.replace(",", "") in flat]
    checks.append((f"반올림하거나 틀린 숫자가 없다 ({len(wrong)}건)", not wrong))

    rv = EXP / "docking" / "redock_validation.json"
    if rv.exists():
        d = json.loads(rv.read_text(encoding="utf-8"))
        BAN = ("thresh", "cutoff", "criteri", "limit", "max", "기준")
        rms = next((v for k, v in d.items() if "rmsd" in k.lower()
                    and isinstance(v, (int, float)) and not isinstance(v, bool)
                    and not any(b in k.lower() for b in BAN)), None)
        cut = next((v for k, v in d.items()
                    if isinstance(v, (int, float)) and not isinstance(v, bool)
                    and any(b in k.lower() for b in BAN)), None)
        if rms is not None and cut is not None and abs(rms - cut) < 1e-9:
            checks.append(("재도킹 RMSD 측정값을 집었다 (기준값을 잘못 집음)", False))
        elif rms is not None:
            checks.append((f"재도킹 RMSD 측정값 {rms} 가 적혀 있다", f"{rms}" in flat))

    # ---------- 그림을 실제로 썼는가 ----------
    figs = sorted((EXP / "figures").glob("fig*.png"))
    used = sum(1 for f in figs if f.stem.split("_")[0] in flat or f.stem in flat)
    with zipfile.ZipFile(rp) as z:
        embedded = len([n for n in z.namelist() if n.startswith("word/media/")]) \
            if rp.suffix.lower() == ".docx" else 0
    if rp.suffix.lower() == ".docx":
        checks.append((f"그림이 문서에 실제로 들어 있다 ({embedded}장)", embedded >= 5))
    if figs:
        warn.append(f"만든 그림 {len(figs)}장 중 본문이 이름으로 언급한 것 {used}장")

    # ---------- 넘지 말아야 할 선 ----------
    bad_claims = [w for w in ("실험으로 확인", "임상", "치료 효과가 입증", "약효가 증명")
                  if w in flat]
    checks.append((f"예측을 실험 결과처럼 쓰지 않았다 ({len(bad_claims)}건)", not bad_claims))
    checks.append(("한계를 적었다", any(w in flat for w in ("한계", "예측값이며", "실험 결합력이 아니")))) 

    # ---------- 출력 ----------
    print("\n채점표")
    bad = 0
    for name, ok in checks:
        print(f"  {'통과' if ok else '실패'}  {name}")
        bad += (not ok)
    if missing:
        print("\n보고서에 없는 숫자")
        for m in missing:
            print(f"  - {m}")
    if wrong:
        print("\n틀린 숫자")
        for w in wrong:
            print(f"  - {w}")
    if bad_claims:
        print("\n과한 표현")
        for w in bad_claims:
            print(f"  - {w}")
    if warn:
        print("\n참고")
        for w in warn:
            print(f"  · {w}")
    print(f"\n채점표 실패 {bad}개")
    if bad:
        print("고칠 때는 보고서 본문이 아니라 skill/screening-report/SKILL.md 를 고치고")
        print("새 세션에서 다시 생성하세요 (교안 25장).")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
