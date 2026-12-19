# -*- coding: utf-8 -*-
"""보고서용 그림 (matplotlib) — 공지 채점표 2번 "보고서 가독성 30점"

글을 줄이고 그림으로 보여주기 위한 것이다. 없는 자료는 건너뛰고 무엇을 건너뛰었는지 알린다.
색은 색각 이상에서도 구분되는 조합만 쓰고, 산점도는 계열을 3개까지만 둔다.
"""
import argparse, csv, json, sys, warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

warnings.filterwarnings("ignore")

# 색각 이상에서도 구분되는 앞 세 칸만 쓴다
C1, C2, C3 = "#257de0", "#f47230", "#00b894"
INK, INK2, GRID = "#191919", "#666666", "#d8d8d8"

for fam in ("AppleGothic", "Apple SD Gothic Neo", "NanumGothic", "Malgun Gothic", "DejaVu Sans"):
    try:
        matplotlib.font_manager.findfont(fam, fallback_to_default=False)
        plt.rcParams["font.family"] = fam
        break
    except Exception:
        continue
plt.rcParams.update({"axes.unicode_minus": False, "figure.dpi": 220,
                     "savefig.dpi": 220, "savefig.bbox": "tight",
                     "axes.edgecolor": GRID, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2,
                     "text.color": INK, "axes.titlesize": 11,
                     "axes.labelsize": 9, "xtick.labelsize": 8,
                     "ytick.labelsize": 8, "legend.fontsize": 8,
                     "legend.frameon": False})


def tidy(ax, grid_axis="y"):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(True, axis=grid_axis, color=GRID, lw=0.6, alpha=0.7)
    ax.set_axisbelow(True)


def rd(p):
    p = Path(p)
    if not p.exists():
        return None
    return list(csv.DictReader(p.open(encoding="utf-8-sig")))


def jl(p):
    p = Path(p)
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else None


def fnum(rows, col):
    out = []
    for r in rows or []:
        try:
            out.append(float(r[col]))
        except (KeyError, TypeError, ValueError):
            pass
    return np.array(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exp", default="experiment")
    ap.add_argument("--out", default="experiment/figures")
    a = ap.parse_args()
    E, O = Path(a.exp), Path(a.out)
    O.mkdir(parents=True, exist_ok=True)

    made, skipped, overlaps = [], [], []

    LOCS = ("upper left", "upper right", "lower right", "lower left",
            "center left", "center right", "upper center", "lower center")

    def _boxes(fig, ax):
        fig.canvas.draw()
        r = fig.canvas.get_renderer()
        out = []
        leg = ax.get_legend()
        if leg is not None:
            out.append(("범례", leg.get_window_extent(r)))
        for t in ax.texts:
            if t.get_text().strip():
                try:
                    out.append((t.get_text().strip().replace("\n", " ")[:16],
                                t.get_window_extent(r)))
                except Exception:
                    pass
        return out

    def _clash(bs):
        bad = []
        for i in range(len(bs)):
            for j in range(i + 1, len(bs)):
                if bs[i][1].overlaps(bs[j][1]):
                    bad.append(f"{bs[i][0]} ↔ {bs[j][0]}")
        return bad

    def save(fig, name, note):
        for ax in fig.axes:
            if ax.get_legend() is None:
                continue
            handles, labels = ax.get_legend_handles_labels()
            if not handles:
                continue
            best, best_bad = ax.get_legend()._loc, _clash(_boxes(fig, ax))
            if best_bad:
                for loc in LOCS:
                    ax.legend(handles, labels, loc=loc)
                    if not _clash(_boxes(fig, ax)):
                        best_bad = []
                        break
                else:
                    ax.legend(handles, labels, loc="upper right")
                    best_bad = _clash(_boxes(fig, ax))
            for b in best_bad:
                overlaps.append(f"{name}: {b}")
        fig.savefig(O / name)
        plt.close(fig)
        made.append((name, note))
        print(f"  {name:34} {note}")

    # 자료 읽기
    sol   = rd(E / "solubility.csv")
    solb  = rd(E / "generated/solubility.csv")
    solc  = jl(E / "solubility_context.json")
    adm   = rd(E / "admet.csv")
    admb  = rd(E / "generated/admet.csv")
    admS  = jl(E / "admet_summary.json")
    dock  = rd(E / "docking/docking_results.csv")
    dockb = rd(E / "docking/docking_results_brics.csv")
    redock = jl(E / "docking/redock_validation.json")
    par   = jl(E / "docking/parallel_comparison.json")
    top100 = rd(E / "library_top100_final.csv")
    brics = rd(E / "generated/brics_candidates.csv")

    print("그림 생성")

    # ---------- 1. 깔때기 ----------
    # 숫자는 13_tables.py 가 실제 파일에서 센 값만 쓴다. 여기서 다시 계산하지 않는다.
    steps, vals = [], []
    counts_rows = rd(E / "tables/counts.csv")
    if counts_rows:
        def short(t):
            t = t.split(" (")[0].strip()
            return {"ChEMBL 배포 파일 전체": "ChEMBL 전체",
                    "약물유사성 선별": "Ro5 위반 ≤ 1",
                    "ABL1 저해제와 유사도 상위": "유사도 상위",
                    "골격 다양성 확보": "골격 다양성 확보",
                    "활성 예측 상위 + 기지 화합물 제외": "활성 예측 상위",
                    "수용해도 계열 기준선": "용해도 통과",
                    "수용해도 선별": "용해도 통과",
                    "ADMET 위반 ≤ 1": "ADMET 통과",
                    "도킹 성공": "도킹 성공"}.get(t, t)
        for r in counts_rows:
            lab = r.get("내용") or r.get("stage") or ""
            raw = (r.get("남은 수") or "").replace(",", "").strip()
            if lab and raw.isdigit():
                steps.append(short(lab)); vals.append(int(raw))
    else:
        skipped.append("fig1 깔때기 (experiment/tables/counts.csv 가 없음 — 13_tables.py 를 먼저 돌리세요)")
    funnel_vals = list(vals)
    if len(steps) >= 4:
        fig, ax = plt.subplots(figsize=(6.4, 3.0))
        y = np.arange(len(steps))[::-1]
        ax.barh(y, vals, height=0.62, color=C1, zorder=3)
        ax.set_xscale("log")
        ax.set_yticks(y); ax.set_yticklabels(steps)
        for yy, v in zip(y, vals):
            ax.text(v * 1.25, yy, f"{v:,}", va="center", fontsize=8, color=INK)
        ax.set_xlabel("남은 화합물 수 (로그 눈금)")
        ax.set_title("단계별 후보 축소")
        ax.set_xlim(1, max(vals) * 12)
        tidy(ax, "x")
        save(fig, "fig1_funnel.png", f"{len(steps)}단계")
    else:
        skipped.append("fig1 깔때기")

    # ---------- 2. 용해도 분포 ----------
    s1, s2 = fnum(sol, "pred_logS"), fnum(solb, "pred_logS")
    if s1.size:
        fig, ax = plt.subplots(figsize=(6.4, 3.0))
        bins = np.linspace(min(s1.min(), s2.min() if s2.size else s1.min()) - 0.3,
                           max(s1.max(), s2.max() if s2.size else s1.max()) + 0.3, 34)
        if s2.size:
            ax.hist(s2, bins=bins, color=C2, alpha=0.75,
                    label=f"BRICS 생성 {s2.size}개", zorder=3)
        ax.hist(s1, bins=bins, histtype="step", color=C1, lw=1.8,
                label=f"ChEMBL 후보 {s1.size}개", zorder=5)
        if solc:
            cut = solc.get("chemotype_cutoff")
            im = solc.get("imatinib_pred_logS")
            if cut is not None:
                ax.axvline(cut, color=INK, lw=1.4, ls="--", zorder=4)
                ax.text(cut, ax.get_ylim()[1] * 0.96, f" 계열 기준선 {cut}", fontsize=8,
                        va="top", ha="left", rotation=90, color=INK)
            if im is not None:
                ax.axvline(im, color=INK2, lw=1.2, ls=":", zorder=4)
                ax.text(im, ax.get_ylim()[1] * 0.96, f" 이매티닙 {im}", fontsize=8,
                        va="top", ha="left", rotation=90, color=INK2)
        ax.set_xlabel("예측 logS  (클수록 잘 녹는다)")
        ax.set_ylabel("화합물 수")
        ax.set_title("용해도 예측 분포와 기준선")
        ax.legend(loc="upper left")
        tidy(ax)
        save(fig, "fig2_solubility.png", f"후보 {s1.size} / BRICS {s2.size}")
    else:
        skipped.append("fig2 용해도")

    # ---------- 3. ADMET 위반 수 ----------
    def vdist(rows):
        d = {}
        for r in rows or []:
            try:
                k = int(r["admet_violations"])
            except (KeyError, ValueError):
                continue
            d[k] = d.get(k, 0) + 1
        return d
    d1, d2 = vdist(adm), vdist(admb)
    if d1:
        ks = sorted(set(d1) | set(d2))
        fig, ax = plt.subplots(figsize=(6.4, 3.0))
        x = np.arange(len(ks)); w = 0.38 if d2 else 0.55
        n1 = sum(d1.values()); n2 = sum(d2.values()) or 1
        ax.bar(x - (w / 2 if d2 else 0), [d1.get(k, 0) / n1 * 100 for k in ks], w,
               color=C1, label=f"ChEMBL 후보 {n1}개", zorder=3)
        if d2:
            ax.bar(x + w / 2, [d2.get(k, 0) / n2 * 100 for k in ks], w,
                   color=C2, label=f"BRICS 생성 {n2}개", zorder=3)
        ax.axvline(1.5, color=INK, lw=1.2, ls="--", zorder=4)
        ax.text(1.55, ax.get_ylim()[1] * 0.95, "통과 기준 · 위반 ≤ 1", fontsize=8,
                rotation=90,
                va="top", color=INK)
        iv = (admS or {}).get("imatinib_violations")
        if iv is not None:
            ax.annotate(f"이매티닙 위반 {iv}개", xy=(iv, 2), xytext=(iv + 0.25, max(
                [d1.get(k, 0) / n1 * 100 for k in ks]) * 0.65),
                fontsize=8, color=INK2,
                arrowprops=dict(arrowstyle="->", color=INK2, lw=0.9))
        ax.set_xticks(x); ax.set_xticklabels([f"{k}개" for k in ks])
        ax.set_xlabel("위험 지표 위반 수 (승인 약 대비 상위 10% 안이면 위반 1)")
        ax.set_ylabel("비율 (%)")
        ax.set_title("ADMET 위반 분포")
        ax.legend(loc="upper right")
        tidy(ax)
        save(fig, "fig3_admet.png", f"후보 {n1} / BRICS {sum(d2.values())}")
    else:
        skipped.append("fig3 ADMET")

    # ---------- 4. 도킹 affinity 분포 ----------
    a1, a2 = fnum(dock, "best_affinity"), fnum(dockb, "best_affinity")
    if a1.size:
        fig, ax = plt.subplots(figsize=(6.4, 3.0))
        lo = min(a1.min(), a2.min() if a2.size else a1.min()) - 0.4
        hi = max(a1.max(), a2.max() if a2.size else a1.max()) + 0.4
        bins = np.linspace(lo, hi, 26)
        if a2.size:
            ax.hist(a2, bins=bins, color=C2, alpha=0.75,
                    label=f"BRICS 생성 {a2.size}개", zorder=3)
        ax.hist(a1, bins=bins, histtype="step", color=C1, lw=1.8,
                label=f"ChEMBL 후보 {a1.size}개", zorder=5)
        if redock and redock.get("top_pose_affinity") is not None:
            v = redock["top_pose_affinity"]
            ax.axvline(v, color=INK, lw=1.4, ls="--", zorder=4)
            ax.text(v, ax.get_ylim()[1] * 0.96,
                    f" 이매티닙 재도킹 {v:.2f}", fontsize=8, va="top", ha="left",
                    rotation=90, color=INK)
        ax.set_xlabel("도킹 affinity (kcal/mol · 낮을수록 강하게 결합)")
        ax.set_ylabel("화합물 수")
        ax.set_title("도킹 결합 점수 분포")
        ax.legend(loc="upper left")
        tidy(ax)
        save(fig, "fig4_docking.png", f"후보 {a1.size} / BRICS {a2.size}")
    else:
        skipped.append("fig4 도킹")

    # ---------- 5. affinity vs CNN pose score ----------
    c1, c2 = fnum(dock, "best_cnn_pose_score"), fnum(dockb, "best_cnn_pose_score")
    if a1.size and c1.size == a1.size:
        fig, ax = plt.subplots(figsize=(5.2, 3.6))
        ax.scatter(a1, c1, s=34, color=C1, edgecolor="white", lw=0.8,
                   label=f"ChEMBL 후보 {a1.size}개", zorder=3)
        if a2.size and c2.size == a2.size:
            ax.scatter(a2, c2, s=26, color=C2, edgecolor="white", lw=0.7,
                       label=f"BRICS 생성 {a2.size}개", zorder=3)
        if a1.size > 2:
            r = np.corrcoef(np.concatenate([a1, a2]) if a2.size else a1,
                            np.concatenate([c1, c2]) if c2.size else c1)[0, 1]
            ax.text(0.03, 0.04, f"상관계수 r = {r:.2f}", transform=ax.transAxes,
                    fontsize=8, color=INK2)
        ax.set_xlabel("affinity (kcal/mol · 낮을수록 좋다)")
        ax.set_ylabel("CNN pose score (높을수록 좋다)")
        ax.set_title("두 도킹 지표는 서로 다른 것을 잰다")
        ax.legend(loc="lower left")
        tidy(ax, "both")
        save(fig, "fig5_affinity_vs_cnn.png", "두 지표 비교")
    else:
        skipped.append("fig5 affinity vs CNN")

    # ---------- 6. 활성 예측 vs 도킹 ----------
    if dock and top100:
        pm = {}
        for r in top100:
            k = r.get("id") or r.get("chembl_id")
            v = r.get("pred_pchembl") or r.get("pred")
            if k and v:
                try:
                    pm[k] = float(v)
                except ValueError:
                    pass
        xs, ys = [], []
        for r in dock:
            if r["id"] in pm:
                xs.append(pm[r["id"]]); ys.append(float(r["best_affinity"]))
        if len(xs) >= 5:
            fig, ax = plt.subplots(figsize=(5.2, 3.6))
            ax.scatter(xs, ys, s=34, color=C1, edgecolor="white", lw=0.8, zorder=3)
            r = np.corrcoef(xs, ys)[0, 1]
            ax.text(0.03, 0.06, f"상관계수 r = {r:.2f}  (n = {len(xs)})",
                    transform=ax.transAxes, fontsize=8, color=INK2)
            ax.set_xlabel("활성 예측 pChEMBL (높을수록 강하다)")
            ax.set_ylabel("도킹 affinity (낮을수록 강하다)")
            ax.set_title("서로 다른 두 모델의 판단 비교")
            tidy(ax, "both")
            save(fig, "fig6_activity_vs_docking.png", f"n={len(xs)}, r={r:.2f}")
        else:
            skipped.append("fig6 활성 vs 도킹 (짝지을 ID 부족)")
    else:
        skipped.append("fig6 활성 vs 도킹")

    # ---------- 7. 화학 공간 지도 ----------
    try:
        from rdkit import Chem, RDLogger
        from rdkit.Chem import rdFingerprintGenerator
        from sklearn.decomposition import PCA
        RDLogger.DisableLog("rdApp.*")
        gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)

        def fps(smis):
            out = []
            for s in smis:
                m = Chem.MolFromSmiles(s)
                if m is not None:
                    out.append(np.array(gen.GetFingerprint(m), dtype=np.int8))
            return np.array(out) if out else np.empty((0, 1024), dtype=np.int8)

        known = []
        for p in ("data/raw/abl1_bioactivity.csv", "data/abl1_bioactivity.csv"):
            rows = rd(p)
            if rows:
                col = next((c for c in rows[0] if "smiles" in c.lower()), None)
                if col:
                    known = [r[col] for r in rows[:600] if r[col]]
                break
        sc = [r["smiles"] for r in (dock or []) if r.get("smiles")]
        sb = [r["smiles"] for r in (dockb or []) if r.get("smiles")]
        Fk, Fc, Fb = fps(known), fps(sc), fps(sb)
        if Fc.shape[0] >= 3 and (Fk.shape[0] + Fb.shape[0]) >= 3:
            allf = np.vstack([x for x in (Fk, Fc, Fb) if x.shape[0]])
            # 지문은 차원이 높아 PCA 두 축으로는 거의 설명되지 않는다.
            # 비슷한 분자를 가깝게 놓는 t-SNE 를 쓰고, 실패하면 PCA 로 돌아간다.
            method = "t-SNE"
            try:
                from sklearn.manifold import TSNE
                per = max(5, min(30, (allf.shape[0] - 1) // 3))
                Z = TSNE(n_components=2, random_state=13, init="pca",
                         perplexity=per, max_iter=1000).fit_transform(allf.astype(float))
            except Exception:
                method = "PCA"
                Z = PCA(n_components=2, random_state=13).fit_transform(allf.astype(float))
            n_k, n_c = Fk.shape[0], Fc.shape[0]
            parts = {"k": Z[:n_k], "c": Z[n_k:n_k + n_c], "b": Z[n_k + n_c:]}
            fig, ax = plt.subplots(figsize=(5.6, 4.2))
            if n_k:
                z = parts["k"]
                ax.scatter(z[:, 0], z[:, 1], s=14, color="#c9c9c9", lw=0,
                           label=f"기지 ABL1 활성 {n_k}개", zorder=2)
            z = parts["c"]
            ax.scatter(z[:, 0], z[:, 1], s=40, color=C1, edgecolor="white", lw=0.8,
                       label=f"ChEMBL 후보 {n_c}개", zorder=4)
            if Fb.shape[0]:
                z = parts["b"]
                ax.scatter(z[:, 0], z[:, 1], s=30, color=C2, edgecolor="white", lw=0.7,
                           label=f"BRICS 생성 {Fb.shape[0]}개", zorder=3)
            ax.set_xlabel(f"{method} 축 1")
            ax.set_ylabel(f"{method} 축 2")
            ax.set_xticks([]); ax.set_yticks([])
            ax.set_title("화학 공간 — 탐색 범위가 넓어졌는가")
            ax.legend(loc="best")
            tidy(ax, "both")
            save(fig, "fig7_chemical_space.png",
                 f"{method} · 기지 {n_k} / 후보 {n_c} / BRICS {Fb.shape[0]}")
        else:
            skipped.append("fig7 화학 공간 (분자 부족)")
    except Exception as e:
        skipped.append(f"fig7 화학 공간 ({type(e).__name__})")

    # ---------- 8. 직렬 vs 병렬 ----------
    if par:
        fig, ax = plt.subplots(figsize=(4.6, 3.0))
        names = ["직렬\n작업자 1명", "병렬\n작업자 2명"]
        vals = [par["serial"]["wall_seconds"], par["parallel"]["wall_seconds"]]
        ax.bar(names, vals, width=0.5, color=[C1, C2], zorder=3)
        for i, v in enumerate(vals):
            ax.text(i, v * 1.02, f"{v:.0f}초", ha="center", fontsize=9, color=INK)
        ax.set_ylabel("전체 경과 시간 (초)")
        ax.set_title(f"같은 후보 {par['n_candidates']}개 · 속도 {par['speedup']:.2f}배 "
                     f"· 예측값 불일치 {par['n_mismatched']}건")
        ax.set_ylim(0, max(vals) * 1.18)
        tidy(ax)
        save(fig, "fig8_parallel.png", f"{par['speedup']:.2f}배")
    else:
        skipped.append("fig8 병렬 비교")

    # ---------- 9. 최종 후보 구조 ----------
    try:
        from rdkit import Chem
        from rdkit.Chem import Draw
        from rdkit.Chem.Scaffolds import MurckoScaffold as M
        pool = [r for r in (dock or []) if r.get("smiles")] + \
               [r for r in (dockb or []) if r.get("smiles")]
        best = sorted(pool, key=lambda r: float(r["best_affinity"]))[:6]
        if best:
            mols, legs, hls = [], [], []
            for r in best:
                m = Chem.MolFromSmiles(r["smiles"])
                if m is None:
                    continue
                mols.append(m)
                aff = float(r["best_affinity"])
                ha = m.GetNumHeavyAtoms()
                le = -aff / ha if ha else float("nan")
                # RDKit 기본 글꼴에 한글이 없어 이 라벨만 영어로 적는다
                legs.append(f"{r['id']}  affinity {aff:.2f}\n"
                            f"heavy atoms {ha}, LE {le:.3f}")
                try:
                    sc = M.GetScaffoldForMol(m)
                    hls.append(list(m.GetSubstructMatch(sc)))
                except Exception:
                    hls.append([])
            img = Draw.MolsToGridImage(mols, molsPerRow=3, subImgSize=(330, 290),
                                       legends=legs, highlightAtomLists=hls,
                                       returnPNG=False)
            img.save(O / "fig9_top_structures.png")
            nb = sum(1 for r in best if str(r.get("id", "")).upper().startswith("BRICS"))
            has = [m.GetNumHeavyAtoms() for m in mols]
            note = (f"상위 {len(mols)}개 (BRICS {nb}개 포함) · 골격 강조 · "
                    f"무거운 원자 {min(has)}~{max(has)}개 · LE 병기")
            if any(ord(c) > 0x2FFF for leg in legs for c in leg):
                overlaps.append("fig9: 구조 그림 라벨에 한글이 섞였다 "
                                "(RDKit 글꼴에 없어 글자가 사라진다)")
            made.append(("fig9_top_structures.png", note))
            print(f"  {'fig9_top_structures.png':34} {note}")
        else:
            skipped.append("fig9 구조 그림")
    except Exception as e:
        skipped.append(f"fig9 구조 그림 ({type(e).__name__})")

    # ---------- 정리 ----------
    (O / "figures_index.json").write_text(json.dumps(
        {"made": [{"file": n, "note": t} for n, t in made], "skipped": skipped},
        ensure_ascii=False, indent=2), encoding="utf-8")

    print(f"\n만든 그림 {len(made)}개 · 건너뛴 것 {len(skipped)}개")
    for s in skipped:
        print(f"  건너뜀 : {s}")
    mono = all(funnel_vals[i] >= funnel_vals[i + 1]
               for i in range(len(funnel_vals) - 1)) if len(funnel_vals) > 1 else True
    cr = rd(E / "tables/counts.csv")
    want = [int((r.get("남은 수") or "0").replace(",", ""))
            for r in (cr or []) if (r.get("남은 수") or "").replace(",", "").isdigit()]
    chk = [("그림 6개 이상", len(made) >= 6),
           ("글자끼리 겹치지 않는다", not overlaps),
           ("깔때기 값이 counts.csv 와 정확히 같다", bool(want) and funnel_vals == want),
           ("깔때기가 단조 감소한다", mono),
           ("모든 파일이 비어 있지 않다",
            all((O / n).exists() and (O / n).stat().st_size > 5000 for n, _ in made)),
           ("깔때기 그림 있음", any(n.startswith("fig1") for n, _ in made)),
           ("구조 그림 있음", any(n.startswith("fig9") for n, _ in made))]
    if overlaps:
        print(f"\n글자 겹침 {len(overlaps)}건")
        for o in overlaps:
            print(f"  {o}")
    print("\n검산")
    bad = 0
    for n, ok in chk:
        print(f"  {'통과' if ok else '실패'}  {n}")
        bad += not ok
    print(f"\n저장 : {O}/")
    print(f"검산 실패 {bad}개")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
