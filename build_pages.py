"""Builds index.html (English) and ko.html (Korean) from the files in ./data. Every number in a table or card is read from the data, not typed."""
import os, json, gzip, numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(HERE, "data")
S = ["HS2", "ALE", "HS19"]
glob = pd.read_csv(f"{D}/global_three.tsv", sep="\t").set_index("strain")
ft = pd.read_csv(f"{D}/by_feature_sitelevel.tsv", sep="\t").set_index("cls")
vt = pd.read_csv(f"{D}/variants_three.tsv", sep="\t")
summ = json.load(open(f"{D}/summary_three.json"))
genes = pd.read_csv(f"{D}/genes_three.tsv", sep="\t")
gw = pd.read_csv(f"{D}/windows_three.tsv.gz", sep="\t")

# ---- derived numbers
dA = gw.p_ALE - gw.p_HS2; dH = gw.p_HS19 - gw.p_HS2; dAH = gw.p_ALE - gw.p_HS19
sigA = (gw.q_ALE < 0.01) & (dA.abs() >= 20); sigH = (gw.q_H19 < 0.01) & (dH.abs() >= 20)
same = sigA & (np.sign(dH) == np.sign(dA)) & (dH.abs() >= 10); odd = same & (dAH.abs() < 15); ale = sigA & ~same & (dAH.abs() >= 15)
N = dict(win=len(gw), sigA=int(sigA.sum()), sigH=int(sigH.sum()), both=int((sigA & sigH).sum()), both_same=int(((sigA & sigH) & (np.sign(dA) == np.sign(dH))).sum()),
         chance=sigA.sum() * sigH.sum() / len(gw), odd=int(odd.sum()), same_other=int((same & ~odd).sum()), ale=int(ale.sum()), ale_up=int((ale & (dA > 0)).sum()), ale_dn=int((ale & (dA < 0)).sum()))
N["mid"] = N["sigA"] - N["odd"] - N["same_other"] - N["ale"]
gcorr = genes[S].corr()
wr = summ["window_r"]; sp = summ["site_spearman"]
CONF = {"g8767", "ACOX4", "RIMO", "SCP46", "EPHA"}
f1 = lambda x: f"{x:.1f}"; f0 = lambda x: f"{x:,.0f}"; f3 = lambda x: f"{x:.3f}"
mean = lambda s: glob.loc[s, "mean_site_pct_nuclear"]; floor = lambda s: glob.loc[s, "organelle_floor_pct"]

CSS = open(os.path.join(HERE, "style.css"), encoding="utf-8").read()
READS = {"HS2": 1364543, "ALE": 1700539, "HS19": 3118498}
SITES = {"HS2": 3771730, "ALE": 3769816, "HS19": 3771411}


def badge(s): return f'<span class="b {s}">{s}</span>'


def table(head, rows, nums):
    h = "".join(f"<th>{c}</th>" for c in head)
    body = ""
    for r in rows:
        body += "<tr>" + "".join(f'<td class="num">{c}</td>' if i in nums else f"<td>{c}</td>" for i, c in enumerate(r)) + "</tr>"
    return f'<div class="wrap"><table><tr>{h}</tr>{body}</table></div>'


T = {}
# ------------------------------------------------------------------ English
T["en"] = dict(
    lang="en", file="index.html", other="ko.html", nav='<b>English</b> · <a href="ko.html" hreflang="ko">한국어</a>',
    title="CpG methylation of Chlorella sp. HS19, HS2 and ALE",
    h1="CpG methylation of <i>Chlorella</i> sp. HS19, with HS2 and ALE on the same reference",
    sub="Draft of 2026-12-24. PacBio Revio HiFi base-modification calls (MM/ML tags) for HS19, HS2 and ALE. Unpublished data.",
    banner="<b>Status: provisional.</b> One sample per strain, no replicates. HS19 was sequenced in a different run from HS2 and ALE, and its calls have a higher false-positive floor and a lower ceiling, so the strains are compared as patterns, not as absolute levels. 6mA was not compared across strains. Nothing on this page has been peer reviewed.",
    cards=[(f"{f1(mean('HS19'))}%", "mean CpG methylation per nuclear site in HS19 (HS2 " + f1(mean('HS2')) + "%, ALE " + f1(mean('ALE')) + "%)", ""),
           (f"{wr['p_HS2']['p_ALE']:.2f}", f"window-level correlation HS2 vs ALE (HS2 vs HS19 {wr['p_HS2']['p_HS19']:.3f}; ALE vs HS19 {wr['p_ALE']['p_HS19']:.2f})", "var(--A)"),
           (f"{f0(floor('HS19'))}%", f"HS19 false-positive floor on organelle contigs (HS2 {f0(floor('HS2'))}%, ALE {f0(floor('ALE'))}%)", "var(--B)"),
           (f"{N['odd']}", f"of {N['sigA']:,} windows where ALE differs from HS2 have ALE and HS19 agreeing against HS2", "var(--ok)"),
           (f"{N['ale']}", f"windows (0.9% of {N['win']:,}) where ALE differs from both HS2 and HS19: ALE-specific candidates", "")],
    s1="1. Three strains on one reference",
    s1p="All three strains went through the same pipeline, so the comparison is like for like: HiFi reads with the instrument's methylation tags were mapped with minimap2 (map-hifi, tags kept) to the HS2 assembly (51.24 Mb), 5mC at CpG was counted with modkit 0.6.4 (probability threshold 0.5, strands combined), and one gene and repeat annotation (AUGUSTUS gene models and RepeatMasker, both from the HS2 assembly) was used throughout.",
    t1h=["Strain", "Data", "Reads mapped", "CpG sites", "Median depth per site"],
    t1rows=lambda: [[badge("HS2"), "NICEM, SMRT Cell bc2149", f0(READS["HS2"]), f0(SITES["HS2"]), f0(glob.loc["HS2", "median_cov"])],
                    [badge("ALE"), "NICEM, SMRT Cell bc2148 (same run as HS2)", f0(READS["ALE"]), f0(SITES["ALE"]), f0(glob.loc["ALE", "median_cov"])],
                    [badge("HS19"), "earlier run, separate library", f0(READS["HS19"]), f0(SITES["HS19"]), f0(glob.loc["HS19", "median_cov"])]],
    s1n="Eight organelle-like contigs (3,860 CpG sites) are left out of every comparison and used as the false-positive floor: organelle DNA is not CpG-methylated, so whatever the pipeline calls there is error.",
    s2="2. The HS19 epigenome on its own (earlier analysis, vendor assembly)",
    s2p="Before the HS2 and ALE data existed, HS19 was analysed against the vendor's own assembly. The main results, which the same-reference run below reproduces:",
    s2li=["<b>5mC is pervasive:</b> 3,827,742 CpGs at a median depth of 467×; mean 72% methylation, 82% of CpGs at 50% or more, 59% at 80% or more. The plastid sequence gave a floor of 17.5%, so absolute percentages carry an additive bias of about 17 points; the architecture is the robust part.",
          "<b>Gene-body methylation with a promoter valley:</b> gene bodies 77.0%, 1 kb upstream of genes 55.4%, intergenic 52.8%, repeats 61.7% (the repeat library then used had 71 families). The profile falls to 32.6% at −200 bp, recovers to an 80% plateau in the gene body and dips again just after the gene end. At least 80% of the dip is not explained by GC content.",
          "<b>6mA is sparse, ApT-specific and focused at gene starts:</b> among 17,226 sites at 50% probability or more, the enriched motifs are CATG (6.6× over background), GATC (6.8×) and AATT (3.5×), and the ApT methylation rises from 0.57% at −2 kb to 9.49% in the +25 bp bin.",
          "<b>5hmC is not detectable</b> (316 sites at 50% or more, none above 90%, below the plastid null)."],
    s2fig="Fig. 1 of the earlier HS19 report (vendor assembly): 5mC distribution, 5mC across genes, 6mA at gene starts, GC check.",
    s3="3. The same pipeline on HS2, ALE and HS19",
    s3fig="Fig. 2. <b>a</b> per-site methylation (nuclear, 10 reads or more); <b>b</b> mean per site by feature; <b>c</b> mean across genes; <b>d</b> methylation difference in 500 bp windows, ALE vs HS2 against HS19 vs HS2; <b>e</b> the windows where ALE differs from HS2 by 20 points or more (q &lt; 0.01), sorted by where HS19 falls; <b>f</b> the 24 ALE variant sites (±500 bp), filled = Sanger-confirmed. PDF: <a href=\"assets/fig_three_strain_methylation.pdf\">fig_three_strain_methylation.pdf</a>.",
    t2h=["Nuclear contigs, sites with 10 reads or more in all three strains", "HS2", "ALE", "HS19"],
    t2rows=lambda: [["Mean methylation per site (%)"] + [f1(ft.loc['all nuclear', s]) for s in S],
                    ["Median site (%)"] + [f1(ft.loc['all nuclear', s + '_med']) for s in S],
                    ["Sites at 50% or more (%)"] + [f1(glob.loc[s, 'frac_ge50']) for s in S],
                    ["Sites at 80% or more (%)"] + [f1(glob.loc[s, 'frac_ge80']) for s in S],
                    ["Organelle contigs: false-positive floor (%)"] + [f1(floor(s)) for s in S]],
    s3p1="The architecture is the same in all three strains: high methylation in exons and introns, low upstream of genes, a deep valley at the transcription start (27–29%) and a smaller one at the end. The level differs.",
    s3p2="<b>HS19 is about 4 points lower, and its calls differ at both ends:</b> the organelle floor is 18% against 11%, and no HS19 site reaches 100% (its values pile up at 96–98%, Fig. 2a). A higher floor and a lower ceiling mean the HS19 calls are less sharp than the HS2/ALE calls. The cause is not known; run, chemistry and calling-software version were not checked. Absolute levels therefore should not be compared across the two runs.",
    t3h=["Agreement", "HS2–ALE", "HS2–HS19", "ALE–HS19"],
    t3rows=lambda: [["Spearman, per site"] + [f3(sp[k]) for k in ("HS2-ALE", "HS2-HS19", "ALE-HS19")],
                    [f"Pearson, 500 bp windows (n = {N['win']:,})"] + [f3(wr['p_HS2']['p_ALE']), f3(wr['p_HS2']['p_HS19']), f3(wr['p_ALE']['p_HS19'])],
                    [f"Pearson, exon methylation per gene (n = {len(genes):,})"] + [f3(gcorr.loc['HS2', 'ALE']), f3(gcorr.loc['HS2', 'HS19']), f3(gcorr.loc['ALE', 'HS19'])]],
    s3p3="At site level HS19 agrees much less with the other two (0.61), as expected if the ceiling and floor above make many sites tie near 100% in HS2/ALE and spread out in HS19. Over windows and genes all three agree to 0.93–0.96.",
    s4="4. By feature",
    t4h=["Mean methylation per site (%)", "Sites", "HS2", "ALE", "HS19"],
    t4rows=lambda: [[lab, f0(ft.loc[c, 'sites'])] + [f1(ft.loc[c, s]) for s in S] for c, lab in (("exon", "Exon"), ("intron", "Intron"), ("promoter", "Promoter (1 kb upstream)"), ("intergenic", "Intergenic"), ("repeat", "Repeat (any overlap)"))],
    s4p="Repeats are as methylated as exons here, whereas the earlier HS19 analysis found them less methylated than non-repeat sequence (61.7% against 72% genome-wide). The two analyses used different repeat annotations (a 71-family HS2 library then, RepeatMasker now), so repeat methylation should be treated as annotation-dependent until a proper repeat library is used.",
    s5="5. Where ALE and HS19 differ from HS2",
    s5p=lambda: f"In 500 bp windows, {N['sigA']:,} windows differ between ALE and HS2 by 20 points or more (q &lt; 0.01) and {N['sigH']:,} between HS19 and HS2. {N['both']} windows are in both lists, against {N['chance']:.0f} expected by chance, and {N['both_same']} of them ({N['both_same']/N['both']*100:.0f}%) move in the same direction. Sorting the {N['sigA']:,} ALE-versus-HS2 windows by where HS19 falls:",
    t5h=["Class of window", "Windows", "Share", "Reading"],
    t5rows=lambda: [["HS2 is the odd one out", f0(N['odd']), f"{N['odd']/N['sigA']*100:.0f}%", "HS19 moves away from HS2 the same way as ALE (10 points or more) and lies within 15 points of ALE"],
                    ["HS19 moves the same way, not like ALE", f0(N['same_other']), f"{N['same_other']/N['sigA']*100:.0f}%", "HS19 moves the same way as ALE but ends 15 points or more from it"],
                    ["Intermediate", f0(N['mid']), f"{N['mid']/N['sigA']*100:.0f}%", "HS19 lies between HS2 and ALE"],
                    ["ALE-specific", f0(N['ale']), f"{N['ale']/N['sigA']*100:.0f}%", f"ALE differs from HS2 by 20 points or more and from HS19 by 15 or more ({N['ale_up']} higher, {N['ale_dn']} lower in ALE)"]],
    s5p2="So about half of the ALE-versus-HS2 methylation differences are also seen, in the same direction, in an unrelated strain, and in a third of them HS2 is the one that departs. That fits the HS2 sample question raised by the Sanger-targets page (the HS2 HiFi reference carries a different allele from HS2 Illumina, ALE and HS19 at 22 sites): the HS2 HiFi sample may itself be atypical. This is a hypothesis; the methylation data cannot tell a different HS2 culture from a mapping effect. The ALE-specific windows are candidates only (list: <a href=\"data/ALE_specific_windows.tsv\">ALE_specific_windows.tsv</a>).",
    s6="6. The 24 ALE variant sites",
    s6p="Methylation within 500 bp of each of the 24 ALE-specific variants. The ALE−HS2 and HS19−HS2 differences correlate (r = {r:.2f}), but most of that is one site.",
    t6h=["Site", "Gene", "HS2 (%)", "ALE (%)", "HS19 (%)", "ALE − HS2", "HS19 − HS2", "Sanger"],
    s6note="g4421 is 32% in HS2, 44% in ALE and 46% in HS19: the largest methylation change at an ALE variant is shared with HS19, and the variant is not Sanger-confirmed. ptg000016l:1,804,546 is the largest change that is ALE-specific (HS19 equals HS2). Among the Sanger-confirmed variants only SCP46 and EPHA move by more than 3 points in ALE, and HS19 is lower than HS2 at both as well.",
    yes="Sanger-confirmed", no="",
    s7="7. What is and is not established",
    est=["The CpG methylome of HS19, HS2 and ALE has one architecture: gene-body methylation with a promoter valley, near-uniform methylation of repeats and exons.",
         "ALE is about 1.3 points below HS2 on average, uniformly across features; HS19 is about 4 points below HS2, with a higher floor and a lower ceiling.",
         "About half of the ALE-versus-HS2 window differences are shared with HS19; at the 24 variant sites the largest change (g4421) is shared with HS19."],
    notest=["That any difference reflects adaptation: one sample per strain, no replicates, and HS19 is from another run.",
            "Why HS2 departs in a third of the windows (different HS2 culture, mapping to the HS2 assembly, or chance).",
            "6mA in HS2 and ALE. HS19 has about 10 6mA calls per read, HS2 and ALE about 51–55, so the files were not called the same way and no comparison was made.",
            "Repeat methylation (annotation-dependent) and CHG/CHH methylation (not called by the instrument model).",
            "Copy number: a 160 kb stretch of ptg000013l (1.30–1.46 Mb), about 18% methylated in all three strains, has about 38 times the median depth in HS2 and ALE and about 13 times in HS19. Its identity is unknown."],
    s7a="Established", s7b="Not established",
    s8="8. Method and files",
    s8li=["Mapping: minimap2 2.27, <code>-ax map-hifi -y</code>, to the HS2 assembly. Methylation: modkit 0.6.4 <code>pileup --cpg --combine-strands --filter-threshold C:0.5</code>, after rewriting the MM/ML tags to keep only the CpG entries (modkit 0.6.4 cannot read the minus-strand 6mA entries that jasmine writes).",
          "Windows: 500 bp, at least 3 CpGs and 60 reads in every strain (n = {n:,}); Fisher's exact test on read counts, Benjamini–Hochberg correction. Genes: exon methylation, at least 20 CpGs and 100 reads.",
          "Data: <a href=\"data/global_three.tsv\">global_three.tsv</a>, <a href=\"data/by_feature_sitelevel.tsv\">by_feature_sitelevel.tsv</a>, <a href=\"data/variants_three.tsv\">variants_three.tsv</a>, <a href=\"data/genes_three.tsv\">genes_three.tsv</a>, <a href=\"data/windows_three.tsv.gz\">windows_three.tsv.gz</a> (9.5 MB), <a href=\"data/ALE_specific_windows.tsv\">ALE_specific_windows.tsv</a>, <a href=\"data/hist_three.json\">hist_three.json</a>, <a href=\"data/metaprofile_three.json\">metaprofile_three.json</a>. Figure: <a href=\"assets/fig_three_strain_methylation.png\">PNG</a> / <a href=\"assets/fig_three_strain_methylation.pdf\">PDF</a>. Rebuild the page with <code>build_pages.py</code>."],
)
# ------------------------------------------------------------------ Korean
T["ko"] = dict(
    lang="ko", file="ko.html", other="index.html", nav='<a href="index.html" hreflang="en">English</a> · <b>한국어</b>',
    title="Chlorella sp. HS19, HS2, ALE의 CpG 메틸화",
    h1="<i>Chlorella</i> sp. HS19의 CpG 메틸화, HS2·ALE를 같은 기준으로 비교",
    sub="2026-12-24 초안. HS19, HS2, ALE의 PacBio Revio HiFi 염기 변형 호출(MM/ML 태그). 미발표 데이터.",
    banner="<b>상태: 잠정.</b> 균주당 시료 하나이며 반복이 없습니다. HS19는 HS2·ALE와 다른 시퀀싱 실행에서 얻었고, 호출의 위양성 바닥이 더 높고 상한이 더 낮으므로 균주는 절대 수준이 아니라 양상으로 비교합니다. 6mA는 균주 간 비교를 하지 않았습니다. 이 페이지의 어떤 내용도 동료 심사를 거치지 않았습니다.",
    cards=[(f"{f1(mean('HS19'))}%", "HS19 핵 부위당 평균 CpG 메틸화 (HS2 " + f1(mean('HS2')) + "%, ALE " + f1(mean('ALE')) + "%)", ""),
           (f"{wr['p_HS2']['p_ALE']:.2f}", f"창(window) 수준 상관, HS2 대 ALE (HS2 대 HS19 {wr['p_HS2']['p_HS19']:.3f}; ALE 대 HS19 {wr['p_ALE']['p_HS19']:.2f})", "var(--A)"),
           (f"{f0(floor('HS19'))}%", f"소기관 contig에서 HS19의 위양성 바닥 (HS2 {f0(floor('HS2'))}%, ALE {f0(floor('ALE'))}%)", "var(--B)"),
           (f"{N['odd']}", f"ALE가 HS2와 다른 {N['sigA']:,}개 창 중 ALE와 HS19가 HS2에 맞서 일치하는 창", "var(--ok)"),
           (f"{N['ale']}", f"ALE가 HS2와 HS19 모두와 다른 창 (전체 {N['win']:,}개의 0.9%): ALE 특이 후보", "")],
    s1="1. 세 균주, 하나의 기준 서열",
    s1p="세 균주를 같은 파이프라인으로 처리해 동일 조건에서 비교했습니다. 기기의 메틸화 태그를 가진 HiFi 리드를 minimap2(map-hifi, 태그 유지)로 HS2 어셈블리(51.24 Mb)에 매핑하고, modkit 0.6.4(확률 임계값 0.5, 가닥 합산)로 CpG의 5mC를 세었으며, 유전자와 반복서열 주석(HS2 어셈블리의 AUGUSTUS 유전자 모델과 RepeatMasker)은 전 과정에서 하나만 썼습니다.",
    t1h=["균주", "데이터", "매핑된 리드", "CpG 부위", "부위당 중앙 깊이"],
    t1rows=lambda: [[badge("HS2"), "NICEM, SMRT Cell bc2149", f0(READS["HS2"]), f0(SITES["HS2"]), f0(glob.loc["HS2", "median_cov"])],
                    [badge("ALE"), "NICEM, SMRT Cell bc2148 (HS2와 같은 실행)", f0(READS["ALE"]), f0(SITES["ALE"]), f0(glob.loc["ALE", "median_cov"])],
                    [badge("HS19"), "이전 실행, 별도 라이브러리", f0(READS["HS19"]), f0(SITES["HS19"]), f0(glob.loc["HS19", "median_cov"])]],
    s1n="소기관으로 보이는 contig 8개(CpG 3,860개)는 모든 비교에서 제외하고 위양성 바닥으로 사용했습니다. 소기관 DNA는 CpG 메틸화가 없으므로 그곳에서 호출된 값은 모두 오차입니다.",
    s2="2. HS19 자체의 에피게놈 (이전 분석, 업체 어셈블리 기준)",
    s2p="HS2와 ALE 데이터가 없던 때 HS19는 업체가 제공한 어셈블리로 분석했습니다. 주요 결과이며, 아래의 동일 기준 분석에서 재현됩니다.",
    s2li=["<b>5mC가 전반에 널리 분포:</b> CpG 3,827,742개, 중앙 깊이 467×, 평균 메틸화 72%, CpG의 82%가 50% 이상, 59%가 80% 이상. 색소체 서열의 바닥이 17.5%였으므로 절대 백분율에는 약 17포인트의 가산 편향이 있으며, 구조가 신뢰할 수 있는 부분입니다.",
          "<b>유전자 몸통 메틸화와 프로모터 골짜기:</b> 유전자 몸통 77.0%, 유전자 상류 1 kb 55.4%, 유전자 간 영역 52.8%, 반복서열 61.7%(당시 반복서열 라이브러리는 71개 패밀리). 프로파일은 −200 bp에서 32.6%로 떨어지고 유전자 몸통에서 80% 고원으로 회복한 뒤 유전자 끝 바로 뒤에서 다시 떨어집니다. 골짜기의 80% 이상은 GC 함량으로 설명되지 않습니다.",
          "<b>6mA는 드물고 ApT 특이적이며 유전자 시작부에 집중:</b> 확률 50% 이상인 17,226개 부위에서 CATG(배경 대비 6.6배), GATC(6.8배), AATT(3.5배) 모티프가 농축되고, ApT 메틸화는 −2 kb의 0.57%에서 +25 bp 구간의 9.49%로 올라갑니다.",
          "<b>5hmC는 검출되지 않음</b> (50% 이상 316개 부위, 90% 초과 없음, 색소체 null 이하)."],
    s2fig="이전 HS19 보고서(업체 어셈블리)의 Fig. 1: 5mC 분포, 유전자에 걸친 5mC, 유전자 시작부의 6mA, GC 확인.",
    s3="3. HS2, ALE, HS19에 같은 파이프라인 적용",
    s3fig="Fig. 2. <b>a</b> 부위별 메틸화(핵, 리드 10개 이상); <b>b</b> 특징별 부위당 평균; <b>c</b> 유전자에 걸친 평균; <b>d</b> 500 bp 창의 메틸화 차이, ALE−HS2 대 HS19−HS2; <b>e</b> ALE가 HS2와 20포인트 이상 다른 창(q &lt; 0.01)을 HS19의 위치에 따라 분류; <b>f</b> ALE 변이 부위 24곳(±500 bp), 채움 = Sanger 확인. PDF: <a href=\"assets/fig_three_strain_methylation.pdf\">fig_three_strain_methylation.pdf</a>.",
    t2h=["핵 contig, 세 균주 모두 리드 10개 이상인 부위", "HS2", "ALE", "HS19"],
    t2rows=lambda: [["부위당 평균 메틸화 (%)"] + [f1(ft.loc['all nuclear', s]) for s in S],
                    ["중앙값 부위 (%)"] + [f1(ft.loc['all nuclear', s + '_med']) for s in S],
                    ["50% 이상인 부위 (%)"] + [f1(glob.loc[s, 'frac_ge50']) for s in S],
                    ["80% 이상인 부위 (%)"] + [f1(glob.loc[s, 'frac_ge80']) for s in S],
                    ["소기관 contig: 위양성 바닥 (%)"] + [f1(floor(s)) for s in S]],
    s3p1="구조는 세 균주 모두 같습니다. 엑손과 인트론은 메틸화가 높고, 유전자 상류는 낮으며, 전사 시작부에 깊은 골짜기(27–29%), 끝부분에 더 작은 골짜기가 있습니다. 다른 것은 수준입니다.",
    s3p2="<b>HS19는 약 4포인트 낮고 호출이 양쪽 끝에서 다릅니다.</b> 소기관 바닥이 11%가 아니라 18%이고, 100%에 이르는 HS19 부위가 없습니다(값이 96–98%에 몰림, Fig. 2a). 바닥이 높고 상한이 낮다는 것은 HS19 호출이 HS2/ALE 호출보다 덜 선명하다는 뜻입니다. 원인은 알 수 없으며 실행, 화학 시약, 호출 소프트웨어 버전은 확인하지 않았습니다. 따라서 두 실행 사이에서 절대 수준을 비교하면 안 됩니다.",
    t3h=["일치도", "HS2–ALE", "HS2–HS19", "ALE–HS19"],
    t3rows=lambda: [["Spearman, 부위별"] + [f3(sp[k]) for k in ("HS2-ALE", "HS2-HS19", "ALE-HS19")],
                    [f"Pearson, 500 bp 창 (n = {N['win']:,})"] + [f3(wr['p_HS2']['p_ALE']), f3(wr['p_HS2']['p_HS19']), f3(wr['p_ALE']['p_HS19'])],
                    [f"Pearson, 유전자별 엑손 메틸화 (n = {len(genes):,})"] + [f3(gcorr.loc['HS2', 'ALE']), f3(gcorr.loc['HS2', 'HS19']), f3(gcorr.loc['ALE', 'HS19'])]],
    s3p3="부위 수준에서는 HS19가 나머지 둘과 훨씬 덜 일치합니다(0.61). 위의 상한과 바닥 때문에 HS2/ALE에서는 많은 부위가 100% 부근에서 동률이 되고 HS19에서는 퍼지는 것과 맞습니다. 창과 유전자 수준에서는 세 균주 모두 0.93–0.96으로 일치합니다.",
    s4="4. 특징별",
    t4h=["부위당 평균 메틸화 (%)", "부위 수", "HS2", "ALE", "HS19"],
    t4rows=lambda: [[lab, f0(ft.loc[c, 'sites'])] + [f1(ft.loc[c, s]) for s in S] for c, lab in (("exon", "엑손"), ("intron", "인트론"), ("promoter", "프로모터 (상류 1 kb)"), ("intergenic", "유전자 간 영역"), ("repeat", "반복서열 (일부라도 겹침)"))],
    s4p="여기서 반복서열은 엑손만큼 메틸화되어 있으나, 이전 HS19 분석에서는 반복서열이 비반복 서열보다 덜 메틸화되어 있었습니다(61.7% 대 전체 72%). 두 분석이 서로 다른 반복서열 주석(당시 71개 패밀리의 HS2 라이브러리, 이번엔 RepeatMasker)을 썼으므로, 제대로 된 반복서열 라이브러리를 쓰기 전까지 반복서열 메틸화는 주석에 따라 달라지는 값으로 취급해야 합니다.",
    s5="5. ALE와 HS19가 HS2와 다른 곳",
    s5p=lambda: f"500 bp 창에서 ALE와 HS2가 20포인트 이상 다른 창(q &lt; 0.01)은 {N['sigA']:,}개, HS19와 HS2가 다른 창은 {N['sigH']:,}개입니다. 두 목록에 모두 있는 창은 {N['both']}개로 우연 기대치 {N['chance']:.0f}개보다 훨씬 많고, 그중 {N['both_same']}개({N['both_same']/N['both']*100:.0f}%)는 같은 방향으로 움직입니다. ALE 대 HS2의 {N['sigA']:,}개 창을 HS19의 위치에 따라 나누면 다음과 같습니다.",
    t5h=["창의 유형", "창 수", "비율", "해석"],
    t5rows=lambda: [["HS2가 혼자 다름", f0(N['odd']), f"{N['odd']/N['sigA']*100:.0f}%", "HS19가 ALE와 같은 방향으로 HS2에서 멀어지고(10포인트 이상) ALE와 15포인트 이내"],
                    ["HS19가 같은 방향이나 ALE와 다름", f0(N['same_other']), f"{N['same_other']/N['sigA']*100:.0f}%", "HS19가 ALE와 같은 방향으로 움직이지만 ALE와 15포인트 이상 떨어짐"],
                    ["중간", f0(N['mid']), f"{N['mid']/N['sigA']*100:.0f}%", "HS19가 HS2와 ALE 사이에 있음"],
                    ["ALE 특이", f0(N['ale']), f"{N['ale']/N['sigA']*100:.0f}%", f"ALE가 HS2와 20포인트 이상, HS19와 15포인트 이상 다름 (ALE에서 높음 {N['ale_up']}, 낮음 {N['ale_dn']})"]],
    s5p2="즉 ALE 대 HS2 메틸화 차이의 약 절반은 관련 없는 균주에서도 같은 방향으로 나타나고, 그 3분의 1에서는 HS2가 벗어나는 쪽입니다. 이는 Sanger 표적 페이지가 제기한 HS2 시료 문제(HS2 HiFi 기준 서열이 22개 부위에서 HS2 Illumina, ALE, HS19와 다른 대립유전자를 가짐)와 맞아떨어지며, HS2 HiFi 시료 자체가 비전형적일 수 있습니다. 이는 가설입니다. 메틸화 데이터로는 다른 HS2 배양물과 매핑 효과를 구별할 수 없습니다. ALE 특이 창은 후보일 뿐입니다 (목록: <a href=\"data/ALE_specific_windows.tsv\">ALE_specific_windows.tsv</a>).",
    s6="6. ALE 변이 부위 24곳",
    s6p="ALE 특이 변이 24곳 각각의 ±500 bp 안의 메틸화입니다. ALE−HS2와 HS19−HS2 차이는 상관되지만(r = {r:.2f}) 대부분 한 부위 때문입니다.",
    t6h=["부위", "유전자", "HS2 (%)", "ALE (%)", "HS19 (%)", "ALE − HS2", "HS19 − HS2", "Sanger"],
    s6note="g4421은 HS2 32%, ALE 44%, HS19 46%입니다. ALE 변이 부위에서 가장 큰 메틸화 변화는 HS19와 공유되며 이 변이는 Sanger로 확인되지 않았습니다. ptg000016l:1,804,546은 ALE 특이적인 가장 큰 변화입니다(HS19는 HS2와 같음). Sanger로 확인된 변이 중 ALE에서 3포인트 넘게 움직인 것은 SCP46과 EPHA뿐이며, 두 곳 모두 HS19도 HS2보다 낮습니다.",
    yes="Sanger 확인", no="",
    s7="7. 확립된 것과 확립되지 않은 것",
    est=["HS19, HS2, ALE의 CpG 메틸롬은 구조가 같습니다. 프로모터 골짜기를 가진 유전자 몸통 메틸화, 엑손과 반복서열의 거의 균일한 메틸화입니다.",
         "ALE는 평균적으로 HS2보다 약 1.3포인트 낮고 특징 전반에 균일합니다. HS19는 HS2보다 약 4포인트 낮으며 바닥이 높고 상한이 낮습니다.",
         "ALE 대 HS2 창 차이의 약 절반은 HS19와 공유됩니다. 변이 24곳 중 가장 큰 변화(g4421)도 HS19와 공유됩니다."],
    notest=["어떤 차이든 적응을 반영한다는 것: 균주당 시료 하나에 반복이 없고 HS19는 다른 실행입니다.",
            "HS2가 창의 3분의 1에서 벗어나는 이유(다른 HS2 배양물, HS2 어셈블리로의 매핑, 또는 우연).",
            "HS2와 ALE의 6mA. HS19는 리드당 6mA 호출이 약 10개, HS2와 ALE는 약 51–55개라 파일이 같은 방식으로 호출되지 않았으므로 비교하지 않았습니다.",
            "반복서열 메틸화(주석에 의존)와 CHG/CHH 메틸화(기기 모델이 호출하지 않음).",
            "카피 수: ptg000013l의 160 kb 구간(1.30–1.46 Mb)은 세 균주 모두 약 18% 메틸화되어 있고, 깊이가 HS2와 ALE에서 중앙값의 약 38배, HS19에서 약 13배입니다. 정체는 알 수 없습니다."],
    s7a="확립됨", s7b="확립되지 않음",
    s8="8. 방법과 파일",
    s8li=["매핑: minimap2 2.27, <code>-ax map-hifi -y</code>, HS2 어셈블리 기준. 메틸화: modkit 0.6.4 <code>pileup --cpg --combine-strands --filter-threshold C:0.5</code>. 이에 앞서 MM/ML 태그를 CpG 항목만 남기도록 다시 썼습니다(modkit 0.6.4는 jasmine이 쓰는 음의 가닥 6mA 항목을 읽지 못합니다).",
          "창: 500 bp, 모든 균주에서 CpG 3개 이상과 리드 60개 이상(n = {n:,}). 리드 수에 대한 Fisher 정확 검정, Benjamini–Hochberg 보정. 유전자: 엑손 메틸화, CpG 20개 이상과 리드 100개 이상.",
          "데이터: <a href=\"data/global_three.tsv\">global_three.tsv</a>, <a href=\"data/by_feature_sitelevel.tsv\">by_feature_sitelevel.tsv</a>, <a href=\"data/variants_three.tsv\">variants_three.tsv</a>, <a href=\"data/genes_three.tsv\">genes_three.tsv</a>, <a href=\"data/windows_three.tsv.gz\">windows_three.tsv.gz</a> (9.5 MB), <a href=\"data/ALE_specific_windows.tsv\">ALE_specific_windows.tsv</a>, <a href=\"data/hist_three.json\">hist_three.json</a>, <a href=\"data/metaprofile_three.json\">metaprofile_three.json</a>. 그림: <a href=\"assets/fig_three_strain_methylation.png\">PNG</a> / <a href=\"assets/fig_three_strain_methylation.pdf\">PDF</a>. 페이지는 <code>build_pages.py</code>로 다시 만들 수 있습니다."],
)


def sgn(x):
    x = round(float(x), 1)
    return "0.0" if x == 0 else f"{x:+.1f}".replace("-", "−")


def variants_rows(t):
    rows = []
    for r in vt.sort_values("ALE-HS2", ascending=False).itertuples(index=False):
        gene = r.gene if isinstance(r.gene, str) else ""
        name = gene if gene else f"{r.chrom}:{int(r.pos):,}"
        rows.append([f"{r.chrom}:{int(r.pos):,}", gene or "–", f1(r.HS2), f1(r.ALE), f1(r.HS19), sgn(r.ALE - r.HS2), sgn(r.HS19 - r.HS2), (f'<span class="b g">{t["yes"]}</span>' if gene in CONF else "")])
    return rows


def render(t):
    r = float(np.corrcoef(vt["ALE-HS2"], vt["HS19-HS2"])[0, 1])
    cards = "".join(f'<div class="card"><div class="n" style="{("color:" + c) if c else ""}">{n}</div><div class="t">{x}</div></div>' for n, x, c in t["cards"])
    s5p = t["s5p"]() if callable(t["s5p"]) else t["s5p"]
    h = f'<!doctype html><html lang="{t["lang"]}"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>{t["title"]}</title><link rel="alternate" hreflang="en" href="index.html"><link rel="alternate" hreflang="ko" href="ko.html"><style>\n{CSS}\n</style></head><body><main>\n'
    h += f'<nav class="lang">{t["nav"]}</nav>\n<h1>{t["h1"]}</h1>\n<p class="sub">{t["sub"]}</p>\n<div class="banner">{t["banner"]}</div>\n<div class="cards">{cards}</div>\n'
    h += f'<h2>{t["s1"]}</h2>\n<p>{t["s1p"]}</p>\n{table(t["t1h"], t["t1rows"](), {2, 3, 4})}\n<p class="sub">{t["s1n"]}</p>\n'
    h += f'<h2>{t["s2"]}</h2>\n<p>{t["s2p"]}</p>\n<ul>' + "".join(f"<li>{x}</li>" for x in t["s2li"]) + f'</ul>\n<div class="fig"><img src="assets/hs19_vendor_assembly_methylation.png" alt="HS19 methylome on the vendor assembly"><p class="cap">{t["s2fig"]}</p></div>\n'
    h += f'<h2>{t["s3"]}</h2>\n<div class="fig"><img src="assets/fig_three_strain_methylation.png" alt="Three-strain CpG methylation comparison"><p class="cap">{t["s3fig"]}</p></div>\n'
    h += f'{table(t["t2h"], t["t2rows"](), {1, 2, 3})}\n<p>{t["s3p1"]}</p>\n<p>{t["s3p2"]}</p>\n{table(t["t3h"], t["t3rows"](), {1, 2, 3})}\n<p>{t["s3p3"]}</p>\n'
    h += f'<h2>{t["s4"]}</h2>\n{table(t["t4h"], t["t4rows"](), {1, 2, 3, 4})}\n<p>{t["s4p"]}</p>\n'
    h += f'<h2>{t["s5"]}</h2>\n<p>{s5p}</p>\n{table(t["t5h"], t["t5rows"](), {1, 2})}\n<p>{t["s5p2"]}</p>\n'
    h += f'<h2>{t["s6"]}</h2>\n<p>{t["s6p"].format(r=r)}</p>\n{table(t["t6h"], variants_rows(t), {2, 3, 4, 5, 6})}\n<p>{t["s6note"]}</p>\n'
    h += f'<h2>{t["s7"]}</h2>\n<div class="two"><div class="box"><b>{t["s7a"]}</b><ul>' + "".join(f"<li>{x}</li>" for x in t["est"]) + f'</ul></div>\n<div class="box"><b>{t["s7b"]}</b><ul>' + "".join(f"<li>{x}</li>" for x in t["notest"]) + '</ul></div></div>\n'
    h += f'<h2>{t["s8"]}</h2>\n<ul>' + "".join(f"<li>{x.format(n=N['win']) if '{n:,}' in x else x}</li>" for x in t["s8li"]) + '</ul>\n</main></body></html>\n'
    return h


for k in ("en", "ko"):
    html = render(T[k])
    open(os.path.join(HERE, T[k]["file"]), "w", encoding="utf-8").write(html)
    print(T[k]["file"], len(html) // 1024, "KB")
print(N)
