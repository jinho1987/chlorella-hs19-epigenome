# CpG methylation of *Chlorella* sp. HS19, with HS2 and ALE on the same reference

**English** · [한국어](#한국어) · Page: `index.html` (English), `ko.html` (한국어)

Draft of 2026-12-24; **provisional, unpublished data**. One sample per strain, no replicates; HS19 is from a different sequencing run. Open `index.html` for the full page (figure, tables, the 24 variant sites).

- **Same pipeline, same reference:** HiFi methylation calls for HS19, HS2 and ALE mapped to the HS2 assembly; CpG 5mC with modkit; one annotation throughout.
- **Architecture is shared:** gene-body methylation with a promoter valley. Mean CpG methylation per nuclear site: HS2 78.6%, ALE 77.3%, HS19 74.3% (HS19 calls have a higher floor, 18% against 11%, and a lower ceiling, so compare patterns, not levels).
- **ALE vs HS2:** about half of the 1,952 windows that differ by 20 points or more are also seen in HS19 in the same direction; in 702 of them (36%) ALE and HS19 agree against HS2. 928 windows (0.9% of all) are ALE-specific candidates.
- **Not done:** 6mA comparison across strains (HS19's file was not called like HS2's and ALE's), replicates, repeat methylation with a proper repeat library.

![Three-strain comparison](assets/fig_three_strain_methylation.png)

Data: `data/` (windows as `windows_three.tsv.gz`, 9.5 MB). Rebuild the page with `python build_pages.py`.

---

## 한국어

전체 페이지(그림, 표, 변이 부위 24곳)는 `ko.html`을 여십시오. 2026-12-24 초안이며 **잠정 결과, 미발표 데이터**입니다. 균주당 시료 하나, 반복 없음, HS19는 다른 시퀀싱 실행입니다.

- **같은 파이프라인, 같은 기준 서열:** HS19, HS2, ALE의 HiFi 메틸화 호출을 HS2 어셈블리에 매핑, modkit으로 CpG 5mC 계산, 주석은 하나만 사용.
- **구조는 공통:** 프로모터 골짜기를 가진 유전자 몸통 메틸화. 핵 부위당 평균 CpG 메틸화: HS2 78.6%, ALE 77.3%, HS19 74.3% (HS19 호출은 바닥이 18%로 11%보다 높고 상한이 낮으므로 수준이 아니라 양상을 비교).
- **ALE 대 HS2:** 20포인트 이상 다른 1,952개 창의 약 절반은 HS19에서도 같은 방향으로 나타나며, 702개(36%)에서는 ALE와 HS19가 HS2에 맞서 일치합니다. 928개 창(전체의 0.9%)은 ALE 특이 후보입니다.
- **하지 않은 것:** 균주 간 6mA 비교(HS19 파일은 HS2·ALE와 같은 방식으로 호출되지 않음), 반복 실험, 제대로 된 반복서열 라이브러리를 쓴 반복서열 메틸화.
