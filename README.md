# One Row, Two Datasets: A Silent Bug in DESeq2 `lfcShrink` (Literature Scale & 12 High-Visibility Biomedical Studies)

**Author:** Ben Kamholtz (NSW, Australia · `ben@whetstone.com.au` · [ORCID: 0009-0002-7144-2239](https://orcid.org/0009-0002-7144-2239))  
**Zenodo Archive DOI:** [`10.5281/zenodo.24589134`](https://doi.org/10.5281/zenodo.24589134)  
**Interactive Explorer:** [https://whetstone.com.au/deseq2/](https://whetstone.com.au/deseq2/) (or open offline [`index.html`](./index.html))  
**Human-Readable Showcase PDF:** [`DESeq2_SplitBrain_Communication.pdf`](./DESeq2_SplitBrain_Communication.pdf)  
**Peer-Review Technical Audit PDF:** [`DESeq2_SplitBrain_Technical_Audit.pdf`](./DESeq2_SplitBrain_Technical_Audit.pdf)  
**Drop-In R Audit & Fix Script:** [`code/deseq2_splitbrain_check.R`](./code/deseq2_splitbrain_check.R)

> **Upstream Fix Shipped (`DESeq2 1.55.1`, 28 Nov 2026):** Following our audit on [thelovelab/DESeq2#136](https://github.com/thelovelab/DESeq2/issues/136), Michael Love implemented `lfcShrink(..., useReplaced = TRUE)`, a default mixed-provenance runtime `message()`, an updated vignette section, and unit tests in commit [`0bbdc83`](https://github.com/thelovelab/DESeq2/commit/0bbdc838df687fba8ca4bfef87a5ddb6f20e0f9f) (crediting Jaret Arnold / `@musharna` and `@bennybuoy` in `NEWS`). For `DESeq2 <= 1.54.0` (current Bioconductor release versions), use the 5-line workaround or `code/deseq2_splitbrain_check.R` below.

---

## Credit Where Due

Credit for first reporting this bug upstream belongs to **Jaret Arnold (`musharna`, Virginia Tech)**, who filed [thelovelab/DESeq2 Issue #136](https://github.com/thelovelab/DESeq2/issues/136) on 1 October 2026 (*"`lfcShrink` (`apeglm` and `normal`) uses original counts for genes refit after outlier replacement"*). Arnold pinpointed the exact source lines (`R/lfcShrink.R:354` for `apeglm` and `:293` for `normal`, shifted `+9` to `:363` and `:302` after commit `66bb31a`), cited DESeq2's own `getContrast()` precedent (`R/results.R:811`), provided a seeded minimal reproducer, and proposed the exact fix. The issue was closed 26 minutes later without changing the code, instead adding a 9-line manual note in commit [`66bb31a`](https://github.com/thelovelab/DESeq2/commit/66bb31ad3a9f745ce2d2b770038e90a67aa8ee54) stating that `lfcShrink` uses original counts.

Independently surfaced overnight when a `Gemini 4 Neon` verifier in Antigravity halted a dormant TCGA cancer reanalysis assuming our own script had broken something—re-running against upstream `DESeq2::lfcShrink()`, discovering upstream `DESeq2` itself dropped `replaceCounts`, patching around it, and moving forward—this release delivers the full empirical and formal proof: **primary-source method verification (Love et al. 2014 `Sec11`/`Sec4` and Zhu et al. 2019), a formal mathematical proof (`Proposition 1`), 48 Monte Carlo calibration stress tests, a 16-cohort TCGA pan-cancer sweep (`533,223` tests; `1,301`/`1,414` significant flips), live OpenAlex & PubMed Central exposure counts, end-to-end live audits of 12/12 purposively selected high-visibility & recent published `n >= 7` papers (plus 6 negative controls/near-misses), Python `PyDESeq2` parity confirmation, an interactive real-R simulator, a hardened R audit utility, and a proposed backward-compatible Bioconductor `useReplaced` patch.** *(Extending this forensic approach to `DESeq2`'s C++ core and four other flagship RNA-seq packages—`PyDESeq2`, `limma`, `edgeR`, and `sva`—surfaced additional live issues being submitted to maintainers and released separately in Part 2.)*

---

## Author Note & Epistemic Scope

> I hold a Bachelor of Biomedical Science (Advanced Medical Research) and a Master of Teaching (Secondary) from the University of Newcastle (NSW, Australia), and work as an independent researcher and secondary science educator rather than a formally trained biostatistician or full-time computational biologist. My final undergraduate research project—a TCGA pan-cancer drug-repurposing analysis (GEPIA → Human Protein Atlas → DrugBank)—was the original seed for the NTR cancer reanalysis during which Google Neon (in stock Antigravity CLI) surfaced this DESeq2 bug. I do not claim to derive or verify every step of the underlying negative-binomial empirical Bayes mathematics by hand. Instead, every conclusion here rests on evidence that any researcher can directly inspect, re-run, and falsify: executable R and Python scripts, 48 seeded Monte Carlo calibration stress tests, 16 TCGA cohorts (`533,223` tests), live replays of 12 published cohorts (including exact published-table reproductions), independent non-DESeq2 comparators (`limma-voom`, Wilcoxon rank tests, `edgeR`, and external 180-patient cohort validation), and open SHA-256 archived ledgers. Formal scrutiny, replication, or critique from professional biostatisticians is explicitly welcomed.

---

## Key Findings at a Glance

| Metric | Verified Result |
|---|---|
| **Core Bug (`DESeq2` `1.16.0`–`1.53.7`, since April 2017)** | When `n >= 7` replicates per design cell (`minReplicatesForReplace = 7`), `DESeq()` replaces Cook's outliers to fit dispersions (`α*`) and Wald `pvalue`/`padj`, then restores raw counts to `counts(dds)`. `lfcShrink("apeglm" \| "normal")` reads raw counts back while reusing `α*`, `τ*`, and `padj`—printing opposite-sign LFCs beside significant tests (`+4.51` directly next to `stat = −8.36` in the same row). Formal proof in Technical Audit **Proposition 1**. |
| **Calibration Collapse (48 Monte Carlo Datasets)** | `0.0%` 95% interval coverage under single-sample spikes; `7.55%` full-list false-sign rate at `s < 0.005` (`15×` above `0.5%` nominal); `608/625` (`n=10`) & `521/624` (`n=25`) significant row contradictions. |
| **16-Cohort TCGA Pan-Cancer Breakage (`7,762` Biopsies)** | Across `533,223` gene–cohort tests (`16` cohorts; `56,751` [`10.64%`] Cook-replaced under `poscounts`, `59,252` under `ratio`), default `apeglm` produces `12,431` `\|ΔLFC\| > 1` shifts and **`1,301` (`poscounts`) / `1,414` (`ratio`)** significant (`padj < 0.05`) sign reversals across **`16/16` cohorts** (`93.5%` Wilcoxon rank agreement; **`1,301 → 0` / `1,414 → 0`** after the fix). The nested 4-cohort multi-estimator subset (`BRCA`, `KICH`, `ESCA`, `COAD`; `136,483` tests) accounts for `564` flips (`91.3%` `voom`, `92.4%` Wilcoxon). |
| **Literature Exposure (Live OpenAlex & PMC)** | `107,567` DESeq2 citations; `2,376` `apeglm` citations (`1,273` [`53.6%`] since 2024 alone); `2,108` OA PMC full-text papers naming `DESeq2` + `lfcShrink`/`apeglm`; `21.3%` (`45/211`) cross `n >= 7` → **`~450–500+` OA paper lower bound**. |
| **Published Papers Audited Live (`2021–2026`)** | **`12/12` (`100%`)** purposively selected high-visibility & recent `n >= 7` `apeglm` papers altered (a visibility/accessibility sample from 3 earlier flagship cohorts + 9 prioritized recent open-access cohorts—not an exhaustive replay of all 45 `n >= 7` papers in the 211-paper prevalence screen, with zero suppressed nulls among live-executed cohorts, plus 6 verified negative controls/near-misses); **`11/12` (`91.7%`)** with `padj < 0.05` sign flips (`+ ↔ −`; `443` deduplicated flips), with swings up to `6–9` log₂ units (e.g., `MYH7` in TCGA-BRCA breast cancer `−7.84 → +1.33`, `SNORA33` in Chiaro et al. *npj Vaccines* 2025 ovarian cancer `+6.61 → −2.33`); **Main Fig. 4b** dots lost in Gorelick et al. (*Nature Metabolism* 2021); **2/2** externally significant AFib genes (`IGKV3-11`, `IGHV1-24`, Leblanc et al. *Nat. Cardiovasc. Res.* 2025) validated the *fixed* direction in an independent 180-patient cohort (`GSE69890`). Headline multi-gene themes survived across all 12 papers while individual candidate targets and GSEA ranks were silently inverted. |
| **Cross-Ecosystem Parity & Coming in Part 2** | Python's `PyDESeq2 0.6.0` (the Python DESeq2 mirror) replicated the exact same Cook's count-assay split (`58` `padj < 0.05` sign flips in TCGA-LUAD and `40` in TCGA-PAAD). Extending this forensic approach to `DESeq2`'s C++ core and four other flagship RNA-seq packages (`PyDESeq2`, `limma`, `edgeR`, `sva`) surfaced additional live issues being submitted to maintainers and released separately in **Part 2**. |

---

## Five-Line Fix Today (R / Bioconductor)

```r
# Inspect resultsNames(dds) and pass the explicit coefficient name
target_coef <- "condition_treated_vs_control"

dds_shrink <- dds
if ("replaceCounts" %in% assayNames(dds_shrink)) {
  counts(dds_shrink) <- counts(dds, replaced = TRUE)
}
res_fixed <- lfcShrink(dds_shrink, coef = target_coef, type = "apeglm") # or type = "normal"
```

Or run our drop-in audit utility (`code/deseq2_splitbrain_check.R`, self-tested 8/8 in both `DESeq2 1.46.0` and `1.50.2`):

```r
source("code/deseq2_splitbrain_check.R")
audit <- audit_lfcShrink_consistency(dds, coef = target_coef, type = "apeglm")
audit$sign_flips
res_clean <- audit$consistent_res
```

---

## Bundle Contents

- `index.html` — Self-contained offline interactive HTML explorer (28-run precomputed real-R simulator including `ashr`, animated TCGA-PAAD volcano with live hover & asymmetric-collapse analysis, 49-gene published gallery, and technical reference appendix).
- `DESeq2_SplitBrain_Communication.pdf` — Human-readable science communication & 12-paper audit edition (with plain-English Proposition 1 summary, 16-cohort TCGA breakage, severity-ranked 12-paper gallery, and Author Note).
- `DESeq2_SplitBrain_Technical_Audit.pdf` — Peer-review technical audit with formal Proposition 1 mathematical proof, primary-source Love (2014) / Zhu (2019) verification, full likelihood equations, sensitivity denominators, and audit ledger.
- `figures/` — High-resolution 300 DPI PNG and vector PDF versions of Figure 1 and Figure 2.
- `code/deseq2_splitbrain_check.R` — Guarded standalone R audit and fix script.
- `data/` — Precomputed real-R simulator grid (`simulator_real_r_grid.json`), frozen TCGA-PAAD ledgers, and 16-cohort TCGA breakage tables.
- `SHA256SUMS.txt` — Cryptographic checksums for all archived artifacts.
- `CITATION.cff` & `zenodo_metadata.json` — Standard citation and Zenodo archive metadata.

## License

- Code (`code/*.R`): **MIT License**
- Manuscripts, figures, HTML explorer, and data tables: **CC-BY-4.0**
