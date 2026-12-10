# ANALYSIS_INDEX.md — where the numbers for each report section live

File map only; no report text. Regenerate everything with the CFSPOPCON venv:
`~/venvs/popcon/Scripts/python.exe tools/compare.py`, `tools/sensitivity.py`, `tools/claim_check.py`.

## Report part 1 — Ignitor claims (≤ 2 pages)
| Need | File |
|---|---|
| Claimed values with sources and conflicts | PARAMS.md §A, §D (limit tiers), §H (profiles) |
| Claimed vs model, side by side | results/step8/claim_check.md (tables A–D), claim_check_A.csv, claim_check_B.csv |
| Required H for ignition per scaling | results/step8/claim_check.md table B; results/step7/H_scan.png |
| Which inputs move the answer most | results/step7/tornado_own_iter97l.png (claim's own basis), tornado_*_*.png, summary.md |
| Full POPCON figures (8 baselines) | results/step7/popcon_{own,matched}_{ipb98y2,iter89p,iter97l,iter97l_lim}.png |
| 9 MA H-mode Q ≥ 10 claim | results/step8/claim_check.md table C |
| CFSPOPCON's own POPCONs | results/step5/cfspopcon_*.png (β_N contour there is wrong, LOG session 6 item 3) |

## Report part 2 — gen-AI tool vs CFSPOPCON (≤ 2 pages)
| Need | File |
|---|---|
| Pre-registered agreement bands | DIFFERENCES.md §0 |
| Matched-convention agreement (2a) | results/step6/summary.md (levels B, B′, C); points.csv; contour_shift.csv |
| Contour overlays | results/step6/overlay_{brems,kr}_{ipb98y2,iter97l}.png |
| Own-convention disagreement and its causes | results/step6/summary.md (level D, attribution table); attribution.csv |
| List of every convention difference (2b) | DIFFERENCES.md §1 (#1–23), §3 |
| CFSPOPCON defects found | DIFFERENCES.md §2 |
| Physics included in s906_popcon.py (2b) | s906_popcon.py docstring + Device fields; PARAMS.md §F, §G, §I; tests/test_popcon.py (31 tests) |
| Install / example / modified-input run | LOG.md session 3 (install), session 5 step 4; results/step4/*.png |

## Report part 3 — feedback (≤ 1 page)
| Need | File |
|---|---|
| Time spent per step, what broke, workarounds | LOG.md (sessions 1–7, "Broke" items) |
| What the AI got wrong and how it was caught | LOG.md session 5 (He bug via tests), session 6 (β_N unit), session 7 (branch wording, #23) |
| Data the AI could not reach | LOG.md session 1 (paywalled NF 2001 paper, PDF parsing), PARAMS.md "Not read directly" |

## Open items you still own
- PARAMS.md "Confirmed" column: all ☐. Check the sourced values against the PDFs yourself.
- Primary references never read by the AI: Coppi et al. NF 41 (2001); Troyon 1984; Greenwald 1988; Martin 2008; ITER Physics Basis 1999.
- Second gen-AI tool for the comparison the assignment suggests: not done.
- Sensitivity ranges marked "chosen" have no source.
