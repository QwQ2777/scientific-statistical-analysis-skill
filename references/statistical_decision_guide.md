# Scientific Statistical Decision Guide, Effect Sizes & Misuse Guardrails

This reference supplements `SKILL.md` with exact method-selection decision
trees, effect-size formulas, SQLite field pitfalls, and chart recommendations.

---

## 1. Method Selection Decision Tree (Assumptions BEFORE Tests)

### A. Two Independent Groups ($k = 2$)
1. **Check $n$ and variance first**:
   - If $n_1 < 2$ or $n_2 < 2$: **stop** inferential testing; report descriptives only + `insufficient_sample_size`.
   - If $SD_1 = 0$ or $SD_2 = 0$: flag `zero_variance_group`; avoid dividing by zero in Student's $t$ / Hedges' $g$; use Mann-Whitney $U$ + raw difference.
2. **Test normality per group** (Shapiro-Wilk for $3 \le n \le 5000$, D'Agostino-Pearson for $n > 5000$) and **variance homogeneity** (Brown-Forsythe median-centered Levene):
   - Non-normal ($p < 0.05$ in either group) or strongly skewed small sample → **Primary: Mann-Whitney $U$** (tie-corrected), Companion: Welch's $t$.
   - Normal & unequal variances (Levene $p < 0.05$) → **Primary: Welch's $t$** (Welch-Satterthwaite $df$), Companion: Mann-Whitney $U$.
   - Normal & equal variances → **Primary: Welch's $t$ (or Student's $t$)**, Companion: Mann-Whitney $U$.
3. **Mandatory bound effect sizes & 95% CIs**:
   - Mean difference $\Delta\bar{x}$ (in original units) + 95% CI
   - Bias-corrected **Hedges' $g$** ($J(df) = 1 - \frac{3}{4\cdot df - 1}$) + 95% CI
   - **Hodges-Lehmann median shift** + 95% bootstrap CI
   - **Cliff's $\delta$** ($P(X>Y) - P(X<Y)$, numerically identical to rank-biserial $r_{\text{rb}}$) + 95% bootstrap CI

### B. Two Paired Groups (Repeated / Matched Pairs)
- Compute differences $d_i = x_{A,i} - x_{B,i}$ on complete pairs only (report dropped incomplete pairs explicitly).
- Test normality of $d_i$:
  - Normal → **Paired $t$-test** + mean diff (95% CI) + **Hedges' $g_z$**.
  - Non-normal → **Wilcoxon signed-rank test** + median paired diff (95% bootstrap CI) + rank-biserial $r$.

### C. Three or More Independent Groups ($k \ge 3$)
- **NEVER apply a 2-sample $t$-test to $k \ge 3$ groups.**
- Test normality per group + Brown-Forsythe Levene:
  - Non-normal in $\ge 1$ group or zero-variance → **Primary: Kruskal-Wallis $H$**, Companion: Welch's ANOVA. Effect sizes: $\epsilon^2 = H/(N-1)$ and $\eta_H^2 = \max(0, (H - k + 1)/(N - k))$ + 95% bootstrap CI.
  - Normal & heteroscedastic → **Primary: Welch's ANOVA**, Companion: Kruskal-Wallis $H$. Effect sizes: $\eta^2$, $\omega^2$ + 95% bootstrap CI.
  - Normal & homoscedastic → **Primary: One-way ANOVA**, Companion: Kruskal-Wallis $H$. Effect sizes: $\eta^2 = SS_B/SS_T$, bias-corrected $\omega^2 = (SS_B - (k-1)MS_W)/(SS_T + MS_W)$ + 95% bootstrap CI.
- **Pairwise post-hoc** across all $\binom{k}{2}$ pairs:
  - Match primary paradigm (Welch $t$ / Games-Howell vs Mann-Whitney $U$).
  - Report **both** `p_raw`, **Holm-Bonferroni** `p_holm` (FWER control), and **Benjamini-Hochberg** `p_bh_fdr` (FDR control), plus per-pair mean diff, 95% CI, Hedges' $g$, and Cliff's $\delta$.

### D. Continuous Association & Regression
- **Correlation**: Report Pearson $r$ (Fisher-$z$ 95% CI), Spearman $\rho$ (bootstrap 95% CI), and Kendall $\tau_b$. Route primary to **Spearman $\rho$** whenever bivariate normality fails OR $|r - \rho| > 0.15$ (nonlinearity / leverage outlier warning). Adjust $p$-values (Holm & BH-FDR) when screening multiple predictors.
- **OLS Regression**: Always check residual normality (Shapiro-Wilk), heteroscedasticity (**Breusch-Pagan** $LM = n R_{\text{aux}}^2$), and multicollinearity (**VIF** when $k \ge 2$, flag VIF > 5 / > 10). Report both classical SEs AND heteroscedasticity-robust **HC3** SEs / 95% CIs; default primary inference to HC3 whenever Breusch-Pagan $p < 0.05$.

### E. Categorical Contingency Tables ($r \times c$)
- Check minimum expected cell count $E_{\min} = \min_{i,j} (R_i C_j / N)$:
  - If $2 \times 2$ and $E_{\min} < 5$: route primary to **Fisher's exact test**.
  - Else: **Pearson $\chi^2$** (warn if $E_{\min} < 5$ in larger tables).
- Bind **Bergsma (2013) bias-corrected Cramér's $V$** (with 95% bootstrap CI), plus Odds Ratio (Haldane-Anscombe 0.5 correction on zero cells) and Risk Difference (95% CI) for $2 \times 2$ tables.

---

## 2. SQLite & Scientific Field Pitfalls

1. **Read-only access**: Always connect via `sqlite3.connect("file:<path>?mode=ro", uri=True)` so `/input/*.db` is never modified or lock-corrupted.
2. **Dynamic typing traps**: SQLite uses type affinity, NOT strict enforcement—a `REAL` column can silently hold `'NA'`, `''`, or `'12.4 mg/L'` as `TEXT`. Always inspect `PRAGMA table_info` AND observed Python types; never coerce missing text to `0`.
3. **Exact duplicate rows in real datasets**: Benchmark and experimental tables (e.g., engineering mix snapshots or morphological datasets) can contain legitimate identical feature+outcome rows. Check data dictionary / primary keys before deduplicating, and always run a **duplicate sensitivity check** (`keep_with_sensitivity`).
4. **Unit provenance**: Look for companion metadata/dictionary tables in SQLite (`units`, `schema`, `metadata`, `variables`) or JSON/MD files in `/input/`. If a numeric column's unit is unspecified, explicitly flag `unit_unspecified` rather than inventing a unit.

---

## 3. Chart Selection Matrix

| Analysis Design | Recommended Honest Chart | Discouraged Anti-Pattern |
|---|---|---|
| 2 or $k \ge 3$ independent groups | Box/violin plot + jittered raw points + mean & 95% CI error bar | Bar-of-means-only ("dynamite plot") hiding distribution & outliers |
| Paired before/after | Paired slopegraph + histogram/dotplot of paired differences with 0 line | Unpaired bar chart ignoring within-subject pairing |
| Normality & regression diagnostics | Q-Q plot; Residuals vs. Fitted scatter | Blindly assuming normality without visual/formal check |
| Continuous correlation / regression | Scatter + fitted curve + 95% confidence band | Reporting $R^2$ without plotting nonlinearity/leverage |
| Categorical contingency | 100% stacked or grouped proportion bar with exact $n$ & 95% CIs | Pie charts or percentages without sample denominators $n$ |

---

## 4. Result Interpretation Anti-Patterns (Strictly Forbidden)

- Never write "$p < 0.05$ proves the treatment works" / "p=0.04 证明有效". Instead report effect size, unit difference, 95% CI, assumption checks, and whether the difference is practically meaningful.
- Never claim a 95% CI contains 95% of individual observations (it reflects uncertainty of the population parameter estimate under repeated sampling).
- Never claim correlation or observational regression proves causation.
- Never hide failed assumptions, dropped rows, outlier sensitivity shifts, or unspecified units.
