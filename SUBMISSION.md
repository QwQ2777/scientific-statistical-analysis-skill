# 作品提交说明：统计分析与结果解读 Skill（`scientific-statistical-analysis`）

## 一、好任务：解决什么真实问题，为什么值得做

科研数据分析的核心难点从来不是“能否跑出一个 p 值”，而是**确保统计口径正确、前提假设核验到位、效应大小与不确定性完整呈现、全流程可独立复算且结论表述严谨克制**。在实际实验记录、临床随访表、数据库（如 SQLite）导出表中，现有通用 Agent 与临时统计脚本经常出现七类致命失真：

1. **数据库字段与缺失/重复口径失控**：SQLite 动态类型导致数值列混入 `'NA'` 字符串，或把缺失值静默转为 `0`、静默整行删除却不交代删了多少；对真实存在的完全重复行既可能不加核查盲目膨胀样本量，也可能把合法重复观测误删而不做敏感性对照。
2. **研究设计与统计假设误用**：将 3 组及以上数据错误塞进两样本 t 检验；从未检验正态性（Shapiro-Wilk）与方差齐性（Brown-Forsythe Levene）就套用参数方法；对期望频数 `< 5` 的 2×2 列联表硬跑 $\chi^2$ 近似。
3. **只报 p 值、缺失效应量与置信区间**：报告中只有孤立 p 值，缺少匹配设计的效应量（Hedges' $g$、Cliff's $\delta$、$\omega^2$、$\eta_H^2$、$r/\rho$、Cramér's $V$、OR）及 95% 置信区间；甚至将 `p = 0.04` 夸大为“证明有效”，或将 95% 置信区间误解为个体观测范围。
4. **多重比较未校正与 p-hacking**：多组两两比较或多指标相关性筛选不做 Holm-Bonferroni / Benjamini-Hochberg FDR 校正。
5. **回归诊断缺席**：OLS 回归不检查残差正态性、异方差（Breusch-Pagan）与多重共线性（VIF），也不提供异方差稳健标准误（HC3）。
6. **图表误导与不可复算**：用掩盖分布和异常值的“均值柱状图（dynamite plot）”代替箱线/小提琴+散点+CI 图；代码缺乏固定随机种子、环境版本与独立复算校验，报告数字易与数据脱节。

将这些科研统计规范固化为可执行、带自动假设路由和 9 项独立复核不变量的 Skill，可让 Agent 稳定交付真正进入科研流程的分析结果与解释。

---

## 二、好作品：方案设计、关键流程、输入输出与适用边界

### 1. 核心架构与文件清单（18 个纯 UTF-8 文本文件，双后端保障）

本 Skill 入口为 [SKILL.md](./SKILL.md)，配套 5 个 Python 脚本、1 份决策树与公式参考、2 份声明式模板以及 1 组**脱敏合成 SQLite/CSV 最小示例**（全部为 UTF-8 文本，无二进制 `.db` 或文档，无软链接，无凭证）：

- **`SKILL.md`**：面向 64 请求 / 900s 预算设计的 6 阶段执行手册（环境与 SQLite 取证 → 设计与单位核查 → 声明式分析计划 → 统计与敏感性执行 → 9 项独立审计 → 诚实交付与契约核验）。
- **`scripts/inspect_stats_input.py`（Phase 0 取证器）**：
  - 生成不可变原始输入快照与 SHA-256；自动解析 `/input/case.json` 与 `output_contract`。
  - 使用严格只读 URI（`file:<path>?mode=ro`）探查 **SQLite 数据库**全部表/视图的 DDL、`PRAGMA table_info`、外键、精确行数、混合存储类型告警（如 `REAL` 列混入 `TEXT`）、单位元数据表、缺失率、完全重复行数、IQR 异常值数及零方差列。
- **`scripts/stats_engine.py`（Phase 2–3 双后端统计与解读引擎）**：
  - **双后端容错**：在 `scientific-python` 容器中自动调用 `scipy.stats` + `numpy`（记录精确包版本与固定随机种子），同时内置纯 Python 标准库精确分布函数（正则化不完全 Beta/Gamma、Student-$t$、$F$、$\chi^2$、Fisher 精确检验、Brown-Forsythe Levene、Welch ANOVA、Kruskal-Wallis、Mann-Whitney、Wilcoxon、OLS + HC3 稳健标准误 + Breusch-Pagan + VIF、固定种子 Bootstrap 95% CI、Holm-Bonferroni & BH-FDR），杜绝因包缺失崩溃。
  - **研究设计护栏与假设先验路由**：拒绝把 3 组塞入两样本检验；先检每组正态性与方差齐性再自动路由主检验（同时输出稳健伴随检验）；对 2 组独立/配对、$k \ge 3$ 多组、多指标相关、多元 OLS 回归及 $r \times c$ 列联表全面绑定匹配效应量、方向、公式与 95% CI。
  - **敏感性分析**：针对 IQR 异常值与完全重复行自动重跑主检验并报告 `conclusion_stable_at_0_05`，绝不静默删点或误删合法重复观测。
  - **严谨科研解读与图表建议**：程序化生成 `statistical_results.json` 与 `statistical_report.md`（保留高有效位科学计数法，绝不把极小 p 值截断成 `0.0`），明确区分统计显著与实际意义、标注 95% CI 含义边界、给出诚实图表选型建议。
- **`scripts/verify_stats.py`（Phase 4 独立 9 项统计一致性审计器）**：
  - **S1 样本账平**：验证 `n_raw`、`n_exact_duplicates`、`n_analyzed` 残差为 `0` 且与落盘 `analyzed_dataset.csv` 一致。
  - **S2 假设先验与设计基数合规**：每个推断检验均具备前置假设记录且分组数与方法匹配。
  - **S3 效应量与 95% CI 强制绑定**：拒绝孤立 p 值。
  - **S4 多重比较校正单调性**：多组两两比较与多变量相关均具 `p_holm` / `p_bh_fdr` 且满足 $p_{\text{raw}} \le p_{\text{adj}} \le 1$。
  - **S5 数学与区间-p 值一致性**：校验分位数序、$SD \ge 0$、均值/系数落入 CI、95% CI 是否跨 0 与双侧 $p < 0.05$ 一致。
  - **S6 独立重算抽检**：直接重读落盘数据独立复算均值、SD、中位数，确保报告零漂移（误差 `< 1e-4`）。
  - **S7 科学表述反夸大检查**：扫描拦截“证明有效 / proves causation / 95% of individual observations”等违禁表述，核验 CI 解读警示在位。
  - **S8 输出契约与产物存在性**：校验 `result.json` 含 `case_id`、全部 `output_contract` 字段及溯源字段。
  - **S9 Markdown 与 JSON 数字同步**。
- **`scripts/plot_helper.py`**：当案例需要可视化产物时，利用 `matplotlib` 生成高分辨率箱线+原始散点+均值 95% CI 图及 OLS 拟合+残差诊断图（无 `matplotlib` 时优雅跳过）。
- **`references/statistical_decision_guide.md`、`templates/`、`examples/synthetic_sqlite_case/`、`scripts/run_self_test.py`**：提供可复用的统计决策树、计划模板、脱敏合成 SQLite/CSV 端到端样例与回归测试套件。

### 2. 调用方式

```bash
# 1. 只读取证（SQLite + CSV/JSON）与快照
python3 "${SKILL_DIR}/scripts/inspect_stats_input.py" --input-dir /input --work-dir /app/work --case-json /input/case.json

# 2. 按任务要求编写 /app/work/analysis_spec.json 后运行统计引擎
python3 "${SKILL_DIR}/scripts/stats_engine.py" --spec /app/work/analysis_spec.json --out-dir /app/output --work-dir /app/work

# 3. 独立 9 项不变量统计审计与契约核验
python3 "${SKILL_DIR}/scripts/verify_stats.py" --output-dir /app/output --work-dir /app/work --case-json /input/case.json --require-result-json --strict
```

### 3. 适用条件与不适用边界

- **适用场景**：数值/分类/配对/多组科研表格与 SQLite 数据库的描述统计、假设检验、效应量与置信区间估计、多重比较校正、敏感性分析及结果解读。
- **不适用范围**：实验方案设计、前瞻性样本量/功效估算、完整学术论文撰写；在字段单位缺失或仅观测相关性时，本 Skill 明确标示待确认与非因果边界，不做越界推断。

---

## 三、好效果：核心增益与离线实测验证

> **诚实声明**：正式 3 个案例（UCI Concrete/Iris/Wine 快照及 SQLite 数据库）与白板对照由平台 Harbor 评测环境统一运行；以下验证数据仅来自本提交包自带的**脱敏合成测试集（`scripts/run_self_test.py`）**，**不代表平台正式评测分数**。

### 1. 相对基础 Agent 的关键提升

| 环节 | 基础 Agent 常见失误 | 本 Skill 确定性保障 |
|---|---|---|
| SQLite 与数据清洗 | 写模式误改 DB；忽略 `REAL` 列中的 `'NA'` 文本；盲目 `fillna(0)` 或静默删重复 | `?mode=ro` 只读取证、混合类型告警、精确样本账平、`keep_with_sensitivity` 敏感性对照 |
| 检验选择与多重校正 | 3 组误跑 t 检验；跳过正态/方差齐性检查；漏掉多重比较校正 | 设计基数护栏 + Shapiro-Wilk/Levene 自动路由 + Holm-Bonferroni & BH-FDR 双校正 |
| 效应量、CI 与回归 | 只报 p 值；忽略异方差和共线性；小 p 值截断为 `0.0` | 每项检验绑定 Hedges' $g$/Cliff's $\delta$/$\omega^2$/$\eta_H^2$/Cramér's $V$ + 95% CI；OLS 内置 HC3 & VIF |
| 可核验性与严谨解读 | 报告数字手写漂移；把 `p<0.05` 写成“证明有效” | `verify_stats.py` 9 项独立复核（含独立重算抽检与反夸大文本审计） |

### 2. 离线全量测试实测结果（Python 3.12.16，零告警全部通过）

1. **双后端一致性与 SQLite 端到端验证（`sqlite_end_to_end`）**：通过 `build_synthetic_db.py` 生成临时 SQLite 库（含 `variable_metadata` 单位表、混合 `TEXT` `'NA'` 故障、精确重复行与极端异常值），`inspect_stats_input.py` 精准捕获全部异常；`stats_engine.py` 在 `scipy+numpy` 与纯标准库两套后端下交叉比对（ANOVA $p$、Kruskal-Wallis $H$、Levene $F$、OLS HC3 标准误、Fisher 精确检验 $p$）**全部吻合（误差 `< 1e-4` / `< 1e-6`）**，`verify_stats.py` **9/9 项不变量全部 PASS**。
2. **设计护栏与自动路由（`design_guard_and_routing`）**：成功拦截 3 组数据进入 `two_group_independent`（`blocked_design_mismatch`）；异方差两正态组自动路由至 Welch $t$；期望频数 `< 5` 的 2×2 列联表自动路由至 Fisher 精确检验并输出 OR 与 95% CI。
3. **极端异常处理（`reliability_edge_cases`）**：样本量不足（$n=1$）、组内零方差（$SD=0$）、高缺失率（$>20\%$）+ 全空列、字段单位未声明及损坏 SQLite 文件均零崩溃并完整记录结构化异常。
4. **契约校验与篡改/夸大拦截（`contract_and_tamper_overclaim`）**：合法 `result.json` 9/9 PASS；人为篡改均值并注入“p=0.04 证明有效”后，`verify_stats.py` 立即触发 `S6` 与 `S7` 精准拦截（`FAIL`）。
