# Cyber Seeding 1223 投稿稿：修改说明、数据清单与提交前核对

## 1. 版本定位与修订范围

以作者上传的 `Cyber_Seeding_Manuscript_AuthorQueries-修复版本1223.docx` 为正文底稿，沿用此前补充材料版本。目标为 **The Plant Genome — Technical Advance**。题目保持为 **Cyber Seeding: a project-based web platform for G×E-aware genomic prediction and traceable breeding decision support**。核心是育种家的项目化基因组选择分析与决策支持软件平台，玉米杂交选择作为工作流演示，而非另行提出预测模型或证明普遍的育种增益。联盟链用于特定项目操作的记录与溯源，不将其表述为货币交易、原始基因组数据上链、数据确权或经过独立检验的隐私安全保证。

- 正文图1和图2完全采用作者本次上传的修复图件，未重新绘图；正文5张图的嵌入图像逐一核对 SHA-256，均与1223底稿一致。
- 现有结果、五个公式、作者顺序、基金和致谢保留；正文43条参考文献保留。沿用现有作者–年份体例，不转换为数字引用。本轮未重新联网逐篇核验文献，也未重新下载源数据；源链接完整性按作者确认处理。
- 清稿和批注稿内容、表格、图片完全一致，仅批注有区别。清稿无批注和修订标记，批注稿各有2项待确认备注。输出经过 Word 文件结构检查及 LibreOffice PDF 渲染，正文40页、补充材料16页；沿用正文 Times New Roman 12 pt、标题14 pt及图注等11 pt的层级，补充表格保留紧凑排版。

## 2. 正文和补充材料修改对应关系

| 位置 | 本轮处理 |
| --- | --- |
| 2.2 项目工作流 | 统一网页显示五折 PCC 算术均值，后端保留五折平均 RMSE；训练后用选定配置在完整训练群体重拟合和保存模型。 |
| 2.4.1 玉米资源 | 保留已确认的2014年237份亲本（207母本、30父本）及2015年6210个 NCII 组合、五个试验环境、72,137 SNP。JL为Changchun City, Jilin Province。 |
| 2.4.2 模型训练选择 | GBLUP、RF按性状和环境分别拟合，不使用环境协变量；DeepG×E为CNN与离散环境嵌入融合，按亲本ID分折，同一亲本所有环境记录在同一折；三个模型随机种子42。RF网格搜索用R²，具体搜索范围仅在S6展示；DeepG×E SGD、batch size 16、learning rate 0.001。每折先求RMSE，再对五折取平均；PCC同样取五折均值。保持训练阶段模型筛选与2015年杂交观察值用于回顾性评价之间的区别。未将共享随机种子误写为实测折成员完全相同。 |
| 2.4.5 人员操作实验 | 精简实验细节；两界面顺序随机、同样输入与提交标准、四任务依次操作、每个界面每任务记录一次配置至成功提交时间，不计排队或后端运行时间。依据作者已咨询单位伦理部门的说明，正式伦理审批不需要；编号匿名化，无身份信息披露。不虚构伦理编号、知情同意或书面豁免。 |
| 3.2、Discussion | 与2.4.2统一“mean fold PCC/RMSE”的用语，保留现有预测结果、EW误差和DTT敏感性结论。 |
| Supplemental Material / Data Availability | 公开源玉米数据链接覆盖亲本与杂交基因型及表型；附分析包提供图3、图5与相关补充结果的分析输入、代码和输出。保密提供审稿凭据。GitHub 尚未发布或提供链接，因此正文不写虚构仓库地址；批注提示作者补充。 |
| 补充材料封面及 S7 | 增加分析包说明，审稿账号通过投稿系统保密渠道提供；S7统一五折均值说明、模型输入方式与参数，S6保留模型网格和界面参数。S1水稻表型不擅改，批注提示可补充缩写释义。 |

## 3. 数据与复现资料清单

公开源数据（作者确认链接中包含2014亲本和2015杂交的基因型、表型）：

https://ftp.cngb.org/pub/CNSA/data3/CNP0001565/zeamap/99_MaizegoResources/01_CUBIC_related/

网站：https://db.genomics.cn/gs/login

`Cyber_Seeding_GitHub_1223.zip` 为待上传的仓库目录（解压后将目录内文件上传 GitHub）。

| 数据/脚本路径（仓库根目录以内） | 对应文章位置及用途 |
| --- | --- |
| `data/timing/Operation_Time_Converted_Seconds.csv`、`Figure3_Table_S5.tsv` | 匿名编号P1–P6，12条参与者×界面记录，48个单任务时间。对应Fig. 3、Table S5。 |
| `scripts/analyze_operation_time.py`、`scripts/plot_figure3.R` | 配对操作时长、累计均值、倍数、Wilcoxon检验、Holm校正和绘图。 |
| `data/parental/237_env_phenotype.tsv.gz` | 237亲本×5环境的2014年表型导出。 |
| `data/parental/DeepGxE_fold_metrics.csv`、`parental_cv_performance_archived.tsv`、`Table_S6_model_configurations.tsv` | DeepG×E的75条逐折记录，三个模型汇总指标和配置；S6–S7及亲本EW误差参照。GBLUP和RF逐折记录并未提供，保留作者确认的后端均值。 |
| `data/hybrid/summary_results-6210.txt` | DeepG×E预测值与2015年观测值，每类31,050行，共62,100行；保留观测缺失。剔除不用于论文的RF预测行，未改变参与分析的数值。 |
| `data/hybrid/web_display_reference.tsv`、`Figure5A_web_ranking.png`、`archived_negative_DTT_enrichment.tsv` | 网页展示的排名及分数核对，旧负DTT方向结果核对。 |
| `scripts/aggregate_parental_cv.py` | 亲本训练阶段平均RMSE核对与输出。 |
| `scripts/run_maize_dtt_sensitivity.py` | Figure 5B/C、S2–S4、S8–S11：预测指标、偏差、W1排序、超几何富集、权重敏感性。 |
| `scripts/analyze_w1_observed_traits.py` | W1筛选各比例Top/Bottom对应真实表型的分布，Fig. S5。 |
| `run_analysis.py`、`requirements.txt` | 一键执行及Python依赖。 |
| `results/`、`figures_as_submitted/`、`tables_as_submitted/` | 输出表、图、核对记录，原嵌入分析图及对应补充表。 |
| `README.md`、`SHA256SUMS.txt` | 英文运行说明、文件完整性清单。 |

仓库仅定位为论文下游分析复现资料，不公开原始高维SNP矩阵副本、私人操作溯源日志、账号密码或与分析无关的平台截图。全套后端模型训练并未重新执行。完整基因型/表型从上方源地址获取，网页工作流从演示项目查看。建议公开前再次确认数据许可、接口截图和账户信息无隐私风险，指定代码许可。仓库未实际上传。

运行方式：

```bash
python -m pip install -r requirements.txt
python run_analysis.py --output reproduced
```

可单独绘制图3（R）：

```bash
Rscript scripts/plot_figure3.R data/timing/Figure3_Table_S5.tsv reproduced/figure3_R
```

图5及富集单独执行：

```bash
python scripts/run_maize_dtt_sensitivity.py --input data/hybrid/summary_results-6210.txt --output reproduced/hybrid --parental-ew-cv results/parental_cv/parental_DeepGxE_cv_EW.tsv --archived-negative-reference data/hybrid/archived_negative_DTT_enrichment.tsv --web-panel data/hybrid/Figure5A_web_ranking.png --web-score-reference data/hybrid/web_display_reference.tsv
```

## 4. 复现验证与保留的结论

- 本轮已实际执行Python全流程。26份重新生成的TSV/压缩TSV数值、列和行顺序与前一版核对完全一致。保留此前验证的R结果；当前运行环境不具备R，本轮没有重新执行R。重新绘图与正文原嵌入图样式可能略不同，数值来源相同。
- 图3：六人Web/CLI累计操作均值分别2.851和27.680分钟，CLI/Web均值比9.710；四任务原始双侧P值均0.03125，四项Holm调整后均0.125。正文不将未经校正结果描述为校正后显著；仅针对配置和提交时间，不推及模型计算速度。
- 图5：保留W1权重(0.3、0.2、0.5)，Top 10%和Bottom 10%各621份候选；10%–20%六个分位下共60次富集检验，保留相同的原始P值与BH调整结果。保留现有DTT权重敏感性分析、实际表型分布以及亲本–杂交EW误差的解释。

## 5. 投稿前待办（正文/补充材料已有Word批注）

- **GitHub链接**：上传并确认外部可访问后，把确切URL写入正文Data Availability和补充文件的访问说明；建议建立可固定版本tag/release，有条件再使用Zenodo归档DOI并按期刊惯例增加引用。不以虚构地址代替。
- **审稿访问**：确认审稿账户可登录并访问包含完整演示任务的项目。账户和密码通过投稿系统支持的保密渠道发送给编辑部，不公开放在补充材料、公开仓库或论文中。
- 作者信息、利益冲突、基金的最终确认及水稻缩写词典（如可提供）。现有作者及基金文字未改。
- 投稿时提交clean正文和clean补充材料；批注稿只用于作者内部核对，不作为投稿正式文件。
- 正文中图1/图2均为作者最新嵌入图片。全套文件附有原图及表格导出，非本轮重新制作的矢量图；若期刊生产环节要求源矢量图或单独的高分辨率图件，仍应由作者提供原始绘图文件。
