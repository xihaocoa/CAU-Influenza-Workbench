/* i18n.js -- Seamless Chinese / English (中文 / EN) bilingual engine for CAU Influenza Workbench.
 * Preserves original Chinese text in WeakMaps for 100% lossless switching across static HTML,
 * dynamic DOM updates, inline SVG labels/legends, tooltips, modals, and toast notifications. */
(function () {
  const STORAGE_KEY = 'cau_workbench_lang';

  const EXACT_MAP = {
    // Document & Header Brand
    '中国农业大学 · 动物流感研究实验室 | 交互式分析工作台': 'CAU Animal Influenza Research Lab | Interactive Analysis Workbench',
    '检测本地环境...': 'Checking local environment...',
    '工作目录': 'Workspace',
    '📦 打包下载结果': '📦 Download Results (.zip)',
    '📖 引用 (Cite)': '📖 Cite',
    '点击更换官方校徽或实验室标识': 'Click to replace university crest or laboratory logo',
    '选择本机工作文件夹': 'Choose local workspace folder',
    '查看并导出参考文献 (BibTeX / RIS / Methods)': 'View & export references (BibTeX / RIS / Methods)',
    '环境检测异常': 'Environment check failed',

    // Top Navigation Tabs (7 Modules)
    '系统发育建树 & R 工作区': 'Phylogenetics & R Workspace',
    'BEAST 1/2 下游分析': 'BEAST 1/2 Downstream',
    '选择压力 (dN/dS)': 'Selection Pressure (dN/dS)',
    '变异位点 & 序列 Logo': 'Variation & Sequence Logo',
    '晶体结构 & 理化性质': '3D Structure & Physicochem',
    '抗原图谱 (2D / 3D)': 'Antigenic Map (2D/3D)',
    '环境与文件': 'Setup & Files',

    // Common Buttons & Controls
    '导出 SVG': 'Export SVG',
    '导出 PNG': 'Export PNG',
    '导出 PNG (300 DPI)': 'Export PNG (300 DPI)',
    '导出定根 Newick': 'Export Rooted Newick',
    '导出当前视图 SVG': 'Export Current SVG',
    '导出当前视图 PNG': 'Export Current PNG',
    '导出统计 CSV': 'Export Stats CSV',
    '导出着色 Excel (.xlsx)': 'Export Styled Excel (.xlsx)',
    '适配画布': 'Fit View',
    '放大': 'Zoom in',
    '缩小': 'Zoom out',
    '重置视图': 'Reset view',
    '重置': 'Reset',
    '清空': 'Clear',
    '取消': 'Cancel',
    '关闭': 'Close',
    '下载': 'Download',
    '下载 SVG': 'Download SVG',
    '下载 PNG': 'Download PNG',
    '下载 PDF': 'Download PDF',
    '📋 复制': '📋 Copy',
    '💾 保存位点 (.csv)': '💾 Save Sites (.csv)',
    '💾 保存差异位点 (.csv)': '💾 Save Variant Sites (.csv)',
    '🧬 一键画晶体图': '🧬 Map to 3D Structure',
    '无': 'None',
    '未识别': 'Unparsed',
    '未选择': 'None selected',
    '未找到': 'Not found',
    '未检测到': 'Not detected',
    '未检测到 R': 'R not detected',
    '依赖完整': 'Dependencies OK',
    '检测中...': 'Checking...',
    '完成': 'Done',
    '准备中...': 'Preparing...',
    '启动失败': 'Launch failed',

    // Module 1: Phylogenetics & R Workspace
    '打开树文件 (.nwk/.treefile/.nex)': 'Open Tree (.nwk/.treefile/.nex)',
    '⚙ 比对与多方法建树 (MAFFT/MUSCLE → IQ-TREE/FastTree/MrBayes/NJ)': '⚙ Align & Build Tree (MAFFT/MUSCLE → IQ-TREE/FastTree/MrBayes/NJ)',
    '载入内置 H5 示例树 (345 株)': 'Load Built-in H5 Demo Tree (345 strains)',
    '载入内置 H5 模拟示例树 (48 株)': 'Load Synthetic H5 Demo Tree (48 strains)',
    '载入示例进化树': 'Load Demo Tree',
    '未载入树文件': 'No tree loaded',
    '交互式进化树画布': 'Interactive Tree Canvas',
    '内置 R (ggtree) 代码工作空间': 'Built-in R (ggtree) Workspace',
    '树形布局': 'Tree layout',
    '矩形进化树 (Rectangular)': 'Rectangular Tree',
    '扇形 / 环形进化树 (Fan)': 'Fan / Circular Tree',
    '时间标尺树 (Time-Scaled)': 'Time-Scaled Tree',
    '请点击左上角「': 'Click top-left "',
    '打开树文件': 'Open Tree',
    '」、「': '", "',
    '从 FASTA 建树': 'Align & Build Tree',
    '」或「': '" or "',
    '载入内置 H5 示例树': 'Load Demo Tree',
    '载入内置 H5 模拟示例树': 'Load Synthetic Demo Tree',
    '」': '"',
    '支持点击节点直接定根、查询任意序列分化时间 (Age/Time) 与节点支持度、手动圈选分支上色、导出矢量 SVG/PNG':
      'Click internal nodes to reroot or select clades, query tip/MRCA divergence times & support values, color custom clades, and export vector SVG/PNG.',
    'R / ggtree 脚本编辑器': 'R / ggtree Script Editor',
    '模板：ggtree 矩形分枝树': 'Template: ggtree Rectangular',
    '模板：ggtree 扇形进化树': 'Template: ggtree Fan/Circular',
    '模板：节点支持度注释树': 'Template: Bootstrap Annotated Tree',
    '载入模板': 'Load Template',
    '▶ 运行 R 代码': '▶ Run R Script',
    '可直接粘贴 AI 生成的 R 画树代码。系统自动注入变量：': 'Paste custom or AI-generated R scripts directly. Auto-injected variables: ',
    '（当前定根树）、': ' (rooted tree), ',
    '（含分化时间/分区颜色表）、': ' (dates/clade color table), ',
    '、': ', ',
    '。': '.',
    '等待运行 R 代码...': 'Waiting to run R script...',
    'R 运行图形预览': 'R Plot Preview',
    '点击「▶ 运行 R 代码」后在此实时预览 R 生成的进化树': 'Click "▶ Run R Script" to preview the rendered ggtree plot here.',
    '就绪 · 左键拖动画布，滚轮缩放，点击分支或节点查看信息/定根': 'Ready · Drag to pan, scroll to zoom, click any branch/node to inspect or reroot',
    '节点 / 时钟回归概览': 'Tree & Molecular Clock Overview',
    '毒株数': 'Taxa',
    '时间回归速率': 'Clock Rate',
    '根部 tMRCA': 'Root tMRCA',
    '毒株 / 节点数': 'Taxa / Nodes',
    '分子钟模型': 'Clock Model',
    '识别年代序列': 'Dated Taxa',
    '时钟速率': 'Clock Rate',
    'RTT 拟合 R²': 'RTT Fit R²',
    '包含序列数': 'Clade Taxa',
    '节点支持度': 'Node Support',
    '估算年份': 'Est. Year',
    '距今 Age': 'Age (yrs)',
    '以此分支定根': 'Reroot on This Clade',
    '定根与拓扑排序 (Rooting)': 'Rooting & Ladderize',
    '选择外群序列定根': 'Select outgroup taxon',
    '输入或选择序列名...': 'Type or select taxon name...',
    '外群定根': 'Outgroup Root',
    '中点定根': 'Midpoint Root',
    '时间最优定根': 'Best-Fit RTT Root',
    '最大化 Root-to-Tip 时间回归 R²': 'Maximize Root-to-Tip temporal regression R²',
    '梯形排序': 'Ladderize',
    '由小到大 (Up)': 'Ascending (Up)',
    '由大到小 (Down)': 'Descending (Down)',
    '保持原始': 'Original Order',
    '分子钟模型与时间树定年 (TreeTime / LSD)': 'Molecular Clock & Time-Scaling (TreeTime / LSD)',
    '选择分子钟模型': 'Molecular Clock Model',
    '严格分子钟 · 最小二乘定年 (LSD Strict，秒级)': 'Strict Clock · Least-Squares Dating (LSD Strict, fast)',
    '宽松局部时钟 · 惩罚似然法 (Relaxed Local)': 'Relaxed Local Clock · Penalized Likelihood',
    'TreeTime 严格分子钟 (ML Strict)': 'TreeTime Strict Clock (ML Strict)',
    'TreeTime 宽松分子钟 (ML Relaxed)': 'TreeTime Relaxed Clock (ML Relaxed)',
    'TreeTime 严格分子钟 (ML + 90% CI)': 'TreeTime Strict Clock (ML + 90% CI)',
    'TreeTime 宽松分子钟 (ML Relaxed + 90% CI)': 'TreeTime Relaxed Clock (ML Relaxed + 90% CI)',
    'Root-to-Tip 线性回归 (TempEst 粗估)': 'Root-to-Tip Linear Regression (TempEst-style)',
    '严格分子钟 · 最小二乘定年 (LSD Strict)': 'Strict Clock · LSD Strict',
    '速率模式': 'Rate Mode',
    '自动从序列年份估计': 'Estimate from tip dates',
    '手动指定固定速率 (s/s/y)': 'Fixed clock rate (s/s/y)',
    '替换速率 (s/s/y)': 'Substitution Rate (s/s/y)',
    '禽流感 HA 典型速率约 0.003–0.006 subs/site/year': 'Typical avian influenza HA rate: ~0.003–0.006 subs/site/year',
    '序列长度 (bp) / 宽松度': 'Seq Length (bp) / Slack',
    'HA 约 1700 bp，用于 Poisson 枝长方差估计': 'HA ~1700 bp, used for Poisson branch-length variance',
    '宽松时钟弛豫度 (slack)': 'Relaxed clock slack parameter',
    '定年前按时间信号自动定根': 'Auto-reroot by temporal signal before dating',
    '显示 90% 置信区间条 (CI)': 'Show 90% Confidence Intervals (CI)',
    '▶ 应用分子钟重算时间树': '▶ Apply Clock & Re-Date Tree',
    '📅 上传日期表': '📅 Upload Dates Table',
    '上传两列 CSV/TSV (tip, date) 覆盖自动解析年份': 'Upload two-column CSV/TSV (tip, date) to override parsed tip dates',
    '🔍 核对解析年代': '🔍 Audit Tip Dates',
    '检查自动提取的最早/最晚采样年份，排查误解析': 'Inspect auto-parsed sampling dates to catch outliers or misparsed years',
    '分化时间 (Age/Time) 与节点支持度查询': 'Divergence Time (Age/Time) & Support Query',
    '输入目标序列（查分化时间与祖先支持度）': 'Target sequence (query divergence time & support)',
    '输入序列名，如 Demo_...': 'Enter sequence name...',
    '（可选）对照序列（计算两株 MRCA 分化年代）': '(Optional) Reference sequence (compute pairwise MRCA)',
    '可选：如 Demo_Vac1_2020': 'Optional: reference strain...',
    '查询分化时间与支持度': 'Query Divergence & Support',
    '显示节点支持度': 'Show Node Support',
    '支持度高亮阈值': 'Support Threshold',
    '显示节点年代 (Year/Age)': 'Show Node Dates (Year/Age)',
    '不显示': 'Hide',
    '估算年份 (Year)': 'Estimated Year',
    '距今时间 (Age, yrs)': 'Age Before Present (yrs)',
    '手动选区与自定义分支着色': 'Clade Selection & Custom Coloring',
    '提示：点击树上任意': 'Tip: Click any ',
    '内部节点': 'internal node',
    '可一键选中整个进化分支，或在下方输入关键词批量筛选序列，赋予区域名称和自定义颜色。':
      ' on the tree to select an entire clade, or filter tips by comma-separated keywords below and assign custom colors.',
    '关键词批量选取序列（逗号分隔多关键词）': 'Batch select by keywords (comma-separated)',
    '如 Sichuan, Guangxi 或 Branch 3.6': 'e.g. Clade-A, North or Vac1',
    '如 Clade-A, Region_East': 'e.g. Clade-A, Region_East',
    '选取': 'Select',
    '当前已选序列：': 'Selected taxa: ',
    ' 株': ' strains',
    '清空选择': 'Clear Selection',
    '区域 / 分支名称': 'Clade / Group Name',
    '如 Branch 3.6 (新变异)': 'e.g. Clade-D (Drift)',
    '如 Clade-D (变异株)': 'e.g. Clade-D (Drift)',
    '颜色与高亮样式': 'Color & Highlight Style',
    '树枝 + 侧条/扇区': 'Branches + Side Bar / Arc',
    '仅分支着色彩': 'Branches Only',
    '红点引线标出': 'Highlight Dots + Callouts',
    '＋ 添加着色区域': '＋ Add Colored Clade',
    '按谱系一键配色': 'Auto-Color Lineages',
    '按载入的谱系表自动配色': 'Automatically color clades using loaded lineage table',
    '暂无自定义着色区域': 'No custom colored clades yet',
    '图形细节调节（完全自由调节）': 'Visual Styling Controls',
    '树枝线宽': 'Branch Width',
    '叶节点圆点半径': 'Tip Dot Radius',
    '标签字号': 'Label Font Size',
    '显示全部叶标签': 'Show All Tip Labels',
    '显示右侧/外圈分区条': 'Show Clade Side Bars / Arcs',
    '扇形张角 (°)': 'Fan Opening Angle (°)',
    '扇形内圆半径': 'Fan Inner Radius',
    '显示比例尺 (0.01)': 'Show Scale Bar (0.01)',

    // Module 1B: BEAST 1/2 Downstream
    '上传 MCC 时间树 (.tree/.nex)': 'Upload MCC Tree (.tree/.nex)',
    '上传 MCMC / GLM 日志 (.log)': 'Upload MCMC / GLM Log (.log)',
    '上传天际线表 (.tsv)': 'Upload Skyline Table (.tsv)',
    '载入 BEAST 示例 (MCC + GLM + Skygrid)': 'Load BEAST Demo (MCC + GLM + Skygrid)',
    '零 Java 依赖 · 自动兼容 BEAST 1 与 BEAST 2': 'Zero Java · Compatible with BEAST 1 & BEAST 2',
    'MCC 时间树 & 95% HPD': 'MCC Time Tree & 95% HPD',
    'GLM 扩散驱动因子 (PIP / BF / 森林图)': 'GLM Predictors (PIP / BF / Forest)',
    'Skygrid/Skyline & 后验密度 / ESS': 'Skygrid/Skyline & Posterior / ESS',
    'BSSVS 离散迁移热图': 'BSSVS Migration Heatmap',
    '无需安装 Java：直接上传 ': 'No Java required: upload ',
    ' 跑完的 ': ' ',
    'MCC 时间树（TreeAnnotator 输出）': 'MCC Time Tree (TreeAnnotator output)',
    ' 和 ': ' and ',
    '.log 文件': '.log file',
    '，或点击「': ', or click "',
    '载入 BEAST 示例': 'Load BEAST Demo',
    '支持 95% HPD 节点误差棒、日历时间轴美化、离散地理/速率着色、精确 tMRCA 查询、Lemey GLM 贝叶斯因子森林图、Skygrid 群体动态与 BSSVS 迁移矩阵':
      'Supports 95% HPD node bars, calendar time axis, discrete trait/rate coloring, exact tMRCA queries, Lemey GLM Bayes factor forest plots, Skygrid dynamics, and BSSVS migration heatmaps.',
    '就绪 · 自动识别 BEAST 1 (1.10 / X) 与 BEAST 2 (2.6 / 2.7) 标签格式':
      'Ready · Auto-detects BEAST 1 (1.10 / X) and BEAST 2 (2.6 / 2.7) annotations',
    '悬停任意节点、误差棒或柱子可查看完整后验数值与 95% HPD':
      'Hover any node, HPD bar, or chart element to view posterior summaries & 95% HPD',
    'BEAST MCC 时间树概览': 'BEAST MCC Tree Overview',
    '识别版本': 'Detected Format',
    '序列数 / 节点': 'Taxa / Nodes',
    '根部 95% HPD': 'Root 95% HPD',
    '平均进化速率': 'Mean Evol. Rate',
    '精确分化时间 (tMRCA & 95% HPD) 查询': 'Exact tMRCA & 95% HPD Query',
    '最新采样年份校准': 'Latest Tip Date',
    '校准': 'Apply',
    '输入序列 1（或点击树上叶节点）': 'Taxon 1 (or click a tip on tree)',
    '选择序列名...': 'Select taxon...',
    '（可选）对照序列 2（计算两株 MRCA）': '(Optional) Taxon 2 (pairwise MRCA)',
    '可选对照序列...': 'Optional reference taxon...',
    '查询精确分化年份与 HPD': 'Query Exact tMRCA & HPD',
    'MCC 时间树美化参数': 'MCC Tree Styling',
    '树枝着色依据（自动提取性状 / 速率）': 'Color branches by (traits / rate)',
    '统一深青色': 'Uniform Deep Teal',
    '进化速率热色 (Branch Rate)': 'Evolutionary Rate Heatmap (Branch Rate)',
    '显示 95% HPD 节点条': 'Show 95% HPD Node Bars',
    'HPD 误差棒颜色': 'HPD Bar Color',
    '显示高后验概率节点': 'Show High-Posterior Nodes',
    'Posterior 阈值': 'Posterior Threshold',
    '节点旁显示估算年份': 'Show Node Years',
    '时间轴年份斑马背景': 'Alternating Year Bands',
    'MCMC 日志、GLM 与后验参数控制': 'MCMC Log, GLM & Posterior Controls',
    'Burn-in 舍弃比例 (%)': 'Burn-in Discard (%)',
    'GLM 零因子先验 P₀': 'GLM Null Prior P₀',
    '按新 Burn-in 重算 ESS / BF': 'Recalculate ESS / BF',
    '后验密度图展示参数': 'Posterior Density Parameter',
    'A. 后验包含概率 (PIP) 与 Bayes Factor': 'A. Posterior Inclusion Prob. (PIP) & Bayes Factor',
    'B. 条件效应量 β | δ=1 (95% HPD)': 'B. Conditional Effect Size β | δ=1 (95% HPD)',
    'BEAST GLM 驱动因子统计表（Lemey et al. 2014 贝叶斯因子）': 'BEAST GLM Predictor Summary (Lemey et al. 2014 Bayes Factors)',
    '驱动因子 (Predictor)': 'Predictor',
    '包含概率 (PIP)': 'Inclusion Prob. (PIP)',
    '支持强度': 'Support Tier',
    '条件效应中位数 (β|δ=1)': 'Cond. Median (β|δ=1)',
    '95% HPD 区间': '95% HPD Interval',
    'Bayesian Skygrid / Skyline 有效种群规模动态 (Ne·τ 及其 95% HPD)': 'Bayesian Skygrid / Skyline Effective Population Size (Ne·τ & 95% HPD)',
    'MCMC 参数后验汇总（ESS < 200 自动标黄预警）': 'MCMC Posterior Summary (ESS < 200 highlighted in amber)',
    '参数 (Parameter)': 'Parameter',
    'BSSVS 离散性状传播路径 Bayes Factor 热图（行 = 来源 Origin → 列 = 目的地 Dest）':
      'BSSVS Discrete Trait Transition Bayes Factor Heatmap (Rows = Origin → Cols = Destination)',
    'BSSVS 显著传播路径排序表': 'BSSVS Supported Transition Routes',
    '迁移路径 (Origin → Dest)': 'Transition (Origin → Dest)',
    '平均迁移速率': 'Mean Rate',
    '请上传 BEAST 1/2 MCC 树文件（.tree/.nex）或点击「载入 BEAST 示例」':
      'Upload a BEAST 1/2 MCC tree (.tree/.nex) or click "Load BEAST Demo".',
    '请上传 BEAST Skygrid .log 文件或 Tracer 导出的天际线表格 (.tsv)，或点击「载入 BEAST 示例」。':
      'Upload a BEAST Skygrid .log file or Tracer Skyline table (.tsv), or click "Load BEAST Demo".',

    // Module 1C: Selection Pressure (HyPhy + Fast Screening)
    '上传核酸编码区 FASTA': 'Upload Coding DNA FASTA',
    '载入 14 株快测示例': 'Load 14-Strain Fast Demo',
    '14 株 H5 示例，适合快速体验正式 HyPhy 多方法分析（约 20–40 秒）': '14-strain demo for rapid official HyPhy multi-method run (~20–40 s)',
    '载入 345 株 H5 示例': 'Load Full H5 Demo (345 strains)',
    '载入 48 株模拟示例': 'Load 48-Strain Synthetic Demo',
    '载入完整示例': 'Load Full Demo',
    '亚型：': 'Subtype:',
    'H5 (HA1 成熟编号)': 'H5 (Mature HA1)',
    '未运行选择压力分析': 'No selection analysis run',
    '保存当前显著正选择位点为标准 CSV（可随时拖入晶体结构模块画图）':
      'Save significant positively selected sites as standard CSV (drag directly into 3D Structure module)',
    '直接将显著正选择位点发送到 3D 晶体结构模块自动标记/出图':
      'Send significant positively selected sites directly to 3D Structure module for automated mapping/rendering',
    '多方法联合位点图 (HyPhy 共识)': 'Multi-Method Consensus (HyPhy)',
    '逐位点 κ-SLAC（极速初筛）': 'Site-by-Site κ-SLAC (Fast Screen)',
    '滑动窗口 ω = dN/dS 曲线': 'Sliding-Window ω = dN/dS',
    '分时期选择压力演替': 'Temporal ω Dynamics',
    '正在运行本地 HyPhy 多方法分析...': 'Running local HyPhy multi-method analysis...',
    '⏹ 停止': '⏹ Stop',
    '上传核酸编码区 FASTA（≥ 4 条序列），或点击「': 'Upload coding DNA FASTA (≥ 4 sequences), or click "',
    ' / ': ' / ',
    '345 株示例': 'Full Demo',
    '48 株模拟示例': '48-Strain Demo',
    '支持 ': 'Dual-engine: ',
    '🧬 本地正式 HyPhy 2.5（Datamonkey 同源：MEME / FUBAR / FEL / SLAC / BUSTED / aBSREL，可发表）':
      '🧬 Official Local HyPhy 2.5 (Datamonkey-equivalent: MEME / FUBAR / FEL / SLAC / BUSTED / aBSREL, publication-grade)',
    ' 与 ': ' & ',
    '⚡ 无树极速初筛（2–3 秒）': '⚡ Fast Tree-Free Screening (2–3 s)',
    ' 双引擎；检出位点可保存为文件或一键送入 3D 晶体结构出图':
      '; detected sites can be saved as CSV or sent directly to 3D crystal structure rendering.',
    '就绪 · 双引擎：正式 HyPhy（MG94×REV 系统发育似然模型）+ 极速初筛':
      'Ready · Dual Engine: Official HyPhy (MG94×REV phylogenetic likelihood) + Fast Screening',
    '悬停位点查看 MEME / FUBAR / FEL / SLAC 精确统计值':
      'Hover any site to inspect exact MEME / FUBAR / FEL / SLAC statistics',
    '🧬 正式 HyPhy 多方法引擎（Datamonkey 同源）': '🧬 Official HyPhy Multi-Method Engine',
    '正在检测本机 HyPhy...': 'Detecting local HyPhy...',
    '勾选分析方法（推荐至少选 MEME + FUBAR + FEL）': 'Select methods (MEME + FUBAR + FEL recommended)',
    '偶发性正选择（流感抗原逃逸必做）': 'Episodic diversifying selection (essential for antigenic escape)',
    '偶发位点': 'Episodic',
    '贝叶斯持续性选择（速度快、高灵敏）': 'Fast Bayesian pervasive selection',
    '贝叶斯': 'Bayesian',
    '固定效应最大似然 LRT 持续性选择': 'Fixed-effects ML likelihood ratio test',
    '似然 LRT': 'ML LRT',
    '基于系统发育树祖先重构的正式 SLAC': 'Phylogeny-based ancestral counting SLAC',
    '祖先计数': 'Ancestral',
    '检验整个基因是否存在偶发正选择（耗时较长）': 'Gene-wide test for episodic selection (slower)',
    '基因整体': 'Gene-wide',
    '识别哪些特定分支经历了正选择（耗时较长）': 'Identify specific lineages under positive selection (slower)',
    '分支级': 'Branch-site',
    'p-value 阈值 (MEME/FEL/SLAC)': 'p-value Cutoff (MEME/FEL/SLAC)',
    '0.05 (严格)': '0.05 (Strict)',
    '0.10 (Datamonkey 推荐)': '0.10 (Datamonkey Default)',
    '0.10 (推荐)': '0.10 (Recommended)',
    '0.20 (探索性)': '0.20 (Exploratory)',
    'FUBAR 后验概率 PP 阈值': 'FUBAR Posterior Prob. (PP)',
    '0.95 (严格)': '0.95 (Strict)',
    '0.90 (Datamonkey 推荐)': '0.90 (Datamonkey Default)',
    '0.85 (探索性)': '0.85 (Exploratory)',
    '共识筛选（高亮 & 导出）': 'Consensus Filter (Highlight & Export)',
    '≥ 1 种方法检出': '≥ 1 method',
    '≥ 2 种方法共识（论文推荐）': '≥ 2 methods (Recommended)',
    '≥ 3 种方法强共识': '≥ 3 methods (Strict)',
    '系统发育树来源': 'Phylogenetic Tree Source',
    '自动 FastTree 构建 GTR 进化树（推荐）': 'Auto-build GTR tree via FastTree (Recommended)',
    '复用第 1 页已载入的进化树': 'Reuse tree loaded in Phylogenetics tab',
    '上传自定义 Newick 树文件 (.nwk)': 'Upload custom Newick tree (.nwk)',
    '选择树文件': 'Choose Tree File',
    '去重相同序列（官方推荐加速）': 'Deduplicate identical sequences (Recommended)',
    'CPU 多线程数': 'CPU Threads',
    '▶ 启动正式 HyPhy 多方法分析': '▶ Run Official HyPhy Suite',
    '提示：14–50 株约需 20–60 秒；200–345 株约需数分钟（与 Datamonkey 同等算法，本地多线程免排队）。':
      'Tip: 14–50 strains take ~20–60 s; 200–350 strains take a few minutes (same algorithms as Datamonkey, local multi-threaded with zero queue).',
    '🔗 位点导出与 3D 晶体联动': '🔗 Export Sites & 3D Crystal Link',
    '送入晶体后自动 PyMOL 出图': 'Auto-render PyMOL upon sending',
    '请先运行分析以提取显著正选择位点': 'Run selection analysis first to extract positive sites',
    '⚡ 极速初筛参数（无树近似，2–3 秒）': '⚡ Fast Tree-Free Screening (2–3 s)',
    '说明：极速初筛基于众数密码子近似，适合快速看趋势与滑动窗口/分期 ω；正式论文发表请使用上方':
      'Note: Fast screening uses consensus-codon approximation for rapid sliding-window/temporal trends; for publication use',
    '说明：极速初筛基于众数密码子近似，适合快速看趋势与滑动窗口/分期 ω；正式论文发表请使用上方 ':
      'Note: Fast screening uses consensus-codon approximation for rapid sliding-window/temporal trends; for publication use ',
    'HyPhy 多方法引擎': 'Official HyPhy Engine',
    '初筛显著性 α (p-value)': 'Fast Screen α (p-value)',
    '滑动窗口宽度 (aa)': 'Window Size (aa)',
    '滑动窗口步长 (aa)': 'Window Step (aa)',
    '过滤 Sanger 末端移码': 'Filter Terminal Frameshifts',
    '⚡ 运行极速初筛 & 刷新窗口/分期图': '⚡ Run Fast Screen & Refresh Plots',
    '尚未运行正式 HyPhy 多方法分析': 'Official HyPhy Multi-Method Analysis Not Yet Run',
    '正式 HyPhy 引擎': 'Official HyPhy Engine',
    '共识正选择 (≥2法)': 'Consensus Positive (≥2)',
    '纯化选择位点': 'Purifying Sites',
    '表位区 vs 全局 ω': 'Epitope vs Global ω',
    'BUSTED 基因检验': 'BUSTED Gene Test',
    '✔ 显著受偶发正选择': '✔ Significant Episodic Selection',
    '未达 0.05 显著': 'Not significant (p > 0.05)',
    'aBSREL 分支检验': 'aBSREL Branch Test',
    '校正 p ≤ 0.05 正选择分支': 'Holm-Bonferroni p ≤ 0.05 branches',
    '模式': 'Mode',
    '⚡ 极速初筛': '⚡ Fast Screen',
    '无树近似（发表请用 HyPhy）': 'Tree-free approx (use HyPhy for papers)',
    '全局 ω (dN/dS)': 'Global ω (dN/dS)',
    '抗原表位区 ω': 'Epitope Region ω',
    '初筛正选择 (p≤α)': 'Fast Positive (p≤α)',
    '初筛纯化选择': 'Fast Purifying',
    'MEME (偶发正选择)': 'MEME (Episodic)',
    'FUBAR (贝叶斯)': 'FUBAR (Bayesian)',
    'FEL (似然 LRT)': 'FEL (ML LRT)',
    'SLAC (祖先计数)': 'SLAC (Ancestral)',
    '正选择 (+)': 'Positive (+)',
    '纯化选择 (-)': 'Purifying (-)',
    '检出方法数 (+正选择 / -纯化)': 'Methods Supporting (+Pos / -Purifying)',
    '位点': 'Site',
    '参考→变异': 'Ref→Alt',
    '参考 AA': 'Ref AA',
    '抗原区域': 'Epitope Region',
    '正选择共识': 'Pos. Consensus',
    'MEME p (β+/分支)': 'MEME p (β+/branches)',
    '氨基酸分布': 'AA Distribution',
    '选择类型': 'Selection',
    '分支/毒株': 'Branch / Taxon',
    '速率类': 'Rate Classes',
    '最大 ω (占比%)': 'Max ω (Weight %)',
    '校正 p-value': 'Corrected p-value',
    '时期': 'Period',
    '序列数': 'Seqs',
    '分期选择压力统计表': 'Temporal Selection Statistics',
    '分时期（年代）选择压力 ω = dN/dS 演替趋势': 'Temporal ω (dN/dS) Evolutionary Trajectory',
    '序列名中未检测到跨越 2 年以上的年份分布，无法自动分期。': 'No >2-year date span detected in sequence headers for temporal staging.',
    '所有测试分支校正后 p 值均 > 0.05。': 'All tested branches had Holm-Bonferroni corrected p > 0.05.',
    '高亮行 = 达到共识阈值（导出/画晶体图默认使用高亮行）': 'Highlighted rows = meet consensus cutoff (used for export & 3D mapping)',
    '⬇ HyPhy 汇总表.csv': '⬇ HyPhy Summary.csv',
    '当前阈值下未检出显著正选择位点，可尝试调大 p 阈值（如 0.10 / 0.20）或降低 FUBAR PP 阈值（如 0.85）。':
      'No significant positive sites at current cutoffs. Try relaxing p-value (0.10 / 0.20) or FUBAR PP (0.85).',
    '当前初筛阈值 α 下未检出显著偏离中性的单个位点。': 'No individual sites deviated significantly from neutrality at current α.',
    '当前共识阈值下暂无正选择位点（可将上方「共识筛选」调为 ≥1 种方法）':
      'No positive sites at current consensus cutoff (try setting Consensus Filter to ≥1 method).',
    '当前初筛阈值下暂无正选择位点（可适当调大 α 或运行正式 HyPhy）':
      'No positive sites at current fast-screen cutoff (try increasing α or running Official HyPhy).',

    // Module 2: Variation & Sequence Logo
    '上传 FASTA 序列（核酸或蛋白）': 'Upload FASTA (DNA or Protein)',
    '载入内置 H5 示例 (14 株)': 'Load Built-in H5 Demo (14 strains)',
    '载入模拟 H5 示例 (14 株)': 'Load Synthetic H5 Demo (14 strains)',
    '病毒亚型工作区：': 'Virus Subtype:',
    'H5 (HA1 成熟编号 · Site A–E)': 'H5 (Mature HA1 · Sites A–E)',
    'H3 (经典 Wiley H3 · Site A–E)': 'H3 (Classic Wiley H3 · Sites A–E)',
    'H9 (H9N2 · Site I/II + A–E)': 'H9 (H9N2 · Sites I/II + A–E)',
    'H1 (Caton · Sa/Sb/Ca1/Ca2/Cb)': 'H1 (Caton · Sa/Sb/Ca1/Ca2/Cb)',
    'H7 (H7N9 · Site A–E)': 'H7 (H7N9 · Sites A–E)',
    'Custom (任意蛋白自定义)': 'Custom (Any Protein)',
    '导出差异位点清单 CSV（可独立保存，随时拖入晶体结构模块画图）':
      'Export variant sites as CSV (save independently or drag into 3D Structure module)',
    '直接连通晶体结构模块，自动标红差异位点并可自动渲染高清 3D 图':
      'Send variant sites straight to 3D Structure module and auto-render PyMOL surface',
    '抗原位点对比表（图三样式）': 'Epitope Comparison Table',
    '氨基酸序列 Logo（字母大小表示频率）': 'Amino Acid Sequence Logo',
    '全长变异性热图 & Shannon 熵': 'Variability Heatmap & Shannon Entropy',
    '选择病毒亚型（': 'Select virus subtype (',
    '），上传 FASTA 或点击「': '), upload FASTA or click "',
    '载入内置示例': 'Load Demo',
    '自动识别蛋白起始氨基酸（支持手动微调），自由编辑抗原位点区间与配色，生成着色表、WebLogo 氨基酸字母频率图与变异性热图':
      'Auto-detects mature protein start offset (editable), lets you customize antigenic site ranges & colors, and generates styled comparison tables, WebLogo frequency/bits plots, and Shannon entropy heatmaps.',
    '就绪 · 悬停序列 Logo 或热图柱可查看各残基精确百分比':
      'Ready · Hover any Logo column or entropy bar to inspect exact residue frequencies',
    '编号起点与对照设置（自动识别 + 手动调节）': 'Numbering Offset & Reference Strain',
    '基准对照毒株（表首行）': 'Reference Strain (Top Row)',
    '起始氨基酸偏移 (信号肽)': 'Start AA Offset (Signal Peptide)',
    '自动识别成熟蛋白起始位置，也可随时手动修改': 'Auto-detected mature peptide start offset; editable anytime',
    '分析长度 (AA，如 HA1=323)': 'Analysis Length (AA, e.g. HA1=323)',
    '仅显示存在变异的位点': 'Show Variable Sites Only',
    'Sanger 末端移码过滤': 'Filter Terminal Frameshifts',
    '应用编号并刷新分析': 'Apply & Refresh Analysis',
    '🔗 差异位点保存 & 晶体结构自动出图': '🔗 Save Variants & 3D Crystal Mapping',
    '提取差异位点方式': 'Variant Extraction Mode',
    '指定单株 vs 参考株的差异位点（精确 A136B）': 'Single Strain vs Reference (exact A136B)',
    '当前抗原对比表所有变异位点': 'All Variable Sites in Current Table',
    '高变热点位点（Shannon 熵 ≥ 阈值）': 'Hypervariable Hotspots (Entropy ≥ Cutoff)',
    '目标对比毒株（与上方基准对照株比较）': 'Target Strain (compared against reference)',
    '仅限当前抗原区域内位点': 'Restrict to Defined Antigenic Regions',
    '一键发送后自动渲染 PyMOL 高清图': 'Auto-render PyMOL HD Surface on Send',
    '载入序列后即可自动汇总差异位点': 'Load sequences to summarize variant sites',
    '当前筛选条件下无差异位点（可取消「仅限抗原区域」或切换提取方式）':
      'No variant sites under current filter (try unchecking "Restrict to Defined Regions").',
    '抗原区域区间与颜色编辑（完全自定义）': 'Antigenic Site Ranges & Colors (Editable)',
    '＋ 新增区域': '＋ Add Region',
    '恢复亚型默认': 'Reset Defaults',
    '差异突变高亮填充 / 边框': 'Mutation Highlight Fill / Border',
    '差异底色': 'Mutation fill color',
    '差异文字与边框色': 'Mutation text & border color',
    '序列 Logo 与变异性热图参数': 'Sequence Logo & Entropy Settings',
    'Logo 位点筛选': 'Logo Site Filter',
    '仅显示变异位点': 'Variable Sites Only',
    '自定义起止区间': 'Custom Position Range',
    '仅显示抗原区域位点': 'Antigenic Regions Only',
    '位点范围': 'Position Range',
    'Logo 纵轴高度模式': 'Logo Y-Axis Scaling',
    '残基频率比例 (0–100%，直观)': 'Residue Frequency (0–100%)',
    '信息熵含量 (Bits，WebLogo 标准)': 'Information Content (Bits, WebLogo)',
    '高变熵阈值 (bits)': 'Entropy Threshold (bits)',
    '列宽 / 字号调节': 'Column Width / Font',
    '表头颜色': 'Header color',
    '如 116-143, 152-158': 'e.g. 116-143, 152-158',
    '毒株名称': 'Strain Name',
    '无变异': 'Conserved',
    '差异': 'Diff',
    '位点数': 'Sites',
    '保守': 'Cons.',
    '对照': 'Ref',
    '氨基酸序列 Logo（信息熵 Bits 高度）': 'Amino Acid Sequence Logo (Information Content in Bits)',
    '氨基酸序列 Logo（字母高度 = 残基出现频率，出现越多越大）': 'Amino Acid Sequence Logo (Letter Height = Residue Frequency)',
    '碱性正电 (K/R/H)': 'Basic + (K/R/H)',
    '酸性负电 (D/E)': 'Acidic − (D/E)',
    '极性 (N/Q/S/T)': 'Polar (N/Q/S/T)',
    '芳香族 (F/W/Y)': 'Aromatic (F/W/Y)',
    '疏水 (A/V/I/L/M)': 'Hydrophobic (A/V/I/L/M)',
    '特殊 (G/P/C)': 'Special (G/P/C)',
    'Shannon 熵 (bits)': 'Shannon Entropy (bits)',
    '变异度': 'Variability',

    // Module 3: 3D Crystal Structure & Physicochem
    '上传晶体结构 (.pdb / .cif)': 'Upload Structure (.pdb / .cif)',
    '载入内置 H5 晶体结构 (2FK0 三聚体)': 'Load Built-in H5 Crystal (2FK0 Trimer)',
    '未载入结构': 'No structure loaded',
    '生成高清表面晶体图（图四样式）': 'Render HD Surface Figure (PyMOL)',
    '轻量化交互 3D 预览（无原子数上限）': 'Interactive 3D Preview (No Atom Limit)',
    '高清分子表面图（PyMOL 图四样式）': 'HD Molecular Surface (PyMOL)',
    '结构基础特征 & A→B 突变理化分析': 'Baseline Properties & A→B Mutation Physics',
    '切换左键拖动行为（右键拖动始终为另一模式）': 'Toggle left-drag mode (right-drag always uses alternate mode)',
    '🔄 旋转': '🔄 Rotate',
    '✋ 平移': '✋ Pan',
    '正面': 'Front',
    '侧面': 'Side',
    '顶视': 'Top',
    '正面 (0°, 0°)': 'Front view (0°, 0°)',
    '侧面 (90°, 0°)': 'Side view (90°, 0°)',
    '顶视 RBS (0°, 90°)': 'Top RBS view (0°, 90°)',
    '重置视角与居中': 'Reset camera & center',
    '点击「': 'Click "',
    '载入内置 H5 晶体结构 (2FK0)': 'Load Built-in H5 Crystal (2FK0)',
    '」或上传任意 ': '" or upload any ',
    ' 文件（支持大分子三聚体，不限原子数）': ' file (supports full trimers with no atom limit)',
    '左键拖动 360° 自由旋转 · 右键（或 Shift+左键 / 切换平移模式）拖动画布 · 滚轮缩放 · 单击残基快速标记':
      'Left-drag to rotate 360° · Right-drag (or Shift+drag / Pan mode) to pan · Scroll to zoom · Click any residue to annotate',
    '在右侧选好抗原区域颜色和手动标记的突变位点后，点击顶部「':
      'Configure antigenic region colors and mutation markers on the right, then click "',
    '」，后台将调用 PyMOL 渲染高质感分子表面 + 零交叉水平引线矢量 SVG 与 300 DPI PNG。':
      '" above to ray-trace the molecular surface in PyMOL with non-overlapping callout labels (vector SVG + 300 DPI PNG).',
    '渲染后支持：': 'After rendering: ',
    '平移模式': 'Pan mode',
    '自由拖拽/滚轮缩放图片 · ': ' drags/zooms freely · ',
    '旋转模式': 'Rotate mode',
    '拖动实时预览 3D 角度并松手自动重渲染 PyMOL！': ' previews 3D rotation live and auto re-renders in PyMOL on release!',
    'PyMOL 就绪': 'PyMOL Ready',
    '单点 / 多点突变（A → B）理化性质与三维微环境变化表': 'Single / Multi-Site Mutation (A → B) Physicochemical & 3D Microenvironment Shifts',
    '导出理化变化表 (CSV)': 'Export Physicochem CSV',
    '突变 (A→B)': 'Mutation (A→B)',
    'PDB号': 'PDB ID',
    '类型变化': 'Class Shift',
    '电荷变化 (Δq)': 'Charge (Δq)',
    '疏水性 (ΔKD)': 'Hydropathy (ΔKD)',
    '体积 (ΔÅ³)': 'Volume (ΔÅ³)',
    '表面积 (ΔÅ²)': 'Area (ΔÅ²)',
    '分子量 (ΔDa)': 'Mass (ΔDa)',
    'Grantham 距离': 'Grantham Dist.',
    '空间暴露度': 'Exposure',
    '10Å 周边带电残基': 'Charged within 10Å',
    '糖基化影响': 'Glycosylation',
    '在右侧「位点突变理化模拟器」选择位点与突变氨基酸并点击计算':
      'Select a site and mutant amino acid in "Mutation Physicochemical Simulator" on the right.',
    '在右侧选择位点与突变后点击「＋ 加入突变并计算」':
      'Select a site and mutant residue on the right, then click "＋ Add & Compute".',
    '就绪 · 残基级索引引擎（即使 >50,000 原子 PDB 也可秒开）':
      'Ready · Residue-indexed 3D engine (instant rendering even for >50,000-atom PDBs)',
    '晶体结构与坐标映射': 'Structure & Numbering Summary',
    '结构文件': 'Structure File',
    '原始原子数': 'Total Atoms',
    '原始 PDB 原子数': 'Total PDB Atoms',
    '构象残基数': 'Rendered Residues',
    '三聚体渲染残基': 'Assembly Residues',
    '主链 / 链列表': 'Primary / Chains',
    '分子量 / 等电点': 'MW / Isoelectric pI',
    'pH 7.4 净电荷': 'Net Charge (pH 7.4)',
    '主链长度': 'Chain Length',
    '分子量 (MW)': 'Molecular Weight',
    '精确残基加和': 'Exact residue sum',
    '理论等电点 (pI)': 'Theoretical pI',
    '净电荷 (pH 7.4)': 'Net Charge (pH 7.4)',
    '疏水性 (GRAVY)': 'Hydropathy (GRAVY)',
    '脂肪族指数': 'Aliphatic Index',
    '位点文件拖入 & 手动标记（用于图四）': 'Site File Dropzone & Manual Markers',
    '支持拖入或点击上传 .csv / .tsv / .json / .txt 位点文件': 'Drag & drop or click to upload .csv / .tsv / .json / .txt site list',
    '📂 拖入差异/正选择位点文件到此处': '📂 Drop Variant / Selection Site File Here',
    '（或点击选择）': ' (or click to browse)',
    '兼容「变异位点 / 选择压力」导出的 CSV/JSON，或手写 ': 'Accepts CSV/JSON exported from Variation / Selection modules, or plain ',
    ' 表格': ' lists',
    '导入时替换原有标记': 'Replace existing markers on import',
    '导入后自动调用 PyMOL 渲染高清图': 'Auto-render PyMOL HD image on import',
    '手动位点编号': 'Residue Position',
    '如 136 或 189': 'e.g. 136 or 189',
    '显示文字标签': 'Display Label',
    '如 P136S 或 K189N': 'e.g. P136S or K189N',
    '标记高亮颜色': 'Marker Highlight Color',
    '＋ 添加标记位点': '＋ Add Marker',
    '载入图四示例': 'Load Demo Sites',
    '💾 保存当前标记': '💾 Save Markers',
    '把当前标记位点存为标准 CSV，方便下次直接拖入复用': 'Save current markers as standard CSV for reuse',
    '⚗ 算理化变化': '⚗ Compute Physics',
    '将标记中所有 A136B 形式突变直接灌入下方理化模拟器': 'Load all A136B markers into physicochemical simulator below',
    '暂无手动标记位点（可点击 3D 结构或手动输入添加）': 'No markers yet (drop a site file, click 3D structure, or add above)',
    '位点突变理化模拟器（手动选 A → B）': 'Mutation Physicochemical Simulator (A → B)',
    '选择位点': 'Select Site',
    '野生型 A → 突变型 B': 'Wild-Type A → Mutant B',
    '计算环境 pH 值': 'Ambient pH',
    '＋ 加入突变并计算': '＋ Add & Compute',
    '也支持批量输入（如 ': 'Or batch input (e.g. ',
    '）：': '):',
    '批量算': 'Batch Run',
    '表面着色区域与 PyMOL 渲染设置': 'Surface Epitope Regions & PyMOL Settings',
    '亚型编号映射': 'Subtype Numbering Map',
    'H5 (自动对齐 2FK0)': 'H5 (Auto-align to 2FK0)',
    'H3 (PDB 原始编号)': 'H3 (Native PDB numbering)',
    'PDB 原始编号': 'Native PDB numbering',
    '水平旋转角 (Y°)': 'Horizontal Yaw (Y°)',
    '垂直俯仰角 (X°)': 'Vertical Pitch (X°)',
    '表面样式': 'Representation',
    '分子表面 (Surface · 图四)': 'Molecular Surface (Publication)',
    '飘带卡通 (Cartoon)': 'Ribbon Cartoon',
    '清晰度': 'Resolution',
    '快速预览': 'Fast Preview',
    '出版标准': 'Publication Standard',
    '超清大图': 'Ultra HD',
    '生物三聚体模式': 'Biological Trimer Mode',
    '显示底部图例': 'Show Legend',
    '正在调用本地 PyMOL 进行正交光线追踪与零交叉引线排版（约 3–6 秒）...':
      'Ray-tracing molecular surface in local PyMOL with non-overlapping leader labels (~3–6 s)...',

    // Module 4: Antigenic Cartography
    '上传交叉 HI 表 (.csv / .xlsx)': 'Upload Cross-HI Table (.csv / .xlsx)',
    '载入内置 HI 示例 (14株 × 8血清)': 'Load Built-in HI Demo (14 Ag × 8 Sera)',
    '载入模拟 HI 示例 (14株 × 8血清)': 'Load Synthetic HI Demo (14 Ag × 8 Sera)',
    '⬇ 标准模板 (.csv)': '⬇ Template (.csv)',
    '⬇ 标准模板 (.xlsx)': '⬇ Template (.xlsx)',
    '▶ 运行 Racmacs (2D + 3D)': '▶ Run Racmacs (2D + 3D)',
    '2D 交互抗原图谱（可拖动标签）': '2D Antigenic Map (Draggable Labels)',
    '3D 立体抗原图谱（带落点虚线）': '3D Antigenic Map (Drop-Lines)',
    '自动识别 HI 表 & AU 距离矩阵': 'Parsed HI Table & AU Distance Matrix',
    '请上传标准交叉 HI 表格（自动识别': 'Upload a cross-HI titer table (auto-detects ',
    '抗原行': 'antigen rows',
    '、': ', ',
    '血清列': 'sera columns',
    '与 ': ' & ',
    ' 删失滴度），或点击「': ' censored titers), or click "',
    '载入内置 HI 示例': 'Load HI Demo',
    '支持 Racmacs 2D & 3D 抗原制图；2D 图中可直接用鼠标拖动任意毒株标签调整位置，导出可编辑矢量 SVG 与高清 PNG':
      'Powered by Smith et al. (2004) / R Racmacs 2D & 3D MDS; drag strain labels freely on the 2D map and export editable SVG & high-DPI PNG.',
    '实时旋转 3D 抗原空间（拖动旋转，含垂直落点虚线）': 'Interactive 3D Antigenic Space (Drag to Rotate)',
    '高清 3D 出版图（图六样式 · SVG/PNG 同步）': 'Publication 3D Figure (SVG + PNG)',
    '按当前视角出图': 'Render Current View',
    '旋转左侧 3D 视角满意后，点击「按当前视角出图」生成带 1 AU 标尺的高清矢量 SVG/PNG':
      'Rotate the 3D view on the left, then click "Render Current View" for publication-ready SVG/PNG with 1 AU scale bar.',
    '自动识别的交叉 HI 矩阵（可直接在右侧修改分组颜色）': 'Auto-Parsed Cross-HI Titer Matrix (Edit group colors on the right)',
    '两两抗原距离矩阵（AU，1 AU = 2 倍 HI 滴度差异）': 'Pairwise Antigenic Distance Matrix (1 AU = 2-fold HI titer difference)',
    '就绪 · 2D 图中拖动任意文字标签可微调排布，双击标签还原':
      'Ready · Drag any strain label in 2D map to reposition; double-click to reset',
    'Racmacs 计算参数': 'Racmacs Optimization Parameters',
    '制图维度': 'Dimensions',
    '2D + 3D 同时构建': 'Both 2D & 3D',
    '仅 2D 平面': '2D Only',
    '仅 3D 立体': '3D Only',
    '优化重启次数': 'Optimization Restarts',
    '最小列基线': 'Min Column Basis',
    'none (标准)': 'none (Standard)',
    '执行 1D–4D 维度检验': 'Run 1D–4D Dimension Test',
    '2D / 3D 视觉与坐标轴自由调节': '2D / 3D Visual & Axis Styling',
    '横轴 / 纵轴名称': 'X / Y Axis Labels',
    '显示 1 AU 正交网格': 'Show 1 AU Grid',
    '显示 1 AU 比例尺': 'Show 1 AU Scale Bar',
    '显示参考血清 (空心方框)': 'Show Reference Sera (Squares)',
    '显示毒株标签': 'Show Strain Labels',
    '显示 3D 垂直落点虚线': 'Show 3D Vertical Drop-Lines',
    '显示图例': 'Show Legend',
    '抗原点大小': 'Antigen Point Size',
    '2 AU 漂移圈（支持多疫苗株同时叠加）': '2 AU Drift Circles (Multi-Vaccine)',
    '选择中心株': 'Center Strain',
    '半径 (AU) & 颜色': 'Radius (AU) & Color',
    '＋ 添加': '＋ Add',
    '分组配色管理（点击色块实时改色）': 'Group Colors (Click Swatch to Edit)',
    '载入 HI 表后自动生成分组配色': 'Group colors appear after loading an HI table',
    '未添加漂移圈（可任选疫苗株叠加多个 2 AU 圈）': 'No drift circles yet (add 2 AU circles around vaccine strains)',
    '参考血清': 'Reference Sera',

    // Module 5: Setup & Workspace Files
    '1. 本地分析软件状态与一键安装': '1. Local Software Status & One-Click Setup',
    '安装 / 补齐 Python 依赖': 'Install Python Packages',
    '安装 / 补齐 R 包 (Racmacs / ggtree)': 'Install R Packages (Racmacs / ggtree)',
    '刷新检测': 'Refresh Check',
    '新电脑首次配置指南（含 HyPhy 多方法选择压力 + MAFFT/IQ-TREE/MrBayes + PyMOL）：':
      'First-Time Setup Commands (HyPhy + MAFFT / IQ-TREE / MrBayes + PyMOL):',
    '① Windows 首次启用 Ubuntu WSL（在管理员 PowerShell 中运行一次并重启）：':
      '① Windows: Enable Ubuntu WSL once (run in Admin PowerShell & reboot):',
    '② Windows WSL Ubuntu / Linux 一键安装全部生信、HyPhy 与 PyMOL 工具：':
      '② Windows WSL Ubuntu / Linux: Install all bioinformatics, HyPhy & PyMOL tools:',
    '③ macOS / Conda 跨平台一键安装命令（无 apt 时使用）：':
      '③ macOS / Conda cross-platform one-line install:',
    '2. 本地软件路径与工作目录配置': '2. Local Tool Paths & Workspace Folder',
    '当前工作文件夹（所有输出自动保存于此）': 'Active Workspace Directory (all outputs saved here)',
    '📂 浏览': '📂 Browse',
    '切换': 'Apply',
    'Python 可执行文件路径': 'Python Executable Path',
    'Rscript 可执行文件路径': 'Rscript Executable Path',
    'WSL 发行版名称（Windows 调用 MAFFT / PyMOL 用）': 'WSL Distro Name (Windows bridge for MAFFT / HyPhy / PyMOL)',
    '保存路径配置并重新检测': 'Save Paths & Re-Check',
    '3. 当前工作目录结果文件列表': '3. Active Workspace Output Files',
    '刷新文件列表': 'Refresh File List',
    '📦 打包下载全部结果 (.zip)': '📦 Download All Outputs (.zip)',
    '相对路径': 'Relative Path',
    '类型': 'Type',
    '大小 (KB)': 'Size (KB)',
    '操作': 'Action',
    '当前工作目录尚无输出文件': 'No output files in current workspace yet.',
    'Python：': 'Python: ',
    'Rscript：': 'Rscript: ',
    '外部生信/结构工具：': 'External Bioinfo / Structural CLI Tools: ',

    // Footer & Modals
    '如在论文中使用本工作台及集成算法，请注明引用：': 'If you use this workbench in your publication, please cite:',
    '📖 引用信息 · BibTeX / RIS / Methods 段落': '📖 Citations · BibTeX / RIS / Methods',
    '📖 引用信息与方法学参考 (How to Cite)': '📖 Citations & Methods Generator (How to Cite)',
    '参考 MAFFT、IQ-TREE、Nextstrain 与 MPI Bioinformatics Toolkit 等国际生信平台规范，勾选您在研究中使用到的模块，即可自动生成对应的参考文献列表、可直接用于论文的英文 ':
      'Check the modules used in your study to auto-generate formatted references, a ready-to-paste ',
    ' 段落，以及支持导入 EndNote / Zotero / LaTeX 的 ': ' paragraph, and ',
    ' 文件。': ' citation files for EndNote / Zotero / LaTeX.',
    ' 本工作台 (CAU Workbench)': ' Platform (CAU Workbench)',
    ' 多方法比对与建树 (MAFFT/MUSCLE/IQ-TREE/FastTree/MrBayes)': ' Alignment & Phylogenetics (MAFFT/MUSCLE/IQ-TREE/FastTree/MrBayes)',
    ' BEAST 1/2 下游 (BEAST / Lemey GLM)': ' BEAST 1/2 Downstream (BEAST / Lemey GLM)',
    ' 选择压力 (HyPhy: MEME/FUBAR/FEL/SLAC/BUSTED/aBSREL)': ' Selection Pressure (HyPhy: MEME/FUBAR/FEL/SLAC/BUSTED/aBSREL)',
    ' 序列 Logo': ' Sequence Logo',
    ' 3D 晶体与理化': ' 3D Structure & Physicochem',
    ' 抗原图谱 (Racmacs)': ' Antigenic Cartography (Racmacs)',
    '论文 Materials & Methods 英文参考段落（按勾选模块自动拼接）': 'Ready-to-Use Materials & Methods Paragraph (Auto-Assembled)',
    '📋 复制 Methods 段落': '📋 Copy Methods',
    '📋 复制全部参考文献': '📋 Copy All References',
    '⬇ 导出 BibTeX (.bib)': '⬇ Export BibTeX (.bib)',
    '⬇ 导出 EndNote / Zotero (.ris)': '⬇ Export EndNote / Zotero (.ris)',
    '请至少勾选一个分析模块。': 'Please check at least one analysis module.',
    '工作台平台': 'Platform',
    'MAFFT 多序列比对': 'MAFFT Alignment',
    'IQ-TREE 2 建树': 'IQ-TREE 2 ML',
    'FastTree 2 建树': 'FastTree 2 ML',
    '时钟回归 (Root-to-Tip)': 'Root-to-Tip Clock',
    'TreeTime 分子钟定年': 'TreeTime Dating',
    'LSD 最小二乘分子钟': 'LSD Least-Squares Dating',
    'MrBayes 3.2 贝叶斯建树': 'MrBayes 3.2 Bayesian',
    'BEAST GLM 扩散因子': 'BEAST GLM Predictors',
    'HyPhy 2.5 选择压力引擎': 'HyPhy 2.5 Engine',
    'MEME 偶发正选择': 'MEME Episodic',
    'FUBAR 贝叶斯选择': 'FUBAR Bayesian',
    'SLAC & FEL 持续性选择': 'SLAC & FEL Pervasive',
    'BUSTED & aBSREL 基因/分支偶发选择': 'BUSTED & aBSREL Gene/Branch',
    'ggtree R 可视化': 'ggtree Visualization',
    'Sequence Logo 信息熵': 'WebLogo Entropy',
    'H5 HA 晶体结构 (2FK0)': 'H5 HA Structure (2FK0)',
    'PyMOL 分子渲染': 'PyMOL Rendering',
    '理化标度 (KD / Grantham)': 'Physicochem Scales',
    '抗原制图核心算法': 'Antigenic Cartography',
    'Racmacs R 软件包': 'Racmacs R Package',

    // Build Tree Modal
    '⚙ 从序列比对到系统发育建树（多方法自由组合）': '⚙ Multiple Alignment & Phylogenetic Tree Builder',
    '① 输入核酸 FASTA 序列': '① Input Nucleotide FASTA',
    ' 使用内置 14 株 H5 示例': ' Use built-in 14-strain demo',
    ' 使用内置 14 株模拟示例': ' Use built-in 14-strain synthetic demo',
    '② 多序列比对方法 (Alignment)': '② Multiple Sequence Alignment',
    'MAFFT --auto（自动最优策略，推荐）': 'MAFFT --auto (Recommended)',
    'MAFFT L-INS-i（高精度，适合 <200 株）': 'MAFFT L-INS-i (High accuracy, <200 seqs)',
    'MAFFT FFT-NS-2（极速，适合大数据集）': 'MAFFT FFT-NS-2 (Fast, large datasets)',
    'MUSCLE（需本机/WSL 已安装）': 'MUSCLE (Requires local/WSL install)',
    'Clustal Omega（需本机/WSL 已安装）': 'Clustal Omega (Requires local/WSL install)',
    '跳过比对（上传文件已比对好）': 'Skip alignment (already aligned)',
    '③ 系统发育建树方法 (Tree Inference)': '③ Phylogenetic Tree Inference',
    '最大似然法 (ML) · FastTree 2（秒级，推荐大树）': 'Maximum Likelihood · FastTree 2 (Seconds, large trees)',
    '最大似然法 (ML) · IQ-TREE 2（高精度 + UFBoot）': 'Maximum Likelihood · IQ-TREE 2 (High accuracy + UFBoot)',
    '贝叶斯推断 (BI) · MrBayes 3.2（MCMC 后验概率）': 'Bayesian Inference · MrBayes 3.2 (MCMC Posterior)',
    '距离法 · Neighbor-Joining (NJ，纯 Python 零依赖)': 'Distance · Neighbor-Joining (Pure Python)',
    '距离法 · UPGMA（纯 Python 零依赖）': 'Distance · UPGMA (Pure Python)',
    '核苷酸替代模型 (Model)': 'Substitution Model',
    'GTR+I+G4（流感推荐）': 'GTR+I+G4 (Recommended for Influenza)',
    'MFP (IQ-TREE ModelFinder 自动选模型)': 'MFP (IQ-TREE ModelFinder Auto)',
    'IQ-TREE 超快自展 (UFBoot)': 'IQ-TREE Ultrafast Bootstrap',
    ' 快速模式 (--fast)': ' Fast mode (--fast)',
    'MrBayes 3.2 贝叶斯 MCMC 参数设置': 'MrBayes 3.2 Bayesian MCMC Settings',
    '替换模型 (lset)': 'Substitution Model (lset)',
    'MCMC 代数 (ngen) / 采样间隔': 'MCMC Generations / Sample Freq',
    '马尔可夫链数 / 独立运行 / Burn-in': 'Chains / Runs / Burn-in',
    '⬇ 仅导出 MrBayes 执行脚本 (.nex)': '⬇ Export MrBayes Script Only (.nex)',
    '▶ 开始比对与建树': '▶ Start Alignment & Tree Building',

    // Logo Modal & Date Audit Modal
    '更换机构标识（中国农业大学校徽 & 动物流感研究实验室标）': 'Customize Institution & Laboratory Logos',
    '工作台已内置清晰矢量校徽与实验室标识预览稿；您可随时上传官方正式 PNG / SVG 图片替换，替换后会永久保存在本机工作台中。':
      'Clean vector logos are built in; upload your own PNG / SVG / JPG logos anytime to persist them locally.',
    '中国农业大学校徽': 'University Crest / Left Logo',
    '动物流感研究实验室标识': 'Laboratory Emblem / Right Logo',
    '支持 PNG / SVG / JPG': 'Supports PNG / SVG / JPG',
    '上传替换': 'Upload',
    '🔍 自动解析的序列采样年份核对': '🔍 Auto-Parsed Tip Sampling Dates Audit',
    '序列名称 (Tip)': 'Taxon Name (Tip)',
    '解析年份': 'Parsed Year',
    '若发现个别序列年份误解析，可准备两列 ': 'If any sampling date was misparsed, upload a 2-column ',
    ' CSV/TSV 并点击「📅 上传日期表」覆盖。': ' CSV/TSV via "📅 Upload Dates Table" to override.',

    // Backend Physicochem / BEAST / Grantham labels
    '决定性 (BF>100)': 'Decisive (BF>100)',
    '极强 (BF>30)': 'Very Strong (BF>30)',
    '强支持 (BF>10)': 'Strong (BF>10)',
    '中等 (BF>3)': 'Substantial (BF>3)',
    '弱/不支持': 'Weak / None',
    '同义/无变化': 'Synonymous / None',
    '未知': 'Unknown',
    '保守替换 (Conservative)': 'Conservative',
    '中度保守 (Mod. Conservative)': 'Mod. Conservative',
    '中度激进 (Mod. Radical)': 'Mod. Radical',
    '激进替换 (Radical)': 'Radical',
    '表面暴露 (Exposed)': 'Exposed',
    '半暴露 (Partially Buried)': 'Partially Buried',
    '内部包埋 (Buried)': 'Buried',
    '疏水脂肪族': 'Hydrophobic',
    '碱性正电': 'Basic (+)',
    '极性不带电': 'Polar',
    '酸性负电': 'Acidic (-)',
    '含硫特殊': 'Special (Cys)',
    '柔性特殊': 'Special (Gly)',
    '弱碱性组氨': 'Weak Basic (His)',
    '疏水含硫': 'Hydrophobic (Met)',
    '芳香疏水': 'Aromatic',
    '刚性脯氨酸': 'Special (Pro)',
    '芳香极性': 'Aromatic Polar',
    '突变位点': 'Mutated Sites',
  };

  // Ordered regex rules for dynamic interpolated strings (status bars, toasts, tooltips, cards, SVG titles)
  const REGEX_RULES = [
    // Header environment pill
    [/^本地运行 · Python (.+?) · R (.+?) · CLI (.+)$/, 'Local · Python $1 · R $2 · CLI $3'],
    [/^当前工作目录：(.+?)（点击切换）$/, 'Workspace: $1 (click to switch)'],
    [/^当前工作目录：(.+)$/, 'Workspace: $1'],
    [/^缺 (.+)$/, 'Missing $1'],

    // Phylogeny dynamic labels
    [/^(.+?) \((\d+) 株\)$/, '$1 ($2 taxa)'],
    [/^([\d.]+)\s*–\s*([\d.]+)\s*年$/, '$1 – $2'],
    [/^(\d+)\/(\d+) 株 \((.+)\)$/, '$1/$2 taxa ($3)'],
    [/^([\d.]+) 年(\s*\[.+?\])?$/, '$1$2'],
    [/^布局:\s*(\S+) · (\d+) 株 · 缩放 (\d+)%$/, 'Layout: $1 · $2 taxa · Zoom $3%'],
    [/^已选内部节点 #(\d+)$/, 'Selected Node #$1'],
    [/^(\d+) 株$/, '$1 taxa'],
    [/^自定义区 (\d+)$/, 'Custom Clade $1'],
    [/^已载入内置 (\d+) 株.+进化树！$/, 'Loaded built-in $1-strain demo tree!'],
    [/^已载入系统发育树：(.+?) \((\d+) 株\)$/, 'Loaded tree: $1 ($2 taxa)'],
    [/^建树完成（(.+?)），共 (\d+) 株！$/, 'Tree built ($1), $2 taxa!'],
    [/^时间树定年完成：(.+?)（tMRCA = (.+?) 年）$/, 'Time-scaling done: $1 (tMRCA = $2)'],
    [/^定根完成：(.+)$/, 'Rerooted: $1'],
    [/^正在执行 (.+?) → (.+?) 建树流程，请稍候\.\.\.$/, 'Running $1 → $2 tree inference...'],
    [/^退出码 (\d+)$/, 'Exit code $1'],
    [/^共 (\d+) 株序列，成功解析采样年代 (\d+) 株；$/, '$1 taxa total, $2 with parsed dates; '],
    [/^年份范围：(.+?) – (.+?) 年（按最新→最早排序，便于一眼排查异常年份）。$/, 'Date range: $1 – $2 (newest → oldest for rapid outlier check).'],

    // BEAST dynamic labels
    [/^离散性状：(.+)$/, 'Discrete trait: $1'],
    [/^(.+?) · 保留 (\d+)\/(\d+) 样本 \(Burn-in ([\d.]+)%\) · GLM因子 (\d+) · BSSVS (\d+)(\s*条)?$/,
      '$1 · Kept $2/$3 samples (Burn-in $4%) · GLM $5 · BSSVS $6'],
    [/^后验密度分布：(.+?)（Median = (.+?) · 95% HPD = (\[.+?\]) · ESS = (.+?)）$/,
      'Posterior Density: $1 (Median = $2 · 95% HPD = $3 · ESS = $4)'],
    [/^已解析 BEAST MCC 树：(.+?) \((\d+) 株，零 Java 直接解析\)$/, 'Parsed BEAST MCC tree: $1 ($2 taxa, zero Java)'],
    [/^已解析 BEAST 日志：(.+?)（识别 (\d+) 个 GLM 因子，(\d+) 条 BSSVS 路径）$/, 'Parsed BEAST log: $1 ($2 GLM predictors, $3 BSSVS routes)'],
    [/^已载入天际线轨迹：(.+?) \((\d+) 时间点\)$/, 'Loaded Skyline trajectory: $1 ($2 time points)'],
    [/^已按 Burn-in ([\d.]+)% 重新计算 ESS \/ GLM Bayes Factor！$/, 'Recalculated ESS / GLM Bayes Factors with $1% burn-in!'],

    // Selection / HyPhy dynamic labels
    [/^(\d+) 唯一株 · (\d+) 密码子$/, '$1 unique seqs · $2 codons'],
    [/^(\d+) 个$/, '$1 sites'],
    [/^≥1 方法共 (\d+) 个 \(共 (\d+) 位点法\)$/, '≥1 method: $1 ($2 site methods)'],
    [/^(\d+)\/(\d+) 支$/, '$1/$2 branches'],
    [/^非表位 ω=(.+)$/, 'Non-epitope ω=$1'],
    [/^(.+?) \((\d+) 株 · (.+?) · 极速初筛\)$/, '$1 ($2 seqs · $3 · Fast Screen)'],
    [/^(.+?) \((\d+)\/(\d+) 株 · (.+?) · (.+?)\)$/, '$1 ($2/$3 seqs · $4 · $5)'],
    [/^HyPhy 多方法选择压力共识分布（(.+?)；上方 = 正选择方法数，下方 = 纯化选择方法数）$/,
      'HyPhy Multi-Method Selection Consensus ($1; Top = Positive, Bottom = Purifying)'],
    [/^逐位点 κ-SLAC 极速初筛（无树近似，dN − dS；红 = 正选择 p≤(.+?)，蓝 = 纯化选择）$/,
      'Site-by-Site κ-SLAC Fast Screen (Tree-free dN − dS; Red = Positive p≤$1, Blue = Purifying)'],
    [/^滑动窗口 ω = dN\/dS 曲线（虚线 ω = 1\.0 为中性演化阈值，高于 1\.0 提示正选择富集区）$/,
      'Sliding-Window ω = dN/dS Profile (Dashed ω = 1.0 neutral threshold; >1.0 indicates positive selection)'],
    [/^(.+?) 成熟蛋白密码子位点 \(1–(\d+)\)$/, '$1 Mature Protein Codon Site (1–$2)'],
    [/^HyPhy 多方法正选择位点交叉验证表（≥(\d+) 方法共识 (\d+) 个 \/ ≥1 方法共 (\d+) 个）$/,
      'HyPhy Multi-Method Positive Selection Cross-Validation (≥$1 consensus: $2 / ≥1 method: $3)'],
    [/^极速初筛显著位点清单（共 (\d+) 个，p ≤ (.+?)；正式发表请用 HyPhy 共识页）$/,
      'Fast-Screen Significant Sites ($1 sites, p ≤ $2; use HyPhy Consensus for publication)'],
    [/^BUSTED 基因水平偶发正选择检验：(.+?) \(LRT = (.+)\)$/, 'BUSTED Gene-Wide Episodic Selection Test: $1 (LRT = $2)'],
    [/^aBSREL 分支级正选择检验：共检测 (\d+) 条分支，发现 (\d+) 条显著正选择分支 \(Holm-Bonferroni 校正 p ≤ 0\.05\)$/,
      'aBSREL Branch-Site Test: $1 branches tested, $2 under positive selection (Holm-Bonferroni p ≤ 0.05)'],
    [/^已提取 (\d+) 个正选择位点：(.+)$/, 'Extracted $1 positively selected sites: $2'],
    [/^正在启动本地 HyPhy \((.+?)\)\.\.\.$/, 'Starting local HyPhy ($1)...'],
    [/^正在运行：(.+?) \((\d+)%\)$/, 'Running: $1 ($2%)'],
    [/^已完成 (\d+)\/(\d+) · 已耗时 ([\d.]+)s$/, 'Completed $1/$2 · Elapsed $3s'],
    [/^✔ HyPhy 多方法分析完成（共耗时 ([\d.]+)s）$/, '✔ HyPhy Multi-Method Analysis Complete ($1s)'],
    [/^HyPhy 分析完成！≥2 方法共识正选择 (\d+) 个，≥1 方法共 (\d+) 个$/, 'HyPhy complete! ≥2-method consensus: $1 sites, ≥1 method: $2 sites'],
    [/^正式 HyPhy 任务已启动（(.+?)），请查看实时进度$/, 'Official HyPhy job started ($1) — tracking live progress'],
    [/^下载原始 HyPhy (.+?) JSON（可导入 Datamonkey Vision）$/, 'Download raw HyPhy $1 JSON (compatible with Datamonkey Vision)'],
    [/^正在对内置 (\d+) 株.+执行极速初筛（约 2–3 秒）\.\.\.$/, 'Running fast screening on $1-strain demo (~2–3 s)...'],
    [/^(\d+) 株极速初筛完成（全局 ω=(.+?)）！点击右侧可运行正式 HyPhy$/, 'Fast screening complete ($1 seqs, global ω=$2)! Run Official HyPhy on the right'],
    [/^\((.+?)\/(\d+)支\)$/, '($1/$2 br)'],

    // Variation dynamic labels
    [/^(.+?) · (\d+) 株 · 起始偏移 (\d+) aa \(自动检测 (\d+)\) · 长度 (\d+) aa$/,
      '$1 · $2 seqs · Offset $3 aa (auto $4) · Length $5 aa'],
    [/^(.+?) \(差异 (\d+) 位点\)$/, '$1 ($2 diffs)'],
    [/^已匹配 (\d+) 个差异位点：(.+)$/, 'Matched $1 variant sites: $2'],
    [/^对比表：(\d+) 株 × (\d+) 列$/, 'Comparison Table: $1 strains × $2 columns'],
    [/^序列 Logo：展示 (\d+) 个位点$/, 'Sequence Logo: showing $1 sites'],
    [/^(.+?) HA1 蛋白位点（成熟编号 1–(\d+)）$/, '$1 HA1 Protein Site (Mature Numbering 1–$2)'],
    [/^全长变异性热图：(\d+) 个位点$/, 'Full-Length Variability Heatmap: $1 sites'],
    [/^已切换至 (.+?) 工作区并自动校准编号起点！$/, 'Switched to $1 subtype workspace and calibrated numbering!'],
    [/^已分析 (\d+) 条序列（自动检测起始氨基酸偏移：(\d+)）$/, 'Analyzed $1 sequences (auto-detected start offset: $2 aa)'],
    [/^已载入内置 (.+?) 示例（(\d+) 株）$/, 'Loaded $1 demo dataset ($2 strains)'],
    [/^已载入模拟 (.+?) 示例（(\d+) 株）$/, 'Loaded synthetic $1 demo dataset ($2 strains)'],

    // Structure dynamic labels
    [/^(.+?) \(([\d,]+) 原子 → (\d+) 残基高速渲染\)$/, '$1 ($2 atoms → $3 residues)'],
    [/^链 (.+)$/, 'Chain $1'],
    [/^疏水占比 ([\d.]+)%$/, 'Hydrophobic $1%'],
    [/^芳香族 ([\d.]+)%$/, 'Aromatic $1%'],
    [/^正在渲染 PyMOL \((.+?)\)\.\.\.$/, 'Rendering PyMOL ($1)...'],
    [/^PyMOL 光线追踪 · (.+?) · 锚定 (\d+)\/(\d+) · 左键按当前模式操作$/, 'PyMOL Ray-Traced · $1 · Anchored $2/$3 · Left-drag per active mode'],
    [/^Python 回退 · (.+?) · 锚定 (\d+)\/(\d+) · 左键按当前模式操作$/, 'Python Fallback · $1 · Anchored $2/$3 · Left-drag per active mode'],
    [/^拖动旋转视角中（松手自动调用 PyMOL 重渲染）· (.+)$/, 'Rotating live preview (release to re-render PyMOL) · $1'],
    [/^PyMOL 表面图渲染完成（(.+?)）$/, 'PyMOL surface rendered ($1)'],
    [/^渲染失败：(.+)$/, 'Render failed: $1'],
    [/^累积突变对整条链的影响（pH ([\d.]+)）：$/, 'Cumulative Chain-Wide Effect (pH $1): '],
    [/^净电荷：(.+?) → $/, 'Net Charge: $1 → '],
    [/^等电点 pI：(.+?) → $/, 'Isoelectric pI: $1 → '],
    [/^GRAVY 疏水性：(.+?) → $/, 'GRAVY Hydropathy: $1 → '],
    [/^分子量变化：$/, 'Molecular Mass Δ: '],
    [/^已高速解析 (.+?)（([\d,]+) 原子无卡顿！）$/, 'Parsed $1 ($2 atoms) smoothly!'],
    [/^已导入 (\d+) 个位点标记（来源：(.+?)），正在自动渲染 PyMOL 高清晶体图\.\.\.$/, 'Imported $1 site markers (source: $2), auto-rendering PyMOL...'],
    [/^已导入 (\d+) 个位点标记（来源：(.+?)）$/, 'Imported $1 site markers (source: $2)'],
    [/^已导入 (\d+) 个位点标记，正在自动渲染 PyMOL 高清晶体图\.\.\.$/, 'Imported $1 site markers, auto-rendering PyMOL...'],
    [/^已导入 (\d+) 个位点标记$/, 'Imported $1 site markers'],
    [/^已将 (\d+) 个突变导入理化模拟器并完成计算！$/, 'Sent $1 mutations to physicochemical simulator!'],
    [/^已点选残基：(.+?)（链 (.+?) · PDB (.+?)），可直接标记或模拟突变$/, 'Selected residue: $1 (Chain $2 · PDB $3) — ready to mark or simulate'],
    [/^获得糖基化 \((.+?)\)$/, 'Gain N-glyc ($1)'],
    [/^丢失糖基化 \((.+?)\)$/, 'Loss N-glyc ($1)'],
    [/^保留 \((.+?)\)$/, 'Retained ($1)'],

    // Antigenic dynamic labels
    [/^自动识别结果（(.+?)）$/, 'Auto-Parsed HI Summary ($1)'],
    [/^([\d.]+) AU 漂移圈$/, '$1 AU Drift Circle'],
    [/^俯仰 (-?\d+)° · 方位 (-?\d+)°$/, 'Elev $1° · Azim $2°'],
    [/^已自动识别 (\d+) 株抗原 × (\d+) 份血清！点击「▶ 运行 Racmacs」开始制图$/, 'Detected $1 antigens × $2 sera! Click "▶ Run Racmacs" to map'],
    [/^已自动识别 $/, 'Auto-detected '],
    [/^(\d+) 株抗原（行）$/, '$1 antigens (rows)'],
    [/^(\d+) 份参考血清（列）$/, '$1 reference sera (cols)'],
    [/^，含 $/, ', including '],
    [/^ 个左删失滴度（如 $/, ' left-censored titers (e.g. '],
    [/^，已完整保留供 Racmacs 截断优化），匹配 $/, ', preserved for Racmacs optimization), matching '],
    [/^ 对同源抗原–血清。$/, ' homologous antigen–serum pairs. '],
    [/^已自动剥离元数据列：$/, 'Auto-stripped metadata columns: '],

    // App / Export toasts
    [/^已保存 (\d+) 个位点至 (.+?)（可直接拖入晶体结构模块画图）$/, 'Saved $1 sites to $2 (drag into 3D Structure module anytime)'],
    [/^已导出矢量 SVG：(.+)$/, 'Exported vector SVG: $1'],
    [/^已导出高清 PNG \((.+?)\)：(.+)$/, 'Exported HD PNG ($1): $2'],
    [/^已复制 (\d+) 条标准参考文献！$/, 'Copied $1 formatted references!'],
    [/^已切换工作目录：(.+)$/, 'Workspace switched to: $1'],
    [/^正在安装 (.+?) 依赖，请稍候\.\.\.$/, 'Installing $1 dependencies...'],
  ];

  // Phrase-level fallback for multi-line tooltips, complex sentences & toast notifications
  const PHRASE_MAP = [
    ['当前已载入「', 'Fast screening results are loaded ("'],
    ['极速初筛', 'Fast Screen'],
    ['」结果（可切到第 2 个页签查看）。点击右侧 ', '" — view on tab 2). Click '],
    ['「▶ 启动正式 HyPhy 多方法分析」', '"▶ Run Official HyPhy Suite"'],
    [' 即可用本机 ', ' on the right to run '],
    [' 同步运行 ', ' locally with '],
    ['（及可选 BUSTED / aBSREL），生成可直接用于 SCI 论文的多方法交叉验证位点图与汇总表。', ' (plus optional BUSTED/aBSREL) for publication-grade multi-method consensus figures and tables.'],
    ['✔ 已检测到正式引擎：', '✔ Official Engine Ready: '],
    ['⚠ 未检测到本机 HyPhy', '⚠ Local HyPhy Not Detected'],
    ['请到第 7 页「环境与文件」复制一键安装指令（', 'Open "Environment & Files" tab to copy the one-line install command ('],
    ['，安装后刷新即可使用）。', ', then refresh).'],
    ['HyPhy 状态检测失败', 'HyPhy probe failed'],
    ['未检测到本机 HyPhy，请先在「环境与文件」页安装 hyphy-pt', 'Local HyPhy not detected. Please install hyphy-pt in the Environment & Files tab first.'],
    ['已上传序列，正在执行快速初筛（完成后可点右侧启动正式 HyPhy 多方法分析）...', 'Uploaded FASTA — running fast screening (you can launch Official HyPhy on the right once done)...'],
    ['初筛完成！可点击右侧「▶ 启动正式 HyPhy 多方法分析」跑 MEME/FUBAR/FEL/SLAC', 'Fast screening done! Click "▶ Run Official HyPhy Suite" on the right for MEME/FUBAR/FEL/SLAC.'],
    ['正在提交任务到本机 HyPhy 多线程引擎...', 'Submitting job to local multi-threaded HyPhy engine...'],
    ['已停止 HyPhy 分析', 'HyPhy analysis stopped'],
    ['HyPhy 执行出错', 'HyPhy execution error'],
    ['请至少勾选一种 HyPhy 方法（如 MEME / FUBAR / FEL / SLAC）', 'Please select at least one HyPhy method (e.g. MEME / FUBAR / FEL / SLAC)'],
    ['请先上传核酸 FASTA 或点击「载入 14 株快测示例 / 345 株示例」', 'Please upload coding DNA FASTA or click a demo button first'],
    ['请先上传核酸 FASTA 或点击「载入 14 株快测示例 / 48 株模拟示例」', 'Please upload coding DNA FASTA or click a demo button first'],
    ['请先上传核酸 FASTA 或载入内置示例', 'Please upload coding DNA FASTA or load a demo dataset'],
    ['已按新参数刷新极速初筛与窗口/分期图！', 'Refreshed fast screening & sliding-window/temporal plots!'],
    ['HyPhy 多方法正选择位点', 'HyPhy Positive Selection'],
    ['选择压力初筛正选择位点', 'Fast-Screen Positive Selection'],
    ['变异位点模块', 'Variation Module'],
    ['位点分析模块', 'Site Analysis Module'],
    ['暂无可导出的选择压力结果', 'No selection results to export'],
    ['✔ 显著支持基因整体存在偶发正选择', '✔ Significant gene-wide episodic diversifying selection'],
    ['未检出显著基因整体正选择', 'No significant gene-wide episodic selection'],
    ['ω 速率分布：', 'ω rate distribution: '],
    ['已载入内置 14×8 交叉 HI 示例，正在自动运行 Racmacs 2D + 3D...', 'Loaded 14×8 cross-HI demo, running Racmacs 2D + 3D...'],
    ['已载入模拟 14×8 交叉 HI 示例，正在自动运行 Racmacs 2D + 3D...', 'Loaded synthetic 14×8 cross-HI demo, running Racmacs 2D + 3D...'],
    ['Racmacs 2D + 3D 抗原图谱计算完成！可拖动 2D 标签或切换 3D 旋转', 'Racmacs 2D + 3D mapping complete! Drag 2D labels or rotate 3D map.'],
    ['请先上传 HI 表格或载入示例', 'Please upload an HI table or load the demo first'],
    ['正在调用本地 R Racmacs 优化抗原图谱，请稍候...', 'Running local R Racmacs optimization...'],
    ['Racmacs 抗原图谱优化完成！', 'Racmacs optimization complete!'],
    ['请先运行包含 3D 的 Racmacs 计算', 'Please run a 3D Racmacs optimization first'],
    ['正在按当前 3D 旋转视角生成图六样式高清矢量 SVG/PNG...', 'Rendering publication 3D antigenic figure (SVG + PNG) at current angle...'],
    ['高清 3D 抗原图（图六样式）已生成！', 'Publication 3D antigenic figure generated!'],
    ['已载入内置 H5 BEAST 示例（含 MCC 树 + 8 因子 GLM + BSSVS + Skygrid）！', 'Loaded BEAST demo (MCC tree + 8-predictor GLM + BSSVS + Skygrid)!'],
    ['已载入模拟 BEAST 示例（含 MCC 树 + 8 因子 GLM + BSSVS + Skygrid）！', 'Loaded synthetic BEAST demo (MCC tree + 8-predictor GLM + BSSVS + Skygrid)!'],
    ['已按新最新采样年份重新校准 BEAST 时间轴与 95% HPD！', 'Recalibrated BEAST time axis & 95% HPD!'],
    ['请输入目标序列名', 'Please enter a target sequence name'],
    ['未检测到 GLM 协变量列（BEAST 1 ', 'No GLM covariate columns found (BEAST 1 '],
    [' 或 BEAST 2 ', ' or BEAST 2 '],
    ['）。请上传 BEAST GLM .log 文件或点击「载入 BEAST 示例」。', '). Upload a BEAST GLM .log file or click "Load BEAST Demo".'],
    ['未检测到 BSSVS 离散迁移指示列（', 'No BSSVS discrete migration indicators found ('],
    ['）。请上传含离散性状 BSSVS 的 .log 文件或点击「载入 BEAST 示例」。', '). Upload a BSSVS .log file or click "Load BEAST Demo".'],
    ['已以选中分支重新定根！', 'Rerooted on selected clade!'],
    ['请先在左侧载入系统发育树', 'Please load a phylogenetic tree first'],
    ['正在调用本机 Rscript 运行您的画树代码，请稍候...', 'Running your R / ggtree script via local Rscript...'],
    ['R 画树代码运行成功！', 'R / ggtree script succeeded!'],
    ['R 代码执行有错误，请检查下方控制台日志', 'R script failed — check console log below'],
    ['请先选择 FASTA 序列文件，或勾选「使用内置 14 株 H5 示例」', 'Please select a FASTA file or check "Use built-in 14-strain demo"'],
    ['请先选择 FASTA 序列文件，或勾选「使用内置 14 株模拟示例」', 'Please select a FASTA file or check "Use built-in 14-strain synthetic demo"'],
    ['正在比对并生成标准 MrBayes .nex 脚本...', 'Aligning sequences & generating MrBayes .nex script...'],
    ['已生成并下载标准 MrBayes NEXUS 脚本 (mrbayes_job.nex)！', 'Generated & downloaded MrBayes NEXUS script (mrbayes_job.nex)!'],
    ['请先载入系统发育树', 'Please load a phylogenetic tree first'],
    ['请先输入或点击选择外群序列', 'Please type or select an outgroup taxon'],
    ['已更新拓扑排序', 'Updated tree ladderization'],
    ['请先载入或构建系统发育树', 'Please load or build a phylogenetic tree first'],
    ['正在调用 TreeTime 计算分子钟时间树与 90% CI，请稍候...', 'Running TreeTime ML molecular clock dating & 90% CI...'],
    ['正在按所选分子钟模型重算时间树...', 'Re-dating tree with selected molecular clock model...'],
    ['请输入要查询的序列名', 'Please enter a sequence name to query'],
    ['请先点击分支或按关键词选取至少 1 株序列', 'Please select at least 1 taxon via clade click or keyword search'],
    ['尚未载入进化树', 'No phylogenetic tree loaded yet'],
    ['已载入 H5 生物三聚体晶体结构 (2FK0)！', 'Loaded H5 HA biological trimer structure (PDB: 2FK0)!'],
    ['请先载入晶体结构（可点击「载入内置 2FK0 三聚体」）', 'Please load a crystal structure first (e.g. built-in 2FK0 trimer)'],
    ['请先载入晶体结构', 'Please load a crystal structure first'],
    ['未在文件中解析到有效位点（需含 pos/位点号 或 P136S 突变标签）', 'No valid sites parsed from file (expected pos column or tokens like P136S)'],
    ['自动载入内置晶体结构失败：', 'Failed to auto-load built-in crystal structure: '],
    ['读取位点文件失败', 'Failed to read site file'],
    ['当前没有标记位点可保存', 'No markers to save'],
    ['当前标记中未检测到 A136B 形式的氨基酸替换（请确保标签如 P136S）', 'No A136B-style mutations found in markers (e.g. P136S)'],
    ['已清空全部位点标记', 'Cleared all site markers'],
    ['请输入要标记的残基位点编号', 'Please enter a residue position'],
    ['暂无可导出的理化计算结果', 'No physicochemical results to export'],
    ['请先上传 FASTA 或载入示例', 'Please upload a FASTA file or load the demo first'],
    ['已按手动编号设置刷新变异分析！', 'Refreshed variation analysis with updated numbering!'],
    ['请先运行变异位点分析', 'Please run variation analysis first'],
    ['Excel 导出失败', 'Excel export failed'],
    ['已导出带颜色格式的 Excel 对比表！', 'Exported styled Excel variation table!'],
    ['当前没有可保存的位点', 'No sites available to save'],
    ['当前没有可发送到晶体结构的位点', 'No sites available to send to 3D Structure'],
    ['当前画布暂无可导出的 SVG 图形', 'No SVG graphic available on canvas to export'],
    ['当前画布暂无可导出的图形', 'No graphic available on canvas to export'],
    ['PNG 渲染失败，请尝试导出 SVG', 'PNG render failed — try exporting SVG'],
    ['已复制英文 Materials & Methods 引用段落！', 'Copied Materials & Methods paragraph!'],
    ['已导出 BibTeX (.bib) 文献文件！', 'Exported BibTeX (.bib) file!'],
    ['已导出 EndNote / Zotero (.ris) 文献文件！', 'Exported EndNote / Zotero (.ris) file!'],
    ['已更换并永久保存机构标识！', 'Updated & saved custom logo!'],
    ['正在打开本机文件夹选择框...', 'Opening local folder picker...'],
    ['已保存本机软件路径配置！', 'Saved local tool path configuration!'],
    ['依赖安装完成！', 'Dependency installation complete!'],
    ['安装过程有警告，请查看下方日志', 'Installation finished with warnings — check log below'],
    ['已复制安装命令到剪贴板！', 'Copied install command to clipboard!'],

    // Tooltip & inline snippet phrases
    ['内部节点 #', 'Internal Node #'],
    ['（包含 ', ' ('],
    [' 株）', ' taxa)'],
    ['节点 #', 'Node #'],
    ['支持度 (Support):', 'Support:'],
    ['支持度:', 'Support:'],
    ['支持度：', 'Support: '],
    ['估算年份:', 'Est. Year:'],
    ['估算时间:', 'Est. Time:'],
    ['估算时间：', 'Est. Time: '],
    ['距今时间 (Age):', 'Age:'],
    ['局部进化速率:', 'Local Rate:'],
    ['采样年份:', 'Sampling Year:'],
    ['采样年：', 'Sampled: '],
    ['谱系:', 'Lineage:'],
    ['谱系：', 'Lineage: '],
    ['最近父节点分化：', 'Parent Node Split: '],
    ['最近父节点 tMRCA：', 'Parent tMRCA: '],
    ['共同祖先 (MRCA)：', 'Common Ancestor (MRCA): '],
    ['分化年代：', 'Divergence Year: '],
    ['节点支持度：', 'Node Support: '],
    ['遗传距离：', 'Patristic Dist.: '],
    ['向上祖先节点支持度：', 'Ancestral Node Supports: '],
    ['[点击选中该分支]', '[Click to select clade]'],
    ['[点击选中该分支以着色或定根]', '[Click to select clade for coloring / rerooting]'],
    ['时间:', 'Time:'],
    ['速率:', 'Rate:'],
    ['速率：', 'Rate: '],
    ['条件效应量 β:', 'Cond. Effect β:'],
    ['年份:', 'Year:'],
    ['中位 Ne·τ:', 'Median Ne·τ:'],
    ['包含概率 PIP:', 'Inclusion PIP:'],
    ['平均速率:', 'Mean Rate:'],
    ['参考血清:', 'Ref. Serum:'],
    ['抗原:', 'Antigen:'],
    ['分组:', 'Group:'],
    ['坐标:', 'Coords:'],
    ['正选择共识:', 'Pos. Consensus:'],
    ['分支=', 'branches='],
    ['残基分布:', 'Residues:'],
    ['位点 ', 'Site '],
    ['(前体 ', '(Precursor '],
    ['(参考 ', '(Ref '],
    ['初筛判定:', 'Screen Call:'],
    ['非共识比例:', 'Non-consensus:'],
    ['窗口 ', 'Window '],
    ['Shannon 熵:', 'Shannon Entropy:'],
    ['变异度:', 'Variability:'],
    ['与 ', 'With '],
    [' 年', ''],
    ['无树近似', 'Tree-free approx'],
    ['当前定根下时间信号较弱（RTT 斜率 ≤ 0），建议先执行「外群定根」或「时间最优定根」，或改用 TreeTime / LSD 宽松时钟。',
      'Weak temporal signal under current rooting (RTT slope ≤ 0). Try Outgroup or Best-Fit RTT rooting, or switch to TreeTime / LSD Relaxed clock.'],
    ['序列名中未识别到采样年份，请上传采样日期表 (.csv/.tsv) 以启用分子钟定年。',
      'No sampling years detected in tip names. Upload a dates table (.csv/.tsv) to enable molecular clock dating.'],
    ['TreeTime 已按最佳时间信号重新优化树根位置。', 'TreeTime re-optimized root position by temporal signal.'],
  ];

  const origTextMap = new WeakMap();
  const origAttrMap = new WeakMap();
  const trackedNodes = new Set();
  const trackedAttrs = new Set();
  const CJK_RE = /[\u4e00-\u9fff]/;

  function detectInitialLang() {
    try {
      const qs = new URLSearchParams(window.location.search);
      const q = (qs.get('lang') || '').toLowerCase();
      if (q === 'en' || q === 'zh') {
        localStorage.setItem(STORAGE_KEY, q);
        return q;
      }
      const saved = (localStorage.getItem(STORAGE_KEY) || '').toLowerCase();
      if (saved === 'en' || saved === 'zh') return saved;
    } catch (e) {}
    return 'zh';
  }

  let currentLang = detectInitialLang();
  let isApplying = false;
  let moTimer = null;

  function translateString(raw) {
    if (typeof raw !== 'string' || !raw || currentLang !== 'en') return raw;
    if (!CJK_RE.test(raw)) return raw;

    const lead = raw.match(/^\s*/)[0];
    const trail = raw.match(/\s*$/)[0];
    const core = raw.slice(lead.length, raw.length - trail.length);
    if (!core) return raw;

    // 1. Exact lookup (whole string or trimmed core)
    if (Object.prototype.hasOwnProperty.call(EXACT_MAP, raw)) return EXACT_MAP[raw];
    if (Object.prototype.hasOwnProperty.call(EXACT_MAP, core)) return lead + EXACT_MAP[core] + trail;

    // 2. Line-by-line regex + phrase translation for multi-line tooltips/messages
    const lines = core.split('\n');
    const outLines = lines.map(line => {
      if (!CJK_RE.test(line)) return line;
      const tLine = line.trim();
      if (Object.prototype.hasOwnProperty.call(EXACT_MAP, tLine)) {
        return line.replace(tLine, EXACT_MAP[tLine]);
      }
      for (const [re, rep] of REGEX_RULES) {
        if (re.test(tLine)) {
          let r = tLine.replace(re, rep);
          // Second pass for nested Chinese phrases inside captured groups
          if (CJK_RE.test(r)) {
            for (const [zh, en] of PHRASE_MAP) {
              if (r.includes(zh)) r = r.split(zh).join(en);
            }
          }
          return line.replace(tLine, r);
        }
      }
      let out = line;
      for (const [zh, en] of PHRASE_MAP) {
        if (out.includes(zh)) out = out.split(zh).join(en);
      }
      // Clean leftover Chinese punctuation if string became mostly English
      if (!CJK_RE.test(out)) {
        out = out.replace(/（/g, '(').replace(/）/g, ')').replace(/：/g, ': ').replace(/；/g, '; ').replace(/，/g, ', ').replace(/。/g, '.');
      }
      return out;
    });
    return lead + outLines.join('\n') + trail;
  }

  function isSkippedElement(el) {
    if (!el || el.nodeType !== 1) return false;
    const tag = el.tagName;
    if (tag === 'SCRIPT' || tag === 'STYLE' || tag === 'DATALIST') return true;
    if (el.hasAttribute('data-no-i18n')) return true;
    if (el.closest && el.closest('[data-no-i18n], .cmd-block code, #ph-r-code, #cite-methods-text')) return true;
    return false;
  }

  function applyBrandAndFooter(lang) {
    const h1 = document.querySelector('.brand-title h1');
    const sub = document.querySelector('.brand-title .sub');
    const fBrand = document.querySelector('footer .footer-inner > div:first-child');
    if (h1) {
      if (!h1.dataset.zhHtml) h1.dataset.zhHtml = h1.innerHTML;
      h1.innerHTML = lang === 'en'
        ? 'China Agricultural University <span>Animal Influenza Research Laboratory</span>'
        : h1.dataset.zhHtml;
    }
    if (sub) {
      if (!sub.dataset.zhHtml) sub.dataset.zhHtml = sub.innerHTML;
      sub.innerHTML = lang === 'en'
        ? 'Local Interactive Analysis Workbench <b>·</b> Phylogenetics <b>·</b> BEAST <b>·</b> HyPhy Selection <b>·</b> 3D Structure <b>·</b> Antigenic Cartography'
        : sub.dataset.zhHtml;
    }
    if (fBrand) {
      if (!fBrand.dataset.zhHtml) fBrand.dataset.zhHtml = fBrand.innerHTML;
      fBrand.innerHTML = lang === 'en'
        ? '<strong>Animal Influenza Research Laboratory, China Agricultural University</strong> · CAU Influenza Workbench v1.0 (MIT Open Source)'
        : fBrand.dataset.zhHtml;
    }
    document.documentElement.lang = lang === 'en' ? 'en' : 'zh-CN';
    document.title = lang === 'en'
      ? 'CAU Animal Influenza Research Lab | Interactive Analysis Workbench'
      : '中国农业大学 · 动物流感研究实验室 | 交互式分析工作台';
  }

  function processSubtree(root) {
    if (!root) return;
    isApplying = true;
    try {
      // 1. Walk Text Nodes (covers HTML + inline SVG <text> / <tspan>)
      const walker = document.createTreeWalker(root, NodeFilter.SHOW_TEXT, null);
      let node;
      while ((node = walker.nextNode())) {
        const parent = node.parentElement;
        if (!parent || isSkippedElement(parent)) continue;
        // Skip language switch buttons themselves
        if (parent.closest && parent.closest('#lang-switch')) continue;

        const cur = node.nodeValue;
        if (!cur || !cur.trim()) continue;

        if (currentLang === 'en') {
          if (CJK_RE.test(cur)) {
            origTextMap.set(node, cur);
            trackedNodes.add(node);
            const tr = translateString(cur);
            if (tr !== cur) node.nodeValue = tr;
          }
        } else {
          if (origTextMap.has(node)) {
            const orig = origTextMap.get(node);
            if (node.nodeValue !== orig) node.nodeValue = orig;
          }
        }
      }

      // 2. Attributes (title, placeholder, alt)
      const attrs = ['title', 'placeholder', 'alt'];
      const els = root.nodeType === 1 ? [root, ...root.querySelectorAll('*')] : [...root.querySelectorAll('*')];
      for (const el of els) {
        if (isSkippedElement(el)) continue;
        if (el.closest && el.closest('#lang-switch')) continue;
        for (const attr of attrs) {
          if (!el.hasAttribute(attr)) continue;
          const val = el.getAttribute(attr);
          if (!val) continue;
          let rec = origAttrMap.get(el);
          if (currentLang === 'en') {
            if (CJK_RE.test(val)) {
              if (!rec) { rec = {}; origAttrMap.set(el, rec); trackedAttrs.add(el); }
              rec[attr] = val;
              const tr = translateString(val);
              if (tr !== val) el.setAttribute(attr, tr);
            }
          } else if (rec && Object.prototype.hasOwnProperty.call(rec, attr)) {
            if (el.getAttribute(attr) !== rec[attr]) el.setAttribute(attr, rec[attr]);
          }
        }
      }
    } finally {
      isApplying = false;
    }
  }

  function updateSwitchButtons() {
    const sw = document.getElementById('lang-switch');
    if (!sw) return;
    sw.querySelectorAll('button[data-lang]').forEach(btn => {
      const active = btn.dataset.lang === currentLang;
      btn.classList.toggle('active', active);
      btn.setAttribute('aria-pressed', active ? 'true' : 'false');
    });
  }

  function setLang(lang, silent = false) {
    const next = lang === 'en' ? 'en' : 'zh';
    currentLang = next;
    try { localStorage.setItem(STORAGE_KEY, next); } catch (e) {}
    if (window.CAU) window.CAU.lang = next;
    updateSwitchButtons();
    applyBrandAndFooter(next);
    processSubtree(document.body);
    window.dispatchEvent(new CustomEvent('cau:lang-changed', { detail: { lang: next } }));
    if (!silent && typeof window.toast === 'function') {
      window.toast(next === 'en' ? 'Switched interface to English' : '已切换为中文界面');
    }
  }

  // Expose helper API on window.CAU
  window.CAU = window.CAU || {};
  window.CAU.lang = currentLang;
  window.CAU.setLang = setLang;
  window.CAU.translateString = translateString;
  window.CAU.t = (zh, en) => (currentLang === 'en' ? en : zh);

  // Hook global toast() and showTip() so dynamically shown messages translate immediately
  function hookGlobals() {
    if (typeof window.toast === 'function' && !window.toast._i18nWrapped) {
      const origToast = window.toast;
      const wrapped = function (msg, isErr) {
        return origToast(translateString(String(msg ?? '')), isErr);
      };
      wrapped._i18nWrapped = true;
      window.toast = wrapped;
    }
    if (typeof window.showTip === 'function' && !window.showTip._i18nWrapped) {
      const origTip = window.showTip;
      const wrapped = function (evt, text) {
        return origTip(evt, translateString(String(text ?? '')));
      };
      wrapped._i18nWrapped = true;
      window.showTip = wrapped;
    }
  }

  function initI18n() {
    hookGlobals();
    const sw = document.getElementById('lang-switch');
    if (sw) {
      sw.querySelectorAll('button[data-lang]').forEach(btn => {
        btn.addEventListener('click', () => {
          if (btn.dataset.lang !== currentLang) setLang(btn.dataset.lang, false);
        });
      });
    }
    updateSwitchButtons();

    // Observe dynamic DOM & SVG updates so freshly rendered charts/tables/status bars stay translated in EN mode
    const obs = new MutationObserver(() => {
      if (isApplying || currentLang !== 'en') return;
      clearTimeout(moTimer);
      moTimer = setTimeout(() => {
        if (currentLang === 'en' && !isApplying) processSubtree(document.body);
      }, 24);
    });
    obs.observe(document.body, { childList: true, subtree: true, characterData: true });

    if (currentLang === 'en') {
      applyBrandAndFooter('en');
      processSubtree(document.body);
    }
  }

  if (document.readyState === 'loading') {
    document.addEventListener('DOMContentLoaded', initI18n);
  } else {
    initI18n();
  }
})();
