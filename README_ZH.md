<div align="center">

# CAU Influenza Workbench（中国农业大学动物流感交互式分析工作台）

**集系统发育建树、BEAST 下游解析、HyPhy 多方法选择压力、变异位点 & 序列 Logo、3D 晶体结构映射与 Racmacs 抗原制图于一体的本地中英文双语生信工作台**

*中国农业大学 · 动物医学院 · 动物流感研究实验室*

[![License: MIT](https://img.shields.io/badge/License-MIT-006c66.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/Python-3.10%2B-3776ab.svg)](requirements.txt)
[![R 4.3+](https://img.shields.io/badge/R-Racmacs%20%7C%20ggtree-276dc3.svg)](install_R_packages.R)
[![HyPhy 2.5](https://img.shields.io/badge/Selection-HyPhy%202.5-b91c1c.svg)](#3-选择压力分析-hyphy-25--极速初筛)
[![UI: 中英双语](https://img.shields.io/badge/UI-%E4%B8%AD%E6%96%87%20%7C%20English-006c66.svg)](#中英文无缝切换)

**[English](README.md)** · **[简体中文](README_ZH.md)**

</div>

---

## 项目简介

**CAU Influenza Workbench** 面向流感病毒（H5、H3、H9、H1、H7 及自定义蛋白）分子演化与抗原变异全流程分析，采用 **100% 本地化运行架构**（数据完全留在本机，不上传任何云端服务器，无需排队），参考国际主流生信平台（Max Planck Bioinformatics Toolkit / MAFFT）极简科研设计，并内置右上角 **`中文 | EN` 一键无损双语切换**。

开源仓库内置 **100% 纯模拟示例数据** 与公开晶体结构 **`2FK0`**（不含任何未发表的实验室监测序列或真实血清滴度），安装后即可一键体验全部七大模块。

| 交互式系统发育与分子钟（英文界面） | HyPhy 多方法选择压力分析 |
| :---: | :---: |
| ![Phylogenetics English UI](docs/screenshots/01_phylo_en.png) | ![Selection Pressure](docs/screenshots/02_selection_en.png) |
| **抗原位点对比与序列 Logo（中文界面）** | **Racmacs 2D/3D 抗原图谱** |
| ![Variation Chinese UI](docs/screenshots/03_variation_zh.png) | ![Antigenic Map](docs/screenshots/04_antigenic_en.png) |

---

## 七大核心功能模块

### 1. 系统发育建树、分子钟定年 & 内置 R (`ggtree`) 工作空间
- **多方法比对与建树**：支持 MAFFT (`--auto` / `L-INS-i` / `FFT-NS-2`)、MUSCLE、Clustal Omega 比对，串联 FastTree 2、IQ-TREE 2 (ModelFinder + UFBoot)、MrBayes 3.2（支持导出 `.nex`）及纯 Python NJ/UPGMA 建树。
- **交互式进化树画布**：支持矩形、扇形/环形、时间标尺三种布局；点击节点一键定根或选中整个分支，支持外群定根、中点定根、时间最优定根 (RTT)，自由圈选分支配色并导出矢量 SVG / 300 DPI PNG / 定根 Newick。
- **多种分子钟模型**：内置严格/宽松最小二乘定年 (LSD)、TreeTime 严格/宽松最大似然分子钟 (含 90% CI 误差条) 与 TempEst 风格 RTT 回归，支持自动解析年份核对与自定义日期表覆盖。
- **内置 R (`ggtree`) 代码沙箱**：可直接粘贴自定义或 AI 生成的 R 画树代码，自动注入 `TREE_FILE`、`META_FILE`、`OUT_PNG`、`OUT_SVG`、`OUT_PDF` 并实时预览结果。

### 2. BEAST 1 / BEAST 2 下游分析器（零 Java 依赖）
- 无需配置 Java 环境，直接解析 BEAST 1.10 / X 与 BEAST 2.6 / 2.7 的 **MCC 时间树**、**`.log` 采样日志**及 Tracer 导出的 **Skyline `.tsv`**。
- 自动生成带 **95% HPD 误差棒**的 MCC 时间树（支持离散性状/速率着色与两株精确 `tMRCA` 查询）、**Lemey GLM 贝叶斯因子森林图 (PIP/BF/β)**、**Bayesian Skygrid/Skyline 种群动态图**、**ESS `< 200` 自动标黄预警**以及 **BSSVS 离散迁移热图**。

### 3. 选择压力分析 (`dN/dS`) — 本地正式 HyPhy 2.5 + 极速初筛双引擎
- **本地正式 HyPhy 2.5 多方法引擎**（与 Datamonkey 同源，本机多线程免排队，可直接用于论文发表）：同步支持 **MEME**（偶发正选择）、**FUBAR**（贝叶斯）、**FEL**（最大似然 LRT）、**SLAC**（祖先计数）、**BUSTED**（基因整体检验）与 **aBSREL**（分支级检验）。
- 自动绘制多方法共识柱状图与交叉验证汇总表，支持下载原始 HyPhy `.json`（兼容 Datamonkey Vision）与汇总 `.csv`。
- **极速初筛引擎**（2–3 秒）：快速查看滑动窗口 `ω` 曲线与分时期 `ω` 演替趋势。
- **晶体联动**：检出的正选择位点可保存为标准 `.csv`，或**一键送入 3D 晶体结构模块自动标红并渲染 PyMOL 高清图**。

### 4. 变异位点对比表、序列 Logo 与 Shannon 熵热图
- 内置 **H5 / H3 / H9 / H1 / H7 / Custom** 六种亚型工作区，自动识别信号肽偏移并允许自由增删/改色抗原位点区间。
- 一键生成带着色格式的 **抗原位点对比表**（可导出彩色 `.xlsx` 与矢量 `.svg`）、**氨基酸序列 Logo**（支持频率比例与 WebLogo Bits 两种模式）及 **全长变异性热图**。
- 支持提取单株 vs 对照株差异位点 (`A136B`)、表内全部变异位点或高变热点，独立保存 `.csv` 或**一键联动晶体结构出图**。

### 5. 3D 晶体结构映射 (`2FK0` 三聚体) 与理化性质模拟器
- **无原子数上限的轻量交互 3D 预览**：残基级索引引擎，即使 `>50,000` 原子的大型生物三聚体也可秒开流畅旋转。
- **PyMOL 出版级表面渲染**：正交光线追踪 + 零交叉水平引线标注（SVG + 300 DPI PNG），支持在高清图界面直接拖动预览 3D 旋转并松手自动重渲染。
- **拖拽导入与跨模块联通**：支持直接将变异位点 / 选择压力导出的 `.csv / .tsv / .json / .txt` 拖入标记，也可手写位点实时出图。
- **单点/多点 `A → B` 理化性质模拟**：自动计算净电荷 (`Δq`)、等电点 (`pI`)、Kyte–Doolittle 疏水性 (`ΔKD`)、体积/表面积/分子量、Grantham 化学距离、BLOSUM62、空间暴露度、`10 Å` 周边带电微环境及 N-糖基化 (`N-X-S/T`) 获得/丢失预测。

### 6. 抗原图谱制图 (Racmacs 2D & 3D)
- 自动识别标准交叉 HI 表格 (`.csv / .tsv / .xlsx`) 中的抗原行、血清列、元数据列与左删失滴度 (`<80` / `<40`)。
- 调用 R **`Racmacs`**（Smith et al., 2004）完成 2D & 3D 多维尺度优化与 1D–4D 维度检验。
- 2D 矢量图支持**鼠标直接拖动任意毒株标签调整排布**与多疫苗株 **2 AU 漂移圈叠加**；3D 视图支持实时拖动旋转（含垂直落点虚线）并按当前视角一键导出高清出版图。

### 7. 本地环境管理与一键引用生成器
- 自动检测 Python / R / WSL 生信工具状态，提供新电脑一键复制安装指令、工作目录文件浏览器及结果一键打包 `.zip`。
- 内置 **📖 引用 (Cite)** 弹窗：按所选模块自动生成规范参考文献、可直接粘贴进论文的英文 *Materials & Methods* 段落，以及 `.bib` (BibTeX) / `.ris` (EndNote & Zotero) 文件。

---

## 中英文无缝切换

点击页面右上角的 **`中文 | EN`** 切换按钮，即可随时在中文与英文界面之间无损切换（涵盖顶部导航、参数面板、动态结果卡片、统计表、SVG 图表标题/图例、Tooltip 悬停提示与弹窗），且不中断当前正在分析的数据；也可直接通过 `http://127.0.0.1:8050/?lang=en` 以英文启动。

---

## 快速开始

### 1. 克隆仓库
```bash
git clone https://github.com/xihaocoa/CAU-Influenza-Workbench.git
cd CAU-Influenza-Workbench
```

### 2. 首次安装依赖

#### Windows 用户（Python + R + WSL Ubuntu）
1. 双击运行 **`01_Install_Environment.bat`**，自动安装 Python 依赖与 R 包（`Racmacs` / `ggtree`），并引导安装 WSL 生信套件。
2. 若本机尚未启用 Ubuntu WSL，请在管理员 PowerShell 中运行一次并重启电脑：
   ```powershell
   wsl --install -d Ubuntu-22.04
   ```
3. 在 Ubuntu WSL 终端中一键安装全部生信与 3D 结构工具（含 HyPhy 2.5 与 PyMOL）：
   ```bash
   sudo apt-get update && sudo apt-get install -y mafft fasttree iqtree mrbayes muscle clustalo hyphy-pt pymol python3-pil python3-numpy default-jre
   ```

#### Linux / macOS 用户
```bash
chmod +x 01_install_env.sh 02_start_workbench.sh
./01_install_env.sh
```
也可使用 Conda（`conda-forge` + `bioconda`）跨平台安装命令行工具：
```bash
conda install -y -c conda-forge -c bioconda mafft fasttree iqtree mrbayes muscle clustalo hyphy pymol-open-source
```

### 3. 启动工作台
- **Windows**：双击 **`02_Start_Workbench.bat`**
- **Linux / macOS**：运行 **`./02_start_workbench.sh`**（或 `python3 server.py`）

程序启动后将自动在浏览器打开 **`http://127.0.0.1:8050`**。

---

## 关于内置模拟数据

本开源仓库 `data/demo/` 与 `backend/beast_engine.py` 中的全部示例数据均为 **100% 计算机模拟生成**（包括 48 株模拟 HA 编码序列与进化树、14 株快测参考/查询序列、14 × 8 模拟交叉 HI 矩阵及模拟 BEAST MCC/GLM/BSSVS/Skygrid 日志），仅搭配 RCSB PDB 公开晶体结构 **`2FK0`**（*Stevens et al., Science 2006*）与已发表经典抗原表位定义 (`data/reference/epitopes.json`)，不包含任何未发表的实验室毒株或真实监测数据。

---

## 开源协议

本项目基于 [MIT License](LICENSE) 开源发布。
