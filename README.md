# NMR 结构解析

🧪 用于 1D/2D NMR 解谱的 Claude Code 技能——从 Word/PPT 中的矢量谱图精确提取数据，穷举检验候选结构与相对构型。

适用于有机小分子的结构解析：给出 ¹H、¹³C、DEPT、HSQC、COSY、HMBC、NOESY 谱图（以及 MS/IR）和分子式，由 Claude Code 按固定流程推导结构、确定相对构型、给出信号归属，或检验一个已提出/已发表的结构是否与数据一致。

## 功能

- **精确提取谱图数据**：`scripts/emf.py` 从 .docx/.pptx 中取出以 EMF 矢量图形式嵌入的谱图；`scripts/spectra.py` 自动标定坐标轴，输出一维峰列表、多重峰裂分（Hz）、积分、二维交叉峰列表、二维谱自带的一维投影，以及二维局部放大重绘。不用"看图读数"。
- **检验平面结构**：`scripts/topology.py` 把观测到的信号以所有可能的方式归属到每个候选结构上，报告每个候选结构最少违反多少条 HMBC（超过 ³J）和 COSY 相关。
- **确定相对构型**：`scripts/stereo.py` 枚举所有立体异构体，剔除无法在三维中构建的异构体，对 MMFF 构象做玻尔兹曼平均，再用 Haasnoot-Altona Karplus 方程计算的偶合常数和 NOE 距离与实验数据打分比较。
- **解谱流程**：`SKILL.md` 是 Claude 遵循的解谱步骤；`references/checklist.md` 是简明检查清单和配置文件格式说明。

## 解谱流程概要

1. **获取精确数值**：从文档中提取矢量谱图并标定，记录标定残差和数字分辨率。
2. **排除杂质信号**：溶剂、残留杂质、HMBC 一键相关假峰、无 ¹³C 对应的 DEPT 峰、与对角峰同号的 NOESY 峰等。
3. **原子清点**：由分子式算不饱和度；用 ¹³C + DEPT + HSQC 给每个碳定类型；推算 OH/NH 数目。
4. **平面结构**：COSY 连出自旋片段，HMBC 连接片段；列出所有可能的竞争结构，用 `topology.py` 逐一检验。
5. **相对构型**：先由大 ³J 和 NOE 定性判断，再用 `stereo.py` 穷举打分，并检验结论对各观测量的依赖程度。
6. **报告**：最终结构、完整归属表、推理链条，以及"尚未证明"的清单。NMR 只能确定相对构型，不给出绝对构型。

## 安装

```bash
git clone https://github.com/Soft1919/NMR-structure-elucidation.git ~/.claude/skills/nmr-structure-elucidation
pip install -r ~/.claude/skills/nmr-structure-elucidation/requirements.txt
```

依赖：NumPy、RDKit、Matplotlib（版本见 `requirements.txt`）。

安装后，在 Claude Code 里提供谱图并请它解析或检验结构即可。

## 单独使用脚本

```bash
# 从 Word/PPT 中提取矢量谱图
python scripts/emf.py 谱图.docx --out work/emf

# 一维峰列表 / 多重峰裂分 / 积分
python scripts/spectra.py peaks1d FILE.json [--thr 0.02]
python scripts/spectra.py mult    FILE.json LO HI [--mhz 400.13]
python scripts/spectra.py integ   FILE.json --ref LO HI NH --reg LO HI [--reg LO HI ...]

# 二维交叉峰 / 投影 / 局部放大
python scripts/spectra.py peaks2d FILE.json [--gap 0.5] [--out peaks.tsv]
python scripts/spectra.py proj    FILE.json [--thr 0.05]
python scripts/spectra.py zoom    FILE.json F2a F2b F1a F1b out.png

# 检验候选平面结构、相对构型
python scripts/topology.py topology.json
python scripts/stereo.py   stereo.json [--nconf 40] [--top 10]
```

`topology.json` 和 `stereo.json` 的格式见 `references/checklist.md` 和 `examples/stereo_glucose.json`。

## 测试

```bash
python -I tests/test_karplus.py        # HLA Karplus 方程与吡喃糖偶合常数对照（RMSD < 1 Hz）
python -I tests/test_emf.py            # 用合成的图元文件测试 EMF 解析
python -I scripts/stereo.py examples/stereo_glucose.json --nconf 20   # 应选出 β-葡萄糖构型
```

## 局限

- EMF 提取假定坐标轴为黑色且刻度标签为数字（MestReNova、TopSpin 和大多数绘图软件导出的谱图都满足）。使用时请检查脚本输出的标定残差。
- Karplus 方程和力场计算约有 1–2 Hz 的误差，适合用来比较不同异构体，不宜作为绝对数值。
- NMR 只能确定相对构型。

## 隐私

脚本不会复制文档中嵌入的 OLE 对象（例如 MestReNova 文档），这些对象可能包含用户名、本地路径和样品编号。请勿提交原始文档、谱图或工作目录；`.gitignore` 已排除 `work/` 和常见的数据格式。

## 许可证

[MIT](LICENSE)
