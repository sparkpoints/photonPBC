# 光子笔形束核计算工具 (pbkc)

本项目是 `photonPencilBeamKernelCalc` MATLAB 工具包的 Python 移植版本。它旨在为奇异值分解 (SVD) 笔形束剂量计算算法计算卷积核，主要用于放射治疗计划研究（如 matRad）。

## 目标
主要目标是允许用户使用自己医院直线加速器 (LINAC) 的实测数据，生成经过物理验证的定制化光子剂量核。通过从 MATLAB 迁移到 Python，本项目获得了更好的互操作性，更容易集成到现代数据流水线中，并且无需专有许可证即可使用。

## 主要特性
- **基于 SVD 的核拟合**：利用奇异值分解逻辑将复杂的笔形束核分解为原射线和小野、大野散射分量。
- **物理驱动的优化**：使用 `scipy.optimize` 拟合 $\mu$ 和 $\beta$ 参数，以匹配实测的 TPR/PDD 曲线。
- **小野修正**：实现基于 2D FFT 的高斯滤波卷积，模拟有限尺寸放射源 (FWHM) 并修正小射野下的输出因子 (Output Factor)。
- **自动化可视化**：生成高质量的诊断图表（包括 TPR、输出因子、原射线注量和最终卷积核曲线）。
- **通用输出格式**：将最终的机器数据导出为结构清晰、标准的 JSON 格式。

## 项目结构与模块说明

- **`main.py`**：核心入口程序。协调从数据读取、物理计算到结果导出的完整工作流。
- **`data_loader.py`**：解析传统的 `.dat` 输入格式。包含对缺失数据（如 0 射野）的自动插值处理。
- **`kernel_calc.py`**：包含径向归一化和源尺寸卷积修正的物理引擎。
- **`pbkc_core.py`**：实现数学核心逻辑，包括 $\mu$ 和 $\beta$ 参数优化以及针对不同 SSD 的核生成。
- **`visualization.py`**：基于 `matplotlib` 的专用绘图工具，用于生成所有必需的物理和诊断图表。

## 环境要求
- Python 3.8+
- NumPy
- SciPy
- Matplotlib

可以通过以下命令安装依赖：
```bash
pip install numpy scipy matplotlib
```

## 使用说明

要在特定 LINAC 数据集上生成卷积核和图表，请在终端运行以下命令：

```bash
python pbkc/main.py <输入目录> <机器名称> --output_dir <输出路径>
```

### 示例
使用提供的 `synergy` 样本数据：
```bash
python pbkc/main.py ./synergy synergy_6MV --output_dir ./output
```

### 命令行参数
- `input_dir`：包含 `tpr.dat`、`of.dat`、`primflu.dat` 和 `params.dat` 的目录路径。
- `machine_name`：输出文件的前缀名称（例如 `Elekta_Versa_6X`）。
- `--output_dir`：(可选) 保存生成的 JSON 和 PNG 图表的目录。默认为 `./output`。
- `--no_plots`：(可选) 运行计算但不生成诊断图表。

## 数据格式要求
程序要求输入目录中包含以下文件：
1. `tpr.dat`：组织体模比 (TPR) 数据。
2. `of.dat`：不同射野下的输出因子。
3. `primflu.dat`：原射线注量剖面图。
4. `params.dat`：物理参数的键值对（SAD、半影 FWHM、能量等）。
# photonPBC
