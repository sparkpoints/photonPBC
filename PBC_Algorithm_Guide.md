# 光子笔形束卷积 (PBC) 算法核心原理解析与实现指南

本指南深入剖析了放射治疗计划系统（如 matRad）中使用的光子笔形束卷积（Pencil Beam Convolution, PBC）算法。内容涵盖其物理思想、数学推导公式以及现代 Python 化代码实现。

---

## 1. 算法引言

**笔形束卷积 (PBC)** 是一种基于解析模型的放疗剂量计算引擎。它的核心思想是将复杂的宽泛辐射束，数学分解为无数个理想化的、极窄的圆柱形“笔形束”。

*   **基本原理**：通过将空间中各点的光子通量（Fluence）与预先计算好的、单个笔形束在水模型中的能量沉积模式——**剂量核 (Dose Kernel)** 进行数学卷积，最终叠加出靶区的三维总剂量分布。
*   **工程权衡**：相较于作为金标准的蒙特卡洛剂量计算 (Monte Carlo Dose Calculation)，PBC 大幅缩短了计算时间。但在处理高密度异质性界面（如肺-胸壁）、小射野以及缺乏横向电子平衡的高梯度区域时，因为算法对横向散射进行了近似假设且未完全模拟电子传输，可能会产生一定误差。

---

## 2. 核心物理与数学原理

### 2.1 剂量计算形式主义
剂量计算基于 Fano 定理与互易定理。算法采用**剂量-能量通量模型**（Dose-to-energy fluence formalism），即认为吸收剂量与患者暴露的辐射量之间存在线性关系：
$$ d(x,y,z) = D(x,y,z | \Psi(A,x,y,z_0)/\psi_0) $$

### 2.2 SVD 笔形束核分解
在空间中进行全三维的核函数卷积极其耗时。Bortfeld (1993) 提出了通过**奇异值分解 (Singular Value Decomposition, SVD)** 加速卷积过程的方法。

通过 SVD，可以将复杂的空间三维剂量核 $K(r,d)$ 解耦为多个独立的一维分量。具体而言，它被拆解为一维径向权重函数 $w_i(r)$ 与中心轴深度剂量函数 $D_i^*(d)$ 的线性组合。这样，原本高代价的 3D 卷积被简化为了多个独立的 1D 积分计算。

### 2.3 解析深度剂量模型与参数拟合
分解后的中心轴剂量主要由以下三种物理效应主导：
1.  **原射线 (Primary Radiation)**：在小射野下达到侧向电子平衡时的主要能量沉积。
2.  **小野散射 (Small-field Scatter)**。
3.  **大野散射 (Large-field Scatter)**。

这些物理分量均可用双参数（$\mu$ 和 $\beta$）指数衰减模型进行完美解析拟合。

### 2.4 半影建模与小野修正
考虑到实际临床中的光子源并非理想的点光源（具有有限尺寸的虚拟光源，其横截面符合高斯分布），这会导致小射野下明显的半影区域，进而影响输出因子 (Output Factor, OF)。算法通过将主射线注量与高斯滤波器进行卷积（2D FFT 加速），精准还原这一物理模糊现象。

---

## 3. 关键公式解析

以下公式驱动了 PBC 算法的底层逻辑。

**1. 不规则射野离轴点总剂量计算：**
$$ D_{irreg}^{\star}(d)=\int_{-\infty}^{\infty}\int_{-\infty}^{\infty}\Psi(x,y)F(x,y)K(x-x_p,y-y_p,d)dxdy $$
*(其中 $\Psi$ 是光子通量，$F(x,y)$ 为 MLC 或准直器形成的投射函数，$K$ 是剂量核)*

**2. SVD 剂量核近似分解公式：**
$$ K(r,d) \approx \sum_{i=1}^{3}{w_i(r) D_{i}^{\star}(d)} $$

**3. 解析深度剂量衰减模型 $D_i^*(d)$：**
利用水衰减系数 $\mu$ 和各分量散射系数 $\beta_i$，单个分量的深度剂量被定义为：
$$ D_{i}^{\star}(d)=\frac{\beta_i}{\beta_i-\mu}(e^{-\mu \hat{d}}-e^{-\beta_i d}) $$
*(注：对于典型的 15MV 能量束，$\mu \approx 0.031 \text{cm}^{-1}$, $\beta_1 \approx 0.941 \text{cm}^{-1}$)*

**4. 准直器与幻影散射因子修正：**
$$ OF(r)=PSF(r)CSF(r) $$
其中准直器散射因子 (CSF) 可由经验公式模拟：$CSF(r)=(ar)^{\xi}$。

---

## 4. 算法代码实现示例 (Python)

基于上述公式，我们开发了 `pbkc` Python 库进行基础数据生成。以下是部分关键逻辑的示例代码。

### 示例 1：利用 Scipy 优化 $\mu$ 和 $\beta$ 参数
通过对数线性回归与无约束优化求解衰减参数，用于重构解析深度模型：

```python
import numpy as np
from scipy.optimize import minimize

def fit_mu_and_betas(tpr_depths, tpr):
    # 提取 TPR 曲线的峰值与尾部数据
    tpr_max = np.max(tpr, axis=0)
    tpr_max_ix = np.argmax(tpr, axis=0)
    mean_max_pos_mm = np.ceil(np.mean(tpr_depths[tpr_max_ix]))
    
    # 最小二乘法计算衰减系数 mu
    # ... 省略对数回归的数学步骤 ...
    mu = (f_sxy - ((f_sx * f_sy) / n_tail)) / (f_sxx - ((f_sx**2) / n_tail))
    
    # 定义寻峰函数用于计算 beta
    def max_pos_fun(x):
        return (np.log(mu) - np.log(x)) / (mu - x)
        
    # 利用 scipy.optimize.minimize 进行非线性优化拟合 β1, β2, β3
    betas = np.zeros(3)
    res1 = minimize(lambda x: (max_pos_fun(x[0]) - mean_max_pos_mm)**2, x0=[1.0], bounds=[(1e-5, None)])
    betas[0] = res1.x[0]
    
    # 对 β2 和 β3 进行类似拟合以分离大小野散射...
    
    return mu, betas
```

### 示例 2：求解 SVD 权重矩阵 $W_{ri}$
利用矩阵左除/最小二乘求解不同深度下的深度剂量权重：

```python
# 生成 D1, D2, D3 深度分量矩阵
D_matrix = np.column_stack((D_1, D_2, D_3)) # shape (N_tail, 3)
mx1 = D_matrix.T @ D_matrix

# 遍历计算不同 SSD 下的权重贡献
for ssd in range(499, 1001):
    # 按照 SSD 对实测 TPR 进行缩放/插值
    # ... scaled_tpr_tail
    
    mx2 = D_matrix.T @ scaled_tpr_tail
    # 求解权重方程组 mx1 * W_ri = mx2
    W_ri = np.linalg.solve(mx1, mx2).T # shape (len(field_sizes), 3)
```

### 示例 3：输出因子的 2D FFT 模糊修正
模拟真实的有限物理源分布：

```python
from scipy.interpolate import interp1d

# 构建高斯滤波器来代表光子源形状 (FWHM)
gauss_filter = (1.0 / (np.sqrt(2.0 * np.pi) * sigma_vox) * np.exp(-X**2 / (2.0 * sigma_vox**2))) * \
               (1.0 / (np.sqrt(2.0 * np.pi) * sigma_vox) * np.exp(-Y**2 / (2.0 * sigma_vox**2)))

# 使用 2D FFT 进行快速卷积以修正场型
f1 = np.fft.fft2(field_shape * primflu_2d, s=(kernel_extension, kernel_extension))
f2 = np.fft.fft2(gauss_filter, s=(kernel_extension, kernel_extension))
conv_res = np.fft.fftshift(np.fft.ifft2(f1 * f2).real)

# 用中心点响应校准最终的输出因子
corrected_of[i, 1] = output_factor[i, 1] / conv_res[i_center-1, i_center-1]
```

---

## 5. 与 matRad 工作流的集成

生成的 Kernel 基础数据能够无缝对接至开源放疗平台 **matRad** 中，其完整的临床计算生命周期如下：

1.  **LPS 几何变换**：
    matRad 使用 LPS (Left-Posterior-Superior) 坐标系统。通过构建机架 (Gantry, 绕 Z 轴) 和治疗床 (Couch, 绕 Y 轴) 的齐次旋转矩阵 $\text{rotMat}$，将 CT 的 Voxel 坐标精准映射到物理设备的射线空间中。
2.  **Siddon 射线追踪**：
    为了准确计算患者体内的非均质组织衰减，系统调用了 `matRad_siddonRayTracer`。该算法快速追踪射线穿过 3D CT 矩阵的路径，计算出每一束 Bixel 的等效放射学深度 (Radiological Depth)。
3.  **剂量影响矩阵 (Dose Influence Matrix)**：
    利用我们算出的 SVD Kernel 结合射线深度信息，生成一个巨型的双精度稀疏矩阵 $d_{ij}$。该矩阵记录了每一个射束 (Bixel $j$) 对于每一个体素 (Voxel $i$) 的微观剂量贡献。
4.  **IPOPT 逆向优化**：
    系统通过定义处方约束（如 OAR 最大剂量限制、PTV 的 EUD 或 DVH 目标），将物理矩阵代入大规模非线性优化求解器（默认为 IPOPT）。通过计算目标函数的雅可比 (Jacobian) 梯度，最终反向解算出临床所需的最优 Bixel 发射强度权重。
