# 文献编译：The matRad Packages PBC algorithm

## 方法图谱 (Method Map)
matRad 的剂量计算与优化工作流可分解为以下核心步骤：
1. **几何建模与坐标变换**：
   - 建立 LPS 坐标系 $\rightarrow$ 构建 Gantry 与 Couch 旋转矩阵 $\rightarrow$ 计算总旋转矩阵 $\text{rotMat}$ $\rightarrow$ 将 CT 坐标映射至机械坐标。
2. **射线追踪与深度计算**：
   - 采用 **Siddon Ray Tracing** 算法在 3D 体素空间中计算放射学深度（Radiological Depth）。
3. **剂量计算 (SVD-PBC)**：
   - **核分解**：将剂量核 $K$ 通过奇异值分解（SVD）近似为权重函数 $w_i(r)$ 与中心轴剂量 $D_i^*(d)$ 的线性组合。
   - **半影建模**：主注量与高斯滤波器卷积以模拟有限尺寸虚拟源。
   - **矩阵构建**：生成双精度稀疏剂量影响矩阵 $d_{ij}$（Bixel $j \rightarrow$ Voxel $i$）。
4. **生物剂量映射**：
   - 基于 **Local Effect Model IV (LEM IV)** 将物理剂量转换为生物效应或 RBE 加权剂量。
5. **逆向优化**：
   - 定义目标函数（如 EUD, DVH 约束） $\rightarrow$ 构建非线性约束问题 $\rightarrow$ 调用 **IPOPT** 或 `fmincon` 求解器 $\rightarrow$ 优化 Bixel 强度/通量。

## 关键数字 (Key Numbers)
- **剂量校准基准**：$\text{SSD} = 900\text{mm}$，场大小 $5\text{cm} \times 5\text{cm}$，深度 $5\text{cm}$，所有 Bixel 强度为 1 时，剂量 $\approx 1\text{Gy}$。
- **计算截断半径**：`LateralCutOff` 默认设置为 $50\text{mm}$。
- **头部散射贡献**：约占总剂量的 $5\text{--}15\%$。
- **15MV 能量参数**：$\mu=0.031\text{cm}^{-1}, \beta_1=0.941\text{cm}^{-1}, \beta_2=0.145\text{cm}^{-1}, \beta_3=0.036\text{cm}^{-1}$；CSF 参数 $\alpha=0.186\text{cm}^{-1}, \xi=0.0501$。
- **Co60 能量参数**：$\mu=0.066\text{cm}^{-1}, \beta_1=10.133\text{cm}^{-1}, \beta_2=0.264\text{cm}^{-1}, \beta_3=0.077\text{cm}^{-1}$。

## 文献定位 (Literature Positioning)
本文详细阐述了开源软件 matRad 的核心物理引擎实现，重点在于将 Bortfeld 的 SVD 笔形束算法与大规模非线性优化框架（IPOPT）相结合，为放射治疗的通量优化提供了一个高效率、可扩展的数学实现方案。

---

## 结构化知识条目

### 1. 剂量计算理论与形式主义
- **计算方法**：matRad 支持两种剂量形式主义：
    - **剂量-能量通量法**：$d(x,y,z)=D(x,y,z|\Psi(A,x,y,z_0)/\psi_0)$。
    - **剂量-碰撞 Kerma 法**：$\frac{D}{K_c(A;x,y,z)} = 1 + SPR(A;x,y,z)$，其中 $K_c = (\mu_{en}/\rho)\psi$（Chunk 1）。
- **物理定理依据**：基于 **Fano 定理 (1954)**，在原子组成恒定且初级粒子注量恒定时，次级粒子注量与密度变化无关（Chunk 1）。

### 2. SVD 笔形束卷积 (PBC) 算法
- **核心数学模型**：
    - **通用离轴剂量公式**：
      $$D_{irreg}^{\star}(d)=\int_{-\infty}^{\infty}\int_{-\infty}^{\infty}\Psi(x,y)F(x,y)K(x-x_p,y-y_p,d)dxdy$$
      其中 $F(x,y)$ 为投射函数，$K$ 为剂量核（Chunk 2）。
    - **SVD 加速近似**：为降低计算量，将剂量核 $K$ 分解为：
      $$K(r,d)=\sum_{i=1}^{N}{w_i(r) D_{i}^{\star}(d)}$$
      其中 $D_{r}^{\star}(d)$ 的解析表达式为：$D_{r}^{\star}(d)=\frac{\beta_i}{\beta_i-\mu}(e^{-\mu \hat{d}}-e^{-\beta_i d})$（Chunk 2）。
    - **总剂量计算**：
      $$D_{irreg}^{\star}(x_P, y_p, d)=\sum_{i=1}^{3}(D_i^{\star}(d))\int_{-\infty}^{\infty}\int_{-\infty}^{\infty}\Psi^{'}(x,y)F(x,y)w_i(x-x_p,y-y_p,d)dxdy$$
- **实现细节**：
    - **数据结构**：使用双精度稀疏矩阵存储剂量影响矩阵 $d_{ij}$，表示 Bixel $j$ 到体素 $i$ 的贡献（Chunk 1, 4）。
    - **半影建模**：通过将主注量与高斯滤波器进行卷积来模拟有限尺寸虚拟光子源（Chunk 1, 4）。
    - **准直器散射因子 (CSF)**：采用公式 $CSF(r)=(ar)^{\xi}$ 模拟，精度达 1%（Chunk 2）。

### 3. 射线几何与坐标变换
- **坐标系**：采用右手法则的 **LPS (Left-Posterior-Superior)** 系统（Chunk 5）。
- **旋转矩阵**：
    - **Gantry (绕 z 轴)**：$R_{\text{Gantry}} = \begin{bmatrix} \cos(\theta_g) & -\sin(\theta_g) & 0 \\ \sin(\theta_g) & \cos(\theta_g) & 0 \\ 0 & 0 & 1 \end{bmatrix}$
    - **Couch (绕 y 轴)**：$R_{\text{Couch}} = \begin{bmatrix} \cos(\theta_c) & 0 & \sin(\theta_c) \\ 0 & 1 & 0 \\ -\sin(\theta_c) & 0 & \cos(\theta_c) \end{bmatrix}$
    - **总变换**：$\text{rotMat} = R_{\text{Couch}} \cdot R_{\text{Gantry}}$（Chunk 5）。
- **深度计算**：利用 **Siddon Ray Tracing (1985)** 算法计算 3D 立方体中的放射学深度（Chunk 3, 5）。

### 4. 逆向优化框架
- **优化引擎**：默认使用 **IPOPT** 软件包进行大规模非线性优化（Chunk 2, 3）。
- **架构演进**：
    - **v2.10.0 之前**：通过 `objFunc`, `gradFunc`, `constFunc`, `jacobFunc` 四个 Wrapper 函数协调计算（Chunk 3）。
    - **v2.10.0 之后**：采用面向对象架构，通过继承 `matRad_DoseObjective` 和 `matRad_DoseConstraint` 类实现（Chunk 4）。
- **优化目标**：支持平方过量/不足、剂量偏差、平均剂量、等效均匀剂量 (EUD) 及 DVH 点约束（Chunk 3）。

### 5. 生物剂量模型
- **模型基础**：物理剂量、生物效应及 RBE 加权剂量的计算基于 **Local Effect Model IV (LEM IV)** 的 $\alpha$ 和 $\beta$ 基础数据（Chunk 3, 4）。

---

## 概念提取
- [[SVD-based Pencil Beam Algorithm]]
- [[Dose Influence Matrix]]
- [[Siddon Ray Tracing]]
- [[Local Effect Model IV]]
- [[IPOPT]]