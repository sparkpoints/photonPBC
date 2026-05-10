# photonPencilBeamKernelCalc
Set of Matlab functions computing the convolution kernels for a singular-value-decomposed pencil beam dose calculation algorithm
项目主要模块及功能的总结：

  1. 核心模块与功能

  A. 数据读取与预处理 (ppbkc_readData.m)
   * 功能：从外部文件（.dat 格式）导入物理测量基础数据。
   * 关键数据：
       * TPR (Tissue Phantom
         Ratio)：组织模型比，描述不同深度和射野下的剂量分布。
       * OF (Output Factor)：输出因子，描述射野大小对剂量的影响。
       * Primary Fluence：原射线注量分布。
       * Parameters：包含 SAD (源轴距)、Gauss 半影（FWHM）等几何与物理参数。

  B. 核函数拟合与计算 (ppbkc.m, ppbkc_calcKernelNorm.m)
   * 功能：基于 Bortfeld 等人 (1993) 提出的 奇异值分解 (SVD)
     笔形束算法，将复杂的笔形束核拆解为多个分量进行拟合。
   * 计算逻辑：
       * SVD 分解：将剂量分布 $K(r,d)$ 分解为原射线 ($D_1$)、小野散射 ($D_2$)
         和大野散射 ($D_3$) 等分量，显著提升计算效率。
       * 最小二乘法拟合：使用 fmincon 等优化函数，将测量得出的 TPR
         曲线拟合为解析指数形式（受 $\mu$ 和 $\beta$ 参数控制）。
       * 核归一化：通过 ppbkc_calcKernelNorm.m
         计算核的归一化因子，确保剂量量级的准确性。

  C. 输出因子修正 (ppbkc_outputFactorCorrection.m)
   * 功能：针对有限尺寸虚拟放射源产生的半影进行建模。
   * 原理：利用高斯滤波器（Gaussian
     Filter）与注量进行卷积，修正小射野下的输出因子，以模拟真实的物理半影效果
     。

  D. 几何与射线追踪 (文档所述 matRad 核心)
   * 功能：处理放疗中的坐标转换（图像、患者、机器坐标系）。
   * 关键技术：
       * 机械旋转：处理机架（Gantry）和治疗床（Couch）的旋转矩阵。
       * Siddon 射线追踪：计算光线穿过 CT 3D 体素时的放射学深度（Radiological
         Depth）。

  E. 可视化与验证 (ppbkc_visualizationScrtip.m)
   * 功能：对比计算得出的 Kernels 与 matRad 内置的通用光子核（如
     photons_Generic.mat），验证拟合的准确性。

  ---

  2. 算法流程总结

   1. 输入：读取 TMR/TPR、射野剖面图 (Profiles) 和 OF 等测量数据。
   2. 分解：应用 SVD 将笔形束核分解为 Primary 和 Scatter 分量。
   3. 拟合：针对不同能量（如 6MV, 15MV）的 LINAC，优化拟合参数 $\mu$ 和
      $\beta$。
   4. 生成：计算最终的剂量影响矩阵（Dose Influence Matrix, $d_{ij}$）。
   5. 优化：在 matRad 中进行注量优化（Fluence
      Optimization），以满足临床目标和约束。

  3. 项目定位
  该项目主要作为 matRad 的预处理器，允许用户使用自己医院 LINAC
  的实测数据来生成定制化的光子剂量计算基础数据（Base
  Data），从而替代通用的物理参数。
