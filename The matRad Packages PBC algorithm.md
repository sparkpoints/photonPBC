#Dose #matRad #PBC

division of fluence: $$ \Psi_N^{\star}(r)=\int_{0}^{2\Pi}\Psi(r,\varphi)rd\varphi $$ 如果不考虑平方反比定律（inverse square law)，中心轴上点剂量为：

central axis depth dose: $$ D_{r_0}^{\star}(d)=OF(r_0)TPR(d,r_0) $$

使用d和SS来计算深度d的r大小（范围） $$ r_{g,0}(d)=r_0 \frac{SSD+d}{SAD} $ Total Dose on the central axis, add up the product of primary fluence and transmission factor for each of the ring elements along the polar angle \vardelta$

D_{irreg}^{\star}(d)=\int_{0}^{\infty}(\frac{1}{\Psi_N(r)}\int_{0}^{2\Pi}\Psi(r,\varphi)F(r,\varphi)rd\varphi)\frac{\delta D_r(d)}{\delta r}dr

其中0 \leq F(r,\varphi)\leq1表示MLC或者compose形成的投射函数。

其总定义Dose on the central axis: $$ K(r,d)=\frac{1}{\Psi_{N}^{\star}(r)}\frac{\delta D_{r}^{\star}(d)}{\delta r} $$ 则不规则射野的总剂量的计算公式为（空间坐标系）： $$ D_{irreg}^{\star}(d)=\int_{-\infty}^{\infty}\int_{-\infty}^{-\infty}\Psi(x,y)F(x,y)K(x,y,d)dxdy $$

## 放射治疗中外部光子束的剂量计算_Review [[A_Mm_1999_Dose_calculations_for_external_photon_beams_in_radiotherapy]]

一些方法通过测量数据的微分结合各种积分技术来结合散射剂量的详细建模。 使用蒙特卡罗模拟导出的基于点核或铅笔核的方法，用于表征二次粒子输运

## main Points

1. calculation methods
    1. empirial methods经验方法，经验方法的准确性有限，并且通常无法对广义光束设置进行建模。尽管输运方程和相互作用截面是众所周知的，但尚未开发出足够通用的光子束分析剂量计算算法来以足够高的精度处理放射治疗几何形状。如果在粒子能量完全吸收之前（或者当光子逃离相关系统时）发生非常短的事件链，则分析方法可能会起作用。
    2. modeling methods
    3. Monte carlo simulation

## 物理过程

2. photon physical,治疗计划剂量计算中通常提到的四种剂量类别的相互作用历史——初级剂量、幻影散射剂量、污染物带电粒子剂量和头部散射剂量。
    
    1. primary photon energy
        
    2. scatter photon energy
        
    3. contaminant charged particle energy,治疗头中相互作用的粒子产生两种剂量类别：带电粒子污染和头部散射剂量。关于头部散射剂量的不同散射顺序通常不被分开。根据光束能量，头部散射剂量约占总剂量的 5-15%（Ahnesjo 1994）。 因此，剂量测定协议规定，光束应在超出带电粒子污染范围的深度进行校准（IAEA 1987）。
        
    4. Fano 和 O'Connor 的两个重要定理的存在使得水数据的密度缩放成为具有任意密度的“类水介质”。当密度变化但原子组成恒定的物体存在于初级粒子（光子）注量恒定的辐射场中时，次级粒子（电子）注量也恒定且与密度变化无关（法诺定理） 1954）。二次电子的恒定注量等于给定光子注量的带电粒子平衡（CPE）中的注量。因此，任何密度变化区域的吸收剂量都是恒定的。
        
    5. 互易定理指出，_在无限均匀介质内反转点探测器和点各向同性源的位置不会改变检测到的辐射量_（Attix 1986）。核互易性意味着点剂量核不仅描述了光子相互作用位点周围沉积的能量，还描述了将能量传递到剂量沉积点的粒子的散射位点的分布。
        
        ### 深度剂量百分比（PDD）、组织模型比（TPR）和组织最大比（TMR）。
        
    6. 水中某一点的 PDD 定义为该点的吸收剂量与沿中心轴最大累积深度处的吸收剂量之比。PDD 数据对于直接重建剂量分布是不切实际的，因为它们取决于源到表面的距离 (SSD)。
        
    7. TPR 定义为中心轴上深度处的总吸收剂量与中心轴上且距源距离相同但移动模型表面以使该点位于指定参考深度（Karzmark_等人_ 1965）
        
    8. TMR 是重新归一化的 TPR，使得指定的参考深度是最大剂量的深度
        
    9. 组织空气比（TAR）被定义为模型中给定点的吸收剂量与空气中同一点的吸收剂量的比率，但位于小体积模型材料的中心，其质量刚好足够大以在测量点提供电子平衡（ICRU 1973，1976
        

## 治疗计划的剂量计算

1. clinical concerns
    1. computing time
    2. accuracy
    3. effciency

** formalisam**:the quantities and their relations needed for a monitor unit calculation, Framework, or Top Level Moel, contain implenting models. **model:**the calculational model used to evaluate the quantities used by the formalism  
剂量计算的3种方式：

## 1. 一种模型驱动的剂量能量通量的经验公式(Dose-to-energy fluence formalism)

(First Principle) 剂量与患者暴露的辐射量成线性关系。线性使得从“第一性原理”模型计算的剂量很自然地表示为每能量通量的剂量，

```math
d(x,y,z)=D(x,y,z|\Psi(A,x,y,z_0)/\psi_0
```

## 2. 一种基于剂量与kerma关系的经验公式(Dose-to-collision kerma formalism)

Tissue-air-ratio method for dose calculation

```math
D/K_c(A;x,y,z) = 1 + SPR(A;x,y,z)
```

SPR 为散射线与原射线的比值。 K_c为碰撞系数，与能量通量成正比，`K_c=(\mu_{en}/\rou)\psi`

## 3. 一种经验导向的剂量剂量比的经验公式

## 异质性校正和宽束的散射剂量计算

### 1. 异质性的校正和缩放

将异质性描述为对均匀膜体的一种扰动，因此定义一个校正因子来描述异质几何与均匀几何的剂量（剂量率）比率。

### 2. 散射剂量计算

1. 等效场
2. 参数化的散射剂量

散射粒子输运的隐式建模的三种方法：微分散射空气比、增量体积法和基于核的方法

差分散射空气比模型 (DSAR)，Beaudoin (1968) 提出的微分散射空气比方法，该方法通过将一阶和高阶散射缩放为一阶散射来解决异质模型剂量 3D 问题的方法， 增量体积模型，Wong 和 Henkelman 1983，异质介质中某一点的剂量计算为主要剂量、增强的第一散射剂量分量和近似残余多次散射分量的总和。

### **基于内核的模型（卷积/叠加）**

基于核心的模型（卷积/叠加） 基于核心的卷积/叠加模型是源自影像领域的一类模型。类似于图像形成，剂量沉积被视为对点照射的适当加权响应（核心）的叠加。在核心在空间上不变的条件下，可以通过卷积的方式有效地进行叠加评估。代表来自点照射的次要粒子的能量传递和剂量沉积的核心通常无法通过测量获得，但可以通过蒙特卡罗粒子传输代码简单计算。作者所知的剂量测定中对点核心的最早记录是由Loevinger（1950，1956）提出的。Johns等人（1949）采用了一维正向散射函数方法来解释贝塔特龙光子束深度剂量的建立区域。后来，Roesch（1958）引入了"kerma"（他称之为'kerm'）并定义了一个'影响函数'，将点上的kerma能量分布到周围点的吸收剂量中。Dutreix等人（1965）使用各种窄圆形场的建立曲线来确定Roesch影响函数的近似形状。Brahme（1977）使用等效概念计算限制质量能量吸收系数，用于剂量测定。Dean（1980）结合来自LiF热释光剂量计的实验数据，使用1.25MeV伽马射线的点核心，计算散射剂量的相对量。Schoknecht（1971）和Ulmer（1982）使用铅笔核心进行卷积处理，展示了剂量分布的计算。

基于核心的模型在治疗计划中的潜力直到1984年才引起广泛关注，当时该概念由多位独立研究者提出（Ahnesjö 1984，Boyer和Mok 1984，Chui和Mohan1984，Mackie和Scrimger 1984），并随后得到更详细的发展（Boyer和Mok 1985，Mackie等1985，Mohan等1986，Ahnesjö等1987）。尽管该方法的基本形式表述简单且吸引人，但对计算机时间的需求以及对各种二阶光束特性效应进行建模的需求延迟了其在临床上的实施直到最近。核心模型可以明确处理现代治疗机器提出的自由度，而无需进行主要近似，因此通常预计它们将成为顺应疗法应用的主要工具（Webb 1993）。在接下来的章节中，我们将更详细地回顾核心叠加方法。

## 光子

[](https://github.com/e0404/matRad/wiki/Dose-influence-matrix-calculation#photons)



### 使用测量数据来拟合Pencil beam algorithm的kernels
测量数据包括：1. TMRs，2，intensity profile， 3，OFs （output facts）

使用工具： Matlab， MatRad， photonPencilBeamKernelCalc脚本

## 本笔记是MatRad软件包的光子的Pencil beam algorithm算法实现的详细过程。包括物理原理和代码解析部分。

材料来源：
1. Martin Seggel 2008 论文，题目是Development of a fast dose calculation for photon radiotherapy based on a pencil-kernel algorithm。（整个笔记是基于这篇德文论文的框架进行翻译（Ger，En，SimpleCN）
2. Decompose
3. MatRad
### 剂量计算算法

[](https://github.com/e0404/matRad/wiki/Dose-influence-matrix-calculation#dose-calculation-algorithm)

matRad 使用根据[Bortfeld 等人实现的奇异值分解笔形束算法。(1993)医学物理学](http://scitation.aip.org/content/aapm/journal/medphys/20/2/10.1118/1.597070)。[这些功能在 matRad 函数matRad_calcPhotonDose](https://github.com/e0404/matRad/blob/master/matRad_calcPhotonDose.m)和[matRad_calcPhotonDoseBixel](https://github.com/e0404/matRad/blob/master/matRad_calcPhotonDoseBixel.m)中组织。关于算法内部工作原理的更详细描述也可以在 Martin Siggel 的毕业论文“Entwicklung einer schnellen Dosisberechnung auf Basis eines Pencil-Kernel Algorithmus für die Strahlentherapie mit Photonen”（海德堡大学，2008 年）中找到，该论文可用于[在这里](https://raw.githubusercontent.com/wiki/e0404/matRad/resources/DiplomaMartinSiggel.pdf)下载。

使用 MATLAB 的内置双精度稀疏矩阵格式，从 bixel _j传递到某个体素__i_的剂量作为剂量影响矩阵存储在[dij 结构中。](https://github.com/e0404/matRad/wiki/The-dij-struct)[](https://github.com/e0404/matRad/wiki/The-dij-struct)

### 基础数据

[](https://github.com/e0404/matRad/wiki/Dose-influence-matrix-calculation#base-data)

[必要的测量基础数据，即Bortfeld 等人](http://scitation.aip.org/content/aapm/journal/medphys/20/2/10.1118/1.597070)描述的核函数。[(1993) 医学物理学](http://scitation.aip.org/content/aapm/journal/medphys/20/2/10.1118/1.597070)适用于 6MV LINAC，并作为 MATLAB 分段多项式存储在[photons_Generic.mat中。](https://github.com/e0404/matRad/blob/master/basedata/photons_Generic.mat)

matRad 的光子剂量引擎经过校准，使得所有 1 的 Bixel 强度（即 w = Ones(stf.totalNumOfBixels,1)）在 SSD = 900mm 的 5cm x 5cm 场中产生约 1Gy 的剂量，深度为 5cm。如果您想重现这一点，您可以[在此处](https://raw.githubusercontent.com/wiki/e0404/matRad/resources/TG119absDosNorm.mat)下载一组与 TG119 模型配合使用的 stf 和 pln 结构。

### 近似值

[](https://github.com/e0404/matRad/wiki/Dose-influence-matrix-calculation#approximations)

对于光子剂量计算，我们假设主要注量一致。虽然这不会对最终的剂量分布产生任何影响，但由于我们允许强度调制，这减少了计算时间，因为我们只需要执行一次卷积，并且我们可以使用相同的内核矩阵计算来自不同 bixels 的单独贡献（内核1Mx、内核2Mx、内核3Mx）。扩展到不均匀的主要注量是很容易的。

为了对有限尺寸的虚拟光子源进行建模，主要注量与高斯滤波器进行卷积。[该滤波器的大小由等角点处测量的半影决定，这与源大小相关，如Martin Siggel](https://www.dlr.de/sc/desktopdefault.aspx/tabid-1192/1635_read-27193/sortby-lastname/)的以下图像所示( [Siggel M. Entwicklung einer schnellen Dosisberechnung auf Basis eines Pencil-Kernel Algorithmus für die Strahlentherapie mit Photonen。2008 年文凭论文，海德堡大学](https://raw.githubusercontent.com/wiki/e0404/matRad/resources/DiplomaMartinSiggel.pdf)）：

![](https://github.com/e0404/matRad/wiki/images/source_penumbra.png) ![](https://github.com/e0404/matRad/wiki/images/penumbra_gaussian_convolution.png)

matRad 最初使用 5mm 的硬编码值来测量半影。从版本 2.10.1 开始，该值还可以存储在光子基础数据文件中，以便它也可以转换为虚拟源大小，例如用于蒙特卡罗模拟。

### 计算瓶颈

[](https://github.com/e0404/matRad/wiki/Dose-influence-matrix-calculation#computational-bottlenecks)

对于光子剂量计算，有三种主要的可能性来加速计算和减少内存消耗。

1. 通过在导入时对 CT 数据进行下采样，可以降低患者 CT 中剂量计算的空间分辨率。如果您将此作为后处理步骤，请注意您需要相应地调整 cst 元胞数组中的二进制分段。
2. [您可以增加matRad 脚本](https://github.com/e0404/matRad/blob/master/matRad.m)中的变量_pln.bixelWidth_，这可以有效减少必须近似二次计算的 bixel 数量。[](https://github.com/e0404/matRad/blob/master/matRad.m)
3. 您可以减小中心射线周围的半径，通过调整[matRad_calcPhotonDose](https://github.com/e0404/matRad/blob/master/matRad_calcPhotonDose.m)中的变量_LateralCutOff_来计算中心射线周围的剂量。目前该变量已设置为 50mm。

## **Bortfeld_decomosition dose algorithm for PBC**
#Dose 

## 数学定义
division of fluence:
$$
\Psi_N^{\star}(r)=\int_{0}^{2\Pi}\Psi(r,\varphi)rd\varphi
$$

^e8e3a8
如果不考虑平方反比定律（inverse square law)，中心轴上点剂量为：

central axis depth dose:
$$
D_{r_0}^{\star}(d)=OF(r_0)TPR(d,r_0)
$$

使用d和SS来计算深度d的r大小（范围）
$$
r_{g,0}(d)=r_0 \frac{SSD+d}{SAD}
$$
Total Dose on the central axis, add up the product of primary fluence and transmission factor for each of the ring elements along the polar angle $\var\delta$


$$
D_{irreg}^{\star}(d)=\int_{0}^{\infty}(\frac{1}{\Psi_N(r)}\int_{0}^{2\Pi}\Psi(r,\varphi)F(r,\varphi)rd\varphi)\frac{\delta D_r(d)}{\delta r}dr
$$
其中$0 \leq F(r,\varphi)\leq1$表示MLC或者compose形成的投射函数。



其总定义Dose on the central axis:
$$
K(r,d)=\frac{1}{\Psi_{N}^{\star}(r)}\frac{\delta D_{r}^{\star}(d)}{\delta r}
$$

不规则射野的中心轴上点的总剂量的计算公式为（空间坐标系）：

$$
D_{irreg}^{\star}(d)=\int_{-\infty}^{\infty}\int_{-\infty}^{-\infty}\Psi(x,y)F(x,y)K(x,y,d)dxdy
$$
而计算离轴点$(x_p，y_p)$可以shifting，K从（0，0）到$(x_p，y_p)$
eq(13)
$$
D_{irreg}^{\star}(d)=\int_{-\infty}^{\infty}\int_{-\infty}^{-\infty}\Psi(x,y)F(x,y)K(x-x_p,y-y_p,d)dxdy
$$
## the singular value decomposition(SVD)
计算eq（13）需要在不同深度条件下x，y两个方向的卷积，计算量较大。使用SVD方法来近似计算，
K使用矩阵分拆技术，加速计算效率
eq(14),
$$
K(r,d)=\sum_{i=1}^{N}{w_i(r) D_{i}^{\star}(d)}
$$
eq(15) the central axis dose $D_r^{\star}(d)$
$$
D_{r}^{\star}(d)=\sum_{i=1}^{N}{W_i(r) D_{i}^{\star}(d)}
$$

D_1(d), the rpimary radiation,with samll field(lateral electronic equilibrium),
D_2(d),scatter radiation for small field
D_3(d),scatter radiation for large field
d_4(d), build up area (matRad )

eq(16) the central axis dose $D_r^{\star}(d)$
$$
D_{r}^{\star}(d)=\beta_i\int_{0}^{d}(e^{-\mu \hat{d}}e^{-\beta_i(d-\hat{d})})
$$
eq(17) the central axis dose $D_r^{\star}(d)$
$$
D_{r}^{\star}(d)=\frac{\beta_i}{\beta_i-\mu}(e^{-\mu \hat{d}}-e^{-\beta_i d})
$$
for 15MV:
$\mu=0.031cm^{-1},\beta_1=0.941cm^{-1},\beta_2=0.145cm^{-1},\beta_3=0.036cm^{-1}$
for Co60:
$\mu=0.066cm^{-1},\beta_1=10.133cm^{-1},\beta_2=0.264cm^{-1},\beta_3=0.077cm^{-1}$

使用Least squares fit来对比$\sum_{i=t}^{3}W_i(r)D_i^i(d)$和$D_r^{\star}(d)$,得到：
eq  18
 $$
w_i(r)=\frac{1}{\Psi_{N}^{\star}(r)}\frac{\delta W_{i}^{\star}(r)}{\delta r}
$$
因此，不规则射野的总剂量公式为eq(19)
$$
D_{irreg}^{\star}(x_P，y_p，d)=\sum_{i=1}^{3}(D_i^{\star}(d))\int_{-\infty}^{\infty}\int_{-\infty}^{-\infty}\Psi^{'}(x,y)F(x,y)w_i(x-x_p,y-y_p,d)dxdy
$$

$$OF(r)=PSF(r)CSF(r)$$

由于小射野《5cm的剂量，在实际操作中很难实现，使用上面公式进行模拟；
通过测量PSF，模拟得到CSF（精度1%）,eq 21
$CSF(r)=(ar)^{\xi}$

for 15MV
$\alpha=0.186cm^{-1},\xi=0.0501$

lls

## **matRad_example1_phantom.m**

### coordinate, angle, couch rotation
1. @problem 放疗的坐标系比较复杂，首先有图像坐标，患者坐标，机器坐标，如何统一，如何转换往往会很繁琐.
2. @problem 当加速器的机架旋转，collimiter旋转和床旋转时，beam，ray的坐标如何投射到靶区上。
3. @problem 不同坐标系间的转换，TPS中坐标系的建立
4. @problem 坐标系的变化，在不同 Gantry couch Angles时，如何计算
 
 Beam的投射坐标？如何计算MLC segment，甚至Ray的中心位置。
%   stf = matRad_generateStf(ct,cst,pln,visMode)
% Convert linear indices to 3D voxel coordinates
[coordsY_vox, coordsX_vox, coordsZ_vox] = ind2sub(ct.cubeDim,V);


### beam,ray, bixel kernels
 % Ray tracing for beam i and bixel j
        [ix,rad_distancesSq,isoLatDistsX,isoLatDistsZ] = matRad_calcGeoDists(rot_coordsVdoseGrid, ...
                                                               stf(i).sourcePoint_bev, ...
                                                               stf(i).ray(j).targetPoint_bev, ...
                                                               machine.meta.SAD, ...
                                                               find(~isnan(radDepthVdoseGrid{1})), ...
                                                               effectiveLateralCutoff);

## matRad technical document

1. workflow
	1. Set treatment plan parameters




2. Dose influence matrix calculation
First we determine the irradiation geometry by generating the steering information for the desired beam setup. In a second step, we generate dosimetric information by pre-computing dose influence matrices for inverse planning.
Bixel, A small photon intensity element used to subdivide an intensity modulated beam for intensity distribution optimization or dose calculations treatment planning
Beamlet:Also referred to as a bixel; a small photon intensity element used to subdivide an IMRT beam for the purpose of treatment calculation for radiation therapy.

第二步：剂量通量的计算（利用Steering Info，射野物理参数，photon Bixels和Carbon ion Pencil beams）
射线投射Ray casting，分别利用matRad_rayTracing计算肿瘤体积的照射深度，matRad_calcRadGeoDists计算测向照射范围。

光子剂量计算算法，Bortfeld_1993 a singular value decomposed pencil beam algorithm, [[]]


	1. Fluence optimization
The goal of the fluence optimization is to find a set of bixel/spot weights that yield the best possible dose distribution according to the clinical objectives and constraints underlying the radiation treatment.

For mathematical optimization, these clinical objectives and constraints have to be translated into mathematical objectives and constraints. matRad supports the mathematical optimization of a weighted sum of objectives to help finding an optimal trade-off between adequate target coverage and normal tissue sparing for an individual patient as well as the formulation of constraints. The individual objectives and constraints are defined per structure, can be chosen by the user and include, among others:

-   squared overdosage objective
-   squared underdosage objective
-   squared dose deviation objective
-   mean dose objective
-   equivalent uniform dose objective
-   min/max dose constraints
-   DVH point objectives and constraints

The overall fluence optimization process is coordinated by the matRad function [matRad\_fluenceOptimization.m](https://github.com/e0404/matRad/blob/master/matRad_fluenceOptimization.m).

### Since Version 2.10.0

_Since version 2.10.0 objectives and constraints are implemented with an object oriented approach. For the old format, see further down below._ At the moment, matRad allows for objectives and constraints based on dose. Each objective and constraint is defined in a class, found in the optimization/+DoseObjectives & optimization/+DoseConstraints. This enables the easy implementation of new (dose-based) constraints & objectives by writing your own class, inheriting from `matRad_DoseObjective` or `matRad_DoseConstraint`, and implementing the therein declared interface, i.e. the parameter definition, and respective objective/constraint function and its gradient/jacobian. New objectives/constraints are then automatically recognized also in the GUI.

This is extended to the implementation of optimization problems and optimizers. An optimization problem combines the single objectives into an objective function and organizes the constraint structure to give a standard optimization problem to the optimizer. matRad defaults to the [IPOPT](https://www.coin-or.org/Ipopt/) package for large scale non-linear optimization which is included via a MEX file and interfaced in `matRad_OptimizerIPOPT`. MATLAB's proprietary fmincon support is added in `matRad_OptimizerFmincon`, other optimizers may be added as well. So far, only non-linear constrained optimization is supported by matRad\_OptimizationProblem and for optimizers. Optimizers can be changed by setting `pln.propOpt.optimizer`. The `matRad_OptimizationProblem` class also enables to implement advanced planning problems, like direct aperture optimization as implemented in `matRad_OptimizationProblemDAO`.

### Before Version 2.10.0

The objectives and constraints are stored as an [dose objective struct](https://github.com/e0404/matRad/wiki/The-cst-cell#DoseParam) within the [cst cell](https://github.com/e0404/matRad/wiki/The-cst-cell). The objectives and constraints can be set including all necessary parameters via the [matRad GUI](https://github.com/e0404/matRad/wiki/How-to-execute-matRadGUI#set-optimization-parameters). All functions involved in the optimization process are located in a subfolder called "optimization" within the matRad root folder. matRad relies on the [IPOPT](https://www.coin-or.org/Ipopt/) package for large scale non-linear optimization which is included via a MEX file. IPOPT requires call back functions for objective function, gradient, constraint, and Jacobian evaluation. We use the wrapper functions matRad\_objFuncWrapper.m, matRad\_gradFuncWrapper.m, matRad\_constFuncWrapper.m, and matRad\_jacobFuncWrapper.m to coordinate the evaluation of all defined objectives and constraints.

## Optimization based on dose, effect, and RBE weighted dose

All optimization functionalities work equally for optimization processes based on physical dose as well as biological effect [Wilkens & Oelfke (2006)](http://iopscience.iop.org/0031-9155/51/12/009) and RBE-weighted dose according to [Krämer & Scholz (2006)](http://iopscience.iop.org/0031-9155/51/8/001). The biological effect and the RBE-weighted dose are calculated with α and β base data that has been calculated according to the local effect model IV. α and β tables are available as part of the base data set [carbon\_Generic](https://github.com/e0404/matRad/blob/master/basedata/carbon_Generic.mat) which is provided with the matRad release.

## Direct aperture optimization

For photons, matRad also features an experimental direct aperture optimization that largely follows the implementation described in [Wild et al. (2015)](https://doi.org/10.1118/1.4914863) which is based on [Bzdusek et al. (2009)](http://www.ncbi.nlm.nih.gov/pubmed/19610322) and (with some modification) [Unkelbach & Cassioli (2012)](http://iopscience.iop.org/article/10.1088/0031-9155/58/2/301/meta;jsessionid=B918D167B0BD2950E5A559F03F6CC517.c2.iopscience.cld.iop.org).
	2. Visualization
[File permission manager for markClipper](chrome-extension://mcbhalpamcihagflkpllacdcfmmnjemn/permission/index.html)
[剂量影响矩阵计算·e0404/matRad Wiki](https://github.com/e0404/matRad/wiki/Dose-influence-matrix-calculation)






ct
cst{ixOAR}
cst{ixPTV}
Assign relative electron densities(phantom)

## treatment plan
pln

line 219
%% Generate Beam Geometry STF
stf = matRad_generateStf(ct,cst,pln);

		 voiTarget = matRad_addMargin(voiTarget,cst,ct.resolution,ct.resolution,true);
		% calculate rED or rSP from HU
ct = matRad_calcWaterEqD(ct, pln);
    % Get the (active) rotation matrix. We perform a passive/system 
    % rotation with row vector coordinates, which would introduce two 
    % inversions / transpositions of the matrix, thus no changes to the
    % rotation matrix are necessary
    rotMat_system_T = matRad_getRotationMatrix(pln.propStf.gantryAngles(i),pln.propStf.couchAngles(i)); 
	    %% Set Up requested Rotation Matrix
switch system
    case 'LPS'
        %The LPS system is right-handed, gantry rotates counter-clockwise 
        %around z and couch rotates counter-clockwise around y
        
        %active, counter-clockwise rotation Matrix for Gantry around z 
        %with pre-multiplication of the matrix (R*x)
        %Note: Gantry rotation is physically an active rotation of a beam 
        %vector around the target / isocenterin the patient coordinate
        %system
        R_Gantry = [cosd(gantryAngle)  -sind(gantryAngle)  0; ...
            sind(gantryAngle)    cosd(gantryAngle)  0; ...
            0                            0           1];
        
        %active, counter-clockwise rotation for couch around y
        %with pre-multiplication of the matrix (R*x)
        %Note: Couch rotation is physically a passive rotation of the 
        %patient system around the beam target point / isocenter
        R_Couch = [cosd(couchAngle) 0 sind(couchAngle); ...
            0 1 0; ...
            -sind(couchAngle)    0    cosd(couchAngle)];
    otherwise
        error('matRad only supports LPS system so far');


rotMat = R_Couch*R_Gantry;

%通过机械旋转矩阵，将CT坐标系位置与机械坐标进行关联
rot_coords = [coordsX coordsY coordsZ]*rotMat_system_T;

% siddon ray tracing through 3D cube to calculate the radiological depth 
% according to Siddon 1985 Medical Physics
% 
% call
%   [alphas,l,rho,d12,vis] = matRad_siddonRayTracer(isocenter, ...
%                               resolution, ...
%                               sourcePoint, ...
%                               targetPoint, ...
%                               cubes)
%
%% Generate Beam Geometry STF
stf = matRad_generateStf(ct,cst,pln);


#Dose #matRad #PBC


matRad technical document

1. workflow
	1. Set treatment plan parameters




2. Dose influence matrix calculation
First we determine the irradiation geometry by generating the steering information for the desired beam setup. In a second step, we generate dosimetric information by pre-computing dose influence matrices for inverse planning.
Bixel, 
A small photon intensity element used to subdivide an intensity modulated beam for intensity distribution optimization or dose calculations treatment planning
Beamlet: Also referred to as a bixel; a small photon intensity element used to subdivide an IMRT beam for the purpose of treatment calculation for radiation therapy.

第二步：剂量通量的计算（利用Steering Info，射野物理参数，photon Bixels和Carbon ion Pencil beams）
射线投射Ray casting，分别利用matRad_rayTracing计算肿瘤体积的照射深度，matRad_calcRadGeoDists计算测向照射范围。

光子剂量计算算法，Bortfeld_1993 a singular value decomposed pencil beam algorithm, 


	1. Fluence optimization
The goal of the fluence optimization is to find a set of bixel/spot weights that yield the best possible dose distribution according to the clinical objectives and constraints underlying the radiation treatment.

For mathematical optimization, these clinical objectives and constraints have to be translated into mathematical objectives and constraints. matRad supports the mathematical optimization of a weighted sum of objectives to help finding an optimal trade-off between adequate target coverage and normal tissue sparing for an individual patient as well as the formulation of constraints. The individual objectives and constraints are defined per structure, can be chosen by the user and include, among others:

-   squared overdosage objective
-   squared underdosage objective
-   squared dose deviation objective
-   mean dose objective
-   equivalent uniform dose objective
-   min/max dose constraints
-   DVH point objectives and constraints

The overall fluence optimization process is coordinated by the matRad function [matRad\_fluenceOptimization.m](https://github.com/e0404/matRad/blob/master/matRad_fluenceOptimization.m).

### Since Version 2.10.0

_Since version 2.10.0 objectives and constraints are implemented with an object oriented approach. For the old format, see further down below._ At the moment, matRad allows for objectives and constraints based on dose. Each objective and constraint is defined in a class, found in the optimization/+DoseObjectives & optimization/+DoseConstraints. This enables the easy implementation of new (dose-based) constraints & objectives by writing your own class, inheriting from `matRad_DoseObjective` or `matRad_DoseConstraint`, and implementing the therein declared interface, i.e. the parameter definition, and respective objective/constraint function and its gradient/jacobian. New objectives/constraints are then automatically recognized also in the GUI.

This is extended to the implementation of optimization problems and optimizers. An optimization problem combines the single objectives into an objective function and organizes the constraint structure to give a standard optimization problem to the optimizer. matRad defaults to the [IPOPT](https://www.coin-or.org/Ipopt/) package for large scale non-linear optimization which is included via a MEX file and interfaced in `matRad_OptimizerIPOPT`. MATLAB's proprietary fmincon support is added in `matRad_OptimizerFmincon`, other optimizers may be added as well. So far, only non-linear constrained optimization is supported by matRad\_OptimizationProblem and for optimizers. Optimizers can be changed by setting `pln.propOpt.optimizer`. The `matRad_OptimizationProblem` class also enables to implement advanced planning problems, like direct aperture optimization as implemented in `matRad_OptimizationProblemDAO`.

### Before Version 2.10.0

The objectives and constraints are stored as an [dose objective struct](https://github.com/e0404/matRad/wiki/The-cst-cell#DoseParam) within the [cst cell](https://github.com/e0404/matRad/wiki/The-cst-cell). The objectives and constraints can be set including all necessary parameters via the [matRad GUI](https://github.com/e0404/matRad/wiki/How-to-execute-matRadGUI#set-optimization-parameters). All functions involved in the optimization process are located in a subfolder called "optimization" within the matRad root folder. matRad relies on the [IPOPT](https://www.coin-or.org/Ipopt/) package for large scale non-linear optimization which is included via a MEX file. IPOPT requires call back functions for objective function, gradient, constraint, and Jacobian evaluation. We use the wrapper functions matRad\_objFuncWrapper.m, matRad\_gradFuncWrapper.m, matRad\_constFuncWrapper.m, and matRad\_jacobFuncWrapper.m to coordinate the evaluation of all defined objectives and constraints.

## Optimization based on dose, effect, and RBE weighted dose

All optimization functionalities work equally for optimization processes based on physical dose as well as biological effect [Wilkens & Oelfke (2006)](http://iopscience.iop.org/0031-9155/51/12/009) and RBE-weighted dose according to [Krämer & Scholz (2006)](http://iopscience.iop.org/0031-9155/51/8/001). The biological effect and the RBE-weighted dose are calculated with α and β base data that has been calculated according to the local effect model IV. α and β tables are available as part of the base data set [carbon\_Generic](https://github.com/e0404/matRad/blob/master/basedata/carbon_Generic.mat) which is provided with the matRad release.

## Direct aperture optimization

For photons, matRad also features an experimental direct aperture optimization that largely follows the implementation described in [Wild et al. (2015)](https://doi.org/10.1118/1.4914863) which is based on [Bzdusek et al. (2009)](http://www.ncbi.nlm.nih.gov/pubmed/19610322) and (with some modification) [Unkelbach & Cassioli (2012)](http://iopscience.iop.org/article/10.1088/0031-9155/58/2/301/meta;jsessionid=B918D167B0BD2950E5A559F03F6CC517.c2.iopscience.cld.iop.org).
	2. Visualization
[File permission manager for markClipper](chrome-extension://mcbhalpamcihagflkpllacdcfmmnjemn/permission/index.html)
[剂量影响矩阵计算·e0404/matRad Wiki](https://github.com/e0404/matRad/wiki/Dose-influence-matrix-calculation)


## 光子

[](https://github.com/e0404/matRad/wiki/Dose-influence-matrix-calculation#photons)

### 剂量计算算法

[](https://github.com/e0404/matRad/wiki/Dose-influence-matrix-calculation#dose-calculation-algorithm)

matRad 使用根据[Bortfeld 等人实现的奇异值分解笔形束算法。(1993)医学物理学](http://scitation.aip.org/content/aapm/journal/medphys/20/2/10.1118/1.597070)。[这些功能在 matRad 函数matRad_calcPhotonDose](https://github.com/e0404/matRad/blob/master/matRad_calcPhotonDose.m)和[matRad_calcPhotonDoseBixel](https://github.com/e0404/matRad/blob/master/matRad_calcPhotonDoseBixel.m)中组织。关于算法内部工作原理的更详细描述也可以在 Martin Siggel 的毕业论文“Entwicklung einer schnellen Dosisberechnung auf Basis eines Pencil-Kernel Algorithmus für die Strahlentherapie mit Photonen”（海德堡大学，2008 年）中找到，该论文可用于[在这里](https://raw.githubusercontent.com/wiki/e0404/matRad/resources/DiplomaMartinSiggel.pdf)下载。

使用 MATLAB 的内置双精度稀疏矩阵格式，从 bixel _j传递到某个体素__i_的剂量作为剂量影响矩阵存储在[dij 结构中。](https://github.com/e0404/matRad/wiki/The-dij-struct)[](https://github.com/e0404/matRad/wiki/The-dij-struct)

### 基础数据

[](https://github.com/e0404/matRad/wiki/Dose-influence-matrix-calculation#base-data)

[必要的测量基础数据，即Bortfeld 等人](http://scitation.aip.org/content/aapm/journal/medphys/20/2/10.1118/1.597070)描述的核函数。[(1993) 医学物理学](http://scitation.aip.org/content/aapm/journal/medphys/20/2/10.1118/1.597070)适用于 6MV LINAC，并作为 MATLAB 分段多项式存储在[photons_Generic.mat中。](https://github.com/e0404/matRad/blob/master/basedata/photons_Generic.mat)

matRad 的光子剂量引擎经过校准，使得所有 1 的 Bixel 强度（即 w = Ones(stf.totalNumOfBixels,1)）在 SSD = 900mm 的 5cm x 5cm 场中产生约 1Gy 的剂量，深度为 5cm。如果您想重现这一点，您可以[在此处](https://raw.githubusercontent.com/wiki/e0404/matRad/resources/TG119absDosNorm.mat)下载一组与 TG119 模型配合使用的 stf 和 pln 结构。

### 近似值

[](https://github.com/e0404/matRad/wiki/Dose-influence-matrix-calculation#approximations)

对于光子剂量计算，我们假设主要注量一致。虽然这不会对最终的剂量分布产生任何影响，但由于我们允许强度调制，这减少了计算时间，因为我们只需要执行一次卷积，并且我们可以使用相同的内核矩阵计算来自不同 bixels 的单独贡献（内核1Mx、内核2Mx、内核3Mx）。扩展到不均匀的主要注量是很容易的。

为了对有限尺寸的虚拟光子源进行建模，主要注量与高斯滤波器进行卷积。[该滤波器的大小由等角点处测量的半影决定，这与源大小相关，如Martin Siggel](https://www.dlr.de/sc/desktopdefault.aspx/tabid-1192/1635_read-27193/sortby-lastname/)的以下图像所示( [Siggel M. Entwicklung einer schnellen Dosisberechnung auf Basis eines Pencil-Kernel Algorithmus für die Strahlentherapie mit Photonen。2008 年文凭论文，海德堡大学](https://raw.githubusercontent.com/wiki/e0404/matRad/resources/DiplomaMartinSiggel.pdf)）：

![](https://github.com/e0404/matRad/wiki/images/source_penumbra.png) ![](https://github.com/e0404/matRad/wiki/images/penumbra_gaussian_convolution.png)

matRad 最初使用 5mm 的硬编码值来测量半影。从版本 2.10.1 开始，该值还可以存储在光子基础数据文件中，以便它也可以转换为虚拟源大小，例如用于蒙特卡罗模拟。

### 计算瓶颈

[](https://github.com/e0404/matRad/wiki/Dose-influence-matrix-calculation#computational-bottlenecks)

对于光子剂量计算，有三种主要的可能性来加速计算和减少内存消耗。

1. 通过在导入时对 CT 数据进行下采样，可以降低患者 CT 中剂量计算的空间分辨率。如果您将此作为后处理步骤，请注意您需要相应地调整 cst 元胞数组中的二进制分段。
2. [您可以增加matRad 脚本](https://github.com/e0404/matRad/blob/master/matRad.m)中的变量_pln.bixelWidth_，这可以有效减少必须近似二次计算的 bixel 数量。[](https://github.com/e0404/matRad/blob/master/matRad.m)
3. 您可以减小中心射线周围的半径，通过调整[matRad_calcPhotonDose](https://github.com/e0404/matRad/blob/master/matRad_calcPhotonDose.m)中的变量_LateralCutOff_来计算中心射线周围的剂量。目前该变量已设置为 50mm。



ct
cst{ixOAR}
cst{ixPTV}
Assign relative electron densities(phantom)

## treatment plan
pln

line 219
%% Generate Beam Geometry STF
stf = matRad_generateStf(ct,cst,pln);

		 voiTarget = matRad_addMargin(voiTarget,cst,ct.resolution,ct.resolution,true);
		% calculate rED or rSP from HU
ct = matRad_calcWaterEqD(ct, pln);
    % Get the (active) rotation matrix. We perform a passive/system 
    % rotation with row vector coordinates, which would introduce two 
    % inversions / transpositions of the matrix, thus no changes to the
    % rotation matrix are necessary
    rotMat_system_T = matRad_getRotationMatrix(pln.propStf.gantryAngles(i),pln.propStf.couchAngles(i)); 
	    %% Set Up requested Rotation Matrix
switch system
    case 'LPS'
        %The LPS system is right-handed, gantry rotates counter-clockwise 
        %around z and couch rotates counter-clockwise around y
        
        %active, counter-clockwise rotation Matrix for Gantry around z 
        %with pre-multiplication of the matrix (R*x)
        %Note: Gantry rotation is physically an active rotation of a beam 
        %vector around the target / isocenterin the patient coordinate
        %system
        R_Gantry = [cosd(gantryAngle)  -sind(gantryAngle)  0; ...
            sind(gantryAngle)    cosd(gantryAngle)  0; ...
            0                            0           1];
        
        %active, counter-clockwise rotation for couch around y
        %with pre-multiplication of the matrix (R*x)
        %Note: Couch rotation is physically a passive rotation of the 
        %patient system around the beam target point / isocenter
        R_Couch = [cosd(couchAngle) 0 sind(couchAngle); ...
            0 1 0; ...
            -sind(couchAngle)    0    cosd(couchAngle)];
    otherwise
        error('matRad only supports LPS system so far');


rotMat = R_Couch*R_Gantry;

%通过机械旋转矩阵，将CT坐标系位置与机械坐标进行关联
rot_coords = [coordsX coordsY coordsZ]*rotMat_system_T;

% siddon ray tracing through 3D cube to calculate the radiological depth 
% according to Siddon 1985 Medical Physics
% 
% call
%   [alphas,l,rho,d12,vis] = matRad_siddonRayTracer(isocenter, ...
%                               resolution, ...
%                               sourcePoint, ...
%                               targetPoint, ...
%                               cubes)
%
%% Generate Beam Geometry STF
stf = matRad_generateStf(ct,cst,pln);