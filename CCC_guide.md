# 第X章 坍缩锥卷积 (Collapsed Cone Convolution) 剂量计算算法

本章基于项目代码（如 `conehead` 核心模块）以及《CCC AXB Monte Carlo Dose Algorithms.md》文献综述，系统性地介绍放射治疗中坍缩锥卷积 (Collapsed Cone Convolution, 简称 CCC) 算法的理论基础、核心数学模型及其在现代计算机架构下的工程实现细节。

## 1. 引言与核心思想 (Introduction & Core Concept)

### 1.1 背景与算法定位
在放射治疗剂量计算中，**精度与速度的折中**是核心挑战。
* **Type A 算法**（如笔形束 PBC）：速度极快，但在肺部等低密度组织中忽略了侧向电子输运，误差可达 10%-40%。
* **Type C 算法**（如 Monte Carlo 或 AXB）：物理精度极高，能完美处理异质界面，但计算耗时巨大。
* **Type B 算法**（CCC 算法）：由 Ahnesjö 等人提出，作为连接速度与精度的理想桥梁。它引入各向异性核与密度缩放，在异质介质中的精度显著优于 Type A，而耗时远低于 Type C。

### 1.2 算法特征：“坍缩锥”近似
CCC 算法的灵魂在于对三维点剂量核（Point Dose Kernel）的**降维加速**。
* **物理挑战**：全三维卷积中，核能量向周围 $N^3$ 个体素全向发散，导致 $\mathcal{O}(N^6)$ 的极高时间复杂度。
* **近似原理**：算法将三维空间离散化为数十到上百个“几何锥”。假设锥内所有的能量沉积仅沿着该锥的**中心轴（Transport Line）**传输。
* **核心优势**：原本庞大的三维空间体积积分，被成功转换为沿有限条射线方向的 1D 递归累加。复杂度骤降至 $\mathcal{O}(M \times N^3)$（$M$ 为锥数），在**保留侧向散射宏观规律**的同时实现了飞跃式加速。

---

## 2. 核心算法与数学模型 (Mathematical Models and Implementation)

### 2.1 卷积/叠加积分 (Convolution/Superposition Integral)
剂量计算的根本原理是计算射束在组织内部某点释放的能量与预计算的点剂量核（能量沉积分布）的卷积。其基本积分公式为：

$$
D(\mathbf{r}) = \int T(\mathbf{r}') \cdot h(\mathbf{r} - \mathbf{r}') \, dV'
$$

其中：
* $D(\mathbf{r})$：位于计算点 $\mathbf{r}$ 处的最终吸收剂量。
* $T(\mathbf{r}')$：位于 $\mathbf{r}'$ 处的 **TERMA** (Total Energy Released per unit MAss，单位质量释放的总能量)。
* $h(\mathbf{r} - \mathbf{r}')$：点剂量核（Point Dose Kernel），表示从相互作用点释放的初级能量在周围介质中的空间能量沉积概率。

**工程实现:** 
在 `conehead.py` 的 `cuda_dose` 核函数中，积分过程通过遍历预设的方位角 (`kernel_phis`) 和极角 (`kernel_thetas`) 循环实现。算法通过提取离散的三维坐标方向向量，将 TERMA $T(\mathbf{r}')$ 沿着选定的中心轴叠加核值 `k3` (通过 `kernel` 累积差分得到)，完成三维空间内的剂量累积 (`cuda.atomic.add`)。

### 2.2 能量通量与释放计算 (Fluence and TERMA)
在计算剂量核叠加之前，必须首先确定进入患者体内的辐射场分布。TERMA 的计算公式如下：

$$
T(\mathbf{r}) = \Psi(\mathbf{r}) \cdot \left( \frac{\mu_{en}}{\rho} \right)(\mathbf{r}) \cdot e^{-\int \mu \, dl}
$$

其中：
* $\Psi(\mathbf{r})$：计算点的初始能量通量（Fluence）。
* $\left( \frac{\mu_{en}}{\rho} \right)$：质能吸收系数。
* $e^{-\int \mu \, dl}$：沿射线路径的指数衰减项。

**工程实现:** 
1. **多源通量模型**: 在 `cuda_fluence` 核函数中，$\Psi(\mathbf{r})$ 由点源 (Point source)、环形源 (Annular source) 和指数分布的额外散射源 (Exponential source) 叠加而成。通过与 MLC / 挡块的传输率 (`cuda_block_transmission`) 结合，模拟实际光阑投射的遮蔽效果。
2. **TERMA 计算**: 在 `cuda_terma` 核函数中，程序根据 `settings['energy_weights']`（多能谱权重，如 6MV），结合射束软化因子 (`f_soften`) 和喇叭效应因子 (`f_horn`)，计算各个能量成分衰减后的加权总能量释放。

*(附图：CCC 算法的通量场与 TERMA 能量释放场演示)*
![Fluence and TERMA](/Users/yang/bin/conehead/fluence_terma_plot.png)

### 2.3 点剂量核建模 (Point Dose Kernel Modeling)
为了在不同角度和径向距离上表征光子的散射，CCC 算法通常采用 Ahnesjö 提出的解析拟合形式（或者通过 Monte Carlo 模拟预先生成）：

$$
h(r, \theta) \propto \rho \left( A_\theta \frac{e^{-a_\theta \rho r}}{r^2} + B_\theta \frac{e^{-b_\theta \rho r}}{r^2} \right)
$$

其中，$A, B, a, b$ 为与散射角 $\theta$ 相关的拟合参数，分别代表初级电子能量沉积与次级散射光子能量沉积。 

**工程实现:** 
项目中的 `kernel.py` 模块 (`KernelMono` 及 `KernelPoly` 类) 用于解析预先通过 EGSnrc (Monte Carlo 模拟引擎) 生成的 `.egslst` 核数据文件。它将离散微分形式的核数据转换为 0.1 mm 分辨率的累积核（Cumulative Kernels），从而使得随后在 `cuda_dose` 中沿射线穿越每个体素边界时，可以通过简单的减法操作 (`k3 = k1 - k2`) 获得体素内部的能量沉积量。

*(附图：6.0 MeV 下点剂量核累积能量沉积分数随深度的变化。0° 代表前向初级沉积，大角度代表侧向及背向散射。)*
![Kernel Cumulative Plot](/Users/yang/bin/conehead/kernel_cumulative_plot.png)

### 2.4 异质性校正与射线追踪 (Heterogeneity Correction and Ray-Tracing)
人体的密度分布是不均匀的。CCC 算法通过将几何物理距离 $r$ 缩放为**辐射有效深度**或**水等效深度**（Radiologic Path Length, $\rho \cdot r$）来处理密度的异质性。

**工程实现:** 
1. **三维射线追踪**: `cuda_dda_3d` 采用了经典的 **DDA (Digital Differential Analyzer)** 算法。它能在给定的体素网格（Voxel Grid）内，高效地找到射线从起点到边界穿越的所有体素及相应的相交参数 `t`。
2. **有效深度积分**: `cuda_d_eff` 结合插值后的体素密度（`dose_grid_densities`），通过 DDA 提供的路径长度步进计算射线到达任意一点所需的累积水等效距离，为后续的衰减和缩放提供核心参数。

*(附图：CCC 算法中非均匀模体（含高密度骨骼与低密度肺部）的射线追踪有效深度 $d_{eff}$ 及其对最终卷积剂量的影响)*
![Convolution and Heterogeneity](/Users/yang/bin/conehead/convolution_dose_plot.png)

---

## 3. 系统集成与坐标几何 (System Integration and Geometry)

完整的放射治疗计划必须处理治疗机架 (Gantry) 和准直器 (Collimator) 在不同角度下的空间位置关系。本算法采用了两套核心坐标系：
* **全局坐标系 (Global / Patient Coordinates)**：定义患者或 CT 影像的三维空间。
* **射束坐标系 (Beam / Source Coordinates)**：原点随治疗机头旋转移动。

**工程实现:**
* **`source.py`**: `Source` 类负责存储并维护多源几何结构的旋转状态（机架和准直器角度），并在每次角度改变时，动态更新本地基向量 (`v_x, v_y, v_z`) 及其与全局坐标互转的变换矩阵 `transform`。
* **`geometry.py`**: 提供几何碰撞检测支持，其中 `line_block_plane_collision` 函数通过平面方程 $N \cdot (P - P_0) = 0$ 和射线方程求解射线与挡块平面的交点，以计算实际进入人体的射线遮挡状态。

---

## 4. 总结与临床评价 (Summary and Clinical Evaluation)

坍缩锥卷积 (CCC) 算法通过“坍缩”近似在保持了横向电子宏观输运规律的前提下，极大降低了积分的复杂度。虽然在诸如肺部 SBRT 或极微小野的特定严苛场景下，其异质界面的局部精度仍略逊于 Acuros XB (LBTE) 或纯 Monte Carlo 算法，但它在精度与计算资源消耗之间达到了极其优秀的平衡。它能够良好地处理复杂的组织异质性并支持 IMRT / VMAT 的迭代优化计算，至今依然是诸多商用治疗计划系统（TPS，如 Pinnacle, RayStation）的临床验证标杆之一。
