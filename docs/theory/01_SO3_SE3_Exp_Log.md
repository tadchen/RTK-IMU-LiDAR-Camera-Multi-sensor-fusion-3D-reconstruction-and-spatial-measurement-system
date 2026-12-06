# 阶段 0 理论笔记：SO(3)、SE(3) 与指数/对数映射

> 对应代码：`include/common/se3.h`、`src/common/se3.cpp`、`tests/test_se3.cpp`
> 学习方法（README 第 16 节）：理解问题 → 数学模型 → 最小实现 → 验证 → 总结表达。
> 本文档是「理论问题和个人总结」的载体，每节末尾附**面试表达**。

---

## 1. 为什么需要 SO(3) 和 SE(3)

三维刚体旋转有三个候选表示：

| 表示 | 参数个数 | 复合运算 | 主要缺陷 |
|------|---------|---------|---------|
| 旋转矩阵 | 9（受 6 条约束） | 矩阵乘法 | 冗余；数值漂移后需重正交化 |
| 欧拉角 | 3 | 需展开成矩阵 | **万向锁**；插值不连续；顺序约定繁多 |
| 四元数 | 4（受 1 条约束） | 四元数乘法 | 反直觉；存在双覆盖（q 与 −q 同一旋转） |

它们各自都不完美，但它们描述的是**同一个数学对象**：三维旋转群 SO(3)。
"群"意味着元素满足四条公理（封闭、结合律、单位元、逆元）——我们测试用例 6
验证的就是结合律。理解 SO(3) 的群结构，才能理解后面指数映射为什么存在。

**SO(3) 的定义**：行列式为 +1 的 3×3 正交矩阵集合。

$$
SO(3) = \{ R \in \mathbb{R}^{3\times3} \mid R^T R = I,\ \det(R) = +1 \}
$$

两条性质直接对应测试用例 1：

- **正交** ⇒ 逆 = 转置：`R⁻¹ = Rᵀ`（求逆零成本，这是选矩阵存储的实用理由之一）；
- **det = +1** ⇒ 保持手性：不会把右手系变成左手系（det = −1 是反射，不是旋转）。

**SE(3) 的定义**：把旋转与平移合起来，构成特殊欧氏群：

$$
SE(3) = \left\{ T = \begin{bmatrix} R & t \\ 0 & 1 \end{bmatrix} \ \middle|\ R \in SO(3),\ t \in \mathbb{R}^3 \right\}
$$

齐次坐标的作用是把"旋转 + 平移"统一成一次矩阵乘法：

$$
\begin{bmatrix} R & t \\ 0 & 1 \end{bmatrix}
\begin{bmatrix} p \\ 1 \end{bmatrix} =
\begin{bmatrix} Rp + t \\ 1 \end{bmatrix}
$$

> **面试表达**：SO(3)/SE(3) 不是符号游戏，而是把"旋转必须满足的约束"写进
> 数学结构里。det=+1 排除反射、正交性保证长度和角度不变，这些性质是
> ICP、投影、配准所有推导的隐含前提。

---

## 2. 三种表示的互转（对应 `SE3` 成员函数）

### 2.1 四元数 → 旋转矩阵

单位四元数 $q = w + x\,i + y\,j + z\,k$（先归一化！）到矩阵：

$$
R =
\begin{bmatrix}
1-2(y^2+z^2) & 2(xy - zw) & 2(xz + yw) \\
2(xy + zw) & 1-2(x^2+z^2) & 2(yz - xw) \\
2(xz - yw) & 2(yz + xw) & 1-2(x^2+y^2)
\end{bmatrix}
$$

代码即 `q.normalized().toRotationMatrix()`（`se3.cpp` 构造函数）。
**坑**：Eigen 四元数构造参数顺序是 `(w, x, y, z)`，但内存系数顺序是
`(x, y, z, w)`——`coeffs()` 打印出来前三个不是 w。测试用例 9 因未归一化
失败过一次：**非单位四元数对应的矩阵不再是旋转矩阵**（列向量长度 ≠ 1）。

### 2.2 旋转矩阵 → 四元数（与双覆盖）

矩阵转四元数有解析公式（Shepperd 方法按对角元素选分支，数值稳定）。
注意 `R` 与 −q 同一旋转：比较两个旋转是否相同用 `|q1·q2| ≈ 1`
（点积绝对值），测试用例 9 用的就是这一判据。

### 2.3 欧拉角 ↔ 旋转矩阵（对应 `FromEulerZYX` / `eulerZYX`）

**约定**：ZYX 内旋（航空惯例），即先绕 X 转 roll，再绕 Y 转 pitch，
最后绕 Z 转 yaw。矩阵形式：

$$
R = R_z(\text{yaw})\, R_y(\text{pitch})\, R_x(\text{roll})
$$

**三个基本旋转矩阵**（绕 X、Y、Z 轴转角 φ、θ、ψ，右手系）：

$$
R_x(\varphi) = \begin{bmatrix} 1 & 0 & 0 \\ 0 & \cos\varphi & -\sin\varphi \\ 0 & \sin\varphi & \cos\varphi \end{bmatrix}, \quad
R_y(\theta) = \begin{bmatrix} \cos\theta & 0 & \sin\theta \\ 0 & 1 & 0 \\ -\sin\theta & 0 & \cos\theta \end{bmatrix}, \quad
R_z(\psi) = \begin{bmatrix} \cos\psi & -\sin\psi & 0 \\ \sin\psi & \cos\psi & 0 \\ 0 & 0 & 1 \end{bmatrix}
$$

（速记：绕哪个轴转，那个轴对应的行列就是单位矩阵的样子；
非对角块是 [[cos, −sin],[sin, cos]] 的旋转块形式。）

**第一步：计算 $R_y(\theta)\,R_x(\varphi)$**（内旋从最内层开始乘）：

$$
R_y R_x =
\begin{bmatrix}
\cos\theta & \sin\theta\sin\varphi & \sin\theta\cos\varphi \\
0 & \cos\varphi & -\sin\varphi \\
-\sin\theta & \cos\theta\sin\varphi & \cos\theta\cos\varphi
\end{bmatrix}
$$

**第二步：左乘 $R_z(\psi)$，得最终结果**（记 cψ = cos yaw，sθ = sin pitch，以此类推）：

$$
\boxed{\ R = R_z(\psi)R_y(\theta)R_x(\varphi) =
\begin{bmatrix}
\cos\psi\cos\theta & \cos\psi\sin\theta\sin\varphi - \sin\psi\cos\varphi & \cos\psi\sin\theta\cos\varphi + \sin\psi\sin\varphi \\
\sin\psi\cos\theta & \sin\psi\sin\theta\sin\varphi + \cos\psi\cos\varphi & \sin\psi\sin\theta\cos\varphi - \cos\psi\sin\varphi \\
-\sin\theta & \cos\theta\sin\varphi & \cos\theta\cos\varphi
\end{bmatrix}\ }
$$

**用最终矩阵反推提取公式**（把第 3 列第 1 行元素读出来）：

- $R_{31} = -\sin\theta \Rightarrow \text{pitch} = \arcsin(-R_{31})$；
- 第 3 行剩余元素 $R_{32} = \cos\theta\sin\varphi$、$R_{33} = \cos\theta\cos\varphi$，
  两式相除 $\tan(\text{roll}) = R_{32}/R_{33}$，用 atan2 保住象限：
  $\text{roll} = \operatorname{atan2}(R_{32}, R_{33})$；
- 第 1 列剩余元素 $R_{21} = \sin\psi\cos\theta$、$R_{11} = \cos\psi\cos\theta$，
  同理 $\text{yaw} = \operatorname{atan2}(R_{21}, R_{11})$。

即提取公式不是背出来的，是从合成矩阵的元素结构**读**出来的。
这也是测试用例 8（roll=0.2, pitch=−0.3, yaw=1.0 往返）能通过的原理：
`FromEulerZYX` 合成上面的矩阵，`eulerZYX` 从元素反解，二者互逆。

提取（`eulerZYX()`）：

$$
\text{roll} = \operatorname{atan2}(R_{32}, R_{33}),\quad
\text{pitch} = \arcsin(-R_{31}),\quad
\text{yaw} = \operatorname{atan2}(R_{21}, R_{11})
$$

**万向锁**：当 $R_{31} = \pm 1$（pitch = ±90°）时，$\operatorname{atan2}$
的两个参数同时趋于 0，roll 与 yaw 落在同一个自由度上，无法分离。
这就是"配置文件给人读用欧拉角，程序内部用四元数"的根本原因。

**内旋 vs 外旋**：内旋（绕运动中的物体自身轴）等价于矩阵**右乘**，
外旋（绕固定世界轴）等价于**左乘**。ZYX 内旋的矩阵积按书写顺序排开
恰好是 Rz·Ry·Rx——初学者最混乱的一点，建议固定只用一种。

> **面试表达**：欧拉角我只用 ZYX 内旋一种约定并写进配置注释；传递位姿
> 一律四元数，因为万向锁是表示方法的缺陷，不是数值误差。

---

## 3. 主动旋转与被动旋转

同一个矩阵 $R_z(90°)$ 有两种解释：

- **主动**（alibi）：坐标系不动，把向量逆时针转 90°；
- **被动**（alias）：向量不动，坐标系顺时针转 90°——此时新坐标是
  $R^T p$，即同一个物理操作下两种解释互为转置。

**工程结论**：选哪种都行，但**全项目必须统一**。本项目约定：

- 主动解释：`p_dst = R · p_src + t`（`transformPoint`）；
- 坐标系变换用 `T_dst_src` 下标约定（见 `config/sensor.yaml`）。
- 混用两种解释是位姿类 bug 的头号来源，症状是"投影镜像/颠倒"。

---

## 4. 左乘、右乘与变换方向

对世界系 W、传感器系 L：

- **左乘（世界系下的增量）**：`T ← ΔT · T`，ΔT 的旋转轴在**世界系**中表达；
- **右乘（自身系下的增量）**：`T ← T · ΔT`，旋转轴在**传感器自身系**中表达。

复合与求逆（`operator*` 与 `inverse()`，本工程最重要的两处语义）：

$$
T_{W,C} = T_{W,L}\, T_{L,C} \quad\text{（下标相消）}
$$

$$
T_{L,W} = T_{W,L}^{-1} = \begin{bmatrix} R^T & -R^T t \\ 0 & 1 \end{bmatrix}
$$

两个易错点（测试用例 4、5 已锁死）：

1. 复合的平移是 `R₁·t₂ + t₁`，不是简单相加——平移量活在各自的坐标系里；
2. 逆的平移是 `−Rᵀt`，不是 `−t`——因为 t 的含义是"原点在另一系的坐标"。

---

## 5. 李群与李代数：为什么需要指数映射

### 5.1 动机

SO(3) 是弯曲的流形（9 个矩阵元素受 6 条约束，实际自由度只有 3），
**不能直接做加法和微积分**。而优化（ICP、Ceres）和积分（IMU）都需要
对位姿做"加减"和求导。解决思路：

- 在原点附近找一个**平切的线性空间**——李代数 so(3)（3 维向量空间）；
- 用**指数映射**把向量空间"弯"回流形上：`Exp: so(3) → SO(3)`；
- 用**对数映射**把流形上的元素"展平"回向量空间：`Log: SO(3) → so(3)`。

类比：地球（弯曲）与平面地图（平直）的关系。

### 5.2 李代数 so(3) 与 hat/vee 算子

so(3) 是所有 3×3 **反对称矩阵**的集合：

$$
\phi^{\wedge} =
\begin{bmatrix}
0 & -\omega_z & \omega_y \\
\omega_z & 0 & -\omega_x \\
-\omega_y & \omega_x & 0
\end{bmatrix}, \qquad
\phi = (\omega_x, \omega_y, \omega_z)^T \in \mathbb{R}^3
$$

- $\wedge$（hat）：向量 → 反对称矩阵；
- $\vee$（vee）：反对称矩阵 → 向量。

反对称矩阵的定义性质 $\phi^{\wedge T} = -\phi^{\wedge}$ 保证了
$\exp(\phi^{\wedge})$ 是正交阵；$\det = \exp(\operatorname{tr}) = \exp(0) = 1$
保证落在 SO(3) 而不是 O(3)——**这就是指数映射为什么必然输出合法旋转**。

### 5.3 指数映射（Exp）——完整推导

对 $\phi^{\wedge}$ 直接做矩阵泰勒展开（利用反对称性质
$(\phi^{\wedge})^3 = -\theta^2 \phi^{\wedge}$，其中 $\theta = \|\phi\|$）：

$$
\exp(\phi^{\wedge}) = \sum_{n=0}^{\infty} \frac{1}{n!}(\phi^{\wedge})^n
$$

高次项按周期性折叠成 sin/cos，得**罗德里格斯公式（Rodrigues）**：

$$
\boxed{\ R = \exp(\phi^{\wedge}) = I + \frac{\sin\theta}{\theta}\,\phi^{\wedge} + \frac{1-\cos\theta}{\theta^2}\,(\phi^{\wedge})^2\ }
$$

几何形式（$\phi = \theta n$，n 为单位轴）：

$$
R = \cos\theta\, I + (1-\cos\theta)\, n n^T + \sin\theta\, n^{\wedge}
$$

即：**绕单位轴 n 转 θ 角**。旋转向量（3 数）与轴角是同一信息的紧凑形式。

**小角度近似**（雅可比推导的基础，IMU 传播、增量优化反复用到）：

$$
\exp(\phi^{\wedge}) \approx I + \phi^{\wedge} \quad (\theta \to 0，一阶)
$$

$$
\exp(\phi^{\wedge}) \approx I + \phi^{\wedge} + \tfrac{1}{2}(\phi^{\wedge})^2 \quad (二阶)
$$

**两条关键运算规则**（后续求导全部依赖）：

1. **乘法**：$\exp(A)\exp(B) \neq \exp(A+B)$（除非 A、B 可交换）。
   两个小旋转连续作用 ≠ 旋转向量相加，差项由 BCH 公式给出：
   $\ln(\exp(A)\exp(B)) \approx A + B + \tfrac{1}{2}A^{\vee\wedge}B - \tfrac{1}{2}B^{\vee\wedge}A$（一阶）。
2. **扰动形式**（Ceres/Sophus 的局部参数化本质）：
   $$\frac{\partial(R\,\operatorname{Exp}(\delta\phi))}{\partial \delta\phi}\Big|_{\delta\phi=0} \approx -R\,\delta\phi^{\wedge}$$

> **面试表达**：指数映射就是"旋转向量 → 旋转矩阵"的解析解，罗德里格斯
> 公式是它的显式形式。它把李代数的线性空间和李群的弯曲流形无缝连接，
> 优化器才能在 3 维无约束空间里迭代，再映射回合法旋转。

### 5.4 对数映射（Log）——完整推导

Log 是 Exp 的逆运算：已知 R，求旋转向量 φ。

对罗德里格斯公式两边取迹，注意 $\operatorname{tr}(I)=3$、
$\operatorname{tr}(\phi^{\wedge})=0$、$\operatorname{tr}((\phi^{\wedge})^2) = -2\theta^2$：

$$
\operatorname{tr}(R) = 3\cos\theta + (1-\cos\theta) = 1 + 2\cos\theta
$$

$$
\boxed{\ \theta = \arccos\left(\frac{\operatorname{tr}(R) - 1}{2}\right)\ }
$$

旋转轴来自反对称部分。罗德里格斯公式中只有反对称项 $n^{\wedge}$ 贡献
矩阵的反对称部分（系数 $\sin\theta/\theta$），取其 vee：

$$
\phi = \frac{\theta}{2\sin\theta}
\begin{bmatrix}
R_{32} - R_{23} \\
R_{13} - R_{31} \\
R_{21} - R_{12}
\end{bmatrix}
$$

**两个必须处理的退化情形**（工程实现必查，和欧拉角万向锁同级别重要）：

- **θ → 0**：$\sin\theta/\theta \to 0$ 除零。此时 R ≈ I，直接用
  $\phi \approx$ 反对称部分的 vee（一阶近似即可）；
- **θ → π**：$\sin\theta \to 0$ 除零。轴不唯一（绕 n 转π 与绕 −n 转 π
  相同），需从对称部分恢复：$nn^T = (R + I)/2$，取对角元素开方定轴，
  再用非对角元素符号定向。

**数值实现要点**：`acos` 在 θ 接近 0 和 π 时导数发散，误差放大。
工业实现（如 Sophus）用 `atan2` 组合替代裸 `acos`，并按 θ 区间分支。

> **面试表达**：Log 映射把"配准输出的相对位姿"投影回 3 维向量空间做
> 统计——比如 ATE 评估中轨迹误差的定义就是 `Log(T_est⁻¹·T_ref)` 的范数。
> 实现 θ≈0 与 θ≈π 两个退化分支是工程细节，也是面试可讲的深度。

### 5.5 SE(3) 的指数/对数映射

SE(3) 的李代数 se(3) 是 6 维：$\xi = [\rho, \phi]^T \in \mathbb{R}^6$
（ρ 是平移部分，φ 是旋转部分），hat 后为 4×4：

$$
\xi^{\wedge} = \begin{bmatrix} \phi^{\wedge} & \rho \\ 0 & 0 \end{bmatrix}
$$

指数映射会同时耦合旋转与平移：

$$
\operatorname{Exp}(\xi) =
\begin{bmatrix} \operatorname{Exp}(\phi^{\wedge}) & V\rho \\ 0 & 1 \end{bmatrix}
$$

其中 **V 矩阵**（平移与旋转纠缠的来源）：

$$
V = I + \frac{1-\cos\theta}{\theta^2}\,\phi^{\wedge}
      + \frac{\theta - \sin\theta}{\theta^3}\,(\phi^{\wedge})^2
$$

Log 的逆程：$\rho = V^{-1} t$，$V^{-1} = I - \tfrac{1}{2}\phi^{\wedge}
+ \tfrac{1}{\theta^2}\left(1 - \tfrac{\theta}{2}\cot\tfrac{\theta}{2}\right)(\phi^{\wedge})^2$。

**注意**：SE(3) 的平移部分 ρ 不是直接的平移 t！它携带旋转耦合。
"指数映射的平移输出 = V·ρ"意味着：对平移向量做旋转增量时，
等效平移会被旋转"带动"——这正是螺旋运动（screw motion）的体现。

> **面试表达**：SE(3) 的指数映射不是旋转映射和平移映射的简单拼接，
> V 矩阵描述了旋转对平移的耦合。忽略这一点，位姿增量优化会系统性出错。

---

### 5.6 李群/李代数的正式定义与李括号

**群的四条公理**（SO(3)、SE(3) 全部满足）：封闭性、结合律、单位元、逆元。
"李群"= 群 + **光滑流形**：元素连续变化、乘法与求逆是光滑映射——
这保证了"在流形上做微积分"是有意义的。

**李代数的正式定义**：李群在**单位元处的切空间** $𝔤$，配一个二元运算
**李括号** $[\cdot,\cdot]$，满足封闭性、双线性、反对称、雅可比恒等式。
李括号刻画了"两个无穷小变换交换后差多少"——**不可交换性的精确度量**。

**so(3) 的李括号就是叉积**（重要结论，一行写完）：

$$
[\phi_1^{\wedge}, \phi_2^{\wedge}] = \phi_1^{\wedge}\phi_2^{\wedge} - \phi_2^{\wedge}\phi_1^{\wedge}
= (\phi_1 \times \phi_2)^{\wedge}
$$

这解释了 5.3 节 BCH 公式里出现的交叉项为什么长得像叉积。

**se(3) 的李括号**（$\xi_i = [\rho_i, \phi_i]^T$）：

$$
[\xi_1, \xi_2] = \begin{bmatrix} \phi_1 \times \rho_2 - \phi_2 \times \rho_1 \\ \phi_1 \times \phi_2 \end{bmatrix}^{\vee\text{形式}}
$$

平移部分也被旋转"搅动"——与 5.5 节 V 矩阵的耦合现象同源。

> **面试表达**：李括号把"旋转不可交换"从直觉升级为可计算的代数结构，
> so(3) 的括号就是叉积。IMU 预积分、扰动雅可比里的所有高阶修正项
> 本质都是李括号的组合。

### 5.7 伴随表示（Adjoint）与左右雅可比

**伴随性质**：共轭操作把切向量"搬运"到另一个切空间。

$$
R\,\operatorname{Exp}(\phi^{\wedge})\,R^T = \operatorname{Exp}\big((R\phi)^{\wedge}\big)
$$

几何含义：**旋转向量在另一个坐标系下的表达就是 $R\phi$**——
伴随是"角速度/位姿增量如何跨坐标系变换"的数学本体。

SE(3) 版本（$T = (R, t)$，$6\times6$ 矩阵形式）：

$$
T\,\operatorname{Exp}(\xi^{\wedge})\,T^{-1} = \operatorname{Exp}\big((\mathrm{Ad}_T\,\xi)^{\wedge}\big), \qquad
\mathrm{Ad}_T = \begin{bmatrix} R & 0 \\ t^{\wedge} R & R \end{bmatrix}
$$

**用途预告**（这也是它出现在所有 LIO 论文公式里的原因）：
IMU 预积分的协方差传播、误差状态 EKF（InEKF）的预测雅可比、
ICP 对复合变换求导时的链式法则（$\partial\!\log(T_1T_2)$ 需要用
$\mathrm{Ad}$ 把 $T_2$ 处的增量"搬"回 $T_1$ 处）。

**左/右雅可比**（连接"切空间加法"与"流形乘法"的两座桥）：

$$
\mathrm{J}^l(\phi) = I + \frac{1-\cos\theta}{\theta^2}\,\phi^{\wedge} + \frac{\theta - \sin\theta}{\theta^3}\,(\phi^{\wedge})^2
$$

$$
\mathrm{J}^r(\phi) = \mathrm{J}^l(-\phi)
$$

**核心恒等式**（扰动模型的出发点，θ→0 时两者退化为 I）：

$$
\operatorname{Exp}(\phi + \delta\phi) \approx
\underbrace{\operatorname{Exp}(\phi)\,\operatorname{Exp}\big((\mathrm{J}^r(\phi)\,\delta\phi)^{\wedge}\big)}_{\text{右扰动}}
\approx
\underbrace{\operatorname{Exp}\big((\mathrm{J}^l(\phi)\,\delta\phi)^{\wedge}\big)\,\operatorname{Exp}(\phi)}_{\text{左扰动}}
$$

**两个漂亮的联系**：

1. 5.5 节 SE(3) 指数映射里的 **V 矩阵其实就是 $\mathrm{J}^l(\phi)$**——
   "平移被旋转带动"与"切空间映射回流形的畸变"是同一件事；
2. $\operatorname{Exp}(\phi^{\wedge})\,\mathrm{J}^r = \mathrm{J}^l\,\operatorname{Exp}(\phi^{\wedge})$，
   左右雅可比是同一个线性映射在两个规范下的坐标。

**BCH 公式的阶数结构**（so(3)，说明误差从哪来）：

$$
\ln\big(\operatorname{Exp}(\phi_1^{\wedge})\operatorname{Exp}(\phi_2^{\wedge})\big)
= \phi_1 + \phi_2 + \tfrac{1}{2}\,\phi_1 \times \phi_2 + \tfrac{1}{12}\,\phi_1 \times (\phi_1 \times \phi_2) + \tfrac{1}{12}\,\phi_2 \times (\phi_2 \times \phi_1) + O(\theta^4)
$$

一阶近似（直接相加）的误差是**二阶小量**：角度 0.1 rad 时相对误差约
5%，0.5 rad 时约 25%——这就是"小角度才能相加"的定量版本，
也是 IMU 积分必须细分子步的原因。

### 5.8 李群上的扰动模型与不确定性表达

**位姿增量的两种参数化**（优化器迭代一步 = 切空间里走一小步）：

- 左扰动：$T \leftarrow \operatorname{Exp}(\delta\xi^{\wedge})\,T$（增量在**世界系**表达）
- 右扰动：$T \leftarrow T\,\operatorname{Exp}(\delta\xi^{\wedge})$（增量在**自身系**表达）

**点变换对扰动的导数**（ICP 残差、重投影残差求导的基石，左扰动）：
对 $p' = Rp + t$，扰动 $\xi = [\delta\rho, \delta\phi]$：

$$
\frac{\partial p'}{\partial \delta\rho} = I, \qquad
\frac{\partial p'}{\partial \delta\phi} = -(Rp)^{\wedge}
$$

推导一行：$\operatorname{Exp}(\delta\phi^{\wedge})(Rp) \approx Rp + \delta\phi \times (Rp)
= Rp - (Rp)^{\wedge}\delta\phi$（叉积反对称的再次出场）。
这与《视觉 SLAM 十四讲》第 4 讲的结论一致，可直接对照。

**流形上的高斯噪声**：位姿不确定性的正确写法不是给 R 的 9 个元素加
协方差（会破坏正交约束），而是定义在**切空间**：

$$
T = \bar{T}\,\operatorname{Exp}(\xi^{\wedge}), \qquad \xi \sim \mathcal{N}(0, \Sigma \in \mathbb{R}^{6\times6})
$$

误差状态 EKF（InEKF）、IMU 预积分的协方差传播全部建立在此模型上。
这也是 README 阶段 6"设置协方差和信息矩阵"的数学底座。

**四元数侧的对应关系**（收束 2.1 节的伏笔）：纯四元数指数映射给出
单位四元数 $q(\phi) = [\cos(\theta/2),\ n\sin(\theta/2)]$——**半角**来源
于 S³ 对 SO(3) 的**双覆盖**。拓扑解释：SO(3) 不是单连通的
（基本群 $\pi_1 = \mathbb{Z}_2$），四元数所在的球面 S³ 单连通，
因此 slerp 插值在 S³ 上永远光滑，映射回 SO(3) 也没有奇点——
四元数"没有万向锁"的深层原因不在代数而在拓扑。

> **面试表达**：位姿不确定性必须定义在切空间（6 维）而不是矩阵元素上，
> 扰动走 $\operatorname{Exp}$ 回流形。这一句话能同时回答"为什么 InEKF/预积分
> 都长这样"和"你的协方差是怎么定义的"。



多传感器融合的坐标系错误最后都表现为"偏移几十米"或"点云整体翻转"。
本节把整条坐标链从地球尺度到像素尺度一次讲清。

---

## 6. 坐标系百科：大地测量、导航与传感器坐标系

多传感器融合的坐标系错误最后都表现为"偏移几十米"或"点云整体翻转"。
本节把整条坐标链从地球尺度到像素尺度一次讲清。

### 6.1 大地测量层：经纬高 → ECEF

**椭球基准**：地球用参考椭球近似（两参数足够定位椭球）：

| 基准 | 长半轴 a (m) | 扁率倒数 1/f | EPSG（地理 2D） | 备注 |
|------|------------|-------------|----------------|------|
| WGS84 | 6378137 | 298.257223563 | 4326 | GNSS 全球通用 |
| CGCS2000 | 6378137 | 298.257222101 | 4490 | 中国法定基准，与 WGS84 差厘米级 |

**EPSG 常用代码表**（EPSG = 欧洲石油测量组织维护的坐标系编号数据库，epsg.org）：

| EPSG | 名称 | 坐标形式 | 典型用途 |
|------|------|---------|---------|
| 4326 | WGS84 地理 2D | 经度、纬度（度） | GNSS 原始输出、Web 地图 |
| 4979 | WGS84 地理 3D | 经度、纬度、**椭球高** (度/m) | 带 高程的 GNSS 输出 |
| 4978 | WGS84 地心直角（**ECEF**） | X、Y、Z（米） | 卫星轨道、惯导解算 |
| 4490 | CGCS2000 地理 2D | 经度、纬度（度） | 国内测绘法定成果 |
| 4547 | CGCS2000 / 3度带 高斯-克吕格 中央经线 114°E | 北、东（米，假东 500000） | 国内工程测量（适用 112.5°–115.5°E） |
| 326xx / 327xx | UTM（WGS84，北/南半球） | 东、北（米） | 国际通用米制平面 |
| 3857 | Web Mercator | 米（有纬度变形） | 在线地图瓦片 |
| — | GCJ-02 / BD-09 | 经纬度加偏移 | 国内地图加密（**非** EPSG 标准） |

**高斯-克吕格投影**（横轴墨卡托的我国版本）：按经度分带，每带各自展开成
平面直角坐标。3 度带中央经线 $L_0 = 3n$（n 为带号），6 度带 $L_0 = 6n - 3$。
EPSG:4547 是"带号截断版"（EPSG:4526 zone 38 去掉带号前缀），假东 500000 m
避免坐标出现负数。**经典陷阱**：EPSG 官方轴序是 (northing, easting)，
而多数软件默认 (east, north)——轴序错误是投影坐标混用的高发原因。

**ECEF 定义**：原点在地球质心，X 轴指向本初子午线与赤道交点，
Z 轴指向协议北极（CTP），Y 轴右手法则补全。

**经纬高 → ECEF 闭式公式**（阶段 5 `GeodeticToECEF` 的实现依据）：

$$
N = \frac{a}{\sqrt{1 - e^2 \sin^2\varphi}}, \qquad
\begin{cases}
X = (N + h)\cos\varphi\cos\lambda \\
Y = (N + h)\cos\varphi\sin\lambda \\
Z = \left(N(1 - e^2) + h\right)\sin\varphi
\end{cases}
$$

其中 $e^2 = 2f - f^2$（第一偏心率平方），$N$ 是卯酉圈曲率半径。
反算（ECEF → 经纬高）用 Bowring 迭代或闭式解，GeographicLib 已实现，
自实现时用它对照。

**高程的两个概念**（量测系统必区分）：椭球高 h（相对参考椭球面，
GNSS 直接输出）与正高 H（相对大地水准面，即"海拔"），两者差
似大地水准面差距 ξ（我国境内约 −10 ~ +40 m）。**厘米级三维量测的
高程验收必须写清用的是哪个高**。

### 6.2 导航层：ENU 与 NED 局部切平面

GNSS 输出的经纬度是角度，不能直接做米制几何运算；ECEF 数值又大且
各轴含义不直观。工程做法：在测区选一个原点（φ₀, λ₀, h₀），
把 ECEF 转**局部切平面**——该点与地球相切的平面坐标系：

| 坐标系 | 轴定义 | 手性 | 使用领域 |
|--------|--------|------|---------|
| **ENU** | X 东、Y 北、Z 天（Up） | 右手 | ROS/SLAM/多数地面机器人 |
| **NED** | X 北、Y 东、Z 地（Down） | 右手 | 航空、INS、PX4/ArduPilot |

**ECEF → ENU**（原点 φ₀, λ₀）三步：① ECEF 平移差
$d = P_{ecef} - P_{origin}$；② 用原点的纬经度构造旋转：

$$
\begin{bmatrix} E \\ N \\ U \end{bmatrix} =
\begin{bmatrix}
-\sin\lambda_0 & \cos\lambda_0 & 0 \\
-\sin\varphi_0\cos\lambda_0 & -\sin\varphi_0\sin\lambda_0 & \cos\varphi_0 \\
\cos\varphi_0\cos\lambda_0 & \cos\varphi_0\sin\lambda_0 & \sin\varphi_0
\end{bmatrix}
\begin{bmatrix} d_x \\ d_y \\ d_z \end{bmatrix}
$$

③ ENU ↔ NED 只是轴重排（固定置换矩阵，det = +1）：

$$
\begin{bmatrix} N \\ E \\ D \end{bmatrix} =
\begin{bmatrix} 0 & 1 & 0 \\ 1 & 0 & 0 \\ 0 & 0 & -1 \end{bmatrix}
\begin{bmatrix} E \\ N \\ U \end{bmatrix}
$$

**本项目约定**：世界系用 ENU（Z 向上与 LiDAR 系一致，减少一层
上下颠倒的心智负担）；接触 Boreas/航空数据时再适配 NED。

### 6.3 姿态角：yaw / pitch / roll 的两套约定

欧拉角必须依附于"参考水平系 + 机体系"才有定义。两套主流组合：

| 组合 | 水平系 | 机体系 | yaw（航向）定义 | roll/pitch 正方向 |
|------|--------|--------|----------------|------------------|
| 航空/INS | NED | FRD（前右下） | 从**北**起**顺时针**（罗盘航向） | roll 右倾正、pitch 抬头正 |
| ROS/数学 | ENU | FLU（前左上） | 从 X 轴（东）起**逆时针**（数学角） | 同 ZYX 公式 |

**换算陷阱**：航向角 heading 与数学 yaw 差一个 90° 与符号——

$$
\psi_{\text{math}} = 90^\circ - \text{heading}
$$

KITTI OXTS 的 yaw 字段是**罗盘航向**（北起顺时针，度），直接当数学
yaw 用会整体转 90° 并镜像——阶段 5 处理 OXTS 位姿时的必查项。

**与第 2.3 节的关系**：无论 NED-FRD 还是 ENU-FLU，机体到水平系的
姿态矩阵都是 ZYX 形式 $R = R_z(\psi)R_y(\theta)R_x(\phi)$，
差别只在各轴的物理指向与角度正负——又一次印证"先定约定再写码"。

**示意图**（三视图看航空惯例，对比机器人惯例）：

![ZYX 欧拉角两套约定示意图](assets/zyx_attitude_frames.svg)

**"ZYX 内旋"与"轴指向"是两个独立约定，务必分开理解**：

1. ZYX 内旋只规定**顺序**：先绕机体 Z 轴转 yaw，再绕新的机体 Y 轴转
   pitch，最后绕新的机体 X 轴转 roll（"内旋"= 每次都绕刚转完的自身轴）。
   它本身不回答"x 朝前还是朝上"。
2. **航空惯例**把机体轴定为 FRD（x 前、y 右、z 下）——此时机体 Z 轴
   **指向地面**，所以"绕 Z 正转"从天上往下看是**顺时针**，恰好等于
   罗盘航向（北起顺时针）。这就是表格中 yaw 定义"从北顺时针"的来源：
   不是人为规定的巧合，而是 Z↓ 与顺时针的几何必然。
3. pitch 正 = 抬头与 $R_y$ 标准公式不矛盾：合成矩阵 $R = R_{nav,body}$
   把机体坐标变换到导航系，机体 X 轴（机头）在导航系下的方向是 R 的
   **第一列** $[c\psi c\theta,\ s\psi c\theta,\ -s\theta]^T$——pitch
   $\theta > 0$ 时 Down 分量为 $-\sin\theta < 0$，即机头向上。
   roll 同理：机体 Y 轴（右翼）的 Down 分量是 $+\sin\varphi > 0$，
   正 roll = 右翼下沉。
4. **机器人惯例**配套 ENU + FLU（z 上）——机体 Z 轴指向天，正 yaw
   从上往下看是**逆时针**，且从东（X 轴）起算，于是
   heading = 90° − yaw。两套约定的 ZYX 矩阵结构完全相同，
   唯一的差别是轴的物理指向带来的角度含义翻转。

### 6.4 机体坐标系与传感器坐标系

| 坐标系 | 轴定义 | 使用者 | 配套水平系 |
|--------|--------|--------|-----------|
| FRD 机体 | X 前、Y 右、Z 下 | 航空惯导、PX4、KITTI IMU | NED |
| FLU 机体 | X 前、Y 左、Z 上 | ROS `base_link`、KITTI Velodyne | ENU |
| OpenCV 相机 | X 右、Y 下、Z 前（光轴） | OpenCV、KITTI 相机、ROS `optical` | — |
| OpenGL 相机 | X 右、Y 上、Z **后** | 图形渲染（看 −Z） | — |
| 像素系 | u 右、v 下，原点左上 | 图像处理 | — |

**相机系与机体系的固定旋转**（光学系 → FLU 机体，手眼标定前的先验）：
机体"前"= 光学 +Z、"左"= 光学 −X、"上"= 光学 −Y：

$$
R_{body}^{optical} = \begin{bmatrix} 0 & 0 & 1 \\ -1 & 0 & 0 \\ 0 & -1 & 0 \end{bmatrix}
$$

**KITTI 的实际链路**（阶段 1/5/7 全要用）：

- Velodyne 系：X 前、Y 左、Z 上（与 FLU 一致）；
- 相机系：X 右、Y 下、Z 前（OpenCV）；
- IMU/OXTS 系：X 前、Y 右、Z 下（FRD），yaw 为罗盘航向；
- 位姿链：`T_w_imu`（OXTS 经纬高 + RPY 解算）→ `T_w_lidar = T_w_imu · T_imu_lidar`
  （calib 的 `Tr_imu_to_velo` 取逆）→ `T_w_cam = T_w_lidar · T_lidar_cam`。
  下标相消规则在第 4 节已锁死，这里就是实战。

### 6.5 全链路速查图

$$
\text{pixel} \xrightarrow{K^{-1}} \text{camera}
\xrightarrow{T_{body,cam}} \text{body(FLU)}
\xrightarrow{R_{zyx}(\psi,\theta,\phi)} \text{ENU}
\xrightarrow{R_{ECEF\leftarrow ENU}^{-1} + P_0} \text{ECEF}
\xrightarrow{\text{Bowring}} \text{lon/lat/h}
$$

每个箭头都是一个 `T_dst_src`；哪个矩阵属于哪个时间戳，比矩阵本身更容易错。

### 6.6 对本项目的工程落点

1. 阶段 5 实现 `GeodeticToECEF`（6.1 公式）与 `ECEFToENU`（6.2 公式），
   用 GeographicLib 对照验证；
2. `config/sensor.yaml` 已记录本项目选择：ENU 世界系 + FLU 机体 +
   OpenCV 相机系；后续新增传感器先在此登记轴定义再写代码；
3. OXTS 航向角换算（6.3）在读取 KITTI 姿态前必须完成并写注释。

---

## 7. 在本项目中的落点（理论 → 后续阶段的映射）

| 公式 | 使用位置 | 阶段 |
|------|---------|------|
| `R_{k+1} = R_k · Exp(ω_k Δt)` | IMU 陀螺仪姿态传播（README 第 8 节公式） | 5 |
| `T ← T · Exp(ξ^)` 增量更新 | ICP / Point-to-Plane ICP 的迭代求解 | 3 |
| 左乘扰动雅可比 `−R·δφ^` | Ceres 自动/解析雅可比、局部参数化 | 6 |
| `Log(T_est⁻¹ T_ref)` | 轨迹 ATE/RPE 评价 | 9 |
| `Exp/Log` 往返一致性 | 我们单元测试的推广方向（本次尚未实现，见下节） | — |

**为什么 IMU 传播必须用 Exp 而不是欧拉角积分**：角速度向量 ωΔt 沿
流形切空间，Exp 把它映射回流形——一步到位且无万向锁。用欧拉角积分
在大角速度场景会引入顺序相关的伪误差。

---

## 8. 实现建议与下一步练习

`SE3` 类当前实现了表示与代数，Exp/Log 属于阶段 3（ICP 增量）前的必补项。
建议练习（每个都配单元测试）：

1. `so3Exp(phi)`：罗德里格斯公式，处理 θ→0（泰勒分支）与 θ→π；
2. `so3Log(R)`：迹公式 + 反对称提取，两个退化分支；
3. **往返测试**：随机 1000 组 φ，`Log(Exp(φ)) ≈ φ`（θ<π 内），
   统计最大误差——这正是"设计实验"方法论的第一课；
4. 推广到 `se3Exp/se3Log`（阶段 3 前完成即可）；
5. 验证 BCH 一阶项：对两个小旋转向量 φ₁、φ₂，比较
   `Log(Exp(φ₁)Exp(φ₂))` 与 `φ₁+φ₂` 的差随角度的增大速度（二阶）。

## 9. 面试常见追问清单

1. SO(3) 为什么有 3 个自由度？如何从 9 个矩阵元素约束出来？
   （正交 6 条 + det 归一 1 条）
2. 四元数 q 和 −q 表示同一旋转，工程上怎么比较两个旋转相等？
   （|dot| ≈ 1）
3. 为什么旋转向量相加不等于旋转矩阵相乘？误差是几阶？
   （BCH 二阶项，小角度下可忽略）
4. 万向锁发生的数学根源？四元数为什么没有？
   （欧拉角参数化的坐标奇点 vs 四元数双覆盖无奇点）
5. IMU 姿态传播为什么用 Exp 而不是积分欧拉角？
6. Log 映射在 θ=π 附近为什么病态？怎么处理？
7. 主动/被动旋转的区别？你的项目用的是哪种？
8. `T.inverse()` 的平移为什么是 −Rᵀt？
9. EPSG:4326、4979、4978 有什么区别？GNSS 输出应该选哪个？
   （2D 经纬 / 3D 含椭球高 / 地心直角）
10. ENU 和 NED 怎么互转？为什么航空用 NED、地面机器人多用 ENU？
    （轴重排 + 手性；NED 的 Z 向下与"高度增加为负"的习惯）
11. heading 和数学 yaw 的关系？把 KITTI OXTS 的 yaw 直接当数学角用会怎样？
    （差 90° 且镜像）
12. RTK 输出的椭球高和工程上的海拔高差多少？量测验收该怎么写？
    （似大地水准面差距 ξ，可达数十米，必须声明高程基准）
13. EPSG:4547 和 EPSG:4526 的区别？为什么投影坐标不会是负数？
    （带号截断版 vs 完整带号版；假东 500000）
14. 相机光学系（Z 前）到机体系（Z 上）的固定旋转是什么？为什么 ROS
    把相机拆成 `camera_link` 和 `camera_optical_frame` 两个 frame？
15. 李括号的物理含义？so(3) 的李括号对应什么运算？（叉积）
16. 伴随表示 Ad 做什么用的？$\operatorname{Exp}(\phi)R = R\operatorname{Exp}(R^T\phi)$
    说明什么？（旋转向量跨坐标系搬运）
17. 左雅可比和右雅可比的区别？什么时候用哪个？（左扰动 vs 右扰动参数化）
18. 为什么位姿协方差不能定义在旋转矩阵 9 个元素上？
    （破坏正交约束，须定义在 6 维切空间）
19. 四元数双覆盖的拓扑根源？为什么 slerp 没有奇点？
    （SO(3) 基本群 Z₂ 不单连通；S³ 单连通）
20. ZYX 内旋与 FRD 机体的 yaw 为什么恰好是顺时针罗盘航向？
    （机体 Z 轴指向地面，绕 Z 正转从上看顺时针——不是巧合是几何）
21. "ZYX 内旋"本身决定机体系轴指向吗？ENU+FLU 下还能用 ZYX 公式吗？
    （否；能，矩阵结构相同，角度含义随轴指向翻转）

## 10. 参考资料

- Barfoot, *State Estimation for Robotics*，第 2 章（李群视角最严谨）
- 高翔、张涛，《视觉 SLAM 十四讲》第 3、4 讲（中文入门首选）
- Sophus 库源码（`so3.cpp` 的数值实现，θ 退化分支教科书级）
- Ethan Eade, *Lie Groups for 2D and 3D Transformations*（推导简明）
- EPSG 官方数据库：https://epsg.org（4326/4978/4979/4490/4547 的权威定义）
- GeographicLib 文档（GeodeticToECEF/ECEFToENU 的参考实现与精度说明）
- KITTI Raw devkit README（Tr_velo_to_cam / Tr_imu_to_velo 与 OXTS 字段说明）
- ROS REP-103 / REP-105（FLU 机体与 ENU 世界系的社区标准）
- Joan Solà, *Quaternion kinematics for the error-state Kalman filter*（左右雅可比、
  流形扰动模型与 IMU 预积分的最完整推导）

---

*最后更新：阶段 0 完成时（2026-12-06），第 6 章坐标系百科为补充章节。
配套代码见 tests/test_se3.cpp，16 项断言全部通过。*
