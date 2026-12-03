# RTK / IMU / LiDAR / Camera 多传感器融合三维重建与空间量测系统

## 1. 项目定位

**项目目标：** 在已有 RTK/IMU
辅助摄影测量、相机标定、空中三角测量和单点三维量测经验的基础上，增加
LiDAR 几何约束，逐步实现多传感器位姿估计、全局点云地图构建、Camera-LiDAR
融合和图像单点三维量测。

**项目英文名称：** Multi-Sensor Fusion for Georeferenced 3D
Reconstruction and Measurement

### 1.1 最终系统能力

-   读取并处理 LiDAR、Camera、IMU、GNSS/RTK 数据。
-   完成传感器坐标系转换、时间戳关联和必要的点云去畸变。
-   实现点云预处理、几何特征提取、ICP / Point-to-Plane ICP / GICP。
-   利用多帧 LiDAR 数据构建局部地图和全局地图。
-   将 GNSS 位置先验、IMU 姿态/运动先验与 LiDAR 几何约束结合。
-   实现 Camera-LiDAR 外参投影、彩色点云。
-   实现图像像素射线与 LiDAR 局部表面求交，输出三维坐标。
-   使用独立参考轨迹、控制点或参考地图评价位姿、点云和单点量测精度。

### 1.2 推荐技术栈

  模块            技术
  --------------- ----------------------------------
  开发语言        C++17
  构建            CMake
  点云处理        PCL
  矩阵与几何      Eigen
  图像处理        OpenCV
  非线性优化      Ceres
  GNSS 坐标转换   GeographicLib
  可视化          PCL Visualizer / Open3D，后期 Qt
  单元测试        GoogleTest（可选）
  版本管理        Git

第一版以 C++17 + PCL + Eigen + OpenCV + Ceres 为主。暂时不同时引入
GTSAM；完成局部优化后，再研究因子图和滑动窗口。

------------------------------------------------------------------------

## 2. 总体阶段计划

建议按顺序推进，不要一开始直接复现完整 FAST-LIO2 或 FAST-LIVO2。

  --------------------------------------------------------------------------------------------------
  阶段          主要目标                        预计投入 优先级        阶段交付物
  ------------- ---------------------- ----------------- ------------- -----------------------------
  0             工程框架与数据准备               2--3 天 必须          可编译工程、基础测试程序

  1             LiDAR                            3--4 天 必须          BIN 转 PCD、坐标变换和投影
                数据读取与坐标变换                                     

  2             点云预处理与几何特征             4--5 天 必须          降采样、滤波、KD-Tree、法向

  3             ICP / Point-to-Plane             5--7 天 必须          两帧点云配准程序
                ICP / GICP                                             

  4             多帧点云地图构建                 3--5 天 必须          连续帧地图和轨迹

  5             GNSS / IMU 数据处理              5--7 天 必须          ENU 轨迹、IMU 姿态传播

  6             LiDAR + GNSS/IMU                 5--7 天 核心          Ceres 局部位姿优化
                位姿融合                                               

  7             Camera-LiDAR 联合投影            4--5 天 核心          投影图和彩色点云

  8             图像单点三维量测                 4--6 天 核心          像素点击到三维坐标

  9             联合优化与精度验证               1--2 周 进阶          融合优化和实验报告
  --------------------------------------------------------------------------------------------------

时间为初步估计，实际取决于每天投入时间、数据适配难度和调试情况。完整 IMU
预积分、滑动窗口及紧耦合系统可能需要额外时间。

------------------------------------------------------------------------

## 3. 阶段 0：工程框架与数据准备

### 目标

建立可持续扩展的 C++ 工程，统一依赖、坐标系约定、数据结构和测试方式。

### 主要任务

1.  配置 C++17、CMake、PCL、Eigen、OpenCV。
2.  创建统一工程目录。
3.  确定坐标系命名和变换矩阵方向约定。
4.  准备 KITTI Raw 数据，检查数据目录、时间戳和标定文件。
5.  建立最小单元测试和日志输出。

### 推荐目录结构

``` text
MultiSensorFusion/
├── CMakeLists.txt
├── config/
│   ├── sensor.yaml
│   └── calibration.yaml
├── data/
│   ├── kitti/
│   └── results/
├── include/
│   ├── common/
│   ├── lidar/
│   ├── imu/
│   ├── gnss/
│   ├── camera/
│   ├── fusion/
│   └── evaluation/
├── src/
│   ├── common/
│   ├── lidar/
│   ├── imu/
│   ├── gnss/
│   ├── camera/
│   ├── fusion/
│   └── evaluation/
├── apps/
└── tests/
```

### 代码目标

  程序 / 模块     功能
  --------------- ------------------------------
  `test_eigen`    矩阵、向量、四元数基础测试
  `test_se3`      SE(3) 变换、逆变换和组合测试
  `test_pcl`      PCD 读取与显示
  `test_opencv`   图像读取与显示
  `test_ceres`    简单非线性最小二乘测试
  `SE3`           统一封装旋转、平移和坐标变换

### 理论学习

-   旋转矩阵、四元数、欧拉角。
-   齐次坐标和变换矩阵。
-   SO(3)、SE(3) 的基本概念。
-   主动旋转与被动旋转。
-   左乘、右乘和变换方向。
-   旋转组合、逆变换。

统一约定示例：

\[ P_A=T_A\^B P_B \]

表示将 B 坐标系下的点转换到 A 坐标系。

### 阶段验收

-   工程能够稳定编译。
-   自己实现 `SE3` 类。
-   点经过变换和逆变换后能够恢复。
-   旋转矩阵正交性、行列式等基本性质通过测试。
-   配置文件中明确记录传感器坐标系和外参方向。

------------------------------------------------------------------------

## 4. 阶段 1：LiDAR 数据读取与坐标变换

### 目标

读取原始 LiDAR 数据，正确解析点坐标和强度，并完成 LiDAR、Camera
等坐标系之间的转换。

### 数据来源

-   KITTI Raw：<https://www.cvlibs.net/datasets/kitti/raw_data.php>
-   pykitti：<https://github.com/utiasASRL/pykitti>

优先使用 KITTI Velodyne `.bin` 文件。典型点数据包含 `x, y, z, intensity`
四个 float。

### 主要任务

1.  解析 KITTI Velodyne BIN 文件。
2.  将点云保存为 PCD。
3.  统计点数、XYZ 范围、强度范围。
4.  读取 KITTI 标定文件。
5.  实现 LiDAR 到 Camera 的坐标变换。
6.  将 LiDAR 点投影到图像，初步检查外参方向是否正确。

### 代码目标

``` cpp
class LidarReader {
public:
    bool LoadBin(
        const std::string& filename,
        pcl::PointCloud<pcl::PointXYZI>::Ptr cloud);
};

class CoordinateTransform {
public:
    Eigen::Vector3d TransformPoint(
        const Eigen::Vector3d& point,
        const Eigen::Matrix4d& T);
};
```

建议程序：

``` text
lidar_reader
bin_to_pcd
lidar_to_camera
```

### 理论学习

-   LiDAR 坐标系、Camera 坐标系和车辆坐标系。
-   外参矩阵的方向。
-   变换矩阵的组合与求逆。
-   Camera 内参投影模型。
-   点在相机后方、图像边界外时的处理。

投影关系：

\[ `\lambda`{=tex}
```{=tex}
\begin{bmatrix}
u\\v\\1
\end{bmatrix}
```
= K T_C\^L
```{=tex}
\begin{bmatrix}
X_L\\Y_L\\Z_L\\1
\end{bmatrix}
```
\]

### 阶段验收

-   成功读取连续 KITTI BIN 文件。
-   输出 PCD 并可视化。
-   能够将点云转换到 Camera 坐标系。
-   能够将有效 LiDAR 点投影到图像。
-   通过投影结果检查标定参数和坐标变换方向。

------------------------------------------------------------------------

## 5. 阶段 2：点云预处理与几何特征提取

### 目标

掌握点云常用预处理和局部几何分析，为后续点云配准准备稳定输入。

### 主要任务

  -----------------------------------------------------------------------------
  算法                    作用                    PCL 模块
  ----------------------- ----------------------- -----------------------------
  Voxel Grid              体素降采样              `VoxelGrid`

  PassThrough             按坐标范围裁剪          `PassThrough`

  Statistical Outlier     统计离群点去除          `StatisticalOutlierRemoval`
  Removal                                         

  Radius Outlier Removal  半径邻域离群点去除      `RadiusOutlierRemoval`

  KD-Tree                 邻域搜索                `KdTreeFLANN`

  Normal Estimation       局部法向估计            `NormalEstimation`

  Region Growing          区域生长分割            `RegionGrowing`
  -----------------------------------------------------------------------------

优先完成 Voxel Grid、KD-Tree 和法向估计，再扩展其他算法。

### 代码目标

``` cpp
class LidarPreprocessor {
public:
    void VoxelDownsample(...);
    void RemoveOutliers(...);
    void CropPointCloud(...);
    void EstimateNormals(...);
};
```

建议程序：

``` text
lidar_preprocess
normal_visualizer
```

### 理论学习

-   Voxel Grid 体素划分和质心计算。
-   KD-Tree 的近邻搜索原理。
-   PCA 和协方差矩阵。
-   特征值、特征向量与局部几何形状。
-   邻域半径 / 邻居数量对法向估计的影响。
-   离群点去除的误删风险。

局部协方差矩阵：

\[
C=`\frac{1}{N}`{=tex}`\sum`{=tex}\_{i=1}^{N}(p_i-`\bar `{=tex}p)(p_i-`\bar `{=tex}p)^T
\]

最小特征值对应的特征向量可作为局部平面法向的估计。

### 阶段验收

-   对同一帧点云执行不同预处理。
-   输出处理前后点数、耗时和可视化结果。
-   显示法向量。
-   比较不同邻域参数对法向估计的影响。
-   保存一组可复现的配置和结果。

------------------------------------------------------------------------

## 6. 阶段 3：ICP / Point-to-Plane ICP / GICP

### 目标

实现两帧点云之间的相对位姿估计，理解点云配准的误差模型和优化过程。

### 参考项目

-   PCL：<https://github.com/PointCloudLibrary/pcl>
-   fast_gicp：<https://github.com/koide3/fast_gicp>
-   FAST-LIO：<https://github.com/hku-mars/FAST_LIO>

### 3.1 Point-to-Point ICP

优化目标：

\[ `\min`{=tex}\_{R,t}`\sum`{=tex}\_i\|Rp_i+t-q_i\|\^2 \]

实现步骤：

1.  建立源点云和目标点云。
2.  使用 KD-Tree 搜索最近邻。
3.  建立对应点对。
4.  根据距离阈值剔除错误匹配。
5.  使用 SVD 求解旋转和平移。
6.  更新变换并迭代。
7.  根据误差变化和迭代次数判断收敛。

### 3.2 Point-to-Plane ICP

优化目标：

\[ E(R,t)=`\sum`{=tex}\_i\[n_i\^T(Rp_i+t-q_i)\]\^2 \]

重点研究：

-   点到点与点到面误差的区别。
-   SE(3) 位姿增量。
-   Gauss-Newton 优化。
-   雅可比矩阵和 Hessian 矩阵。
-   法向量误差。
-   几何退化和收敛范围。

### 3.3 GICP

研究局部协方差如何参与匹配误差，理解 GICP
如何利用源点云和目标点云的局部几何分布。

### 代码目标

``` cpp
class ICP {
public:
    bool Align(
        const PointCloud::Ptr& source,
        const PointCloud::Ptr& target,
        Eigen::Matrix4d& T);
};
```

建议程序：

``` text
lidar_icp
lidar_point_to_plane
lidar_gicp
registration_compare
```

### 阶段验收

-   两帧点云能够完成配准。
-   输出相对位姿和配准残差。
-   显示配准前后的点云。
-   对比 Point-to-Point、Point-to-Plane 和 GICP。
-   改变初始位姿，测试收敛范围。
-   使用长走廊、大平面等场景研究几何退化。

------------------------------------------------------------------------

## 7. 阶段 4：多帧点云地图构建

### 目标

从两帧点云配准扩展到连续多帧地图，理解里程计累计和局部地图维护。

### 主要任务

1.  连续读取 LiDAR 帧。
2.  完成相邻帧配准。
3.  累计相对位姿。
4.  将每帧点云变换到世界坐标系。
5.  融合多帧点云。
6.  使用降采样维护地图规模。
7.  输出轨迹和全局点云地图。

位姿累计示意：

\[ T_W^{L_k}=T_W^{L\_{k-1}}T\_{L\_{k-1}}\^{L_k} \]

实际实现时必须统一变换方向和矩阵乘法约定。

### 代码目标

``` cpp
class LidarMapping {
public:
    void AddFrame(
        const PointCloud::Ptr& cloud,
        const Eigen::Matrix4d& T_world_lidar);

    void UpdateLocalMap();
    void SaveGlobalMap(const std::string& path);
};
```

建议程序：

``` text
lidar_mapping
trajectory_viewer
```

### 理论学习

-   Scan-to-Scan。
-   Scan-to-Map。
-   位姿累计和漂移。
-   局部地图与全局地图。
-   地图降采样和空间索引。
-   回环检测的基本思想。

### 阶段验收

-   使用 KITTI 连续帧构建道路点云地图。
-   输出车辆轨迹。
-   能够显示局部地图和全局地图。
-   观察累计误差随序列长度的变化。
-   记录配准失败、误匹配和地图重影案例。

第一版不要求达到成熟 SLAM 系统的精度，重点是完整跑通数据和地图构建流程。

------------------------------------------------------------------------

## 8. 阶段 5：GNSS / IMU 数据处理

### 目标

将原有 RTK/IMU 摄影测量经验迁移到 LiDAR 系统，建立统一的 GNSS、IMU 和
LiDAR 位姿数据接口。

### 推荐数据

-   KITTI Raw：<https://www.cvlibs.net/datasets/kitti/raw_data.php>
-   Boreas：<https://www.boreas.utias.utoronto.ca/>
-   pyboreas：<https://github.com/utiasASRL/pyboreas>

### GNSS 任务

1.  读取经纬度、高程和时间戳。
2.  经纬度高程转换为 ECEF。
3.  ECEF 转换为 ENU。
4.  GNSS 轨迹可视化。
5.  GNSS 与 LiDAR 时间戳关联。
6.  分析位置先验误差和协方差。

### IMU 任务

第一步：

-   读取角速度和加速度。
-   实现角速度积分。
-   实现姿态更新。
-   检查姿态连续性。

第二步：

-   建立陀螺仪和加速度计 Bias。
-   研究重力补偿。
-   研究速度和位置传播。
-   研究 IMU 噪声模型和协方差传播。
-   实现 IMU 预积分。

姿态更新的简化表达：

\[
R\_{k+1}=R_k`\operatorname{Exp}`{=tex}(`\omega`{=tex}\_k`\Delta `{=tex}t)
\]

### 代码目标

``` cpp
class GnssProcessor {
public:
    Eigen::Vector3d GeodeticToECEF(...);
    Eigen::Vector3d ECEFToENU(...);
};

class ImuProcessor {
public:
    Eigen::Quaterniond IntegrateGyro(...);
    void PropagateState(...);
};
```

建议程序：

``` text
gnss_processor
imu_processor
trajectory_compare
```

### 理论学习

-   WGS84。
-   ECEF、ENU、NED。
-   IMU 测量模型。
-   陀螺仪和加速度计 Bias。
-   重力补偿。
-   SO(3) 姿态积分。
-   IMU 预积分。
-   协方差传播。

### 阶段验收

-   GNSS 轨迹转换到 ENU。
-   IMU 姿态能够连续传播。
-   GNSS/IMU 位姿能够显示在点云地图中。
-   能够比较 GNSS 轨迹与 LiDAR 轨迹。
-   明确数据集提供的是普通 GPS、GNSS/INS 还是测绘级
    RTK，避免将不同精度等级混为一谈。

------------------------------------------------------------------------

## 9. 阶段 6：LiDAR + GNSS/IMU 位姿融合

### 目标

利用 GNSS/IMU 先验改善 LiDAR 配准的初始化和全局约束，使用 Ceres
实现局部位姿优化。

第一版先做局部位姿优化，不直接实现完整紧耦合 LIO。

### 优化目标

\[
E=E\_{`\text{LiDAR}`{=tex}}+E\_{`\text{GNSS}`{=tex}}+E\_{`\text{IMU}`{=tex}}
\]

GNSS 位置残差：

\[ E\_{`\text{GNSS}`{=tex}}= (p-p\_{`\text{GNSS}`{=tex}})\^T
`\Sigma`{=tex}*p\^{-1} (p-p*{`\text{GNSS}`{=tex}}) \]

IMU 姿态残差：

\[ E\_{`\text{IMU}`{=tex}}= r_R\^T`\Sigma`{=tex}\_R\^{-1}r_R \]

其中：

\[ r_R=`\operatorname{Log}`{=tex}(R\_{`\text{IMU}`{=tex}}\^TR) \]

LiDAR 点到面残差：

\[ E\_{`\text{LiDAR}`{=tex}}= `\sum`{=tex}\_i`\rho`{=tex}`\left`{=tex}(
`\frac{[n_i^T(Rp_i+t-q_i)]^2}{\sigma_i^2}`{=tex} `\right`{=tex}) \]

### 代码目标

``` cpp
class LidarGnssImuOptimizer {
public:
    bool Optimize(
        const Pose& initial_pose,
        const GnssMeasurement& gnss,
        const ImuMeasurement& imu,
        const PointCloud::Ptr& source,
        const PointCloud::Ptr& target,
        Pose& optimized_pose);
};
```

实现内容：

1.  设计统一位姿参数块。
2.  实现 GNSS 位置残差。
3.  实现 IMU 姿态残差。
4.  实现 LiDAR 点到面残差。
5.  设置协方差和信息矩阵。
6.  配置鲁棒核函数。
7.  使用 Ceres 完成局部优化。
8.  输出优化前后的位姿和残差。

### 消融实验

  实验   约束
  ------ -----------------------
  A      纯 LiDAR ICP
  B      LiDAR + GNSS 位置先验
  C      LiDAR + IMU 姿态先验
  D      LiDAR + GNSS + IMU

### 理论学习

-   加权最小二乘。
-   协方差与信息矩阵。
-   鲁棒核函数。
-   Ceres CostFunction。
-   AutoDiff / NumericDiff。
-   Gauss-Newton / Levenberg-Marquardt。
-   位姿参数化和局部参数化。
-   不同传感器观测冲突时的处理。

### 阶段验收

-   四组实验均能运行。
-   输出各组位姿误差和优化残差。
-   解释 GNSS 对全局位置的作用。
-   解释 IMU 对姿态和初始化的作用。
-   解释 LiDAR 几何约束的作用和退化场景。
-   不把参与优化的 GNSS 观测直接当作独立真值评价结果。

------------------------------------------------------------------------

## 10. 阶段 7：Camera-LiDAR 联合投影

### 目标

将摄影测量中的相机模型和 LiDAR
三维几何关联起来，完成点云投影和彩色点云。

### 主要任务

1.  读取 Camera 内参。
2.  读取 Camera-LiDAR 外参。
3.  将 LiDAR 点转换到 Camera 坐标系。
4.  投影到图像平面。
5.  剔除相机后方点和图像范围外点。
6.  处理遮挡和深度可见性。
7.  为点云赋予 RGB 颜色。

投影关系：

\[ `\lambda`{=tex}
```{=tex}
\begin{bmatrix}
u\\v\\1
\end{bmatrix}
```
= K T_C\^L
```{=tex}
\begin{bmatrix}
X_L\\Y_L\\Z_L\\1
\end{bmatrix}
```
\]

### 代码目标

``` cpp
class CameraLidarProjector {
public:
    Eigen::Vector2d ProjectLidarToImage(
        const Eigen::Vector3d& point_lidar);

    void ColorizePointCloud(
        const PointCloud::Ptr& cloud,
        const cv::Mat& image);
};
```

建议程序：

``` text
camera_lidar_projection
colorize_pointcloud
```

### 理论学习

-   针孔相机模型。
-   畸变校正。
-   Camera-LiDAR 外参。
-   多坐标系变换链。
-   深度遮挡与可见性。
-   时间同步误差对投影的影响。

### 阶段验收

-   LiDAR 点能够正确投影到图像。
-   投影结果与物体边缘基本对应。
-   生成彩色点云。
-   分析外参误差、时间偏移对投影的影响。

------------------------------------------------------------------------

## 11. 阶段 8：图像单点三维量测

### 目标

将原有多视图三角化单点量测升级为 LiDAR 辅助的图像单点三维量测。

### 核心流程

1.  用户在图像上点击像素。
2.  根据相机内参和畸变模型生成相机射线。
3.  将射线转换到世界坐标系。
4.  在射线附近搜索 LiDAR 点。
5.  使用局部邻域 PCA 拟合表面平面。
6.  计算射线与平面的交点。
7.  输出三维坐标和量测质量信息。

像素反投影：

\[ d_C=`\operatorname{Normalize}`{=tex} `\left`{=tex}( K\^{-1}
```{=tex}
\begin{bmatrix}
u\\v\\1
\end{bmatrix}
```
`\right`{=tex}) \]

转换到世界坐标系：

\[ O_W=t_C^W,`\qquad `{=tex}d_W=R_C^W d_C \]

射线：

\[ P_W(`\lambda`{=tex})=O_W+`\lambda `{=tex}d_W \]

局部平面：

\[ n\^T(P-P_0)=0 \]

求交：

\[ `\lambda`{=tex}= `\frac{n^T(P_0-O_W)}{n^Td_W}`{=tex} \]

最终交点：

\[ P_W=O_W+`\lambda `{=tex}d_W \]

### 代码目标

``` cpp
class ImagePointMeasurement {
public:
    bool PixelToRay(
        const cv::Point2d& pixel,
        const CameraModel& camera,
        Ray& ray);

    bool FitLocalPlane(
        const PointCloud::Ptr& cloud,
        const Ray& ray,
        Plane& plane);

    bool IntersectRayPlane(
        const Ray& ray,
        const Plane& plane,
        Eigen::Vector3d& point);
};
```

### 必须处理的异常情况

-   射线与平面近似平行。
-   邻域点数量不足。
-   局部平面拟合残差过大。
-   点云和图像不同步。
-   动态物体。
-   前后景遮挡。
-   玻璃、植被、反光表面等不可靠 LiDAR 回波。
-   相机畸变和外参误差。

不能简单地把距离射线最近的 LiDAR
点当作量测结果。应使用局部邻域拟合，并根据平面残差、邻域分布和可见性判断结果是否可靠。

### 阶段验收

-   能够在图像上点击目标点。
-   显示相机射线和局部拟合平面。
-   在三维点云中显示交点。
-   输出 ENU / ECEF 三维坐标。
-   输出局部拟合残差和量测质量标志。
-   使用独立控制点统计 X、Y、Z 和三维误差。

------------------------------------------------------------------------

## 12. 阶段 9：联合优化与精度验证

### 目标

将视觉重投影、LiDAR 几何、GNSS 和 IMU
约束整合到局部优化框架，完成系统级精度评价。

### 联合优化模型

\[ E= E\_{`\text{visual}`{=tex}}+ E\_{`\text{LiDAR}`{=tex}}+
E\_{`\text{GNSS}`{=tex}}+ E\_{`\text{IMU}`{=tex}} \]

视觉重投影误差：

\[ E\_{`\text{visual}`{=tex}}=
`\sum`{=tex}*{i,j}`\rho`{=tex}`\left`{=tex}(
\|u*{ij}-`\pi`{=tex}(K,T\_{C_j}^W,P_i^W)\|\^2 `\right`{=tex}) \]

注意：四种残差不能仅仅形式上相加。必须建立正确的观测关联、状态参数和协方差模型；还要避免同一
LiDAR 观测通过多个残差路径重复计入信息。

### 开发顺序

1.  先完成 LiDAR + GNSS + IMU 局部位姿优化。
2.  增加相机位姿和视觉重投影残差。
3.  明确视觉地图点与 LiDAR 地图的空间关联。
4.  验证联合优化是否真正改善位姿和几何结果。
5.  再扩展到滑动窗口、IMU 预积分、外参在线优化和时间偏移估计。

### 代码目标

``` cpp
class MultiSensorOptimizer {
public:
    void AddVisualResidual(...);
    void AddLidarResidual(...);
    void AddGnssResidual(...);
    void AddImuResidual(...);

    bool Solve();
};
```

### 精度评价指标

  评价对象          指标
  ----------------- ---------------------------------------
  轨迹              ATE、RPE、平移 RMSE
  姿态              Roll / Pitch / Yaw 误差
  点云              Point-to-Plane RMSE、Chamfer Distance
  单点量测          X / Y / Z 误差、3D RMSE、最大误差
  相机-LiDAR 标定   投影误差、外参稳定性
  系统稳定性        运行时间、帧率、失败率

### 必须完成的实验

-   纯视觉与视觉 + LiDAR 对比。
-   纯 LiDAR 与 LiDAR + GNSS/IMU 对比。
-   不同 GNSS / IMU 协方差设置对比。
-   不同场景下的几何退化实验。
-   不同距离、图像位置和表面类型下的单点量测误差。
-   使用独立参考轨迹、控制点或参考地图进行评价。

### 阶段验收

-   联合优化程序能够运行。
-   有完整的实验配置和结果记录。
-   有各项误差统计和可视化。
-   能够解释每种传感器约束对结果的贡献和局限。
-   能够复现主要实验结果。

------------------------------------------------------------------------

## 13. 数据集分配建议

不建议一开始下载大量数据。先用 KITTI
完成主要工程链路，再用其他数据集做补充验证。

  ---------------------------------------------------------------------------------------------------------
  数据集            适用阶段              主要用途                               注意事项
  ----------------- --------------------- -------------------------------------- --------------------------
  KITTI Raw         1、2、3、4、5、7、8   相机、LiDAR、GPS/IMU、标定和同步流程   GPS/IMU 不等于测绘级 RTK

  KITTI Odometry    3、4                  连续序列配准和轨迹评价                 与 Raw
                                                                                 的数据组织和标注不同

  Newer College     3、4、6               LiDAR 几何、轨迹和参考地图评价         不是 RTK 数据集

  Boreas            5、6、9               GNSS/INS、LiDAR 和复杂环境             需要适配数据格式和时间戳

  FAST-LIVO2        7、9                  视觉-LiDAR-IMU 融合研究                优先用于算法复现和对照
  配套数据                                                                       
  ---------------------------------------------------------------------------------------------------------

数据链接：

-   KITTI Raw：<https://www.cvlibs.net/datasets/kitti/raw_data.php>
-   Newer College：<https://ori-drs.github.io/newer-college-dataset/>
-   Boreas：<https://www.boreas.utias.utoronto.ca/>
-   pyboreas：<https://github.com/utiasASRL/pyboreas>
-   FAST-LIVO2：<https://github.com/hku-mars/FAST-LIVO2>

如果最终要验证厘米级三维量测精度，建议自采同场景、同时间的 Camera +
LiDAR + RTK/IMU
数据，并用全站仪独立测量控制点作为真值。不要把不同数据集、不同场景的数据拼接成一套看似同步的融合数据。

------------------------------------------------------------------------

## 14. 开源代码阅读顺序

建议先自己实现基础版本，再阅读成熟项目源码，带着具体问题对照实现。

  ------------------------------------------------------------------------------------------------------------------
  顺序                    项目                                                   重点阅读
  ----------------------- ------------------------------------------------------ -----------------------------------
  1                       [PCL](https://github.com/PointCloudLibrary/pcl)        Voxel、KD-Tree、法向、ICP

  2                       [fast_gicp](https://github.com/koide3/fast_gicp)       GICP、局部协方差、配准

  3                       [FAST-LIO2](https://github.com/hku-mars/FAST_LIO)      点云去畸变、ikd-Tree、Scan-to-Map

  4                       [LIO-SAM](https://github.com/TixiaoShan/LIO-SAM)       IMU 预积分、GPS 因子、因子图

  5                       [MINS](https://github.com/rpng/MINS)                   多传感器融合、在线标定

  6                       [FAST-LIVO2](https://github.com/hku-mars/FAST-LIVO2)   Camera、LiDAR、IMU 紧耦合
  ------------------------------------------------------------------------------------------------------------------

注意检查各项目的许可证。FAST-LIO、FAST-LIVO2、MINS
等项目的许可证可能对修改、分发和商业使用有不同要求。学习和个人实验与商业集成应分别审查许可条款。

------------------------------------------------------------------------

## 15. 第一周详细执行清单

第一周只做工程基础和 LiDAR 数据处理，不要同时开始 ROS、完整 SLAM
或紧耦合优化。

### 第 1 天：工程环境

-   [ ] 建立工程目录。
-   [ ] 配置 C++17 和 CMake。
-   [ ] 配置 PCL、Eigen、OpenCV。
-   [ ] 编译并运行 PCD 读取显示程序。
-   [ ] 创建 Git 仓库。

### 第 2 天：KITTI BIN 读取

-   [ ] 下载一段 KITTI Raw 数据。
-   [ ] 解析 Velodyne BIN 文件。
-   [ ] 转换为 PCD。
-   [ ] 统计点数和坐标范围。
-   [ ] 可视化点云。

### 第 3 天：SE(3) 和坐标变换

-   [ ] 实现 SE3 类。
-   [ ] 实现点坐标变换。
-   [ ] 实现变换矩阵求逆。
-   [ ] 实现多个变换矩阵组合。
-   [ ] 编写正反变换单元测试。

### 第 4 天：降采样与 KD-Tree

-   [ ] 实现 Voxel Grid。
-   [ ] 对比不同体素尺寸。
-   [ ] 实现 KD-Tree 邻域搜索。
-   [ ] 输出近邻搜索距离和耗时。

### 第 5 天：PCA 法向估计

-   [ ] 计算局部协方差矩阵。
-   [ ] 完成特征值分解。
-   [ ] 提取最小特征值对应特征向量。
-   [ ] 可视化点云法向。
-   [ ] 对比不同邻域大小。

第一周交付物：

-   可编译的 C++ 工程。
-   `lidar_reader` 程序。
-   `lidar_preprocess` 程序。
-   `SE3` 类及单元测试。
-   一组 KITTI 点云 PCD 文件。
-   一份阶段实验记录。

------------------------------------------------------------------------

## 16. 每个阶段统一采用的学习方法

每个算法都按照以下流程推进：

1.  **先理解问题：** 明确算法解决什么问题、输入输出是什么。
2.  **理解数学模型：** 写出目标函数、变量、约束和误差来源。
3.  **自己实现最小版本：** 不急于直接调用大型框架。
4.  **使用成熟库验证：** 与 PCL、Ceres 或开源 SLAM 实现对照。
5.  **设计实验：** 改变参数、初始值、场景和噪声。
6.  **记录结果：** 保存配置、日志、可视化和误差统计。
7.  **总结面试表达：** 能解释原理、实现细节、失败案例和工程取舍。

每个阶段至少保留：

-   源码和可执行程序。
-   README 使用说明。
-   数据来源和配置文件。
-   实验结果截图。
-   关键指标统计。
-   理论问题和个人总结。

------------------------------------------------------------------------

## 17. 最终面试项目展示内容

最终准备三个核心演示：

### 演示一：多帧 LiDAR 点云地图

展示原始点云、ICP 配准、累计轨迹、全局地图和误差变化。

### 演示二：Camera-LiDAR 融合

展示图像上的 LiDAR 投影、彩色点云、外参和坐标转换关系。

### 演示三：图像单点三维量测

展示图像点击、相机射线、局部平面拟合、三维交点、ENU/ECEF
坐标和独立控制点误差。

面试重点围绕三个问题展开：

1.  如何利用 LiDAR
    几何约束改善纯视觉在弱纹理、低视差场景下的位姿和几何稳定性？
2.  如何把 RTK/IMU 先验与 LiDAR 几何约束融合到统一优化框架？
3.  如何利用 LiDAR 三维几何和 Camera 投影关系实现图像单点三维量测？

**项目真实性要求：**
本文是计划和目标清单。只有实际完成、测试并能够解释的模块，才能写入简历为已实现工作；实验数值必须来自真实数据和可复现的评价流程。
