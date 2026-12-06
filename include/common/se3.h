// =============================================================================
// se3.h — 统一刚体变换封装（阶段 0 核心交付物）
//
// 【全局变换约定】（整个项目所有模块必须遵守，配置文件中同样记录）：
//
//     P_dst = T_dst_src * P_src
//
//   即：T_dst_src 把"src 坐标系下的点"变换到"dst 坐标系"。
//   T_dst_src 读作 "dst <- src"，下标顺序 = 变换方向。
//
//   推论 1：复合  T_W_C = T_W_L * T_L_C   （LiDAR 点先到 LiDAR 系再到世界系）
//           中间下标必须成对相消，像矩阵乘法的维度检查一样。
//   推论 2：求逆  T_src_dst = T_dst_src.inverse()
//
// 【为什么自己实现而不是直接用 Eigen::Isometry3d】
//   Eigen 的 Isometry3d 就是 SE(3)，本类在其上做薄封装：
//   1. 显式区分"点"与"方向"——方向只能被旋转，不能被平移；
//   2. 强制命名 T_dst_src，把约定写进类型系统附近的文档；
//   3. 提供旋转矩阵 / 四元数 / 欧拉角互转，作为阶段 0 理论练习。
//   后续模块可直接返回 Eigen::Isometry3d，二者语义一致。
//
// 【欧拉角约定】ZYX 内旋顺序（航空惯例 yaw-Z, pitch-Y, roll-X）：
//     R = Rz(yaw) * Ry(pitch) * Rx(roll)
//   注意欧拉角有万向锁（gimbal lock，pitch ≈ ±90°）问题，
//   工程中传递位姿一律用四元数或旋转矩阵，欧拉角仅用于人读配置。
// =============================================================================
#pragma once

#include <Eigen/Dense>
#include <Eigen/Geometry>

namespace msf {

class SE3 {
public:
    // 默认构造：单位变换（旋转 = I，平移 = 0）
    SE3();

    // 由旋转矩阵 + 平移构造
    SE3(const Eigen::Matrix3d& R, const Eigen::Vector3d& t);

    // 由单位四元数（w, x, y, z 顺序）+ 平移构造
    // 注意 Eigen 内部四元数系数存储顺序是 (x, y, z, w)，构造时传 (w,x,y,z)
    SE3(const Eigen::Quaterniond& q, const Eigen::Vector3d& t);

    // 由欧拉角构造（ZYX 内旋，单位：弧度）
    SE3 FromEulerZYX(double roll, double pitch, double yaw) const;

    // ---- 基本查询 ----
    const Eigen::Matrix3d& rotation() const { return R_; }
    const Eigen::Vector3d& translation() const { return t_; }

    // 4x4 齐次矩阵形式
    Eigen::Matrix4d matrix() const;

    // ---- 核心操作 ----

    // 变换点：p_dst = R * p_src + t
    Eigen::Vector3d transformPoint(const Eigen::Vector3d& p_src) const;

    // 变换方向向量（只旋转不平移）：d_dst = R * d_src
    Eigen::Vector3d transformVector(const Eigen::Vector3d& d_src) const;

    // 复合：this * other，即 T_a_c = T_a_b * T_b_c（中间下标相消）
    SE3 operator*(const SE3& other) const;

    // 逆变换：T_src_dst
    SE3 inverse() const;

    // ---- 互转 ----
    Eigen::Quaterniond quaternion() const;

    // 输出 ZYX 欧拉角 (roll, pitch, yaw)；pitch 接近 ±90° 时万向锁，不可逆
    Eigen::Vector3d eulerZYX() const;  // 返回 (roll, pitch, yaw)

private:
    Eigen::Matrix3d R_;  // 旋转（存储时保证正交、det=+1）
    Eigen::Vector3d t_;  // 平移
};

}  // namespace msf
