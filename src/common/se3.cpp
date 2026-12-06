#include "common/se3.h"

namespace msf {

SE3::SE3() : R_(Eigen::Matrix3d::Identity()), t_(Eigen::Vector3d::Zero()) {}

SE3::SE3(const Eigen::Matrix3d& R, const Eigen::Vector3d& t) : R_(R), t_(t) {}

SE3::SE3(const Eigen::Quaterniond& q, const Eigen::Vector3d& t)
    : R_(q.normalized().toRotationMatrix()), t_(t) {}

SE3 SE3::FromEulerZYX(double roll, double pitch, double yaw) const {
    // ZYX 内旋：先绕 X 转 roll，再绕 Y 转 pitch，最后绕 Z 转 yaw
    // 矩阵形式为右乘链展开后的 Rz * Ry * Rx（内旋 = 矩阵右乘，见理论笔记）
    const Eigen::AngleAxisd rollAngle(roll, Eigen::Vector3d::UnitX());
    const Eigen::AngleAxisd pitchAngle(pitch, Eigen::Vector3d::UnitY());
    const Eigen::AngleAxisd yawAngle(yaw, Eigen::Vector3d::UnitZ());
    return SE3(yawAngle * pitchAngle * rollAngle, Eigen::Vector3d::Zero());
}

Eigen::Matrix4d SE3::matrix() const {
    Eigen::Matrix4d T = Eigen::Matrix4d::Identity();
    T.block<3, 3>(0, 0) = R_;
    T.block<3, 1>(0, 3) = t_;
    return T;
}

Eigen::Vector3d SE3::transformPoint(const Eigen::Vector3d& p_src) const {
    return R_ * p_src + t_;
}

Eigen::Vector3d SE3::transformVector(const Eigen::Vector3d& d_src) const {
    // 方向向量没有位置含义，平移对它无意义（只旋转）
    return R_ * d_src;
}

SE3 SE3::operator*(const SE3& other) const {
    // T_a_c = T_a_b * T_b_c:
    //   R_ac = R_ab * R_bc
    //   t_ac = R_ab * t_bc + t_ab
    // 先旋转到 b 系的平移量本身也要被旋转到 a 系，这是初学者最常写错的一行
    return SE3(R_ * other.R_, R_ * other.t_ + t_);
}

SE3 SE3::inverse() const {
    // T_b_a 的旋转 = R^T，平移 = -R^T * t
    // 不能写成 -t！平移是"b 系原点在 a 系中的坐标"，逆变换要先把它旋回 b 系
    return SE3(R_.transpose(), -(R_.transpose() * t_));
}

Eigen::Quaterniond SE3::quaternion() const {
    return Eigen::Quaterniond(R_);
}

Eigen::Vector3d SE3::eulerZYX() const {
    // ZYX 欧拉角提取（yaw-pitch-roll）：
    //   R = Rz(yaw) Ry(pitch) Rx(roll)
    // 展开后可得：
    //   roll  = atan2(R(2,1), R(2,2))
    //   pitch = asin(-R(2,0))
    //   yaw   = atan2(R(1,0), R(0,0))
    // 当 R(2,0) = ±1（pitch = ±90°）时 atan2 的两个参数同时为 0 → 万向锁
    const double pitch = std::asin(-R_(2, 0));
    const double roll = std::atan2(R_(2, 1), R_(2, 2));
    const double yaw = std::atan2(R_(1, 0), R_(0, 0));
    return Eigen::Vector3d(roll, pitch, yaw);
}

}  // namespace msf
