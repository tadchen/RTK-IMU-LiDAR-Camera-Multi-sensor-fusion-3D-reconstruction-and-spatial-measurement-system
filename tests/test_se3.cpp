#include <cmath>
#include <cstdio>

#include "common/se3.h"
#include "test_harness.h"

using Eigen::Matrix3d;
using Eigen::Vector3d;
using msf::SE3;

int RunSe3Tests() {
    std::printf("== test_se3 ==\n");

    // ------------------------------------------------------------------
    // 1. 旋转矩阵基本性质：正交性 R^T R = I，行列式 = +1（SO(3) 的定义）
    //    README 验收项："旋转矩阵正交性、行列式等基本性质通过测试"
    // ------------------------------------------------------------------
    {
        const Eigen::Quaterniond q =
            Eigen::Quaterniond(0.7071, 0.0, 0.0, 0.7071).normalized();  // 绕 Z 90°
        const Matrix3d R = q.toRotationMatrix();
        CHECK_NEAR((R.transpose() * R - Matrix3d::Identity()).norm(), 0.0, 1e-9);
        CHECK_NEAR(R.determinant(), 1.0, 1e-9);
    }

    // ------------------------------------------------------------------
    // 2. 单位变换：T * p == p
    // ------------------------------------------------------------------
    {
        const SE3 T;
        const Vector3d p(1.5, -2.0, 3.7);
        CHECK((T.transformPoint(p) - p).norm() < 1e-12);
    }

    // ------------------------------------------------------------------
    // 3. 已知值测试：绕 Z 轴 +90° 把 X 轴转向 Y 轴
    //    右手系，四指从 +X 转向 +Y，拇指指向 +Z
    // ------------------------------------------------------------------
    {
        // 跨平台 π 的标准写法：acos(-1.0) 在数学上精确等于 π（M_PI 是 POSIX 扩展）
        const SE3 T(Eigen::AngleAxisd(std::acos(-1.0) / 2.0, Vector3d::UnitZ()).toRotationMatrix(),
                    Vector3d::Zero());
        const Vector3d result = T.transformPoint(Vector3d(1.0, 0.0, 0.0));
        CHECK_NEAR(result.x(), 0.0, 1e-9);
        CHECK_NEAR(result.y(), 1.0, 1e-9);
        CHECK_NEAR(result.z(), 0.0, 1e-9);
    }

    // ------------------------------------------------------------------
    // 4. 正反变换恢复：p -> T*p -> T.inverse()*(T*p) == p
    //    README 验收项："点经过变换和逆变换后能够恢复"
    // ------------------------------------------------------------------
    {
        const SE3 T(Eigen::AngleAxisd(0.7, Vector3d(1.0, 2.0, 3.0).normalized())
                        .toRotationMatrix(),
                    Vector3d(10.0, -5.0, 2.5));
        const Vector3d p(0.3, -1.2, 4.4);
        const Vector3d recovered = T.inverse().transformPoint(T.transformPoint(p));
        CHECK_NEAR((recovered - p).norm(), 0.0, 1e-9);

        // 逆变换必须等于齐次矩阵求逆（两种路径应一致）
        CHECK((T.inverse().matrix() - T.matrix().inverse()).norm() < 1e-9);
    }

    // ------------------------------------------------------------------
    // 5. 复合语义验证（本项目最重要的约定测试）：
    //    T_W_L（LiDAR->世界）与 T_L_C（Camera->LiDAR）复合出 T_W_C
    //    用具体点验证：p_world 直接变换 == 分两步变换
    // ------------------------------------------------------------------
    {
        const SE3 T_W_L(Eigen::AngleAxisd(0.5, Vector3d::UnitZ()).toRotationMatrix(),
                        Vector3d(100.0, 50.0, 0.0));
        const SE3 T_L_C(Eigen::AngleAxisd(-0.3, Vector3d::UnitY()).toRotationMatrix(),
                        Vector3d(0.1, 0.02, -0.05));
        const SE3 T_W_C = T_W_L * T_L_C;

        // 相机坐标系下的一个点（相机在 LiDAR 前方，Z 轴指向场景）
        const Vector3d p_camera(0.5, 0.2, 8.0);
        const Vector3d direct = T_W_C.transformPoint(p_camera);
        const Vector3d two_step = T_W_L.transformPoint(T_L_C.transformPoint(p_camera));
        CHECK_NEAR((direct - two_step).norm(), 0.0, 1e-12);

        // 下标相消规则：T_W_C.inverse() 应等于 T_C_W * T_W_L^-1... 的逆序逆
        CHECK_NEAR((T_W_C.inverse().matrix() -
                    (T_L_C.inverse() * T_W_L.inverse()).matrix())
                       .norm(),
                   0.0, 1e-12);
    }

    // ------------------------------------------------------------------
    // 6. 复合结合律：(T1*T2)*T3 == T1*(T2*T3)
    // ------------------------------------------------------------------
    {
        const SE3 T1(Eigen::AngleAxisd(0.1, Vector3d::UnitX()).toRotationMatrix(),
                     Vector3d(1.0, 0.0, 0.0));
        const SE3 T2(Eigen::AngleAxisd(0.2, Vector3d::UnitY()).toRotationMatrix(),
                     Vector3d(0.0, 2.0, 0.0));
        const SE3 T3(Eigen::AngleAxisd(0.3, Vector3d::UnitZ()).toRotationMatrix(),
                     Vector3d(0.0, 0.0, 3.0));
        CHECK(((T1 * T2) * T3).matrix().isApprox((T1 * (T2 * T3)).matrix(), 1e-12));
    }

    // ------------------------------------------------------------------
    // 7. 方向向量只旋转不平移（后续投影射线计算的关键区别）
    // ------------------------------------------------------------------
    {
        const SE3 T(Matrix3d::Identity(), Vector3d(100.0, 200.0, 300.0));
        const Vector3d d(0.0, 0.0, 1.0);
        CHECK_NEAR((T.transformVector(d) - d).norm(), 0.0, 1e-12);
    }

    // ------------------------------------------------------------------
    // 8. 欧拉角往返：ZYX 构造 -> 提取，应恢复原值（非万向锁区域）
    // ------------------------------------------------------------------
    {
        const SE3 T = SE3().FromEulerZYX(0.2, -0.3, 1.0);
        const Vector3d rpy = T.eulerZYX();
        CHECK_NEAR(rpy.x(), 0.2, 1e-9);
        CHECK_NEAR(rpy.y(), -0.3, 1e-9);
        CHECK_NEAR(rpy.z(), 1.0, 1e-9);
    }

    // ------------------------------------------------------------------
    // 9. 四元数 <-> 旋转矩阵一致性（注意 double-check 双覆盖 q 与 -q 同一旋转）
    // ------------------------------------------------------------------
    {
        // 四元数必须单位化才表示旋转：非单位四元数的旋转矩阵没有几何意义。
        // SE3 构造函数内部会 normalized()，因此这里传入前先归一化保持一致
        const Eigen::Quaterniond q =
            Eigen::Quaterniond(0.9239, 0.0, 0.0, 0.3827).normalized();  // 绕 Z 约 45°
        const SE3 T(q, Vector3d::Zero());
        const Eigen::Quaterniond q_back = T.quaternion();
        CHECK_NEAR(std::abs(q_back.dot(q)), 1.0, 1e-9);  // dot≈±1 表示同一旋转
    }

    msf_test::Summary("test_se3");
    return msf_test::g_failures > 0 ? 1 : 0;
}
