// 极简测试框架：CHECK 宏 + 全局失败计数
// 教学目的：看清单元测试的本质 = "给定输入，断言输出"。
// 后续引入 GoogleTest 后语义完全一致，只是报告更漂亮。
#pragma once

#include <cmath>
#include <cstdio>
#include <string>

namespace msf_test {

inline int g_failures = 0;
inline int g_checks = 0;

inline void ReportFailure(const std::string& expr, const char* file, int line) {
    std::printf("  [FAIL] %s:%d  %s\n", file, line, expr.c_str());
    ++g_failures;
}

// 布尔断言
#define CHECK(expr)                                                     \
    do {                                                                \
        ++msf_test::g_checks;                                           \
        if (!(expr))                                                    \
            msf_test::ReportFailure(#expr, __FILE__, __LINE__);         \
    } while (0)

// 浮点近似断言（浮点比较永远不要用 ==，误差来自数值积分与舍入）
#define CHECK_NEAR(a, b, tol)                                           \
    do {                                                                \
        ++msf_test::g_checks;                                           \
        double diff = std::abs(static_cast<double>(a) -                 \
                               static_cast<double>(b));                 \
        if (!(diff <= tol)) {                                           \
            char buf[128];                                              \
            std::snprintf(buf, sizeof(buf), "|%.10g - %.10g| = %.3g > %g", \
                          static_cast<double>(a), static_cast<double>(b), \
                          diff, static_cast<double>(tol));              \
            msf_test::ReportFailure(buf, __FILE__, __LINE__);           \
        }                                                               \
    } while (0)

inline int Summary(const char* suite_name) {
    std::printf("[%s] %d checks, %d failures\n", suite_name, g_checks,
                g_failures);
    return g_failures == 0 ? 0 : 1;
}

}  // namespace msf_test
