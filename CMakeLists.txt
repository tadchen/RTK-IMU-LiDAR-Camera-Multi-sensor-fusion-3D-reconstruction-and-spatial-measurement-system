cmake_minimum_required(VERSION 3.15)
project(multisensor_fusion LANGUAGES CXX)

# 目录级选项只影响"在其之后创建"的目标，因此必须放在所有 add_library 之前
if(MSVC)
    # 源码与执行字符集均为 UTF-8：否则中文注释在 GBK(936) 代码页下触发
    # C4819，解码错位的字节流会吞掉换行符，连锁产生伪编译错误
    add_compile_options(/utf-8)
endif()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Eigen 3.4.0 (header-only) vendored under third_party/
set(EIGEN3_INCLUDE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/third_party/eigen-3.4.0)

# Core library: common math / data structures
add_library(msf_common
    src/common/se3.cpp
)
target_include_directories(msf_common
    PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}/include
        ${EIGEN3_INCLUDE_DIR}
)

# MSVC: use /W4, other compilers: -Wall -Wextra
# MSVC: /W4 严格告警 + /permissive- 标准合规（/utf-8 已在文件头部全局设置）
if(MSVC)
    target_compile_options(msf_common PRIVATE /W4 /permissive-)
else()
    target_compile_options(msf_common PRIVATE -Wall -Wextra)
endif()

# ---------------------------------------------------------------------------
# Tests (minimal assert-based harness, GoogleTest optional later)
# ---------------------------------------------------------------------------
enable_testing()

add_executable(test_se3
    tests/test_main.cpp
    tests/test_se3.cpp
)
target_include_directories(test_se3 PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
target_link_libraries(test_se3 PRIVATE msf_common)
add_test(NAME test_se3 COMMAND test_se3)
