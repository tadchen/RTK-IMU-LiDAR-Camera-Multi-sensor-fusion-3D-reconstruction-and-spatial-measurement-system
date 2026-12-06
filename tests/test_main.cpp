#include <cstdio>

#include "test_harness.h"

// 各测试套件的入口声明（新增测试文件时在此追加并链接）
int RunSe3Tests();

int main() {
    int failures = 0;
    failures += RunSe3Tests();
    return failures == 0 ? 0 : 1;
}
