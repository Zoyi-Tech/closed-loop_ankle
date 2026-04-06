# closed-loop_ankle

并联踝关节机构的运动学建模示例：由上、下电机角度求解足端俯仰/横滚（正运动学），或由俯仰/横滚反求电机角（逆运动学），并提供雅可比矩阵，便于速度/力映射或奇异位形分析。

## 仓库结构

| 文件 | 说明 |
|------|------|
| `closed-loop_ankle.py` | Python 实现，`ParallelAnkle` 类；正解使用 `scipy.optimize.fsolve` |
| `closed-loop_ankle.cpp` | C++ 实现，正解为牛顿迭代 + [Eigen](https://eigen.tuxfamily.org/) |
| `requirements.txt` | Python 依赖：`numpy`、`scipy` |

## 环境要求

- **Python**：建议 3.10+（代码中使用 `tuple[float, float]` 等注解）
- **C++**：C++17 及以上；需安装 Eigen，并将 Eigen 的**头文件根目录**加入编译器的 include 路径（源码中为 `#include "eigen/Eigen"`，请保证该相对路径在你的 include 树下存在，或按本地安装方式改为例如 `#include <Eigen/Dense>` 并调整 include 路径）

## 快速开始

### Python

```bash
pip install -r requirements.txt
python closed-loop_ankle.py
```

### C++

将 `/path/to/eigen` 替换为你本机 Eigen 解压或安装后的目录（该目录下应能解析到 `eigen/Eigen` 或你修改后的头文件路径）：

```bash
g++ -std=c++17 -O2 -I/path/to/eigen closed-loop_ankle.cpp -o closed-loop_ankle
./closed-loop_ankle
```

## 几何参数

构造函数参数与示例默认值（与源码中 `__main__` / `main` 一致），长度单位均为 **毫米 (mm)**：

| 符号 | 含义（简述） | 示例值 |
|------|----------------|--------|
| `l1` | 连杆相关长度 | 60 |
| `d1` | 横向特征尺寸 | 21.77 |
| `h1`, `h2` | 与两条约束链相关的标称长度 | 260, 185 |

可选参数 **`t1_sign`**、**`t2_sign`**（默认分别为 `1`、`-1`）：用于电机零位与装配方向约定，逆解输出会乘以对应符号。

## API 摘要

两类实现均提供同名核心接口（角度均为**弧度**）：

| 方法 | 输入 | 输出 |
|------|------|------|
| `forward` | 上电机角 `t1`，下电机角 `t2` | 俯仰 `tp`，横滚 `tr` |
| `inverse` | `tp`，`tr` | `t1`，`t2` |
| `jacobian` | `t1`，`t2`，`tp`，`tr` | 2×2 雅可比矩阵 |

**奇异位形**：Python 实现在 `Jx` 不可逆时 `jacobian` 返回 `None`；C++ 实现在捕获求逆异常时返回**零矩阵**，调用方需自行判断。

## 实现差异说明

- **正运动学**：Python 使用 `fsolve` 求解非线性方程组；C++ 使用固定最大迭代次数的牛顿法，收敛判据与初值与实现细节相关，两者数值结果在一般位形下应接近，容差不必完全一致。
- **自测**：运行脚本/可执行文件会打印多组给定姿态下的正解、逆解与雅可比，便于对照验证。

## 参考

- [HuNingHe/closed_loop_ankle](https://github.com/HuNingHe/closed_loop_ankle)
- [Wangxinhui-bot/parallel_ankle_kinematics](https://github.com/Wangxinhui-bot/parallel_ankle_kinematics)

## 许可证

本项目采用 **MIT License**。完整条款见仓库根目录的 [`LICENSE`](LICENSE) 文件。

> `LICENSE` 中的版权署名目前为占位符 `[fullname]`，发布前请替换为你的姓名或组织名。
