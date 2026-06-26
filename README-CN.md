# Mini Advanced Process Control (APC)（迷你先进过程控制）

**从零开始、零依赖的 C 语言实现**，涵盖工业先进过程控制（APC）算法。每个模块对应顶尖大学的控制工程课程，将教科书中的理论——从系统辨识、模型预测控制到实时优化——转化为可运行的 C 代码。

## 子模块总览

| 子模块 | 主题 | 参考课程 |
|--------|--------|-------------|
| [mini-apc-architecture-rto-mpc-pid](mini-apc-architecture-rto-mpc-pid/) | 三层 APC 架构（RTO→MPC→PID），跨层通信，状态机编排 | MIT 6.241J, MIT 10.450, CMU 24-766 |
| [mini-apc-deployment-commissioning](mini-apc-deployment-commissioning/) | 控制器投运、无扰切换、模型验证、性能监控、阶跃测试设计 | MIT 2.830, McMaster CHENG 4C04 |
| [mini-apc-economic-objective-function](mini-apc-economic-objective-function/) | 经济目标函数构建、约束建模、线性与边界约束集 | Stanford EE364A, Stanford CME 334 |
| [mini-apc-model-identification-step-test](mini-apc-model-identification-step-test/) | 阶跃测试模型辨识、最小二乘估计、递推参数估计、模型验证 | MIT 2.171, Linköping TSRT 62 |
| [mini-dmc-dynamic-matrix-control](mini-dmc-dynamic-matrix-control/) | 动态矩阵控制（DMC）、QP 求解器、移动抑制、有约束/无约束解 | UT Austin CHE 466, CMU 24-779 |
| [mini-gpc-generalized-predictive-control](mini-gpc-generalized-predictive-control/) | 广义预测控制（GPC）、自适应控制、约束处理、丢番图方程 | UT Austin CHE 466, Oxford |
| [mini-multi-variable-process-id](mini-multi-variable-process-id/) | 多变量系统辨识、ARX 模型、PCA/PLS、子空间辨识、预测误差法 | MIT 2.171, Linköping TSRT 62 |
| [mini-rto-real-time-optimization](mini-rto-real-time-optimization/) | 实时优化（RTO）、修正量自适应、数据协调、约束回退 | NTNU TKP 4170, CMU 24-766 |

## 设计理念

- **零外部依赖** — 纯 C（C99/C11），仅使用 `libc` 和 `libm`
- **模块自包含** — 每个目录自带 `Makefile`、`include/`、`src/`、`examples/`、`tests/`、`benches/`
- **理论到代码的映射** — 每个模块直接对应既有控制工程课程体系（MIT、Stanford、UT Austin、NTNU 等）
- **工业相关性** — 算法反映真实的 APC 实践：阶跃测试、模型辨识、MPC、经济优化、投运流程

## 构建方式

每个模块相互独立。进入模块目录后运行：

```bash
cd mini-apc-architecture-rto-mpc-pid
make all    # 构建全部
make test   # 运行测试
```

需要 **GCC** 和 **GNU Make**。

## 项目结构

```
mini-advanced-process-control-apc/
├── mini-apc-architecture-rto-mpc-pid/    # 三层 RTO→MPC→PID 架构
├── mini-apc-deployment-commissioning/    # 投运、无扰切换、模型验证
├── mini-apc-economic-objective-function/ # 经济目标与约束建模
├── mini-apc-model-identification-step-test/ # 阶跃测试辨识与参数估计
├── mini-dmc-dynamic-matrix-control/      # 动态矩阵控制（含 QP 求解器）
├── mini-gpc-generalized-predictive-control/ # 广义预测控制
├── mini-multi-variable-process-id/       # 多变量系统辨识
└── mini-rto-real-time-optimization/      # 实时优化与修正量自适应
```

## 许可证

MIT
