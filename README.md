# `nbody_simd` — 高性能 N-body 模拟

本项目为基于 OpenMP + SIMD 优化的二维 N-body 模拟程序，支持 AVX512 指令集和多线程加速。

---

## 文件说明

| 文件名         | 说明                     |
|----------------|--------------------------|
| `nbody_simd.c` | 主程序源码               |
| `Makefile`     | 编译配置，支持 AVX512    |
| `README.md`    | 本文档                   |

---

## 编译方式

### 默认编译（自动使用 SIMD）：

```bash
make
```

### 启用 AVX512（如果你的 CPU 支持）：

```bash
make AVX512=1
```

### 清除旧文件：

```bash
make clean
```

### 示例编译命令（Makefile中实际执行）：

```bash
gcc -O3 -march=native -ffast-math -fopenmp -DUSE_SIMD -o nbody_simd nbody_simd.c -lm
```

启用 AVX512 时自动增加：

```bash
-mavx512f -DUSE_AVX512
```

---

## 运行方式

```bash
export OMP_NUM_THREADS=32
./nbody_simd 10000 10 0.01 1 g
```

### 参数含义：

| 参数位置 | 示例值 | 说明                                     |
|----------|--------|------------------------------------------|
| `$1`     | 10000  | 粒子总数                                  |
| `$2`     | 10     | 时间步数（迭代次数）                      |
| `$3`     | 0.01   | 时间步长（delta_t）                       |
| `$4`     | 1      | 每隔多少步输出一次（如为 1 则每步都输出） |
| `$5`     | g      | `g` 为随机生成初始条件，`i` 为手动输入    |

### 线程数设置：

```bash
export OMP_NUM_THREADS=32     # 建议为物理核心数以达到最优效果
```

---

## 示例输出（含能量计算）：

```bash
   PE = -1.447e+39, KE = 2.250e+37, Total = -1.425e+39
 step 1 : PE = ..., KE = ..., Total = ...
Elapsed = 0.217 s
```

---

## 编译优化说明

- 使用 `-march=native` 启用适合本机 CPU 的全部指令；
- 使用 `-ffast-math` 提升浮点计算性能（需确保数值稳定性）；
- 启用 OpenMP 并行与 AVX 向量化提升吞吐量；
- 手动支持 AVX512 加速路径（通过 `#ifdef USE_AVX512` 控制）。

---

## 性能建议

| 设置 | 建议 |
|------|------|
| `OMP_NUM_THREADS` | 与物理核心数一致（如 32） |
| `BLOCK` 宏 | 默认 64，按实际平台缓存可调 |
| 粒子数 `n` | 建议不少于 1 万，体现并行优势 |

---

## 开发与测试环境（示例）

- **CPU**：Intel Xeon Platinum 8352V (64 核 128 线程, AVX512 支持)
- **系统**：Ubuntu 20.04 LTS (autodl 容器)
- **编译器**：GCC 13.x
- **并行模型**：OpenMP + SIMD (AVX2 / AVX512)
