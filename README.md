# TCB Spline Surface

一个只依赖 C++17 标准库的 TCB spline 曲线与曲面生成项目。

TCB spline 也称 Kochanek-Bartels spline。每个控制点可设置：

- `tension`：张力。`1` 会把该点附近切线压到零，使曲线在控制点处趋于停顿。
- `continuity`：连续性。控制进入和离开切线的偏折。
- `bias`：偏置。控制曲线向前一段或后一段倾斜。

## 功能

- 开放和闭合 TCB spline。
- 分段均匀个数采样：每个原始曲线段使用相同细分数。
- 全局弧长均匀采样：按整条曲线近似弧长均匀分布。
- 分段均匀采样返回原始控制点在新曲线点数组中的索引。
- 基于采样曲线生成 tube sweep 管状曲面。
- 基于多条采样曲线生成 loft 曲面。
- OBJ 输出示例。

## 构建

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure
```

生成示例曲面：

```bash
./build/tcb-demo tube.obj loft.obj
```

## 分段均匀采样

`intervals_per_segment` 表示每个原始曲线段的等分间隔数。

开放曲线有 `n` 个控制点时：

```text
输出点数 = (n - 1) * intervals_per_segment + 1
控制点 i 的输出索引 = i * intervals_per_segment
```

闭合曲线有 `n` 个控制点时：

```text
输出点数 = n * intervals_per_segment
控制点 i 的输出索引 = i * intervals_per_segment
```

闭合采样不会在末尾重复第一个控制点。

```cpp
#include <tcb_spline/tcb_spline_surface.hpp>

std::vector<tcb::Vec3> controls = {
    {0, 0, 0},
    {1, 1, 0},
    {2, 0, 0},
};

tcb::SampledCurve sampled =
    tcb::sample_per_segment(controls, 8, false);

std::size_t original_1_index = sampled.control_point_indices[1];
```

## 全局弧长均匀采样

全局采样先用每段的细分表估算弧长，再按总弧长插值取样。

```cpp
tcb::GlobalSampleOptions options;
options.sample_count = 100;
options.arc_length_subdivisions_per_segment = 32;

tcb::SampledCurve uniform =
    tcb::sample_global_uniform(controls, false, options);
```

开放曲线的 `sample_count` 包含首尾点。闭合曲线不会重复首点。

## 曲面生成

管状扫掠曲面：

```cpp
tcb::SampledCurve centerline =
    tcb::sample_global_uniform(controls, false, {128, 32});

tcb::TubeOptions tube_options;
tube_options.radius = 0.05;
tube_options.radial_segments = 16;

tcb::Mesh tube = tcb::make_tube_surface(centerline, tube_options);
tcb::save_obj(tube, "tube.obj");
```

Loft 曲面：

```cpp
std::vector<tcb::SampledCurve> profiles = {
    tcb::sample_per_segment(profile0, 8, true),
    tcb::sample_per_segment(profile1, 8, true),
    tcb::sample_per_segment(profile2, 8, true),
};

tcb::LoftOptions loft_options;
loft_options.close_profile = true;

tcb::Mesh loft = tcb::make_loft_surface(profiles, loft_options);
```

所有 profile 必须具有相同采样点数。可以通过相同的控制点数量和
`intervals_per_segment` 保证这一点。

## TCB 公式

对控制点 `P_i`：

```text
out_i = 0.5(1-T)(1+C)(1+B)(P_i - P_{i-1})
      + 0.5(1-T)(1-C)(1-B)(P_{i+1} - P_i)

in_i  = 0.5(1-T)(1-C)(1+B)(P_i - P_{i-1})
      + 0.5(1-T)(1+C)(1-B)(P_{i+1} - P_i)
```

每段使用三次 Hermite 插值，从 `P_i` 到 `P_{i+1}`，切线为
`out_i` 和 `in_{i+1}`。

开放曲线端点使用端点复制策略计算切线；闭合曲线使用环形索引。
