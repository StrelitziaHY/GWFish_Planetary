# GWFish Planetary

[English README](README.md) · [文档](https://gwfish.readthedocs.io/) · [上游 GWFish](https://github.com/janosch314/GWFish)

GWFish Planetary 是用于引力波信噪比（SNR）、探测 horizon 和 Fisher 矩阵计算的
研究代码包。它在 [GWFish](https://github.com/janosch314/GWFish) 基础上增加了可配置的
固体天体地震仪阵列，同时保留上游地面、月球和空间探测器的接口。

独立的 Python 导入名为 **`GWFish_Planetary`**。安装本包不会替换或遮蔽上游
`GWFish`。

> **适用范围：**Io 和 Dione 配置目前分别用木星、土星系统质心代替卫星位置。
> 这可用于探索性的 SNR 研究，但涉及这些配置的相干天区定位只是近似结果。
> 详见[轨道与自转](#轨道与自转)。

## 功能概览

- 保留上游地面探测器、LISA 和原始 `lunararray` 模型。
- 新增通用 `bodyarray`，可把任意已注册固体天体组合到同一个 `Network`。
- 支持自定义位移噪声仪器和表格形式的天体固体响应。
- 采用水平通道响应约定 \(2T(f)\)，计算包含台站平均和可选地形放大的
  单边等效应变 PSD。
- 支持 YAML 定义的常数或频率依赖地形放大因子。
- 支持固定自转极点的天体自转，以及 Astropy/JPL 质心位置插值。
- 提供内置 `TaylorF2`、`IMRPhenomD`，并可选接入 LALSuite 频域波形。
- 提供网络 SNR、单探测器和网络 Fisher 矩阵、horizon 与天区椭圆面积计算。

## 安装

需要 Python 3.9 或更高版本。在代码包根目录运行：

```bash
python -m pip install .
```

如需更多 LALSuite 波形：

```bash
python -m pip install '.[waveforms]'
```

内置 `TaylorF2` 和 `IMRPhenomD` 不依赖 LALSuite。首次使用星历时，Astropy
可能需要下载 JPL 星历文件。

构建文档：

```bash
python -m pip install '.[docs]'
python docs/generate_includes.py
python -m sphinx -b html docs/source docs/build/html
```

## 快速开始

```python
import numpy as np
import pandas as pd

import GWFish_Planetary.modules as gw

parameters = pd.DataFrame({
    'chirp_mass': [26.1],             # 探测器系，太阳质量
    'mass_ratio': [0.83],
    'luminosity_distance': [1000.0], # Mpc
    'theta_jn': [0.0],
    'ra': [1.0],                     # 弧度
    'dec': [0.2],                    # 弧度
    'psi': [0.3],
    'phase': [0.0],
    'geocent_time': [1261872000.0],  # GPS 秒
    'a_1': [0.0],
    'a_2': [0.0],
})

network = gw.detection.Network(
    ['Moon_TX', 'Dione_TX'], detection_SNR=(0.0, 8.0))

fisher_parameters = ['chirp_mass', 'ra', 'dec', 'psi']
detected, network_snr, errors, sky_area = gw.fishermatrix.compute_network_errors(
    network=network,
    parameter_values=parameters,
    fisher_parameters=fisher_parameters,
    waveform_model='IMRPhenomD',
    waveform_class=gw.waveforms.IMRPhenomD,
)

print(network_snr)
print(dict(zip(fisher_parameters, errors[0])))
```

`sky_area` 是一倍标准差天区椭圆面积，单位为平方弧度。换算为 90% 置信度的
平方度面积：

```python
sky_area_90 = sky_area * gw.fishermatrix.sky_localization_percentile_factor(90.0)
```

单探测器 Fisher：

```python
detector = gw.detection.Detector('Moon_TX')
fisher, snr_squared = gw.fishermatrix.compute_detector_fisher(
    detector,
    parameters.iloc[0],
    fisher_parameters=fisher_parameters,
    waveform_model='IMRPhenomD',
    waveform_class=gw.waveforms.IMRPhenomD,
)
```

Fisher 例程对探测器系 `chirp_mass` 求导。若需要源系结果，必须加入相应的红移
Jacobian；这些例程不会隐式完成该转换。

## 探测器配置

`GWFish_Planetary/detectors.yaml` 保存命名的探测器实例。公开构造方式与上游
GWFish 保持一致：

```python
from pathlib import Path
from GWFish_Planetary.modules.detection import Detector, Network

config = Path('my_detectors.yaml')
detector = Detector('MyArray', config=config)
network = Network(['Moon_TX', 'MyArray'], config=config)
```

支持的类型：

| `detector_class` | 位置和响应模型 |
|---|---|
| `earthL`、`earthDelta` | 上游地面干涉仪 |
| `satellitesolarorbit` | 上游太阳轨道干涉仪模型 |
| `lunararray` | GWFish 原始月球阵列响应和表格应变 PSD |
| `bodyarray` | 固体天体水平响应、自定义位移噪声、自转和星历 |

`bodyarray` 示例：

```yaml
Dione_TX_custom:
  body: dione
  instrument: tx
  n_stations: 4
  terrain_factor_profile: log_ramp_10mHz_100mHz_1_to_10
  lat: 0
  lon: 0
  azimuth: null
  duty_factor: 1
  detector_class: bodyarray
  mission_lifetime: 10 * 3.16e7
  rotation_epoch: 1261872000.0
  rotation_phase: 0.0
  plotrange: 0.03, 0.5, 1e-24, 1e-16
  fmin: 0.03
  fmax: 0.5
  spacing: linear
  df: 5e-5
```

`azimuth: null` 建立两个正交水平通道；数值方位角则建立一个通道。
`spacing: linear` 需要 `df`，`spacing: geometric` 需要 `npoints`。
`utilities.add_new_detector` 会验证这些字段，并可把新的命名条目追加到 YAML。

## 固体响应与噪声约定

单个水平通道的测量模型为

\[
d(t)=2T(f)\,(\hat r\cdot\mathsf h\cdot\hat e)\,h(t)+x_n(t).
\]

代码把确定性幅度响应折算到等效应变 PSD：

\[
S_h(f)=\frac{x_n(f)^2}{[2T(f)]^2N F(f)^2},
\qquad h_n(f)=\sqrt{fS_h(f)}.
\]

- \(T(f)\)：表格中的水平 Dyson 响应幅度，单位 m/strain。
- 因子 2 属于水平通道约定，与台站数无关。
- \(x_n(f)\)：单台仪器的位移噪声 ASD，单位 m/\(\sqrt{\mathrm{Hz}}\)。
- \(N\)：`n_stations`，假设各台仪器相同且噪声独立。
- \(F(f)\)：假设的信号地形放大；不采用该假设时设为 1。
- 注册响应有效频段之外的 PSD 为无穷大。
- 独立探测器的网络 SNR 平方和 Fisher 矩阵分别求和，无需天体专用 Fisher 分支。

### 自定义仪器噪声

`modules/bodynoise.py` 提供三个仪器名称：

| 名称 | 模型 |
|---|---|
| `tx` | 解析热噪声和干涉读出加速度噪声，并转换为位移 ASD |
| `lgwa_si` | 对数字化的单传感器位移 ASD 锚点作 log-log 插值 |
| `lgwa_nb` | 对应的数字化 LGWA-Nb 锚点 |

增加仪器时，在 `instrument_displacement_asd(instrument, f)` 中添加分支，返回
单位为 m/\(\sqrt{\mathrm{Hz}}\) 的单传感器位移 ASD，再在探测器 YAML 的
`instrument` 中使用该名称。噪声锚点在表外采用 log-log 端点外推，最终可用频段仍由
天体响应的有效区间限制。

### 注册新天体

1. 把响应表放入 `GWFish_Planetary/body_data/`。
2. 在 `body_data/bodies.yaml` 中添加：

   ```yaml
   my_body:
     response_file: my_body_response.txt
     response_skiprows: 3
     horizontal_response_column: 1  # NumPy 从 0 开始的列号
     valid_range_hz: [0.001, 0.5]
     ephemeris_target: my_body
     ephemeris_position_proxy: false
     ephemeris_time_step_seconds: 3600.0
     rotation_pole_ra_deg: 0.0
     rotation_pole_dec_deg: 90.0
     rotation_period_days: 1.0
   ```

3. 在探测器 YAML 中增加一个或多个 `bodyarray` 实例。

响应加载器取所选列的绝对值，并对 \(\log T\) 关于 \(\log f\) 作线性插值。
频率和幅度必须有限且为正，频率必须严格递增。无需新增投影、SNR 或 Fisher 类。

## 频率依赖地形放大因子

所有命名 profile 集中保存在 `body_data/terrain_profiles.yaml`：

```yaml
profiles:
  constant_10:
    interpolation: linear_in_log10_frequency
    frequency_hz: [0.01]
    factor: [10.0]
  log_ramp_10mHz_100mHz_1_to_10:
    interpolation: linear_in_log10_frequency
    frequency_hz: [0.01, 0.1]
    factor: [1.0, 10.0]
```

在 `bodyarray` 条目中选用：

```yaml
terrain_factor_profile: log_ramp_10mHz_100mHz_1_to_10
```

插值是 **\(F\) 对 \(\log_{10}f\) 线性**，不是 \(\log F\) 线性。节点外保持端点值。
因此示例在 10 mHz 以下为 \(F=1\)，对数频率中点为 \(F=5.5\)，100 mHz 以上为
\(F=10\)。指定 profile 后优先于标量 `terrain_factor`；不指定 profile 时保留标量路径。
`terrain_factor: 10.0` 与 `constant_10` 给出相同的等效 PSD。

该设置只作用于显式选用它的 `bodyarray`；原始 `lunararray` 和 LISA 不受影响。

## 轨道与自转

`BodyEphemeris` 使用 JPL 星历调用
`astropy.coordinates.get_body_barycentric`，再对 GPS 时间上的笛卡尔位置作线性插值。
默认月球路径改用 `MoonEphemeris`，在一小时网格上作三次插值。原始 `lunararray`
使用 `LunarStationEphemeris`：根据随包提供的 2005–2055 年坐标数据，台站局部
垂直/北/东方向和位置包含月球真实指向与天平动。LISA 使用 `SolarOrbitEphemeris`，
在 ICRS 中跟随地球真实轨道、落后地球 20 度，并包含到星座质心的光行时延迟。
`IoEphemeris` 是本项目新增的便捷封装，使用木星位置近似 Io。

台站方向采用固定自转极点和

\[
W(t)=W_0+\frac{2\pi(t-t_{\rm ref})}{P},
\]

其中 `rotation_phase` 为 \(W_0\)，`rotation_epoch` 为 \(t_{\rm ref}\)，\(P\) 来自
`rotation_period_days`。时间切片和 Fisher 参数扰动不会改变历元与初相位。该模型不是
完整的 IAU 岁差、章动或物理天平动模型。

**特别注意：**Io 和 Dione 的默认星历目标分别是 `jupiter` 和 `saturn`，其
`ephemeris_position_proxy: true` 会触发运行时警告。忽略卫星绕宿主行星的运动会引入
频率依赖的相位误差；纯相位因子不改变单探测器 SNR，但会改变多探测器相干 Fisher
定位。因此不能把这些结果称为精密卫星轨道计算。精密实现应查询卫星相对太阳系质心的
J2000/ICRF 几何状态，不使用像差修正，并根据真实卫星运动选取插值步长。

## Fisher 矩阵与 horizon

本包保留上游基于 SVD 的 `invertSVD` 和局部高斯 Fisher 近似。除距离和并合
时间的解析导数外，其余采用有限差分。波形与时间导数采用 LAL 的傅里叶约定，
并合相位导数通过有限差分计算。默认 `redefine_tf_vectors=False`，保留探测器网格；
设为 `True` 目前会明确抛出 `NotImplementedError`，该参数仅为兼容上游接口而保留。

horizon 接口接受 `Detector` 或 `Network`：

```python
distance_mpc, redshift = gw.horizon.horizon(
    {
        'mass_1': 30.0,
        'mass_2': 30.0,
        'theta_jn': 0.0,
        'ra': 1.0,
        'dec': 0.2,
        'psi': 0.0,
        'phase': 0.0,
        'geocent_time': 1261872000.0,
        'a_1': 0.0,
        'a_2': 0.0,
    },
    network,
    target_SNR=8.0,
    waveform_model='IMRPhenomD',
    waveform_class=gw.waveforms.IMRPhenomD,
    source_frame_masses=True,
)
```

低 SNR 或病态 Fisher 矩阵的参数误差不可靠。若形式天区椭圆大于全天，说明局部近似
没有物理意义；代码不会把它强行截断为物理面积。

工作区中的独立研究脚本 `calc_Dione_F/fisher_horizon.py` 使用四参数完整矩阵求逆，
并通过红移 Jacobian 把 chirp mass 协方差转换到源系。这是该研究的专用选择，不是
`compute_network_errors` 的新默认行为。

## 相对上游 GWFish 的全部主要改动

本包源自上游提交 `5a19d3bf458b8e56aeee619484bff9d0204fcbee`，并已同步至
上游提交 `8d91053da1c0c1cf1ca68bf9572b770e826a7211`（2026-12-16）。
相对该已同步上游状态，主要改动如下：

| 范围 | 改动 |
|---|---|
| 包标识 | 更名为 `GWFish_Planetary`，导入独立于上游 `GWFish`；元数据与版本统一为 1.0.0。 |
| 天体阵列 | 新增 `bodyarray`、天体注册表、响应加载、仪器噪声、通用台站几何、固定历元自转和 `BodyEphemeris`。 |
| 响应归一化 | 自有固体天体通道统一使用 \(2T\)；原始 `lunararray` 路径保持独立。 |
| 地形放大 | 新增经过验证的标量和命名频率依赖 profile；包内自有阵列默认仍为标量 \(F=10\)。 |
| 轨道诊断 | 新增宿主质心近似元数据，以及 Io、Dione 的运行时警告。 |
| 波形 | 内置 IMRPhenomD 相位导数改为相对几何频率求导，并在插值网格外采用端点值；修复 `delta_t` 初始化、TaylorF2 非整数 `maxn` 校验和 IMRPhenomD 绘图函数。 |
| 投影与 horizon | 对不一致的上游时间—频率重网格路径明确抛出 `NotImplementedError`；默认固定网格路径不变。空带内切片现在保留分量维度。 |
| 网络 Fisher | `compute_network_errors` 一致返回 `(detected, network_snr, parameter_errors, sky_localization)`；不再修改调用方参数列表，并传递 `redefine_tf_vectors`。空输入抛出 `ValueError`；求逆失败保留 SNR 并返回 `NaN` 误差，避免二次索引异常。SVD 求逆算法本身未改。 |
| 辅助与文本输出 | 修复旧辅助 horizon 路径的质量对转换和 ET 分量索引；Fisher 文本导出现在一致过滤排除参数，并正确输出字符串事件标识，不再对其套用数值格式。 |
| 工具函数 | `get_detector_psd` 通过 `Detector` 获取 PSD，支持动态天体阵列；`add_new_detector` 按类型验证字段，并写入正确的 `plotrange`。 |
| 检测报告 | `analyzeDetections` 改为要求显式的逐事件探测器 SNR 数组，不再访问不存在的 `Network.SNR`，并返回增补后的 DataFrame。 |
| 配置读取 | YAML 使用 `safe_load`；数值配置表达式仍保留上游表达式语法。 |
| CBC 示例 | 更新为当前 `Network` 和 SNR 调用签名，修正 plotrange 访问、总体文件参数和输出目录处理。 |
| 探测器目录 | 同步 CE20/CE40 与 ET 的 PSD 更新、KAGRA/LGWA 命名、LISA 轨道偏角和过时目录项删除；为兼容工作区旧脚本，保留未被新目录引用的旧 PSD 文件。 |
| 文档 | 探测器生成支持动态天体阵列 PSD；更新文档元数据、安装说明和 Read the Docs 生成步骤。 |

2026 年 12 月的上游同步还加入了零噪声似然与 Bilby 适配器、符合 LAL 约定的
波形和时间导数符号、并合相位有限差分、精密 LISA/LGWA 几何、LISA 臂响应和
T 通道噪声修正、月球三次插值以及地面探测器 PSD 更新。最后同步的上游修订将
15 km L 形 ET 几何设为默认；它不改变天体阵列、LGWA 或 LISA 的计算。这些属于
上游修正，不是本项目另设的天体阵列约定。

## 科学限制与数据质量

- Fisher 矩阵是局部高斯近似，通常要求足够高的 SNR；每个研究场景都应检查矩阵
  条件数和数值导数。
- 响应表和设计噪声曲线是模型输入，不是普适预言；结构模型不确定性可能远大于
  数值误差。
- `bodynoise.py` 中 LGWA 仪器锚点是数字化近似，与原始 `lunararray` 的表格应变
  PSD 不是同一输入路径。
- Dione 使用球平均、全固体、无全球海洋的 Pratt 参考分支，并非唯一内部结构反演。
  水平响应位于七列表格的索引 2 列，有效范围 0.001–0.5 Hz。
- `dione_validation.txt` 和 `dione_quality_control.json` 有意保留
  `strict_guide_identity_pass: false` 和 `strict_guide_response_pass: false`。
  1–20 mHz 响应另有约 3.5% 数值系统偏差；直接 Dyson 积分没有被恒等式替代。
  物理和结构不确定性更大。
- 默认 Io、Dione 位置忽略绕宿主行星的运动，限制见上文。
- 假定响应相对相位固定；未加入额外相位标定或随机的地形响应模型。
- 星历插值网格按首次查询范围缓存。若要求逐位复现已归档矩阵，应从新进程按文档
  顺序运行完整流程；不同缓存历史下的孤立重算可能因插值而有轻微差异。

## 工作区复现

配套研究工作区把科学计算脚本放在可安装包之外。在工作区根目录依次运行：

```bash
python calc_Dione_F/plot_strain_curves.py
python calc_Dione_F/horizon.py --workers 9
python calc_Dione_F/fisher_horizon.py
```

这些命令更新 `calc_Dione_F/results/` 中的 strain、horizon、Fisher、corner 图和
天区结果。旧常数 \(F=10\) 的 Dione 结果保留在 `calc_Dione/results/`。
`archive/Moon_Io_legacy_T/` 中采用旧 \(T\) 归一化的 Moon–Io 结果不能与当前
\(2T\) 结果混用。

**归档兼容性：**`calc_Dione_F` 和 `calc_localization_time` 已在 2026-12-13 上游
同步之后重算并通过验证；其他较早的工作区归档仍可能早于这些修正。傅里叶约定、
LISA、LGWA 和月球插值修正可能改变重新生成的数值结果；在把新输出视为旧结果的
替代前，仍应明确比较受影响的归档。

## 引用与许可

使用上游框架时请引用原始 GWFish 论文：

```bibtex
@ARTICLE{DupletsaHarms2023,
  author = {Dupletsa, U. and Harms, J. and Banerjee, B. and Branchesi, M. and
            Goncharov, B. and Maselli, A. and Oliveira, A. C. S. and
            Ronchini, S. and Tissino, J.},
  title = {GWFISH: A simulation software to evaluate parameter-estimation
           capabilities of gravitational-wave detector networks},
  journal = {Astronomy and Computing},
  year = {2023},
  volume = {42},
  pages = {100671},
  doi = {10.1016/j.ascom.2022.100671},
  eprint = {2205.02499},
  archivePrefix = {arXiv}
}
```

本工作采用 [Creative Commons Attribution 4.0 International License](https://creativecommons.org/licenses/by/4.0/)，
全文见 `LICENSE`。请保留上游署名，并在发表时引用所使用的灵敏度和响应数据来源。
