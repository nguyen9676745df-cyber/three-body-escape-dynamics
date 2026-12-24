# 三体逃逸后，两段距离会一直增加吗？
**数学审读样例 v0.2 · 2026-12-24 · 供独立复核，尚未经外部同行评审**

[English · long delay](delay-en.md) · [English · two-case comparison](review-en.md) · [中文一般判据](proof-zh.md) · [前一版 v0.1](https://github.com/nguyen9676745df-cyber/three-body-escape-dynamics/tree/b9c4368ec27c5e810baa614b3b1a93ad7148ac1a)

一颗星正在远离一对双星的质心。双星中的某个成员转到合适的位置时，仍可能沿视线追近它。我们想请读者检查，能否仅凭某一时刻带误差的位置和速度，判断以后还会不会出现这种短暂的追近。

## G 算例 · 超过 8.56 亿圈后才第一次追近

在一组专门构造的等质量初态里，双星先公转超过 **856,000,000 圈**，逃逸星到两颗成员的距离才先后出现首次缩短。对成员 B 的等待时间超过成员 A 的 **1022 倍**。两段距离最终仍都趋于无穷。初始外距为一亿个初始双星间距（取中心值），八个位置与速度分量各允许独立偏差 ±10⁻¹⁶。这是一个具体例子，不能用来估计这种现象在自然界出现的频率。

关键是把一整圈里最小的距离变化率夹住。逃逸星还在减速，有限距离下的速度修正约为 3/R。它要降到约 10⁻⁹ 或 10⁻¹² 的追赶优势以下，才可能发生第一次缩短。两个时间界由不等式给出，无须逐圈积分。

[中文推导与复核问题](delay-zh.md) · [精确初值与原始输出](challenge.json) · [本地事前记录](加试预测.md)

在解压目录里执行以下两条命令，只需 Python 3 标准库。第一条重算并对照保存值，第二条从初值另做有理数估计。两者共享数学前提，尚需独立审读。

```text
python -B -S challenge.py
python -B -S audit_delay.py
```

## 短时间对照 · 两个初速度只差 0.02 的算例

以下图表只属于短时间对照，两组初始外距均为 100。见[区间数据](bounds.json)和[数值事件表](events.csv)。

![两组算例中星 B 的距离变化率局部极小值](minima.svg)

图中每一点取自中心轨道的一次局部极小值。纵轴是距离的变化率，低于零意味着此刻距离正在缩小。曲线只帮助理解，不承担全时证明。图中只画 B，A 的数据也在事件表中。

### 用一个初速度区分两种结局

采用平面牛顿引力，G = 1，三个质量都为 1/2。令 x 为 A 相对 B 的位置，X 为逃逸星相对双星质心的位置，w 和 V 分别是它们的时间导数。起点 x = (1,0)，w = (0,−1)，X = (100,0)，V = (z,0)。质量固定，八个位置与速度分量各允许独立偏差 ±10⁻⁸。时间均用模型单位。

| 外向初速度 z | 前 40 个时间单位，两段距离的变化率均大于 | 稿件对后续运动的判断 |
|---|---:|---|
| 0.51 | 0.00449 | 两段距离各自都会无穷多次短暂缩小 |
| 0.53 | 0.02456 | 两段距离从起点一直增加，变化率始终大于 0.00056 |

两组的早期变化率同号，数值并不相同。0.51 取自原研究 E 组，0.53 是查看初步结果后为说明差别另选的对照组。对中心值做浮点积分，0.51 组中 B 和 A 的距离第一次出现极大值约在 102.085 和 105.212。这两个时刻是数值定位结果，仅指中心初态。全时判断依赖数学估计和区间运算。

### 怎样复核

解压后，在本目录使用 Python 3。第一条只需标准库。第二条为可选的中心轨道积分，需要 NumPy 和 SciPy。实测为 Python 3.14.5、NumPy 2.3.5、SciPy 1.17.1。两条命令只打印结果。

```text
python -B -S check_pair.py
python -B sample.py
```

- **check_pair.py** 调用原始 **certify.py**，比较两组的四个符号、下界与 bounds.json。gap 是极限逃逸速度减去该成员沿逃逸方向的最大极限投影速度。区间上端为负，才可据此认定有无穷多次追近。lower40、lower_all 分别给出前 40 个时间单位和所有未来时刻的变化率下界。下界为负不能单独证明发生追近。
- **sample.py** 调用 **experiment.py** 的积分函数，输出与 events.csv 同格式的数据。rate_min 是变化率的局部极小值，D_max、D_min 是距离的局部极大、极小。不同平台的末位数字可能不同。cases.json 原样保留研究组的 A–F 输入，本例只读 E，并改变一个分量生成对照组。
- **proof-zh.md** 为原研究稿的审读副本。这里只请核对第 2–4 节。原文提及的其余专题未随包收录。英文稿对这两组等质量情形单独列出了复核步骤。

**请优先指出两件事**  
一、对未来扰动的估计能否覆盖整个初态误差范围，特别是第 4.2 节的速度方向估计和第 4.3 节的全时下界？  
二、若已有定理能从有限时刻分别判断两段距离的行为，敬请提供文献、定理号或能否定本判断的初态。

本项目由人类组织者提出目标、追问误差与证明依据并组织审读。科研 AI 负责原始推导、代码和计算，另一 AI 负责选取对照、整理讲解、编写 G 的第二套算术检查并重新运行。尚未独立确立优先权。

---

### English quick start

For [case G](delay-en.md), run `python -B -S challenge.py` and `python -B -S audit_delay.py` to check the waiting-time bounds. The binary completes over 856 million revolutions before either individual distance first decreases. For [the two earlier cases](review-en.md), run `python -B -S check_pair.py` to check the four classifications. The optional `sample.py` uses NumPy and SciPy to reproduce events.csv for those two central states. The plot shows local minima of member B’s distance rate in that comparison only. No external review or priority claim is implied.
