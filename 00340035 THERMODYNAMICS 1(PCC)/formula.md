# 热力学 I（Thermodynamics I）核心公式表

本公式表整理自课程 034035（Lecture 1 – Lecture 5）讲义。

---

## Lecture 1：基本概念与状态性质（Basic Concepts）

| 概念 / 名称 | 公式 | 说明与单位 |
| :--- | :--- | :--- |
| **比容（Specific volume）** | $v = \frac{V}{m}$ | 强度性质（Intensive property），单位 $\text{m}^3/\text{kg}$ |
| **状态性质变化（全微分）** | $\int_{1}^{2} dF = F_2 - F_1$ | 状态性质 $F$ 仅取决于初末状态，与过程路径无关 |
| **循环积分（热力学循环）** | $\oint dF = 0$ | 状态性质沿任意闭合循环的积分为零 |
| **全微分充要条件** | $\frac{\partial M}{\partial Y} = \frac{\partial N}{\partial X}$ | 对于 $\delta F = M(X,Y)dX + N(X,Y)dY$，满足此式则 $\delta F = dF$ 为全微分 |
| **温标换算（摄氏与华氏）** | $T(^\circ\text{C}) = \frac{5}{9}\left[T(^\circ\text{F}) - 32\right]$ | 冰点 $0^\circ\text{C} = 32^\circ\text{F}$，沸点 $100^\circ\text{C} = 212^\circ\text{F}$ |

---

## Lecture 2：能量与闭口系统热力学第一定律（Closed Systems）

| 概念 / 名称 | 公式 | 说明与单位 |
| :--- | :--- | :--- |
| **机械功定义** | $W = \int_{S_1}^{S_2} \vec{F} \cdot d\vec{S}$ | 宏观力与位移的点积积分 |
| **热力学功的度量** | $W = mg\Delta h$ | 唯一外部效应为重力场中重物高度变化；$W>0$ 系统对外做功，$W<0$ 外界对系统做功 |
| **等效外压（活塞-气缸-弹簧）** | $p_e = p_a + \frac{mg}{A} + \frac{F}{A}$ | $p_a$ 为大气压，$mg/A$ 为活塞压强，$F/A$ 为弹簧压强 |
| **可压缩系统边界功（一般过程）** | $W_{12} = \int_{1}^{2} p_e dV \le \int_{1}^{2} p_{\text{gas}} dV$ | 膨胀时 $dV>0, p_e \le p_{\text{gas}}$；压缩时 $dV<0, p_e \ge p_{\text{gas}}$ |
| **准静态边界功** | $W = \int_{1}^{2} p_e dV = \int_{1}^{2} p_{\text{gas}} dV$ | 任意瞬间均处于平衡态，满足 $p_{\text{gas}} = p_e$ |
| **弹簧做功（准静态示例）** | $W_{12} = -\int_{x_1}^{x_2=0} kx \, dx = \frac{kx_1^2}{2} = \frac{M^2 g^2}{2k}$ | 每步平衡 $m(x)g = kx$；若突然移去重物（非准静态），则 $W_{12} = 0$ |
| **能量的定义（绝热功）** | $E_2 - E_1 = \Delta E = -W_{\text{adiab}}$ | 绝热过程功仅取决于初末状态 |
| **过程量与状态量积分区别** | $\int_{1}^{2} dE = E_2 - E_1$ <br> $\int_{1}^{2} \delta W = W_{12} \neq W_2 - W_1$ <br> $\int_{1}^{2} \delta Q = Q_{12} \neq Q_2 - Q_1$ | $Q$ 和（非绝热）$W$ 均为路径函数，不是状态性质；$Q>0$ 系统吸热，$Q<0$ 系统放热 |
| **总能量变化组成** | $E_2 - E_1 = (KE_2 - KE_1) + (PE_2 - PE_1) + (U_2 - U_1)$ | 总能量 = 动能 $KE$ + 势能 $PE$ + 内能 $U$，单位 $\text{J}$ |
| **第一定律（有限过程）** | $E_2 - E_1 = Q - W$ | 闭口系统在 $\Delta t = t_2 - t_1$ 内的能量守恒，单位 $\text{J}$ |
| **第一定律（微分形式）** | $dE = \delta Q - \delta W$ | 单位 $\text{J}$ |
| **第一定律（速率形式）** | $\frac{dE}{dt} = \dot{Q} - \dot{W}$ | 单位 $\text{J/s}$ 或 $\text{W}$ |
| **机械功率** | $\dot{W} = \vec{F} \cdot \vec{v}$ | 单位 $\text{J/s} = \text{W}$ |

---

## Lecture 3：简单系统与工质性质评估（Simple Systems & Properties）

### 1. 状态方程、内能、焓与比热容

| 概念 / 名称 | 公式 | 说明与单位 |
| :--- | :--- | :--- |
| **质量与密度关系** | $\rho V = m$ | 闭口系统质量恒定，$\rho$ 与 $V$ 不相互独立 |
| **状态方程一般形式** | $F(p, T, V) = 0 \quad \text{或} \quad f(p, T, v) = 0$ | 简单可压缩系统由两个独立强度性质确定状态 |
| **简单系统第一定律** | $\Delta U = Q - W$ | 处于平衡态的简单系统（忽略宏观动能、势能变化） |
| **比内能全微分** | $du = \left(\frac{\partial u}{\partial T}\right)_v dT + \left(\frac{\partial u}{\partial v}\right)_T dv$ | $u = u(T, v)$，单位 $\text{J/kg}$ |
| **定容比热容** | $c_v = \frac{C_v}{m} = \left(\frac{\partial u}{\partial T}\right)_v$ | 单位 $\text{J/(kg}\cdot\text{K)}$ |
| **定容过程内能变化** | $u_2 - u_1 = \int_{1}^{2} c_v dT$ <br> $U_2 - U_1 = m \int_{1}^{2} c_v dT$ | 定容过程 $dv = 0$ |
| **定压过程能量方程** | $Q - W^x = \Delta U + p\Delta V = \Delta(U + pV) = \Delta H$ | $p_1 = p_2 = p_e$，$W^x < 0$ 为非准静态功 |
| **焓与比焓定义** | $H = U + pV \text{ [J]}$ <br> $h = u + pv \text{ [J/kg]}$ | 组合状态性质 |
| **比焓全微分** | $dh = \left(\frac{\partial h}{\partial T}\right)_p dT + \left(\frac{\partial h}{\partial p}\right)_T dp$ | $h = f(p, T)$ |
| **定压比热容** | $c_p = \frac{C_p}{m} = \left(\frac{\partial h}{\partial T}\right)_p$ | 单位 $\text{J/(kg}\cdot\text{K)}$ |
| **定压过程焓变** | $h_2 - h_1 = \int_{1}^{2} c_p dT$ <br> $H_2 - H_1 = m \int_{1}^{2} c_p dT$ | 定压过程 $dp = 0$ |

### 2. 相变、干度、查表插值与压缩液体近似

| 概念 / 名称 | 公式 | 说明与单位 |
| :--- | :--- | :--- |
| **相区温度判据** | 过冷/压缩液体：$T < T_{\text{sat}}$ <br> 过热蒸汽：$T > T_{\text{sat}}$ | $T_{\text{sat}}$ 为对应压力下的饱和温度 |
| **干度（Quality）** | $x = \frac{m_{\text{vapor}}}{m_{\text{liquid}} + m_{\text{vapor}}}$ | 气液两相区参数，满足 $0 \le x \le 1$ |
| **线性插值公式** | $\frac{T_L - T}{T_H - T_L} = \frac{v_L - v}{v_H - v_L}$ | 下标 $L$ 为表中较低值，$H$ 为表中较高值 |
| **两相区比容** | $v = (1-x)v_f + x v_g = v_f + x(v_g - v_f) = v_f + x v_{fg}$ | 下标 $f$ 表示饱和液体，$g$ 表示饱和蒸汽 |
| **两相区通用性质公式** | $\Pi = \Pi_f + x(\Pi_g - \Pi_f) = \Pi_f + x\Pi_{fg}$ | $\Pi$ 可代表 $v, u, h, s$ 等比性质 |
| **压缩液体近似（比容、内能）** | $v(T,p) \approx v_f(T), \quad u(T,p) \approx u_f(T)$ | 压缩液体性质对压力不敏感，可按同温饱和液体近似 |
| **压缩液体近似（比焓）** | $h(T,p) \approx h_f(T) + v_f(T)\left[p - p_{\text{sat}}(T)\right]$ | 由 $h \approx u_f(T) + pv_f(T)$ 与 $h_f = u_f + p_{\text{sat}}v_f$ 推得 |
| **不可压缩液体微分关系** | $du \approx c_v dT, \quad dh \approx du + v dp$ | 定压时 $dh = c_p dT = du = c_v dT$；定温时 $dh = v dp$ |
| **液态水经验近似（定压）** | $c_p \approx c_v \approx 4.2 \text{ kJ/(kg}\cdot\text{K)}$ <br> $u \approx h \approx 4.2 T \text{ [kJ/kg]}$ | 此处温度 $T$ 的单位为 $^\circ\text{C}$ |

---

## Lecture 4：理想气体状态方程与典型过程（Ideal Gas）

### 1. 状态方程与比热容关系

| 概念 / 名称 | 公式 | 说明与单位 |
| :--- | :--- | :--- |
| **理想气体状态方程** | $pv = RT$ <br> $pV = mRT$ <br> $pV = n\bar{R}T$ | $p$ [Pa]，$v$ [$\text{m}^3/\text{kg}$]，$T$ [K]，$n$ 为摩尔数 |
| **开尔文温标换算** | $T(\text{K}) = T(^\circ\text{C}) + 273.15$ | 理想气体方程中必须使用绝对温度 |
| **气体常数** | $R = \frac{\bar{R}}{M}$ | 通用气体常数 $\bar{R} = 8.314 \text{ kJ/(kmol}\cdot\text{K)}$，$M$ 为分子量 [kg/kmol] |
| **定质量两状态关系** | $\frac{p_1 V_1}{T_1} = \frac{p_2 V_2}{T_2}$ | 适用于闭口系统中的理想气体 |
| **压缩因子（Compressibility factor）** | $Z = \frac{pv}{RT}$ | 衡量偏离理想气体的程度；理想气体 $Z = 1$ |
| **理想气体内能与定容比热** | $u = u(T), \quad c_v(T) = \frac{du}{dT}$ <br> $u(T_2) - u(T_1) = \int_{T_1}^{T_2} c_v(T) dT$ | 内能仅是温度的函数 |
| **理想气体焓与定压比热** | $h = h(T), \quad c_p(T) = \frac{dh}{dT}$ <br> $h(T_2) - h(T_1) = \int_{T_1}^{T_2} c_p(T) dT$ | 焓仅是温度的函数 |
| **定比热容假设下的 $\Delta U, \Delta H$** | $\Delta U = m c_v \Delta T, \quad \Delta H = m c_p \Delta T$ | 适用于比热容在温度范围内近似为常数时 |
| **迈耶公式（Mayer's Relation）** | $c_p(T) = c_v(T) + R$ | 由 $h(T) = u(T) + RT$ 对 $T$ 求导得到 |
| **比热比（绝热指数）** | $k(T) = \frac{c_p(T)}{c_v(T)}$ | 单原子气体（He, Ar）：$k=\frac{5}{3}, c_v=\frac{3}{2}R, c_p=\frac{5}{2}R$；双原子气体（Air, $\text{O}_2, \text{N}_2, \text{H}_2$）：$k=\frac{7}{5}, c_v=\frac{5}{2}R, c_p=\frac{7}{2}R$ |
| **$c_p, c_v$ 与 $k, R$ 的关系** | $c_p(T) = \frac{kR}{k-1}, \quad c_v(T) = \frac{R}{k-1}$ | 由 $c_p - c_v = R$ 与 $k = c_p / c_v$ 联立得出 |

### 2. 理想气体闭口系统准静态过程（定比热容）

| 过程类型 | 过程方程与状态关系 | 功 $W$ | 热量 $Q$ |
| :--- | :--- | :--- | :--- |
| **定容过程（Isochoric）** <br> $n = \pm\infty$ | $V = \text{const}$ | $W = 0$ | $Q = \Delta U = m c_v (T_2 - T_1)$ |
| **定压过程（Isobaric）** <br> $n = 0$ | $p = \text{const}$ | $W = p(V_2 - V_1) = mR(T_2 - T_1)$ | $Q = \Delta H = m c_p (T_2 - T_1)$ |
| **定温过程（Isothermal）** <br> $n = 1$ | $T = \text{const}, \quad pV = \text{const}$ <br> $\Delta u = \Delta h = 0$ | $W = mRT \ln\frac{V_2}{V_1} = p_1 V_1 \ln\frac{p_1}{p_2}$ | $Q = W = mRT \ln\frac{V_2}{V_1} = p_1 V_1 \ln\frac{p_1}{p_2}$ |
| **准静态绝热过程（Adiabatic）** <br> $n = k$ | $pV^k = \text{const}, \quad TV^{k-1} = \text{const}, \quad \frac{p^{\frac{k-1}{k}}}{T} = \text{const}$ <br> $\frac{T_2}{T_1} = \left(\frac{V_1}{V_2}\right)^{k-1} = \left(\frac{p_2}{p_1}\right)^{\frac{k-1}{k}}, \quad \frac{p_2}{p_1} = \left(\frac{V_2}{V_1}\right)^{-k}$ | $W = -\Delta U = m c_v (T_1 - T_2)$ <br> $= \frac{p_1 V_1 - p_2 V_2}{k-1} = \frac{mRT_1}{k-1}\left[1 - \left(\frac{p_2}{p_1}\right)^{\frac{k-1}{k}}\right]$ | $Q = 0$ |
| **多变过程（Polytropic）** <br> $n \neq 1$ | $pv^n = \text{const}$ <br> $\frac{T_2}{T_1} = \left(\frac{p_2}{p_1}\right)^{\frac{n-1}{n}} = \left(\frac{V_1}{V_2}\right)^{n-1}$ | $W = \frac{p_2 V_2 - p_1 V_1}{1-n}$ （任意工质通用） <br> $W = \frac{mR(T_2 - T_1)}{1-n}$ （理想气体） | $Q = \Delta U + W = m c_v \left(\frac{n-k}{n-1}\right)(T_2 - T_1)$ |

---

## Lecture 5：控制体的质量与能量分析（Control Volumes）

### 1. 质量守恒与能量守恒方程

| 概念 / 名称 | 公式 | 说明与单位 |
| :--- | :--- | :--- |
| **控制体质量速率平衡** | $\frac{dm_{cv}}{dt} = \sum_i \dot{m}_i - \sum_e \dot{m}_e$ | 多进多出开口系统（$i$ 入口，$e$ 出口） |
| **质量流量（Mass flow rate）** | $\dot{m} = \int_A \rho \hat{V}_n dA$ <br> 均匀流：$\dot{m} = \rho A \hat{V} = \frac{A\hat{V}}{v}$ | $\hat{V}$ 为流速，$A$ 为截面积，单位 $\text{kg/s}$ |
| **稳态质量平衡** | $\frac{dm_{cv}}{dt} = 0 \implies \sum_i \dot{m}_i = \sum_e \dot{m}_e$ | 控制体内性质不随时间变化 |
| **控制体总功分解** | $\dot{W} = \dot{W}_{CV} + (p_e A_e)\hat{V}_e - (p_i A_i)\hat{V}_i$ <br> $= \dot{W}_{CV} + \dot{m}_e (p_e v_e) - \dot{m}_i (p_i v_i)$ | 分为控制体其他功 $\dot{W}_{CV}$ 与流动功（Flow work），单位 $\text{W}$ |
| **控制体第一定律（未合并流动功）** | $\frac{dE_{cv}}{dt} = \dot{Q} - \dot{W} + \dot{m}_i\left(u_i + \frac{\hat{V}_i^2}{2} + gz_i\right) - \dot{m}_e\left(u_e + \frac{\hat{V}_e^2}{2} + gz_e\right)$ | 单进单出形式 |
| **控制体第一定律（通用焓形式）** | $\frac{dE_{cv}}{dt} = \dot{Q} - \dot{W}_{CV} + \sum_i \dot{m}_i\left(h_i + \frac{\hat{V}_i^2}{2} + gz_i\right) - \sum_e \dot{m}_e\left(h_e + \frac{\hat{V}_e^2}{2} + gz_e\right)$ | 引入 $h = u + pv$；滞止焓（Stagnation enthalpy）$h^o = h + \frac{\hat{V}^2}{2}$ |
| **稳态控制体第一定律** | $\dot{Q} + \sum_i \dot{m}_i\left(h_i + \frac{\hat{V}_i^2}{2} + gz_i\right) = \dot{W}_{CV} + \sum_e \dot{m}_e\left(h_e + \frac{\hat{V}_e^2}{2} + gz_e\right)$ | 稳态条件 $\frac{dE_{cv}}{dt} = 0$，输入总能率等于输出总能率 |

### 2. 常见稳态工程设备的简化公式

| 设备名称 | 典型假设 | 核心方程 |
| :--- | :--- | :--- |
| **喷管与扩压管（Nozzles & Diffusers）** | $\dot{m}_1 = \dot{m}_2 = \dot{m}$，$\dot{W}_{CV} = 0$，$\Delta z \approx 0$ | 一般：$0 = \dot{Q}_{CV} + \dot{m}\left[(h_1 - h_2) + \left(\frac{\hat{V}_1^2}{2} - \frac{\hat{V}_2^2}{2}\right)\right]$ <br> 绝热喷管出口速度：$\hat{V}_2 = \sqrt{\hat{V}_1^2 + 2(h_1 - h_2)} \text{ [m/s]}$ |
| **透平（Turbines）** | $\dot{m}_1 = \dot{m}_2 = \dot{m}$，对外输出功 $\dot{W}_{CV} > 0$（绝热时输出功最大） | $\dot{W}_{CV} = \dot{m}\left[(h_1 - h_2) + \left(\frac{\hat{V}_1^2}{2} - \frac{\hat{V}_2^2}{2}\right) + g(z_1 - z_2)\right] + \dot{Q}_{CV}$ |
| **泵与压缩机（Pumps & Compressors）** | $\dot{m}_1 = \dot{m}_2 = \dot{m}$，消耗功 $\dot{W}_{CV} < 0$ | $\dot{W}_{CV} = \dot{m}\left[(h_1 - h_2) + \left(\frac{\hat{V}_1^2}{2} - \frac{\hat{V}_2^2}{2}\right) + g(z_1 - z_2)\right] + \dot{Q}_{CV}$ |
| **换热器（Heat Exchangers）** | $\dot{W}_{CV} = 0$，忽略动能和势能变化；$\dot{m}_{c,1}=\dot{m}_{c,2}=\dot{m}_c$，$\dot{m}_{h,3}=\dot{m}_{h,4}=\dot{m}_h$ | 整体绝热：$\dot{m}_c(h_1 - h_2) + \dot{m}_h(h_3 - h_4) = 0$ <br> 单侧流体（如热流体）：$\dot{m}_h(h_3 - h_4) + \dot{Q} = 0$ |
| **节流装置（Throttling Devices）** | 绝热 $\dot{Q} = 0$，无功 $\dot{W} = 0$，忽略动能和势能变化 | $h_1 = h_2$（等焓过程） |
| **混合室（Mixing Chamber）** | 绝热 $\dot{Q} = 0$，无功 $\dot{W} = 0$，忽略动能和势能变化 | 质量平衡：$\dot{m}_1 + \dot{m}_2 = \dot{m}_3$ <br> 能量平衡：$\dot{m}_1 h_1 + \dot{m}_2 h_2 = \dot{m}_3 h_3$ |


