# 静电能、静电平衡导体与电容器 — 核心复习笔记

## 0. 符号防坑对照表（中英文讲义切换）

英文大学物理讲义与国内高中习惯的字母完全相反，做题前先对齐符号：

| 物理量 | 国内高中习惯 | 英文讲义符号 | 国际单位（SI） | 物理直觉 |
| :--- | :---: | :---: | :---: | :--- |
| **电势** | $\varphi$ | $\varphi$（有时用 $V$） | $\text{V}$（伏特） | 空间某点的“海拔” |
| **电压 / 电势差** | $U$ | **$V$** 或 $\Delta\varphi$ | $\text{V}$（伏特） | 两点之间的“高度差” |
| **静电能 / 电势能** | $E_p$ | **$U$**（大写） | $\text{J}$（焦耳） | 系统储存的总能量 / 组装做功 |
| **电场能量密度** | — | **$u$**（小写） | $\text{J/m}^3$ | 每 $1\text{ m}^3$ 空间存的能量 |
| **库仑常数** | $k$ | $k = \dfrac{1}{4\pi\varepsilon_0}$ | $8.99 \times 10^9\text{ N}\cdot\text{m}^2/\text{C}^2$ | $\varepsilon_0 \approx 8.854 \times 10^{-12}\text{ F/m}$ |

---

## 1. 静电能（Electrostatic Energy）

### 1.1 点电荷系统（离散电荷 $\to$ 数对子法）
* **两点电荷电势能**：
  $$U_{12} = \frac{k q_1 q_2}{r_{12}}$$
  *(联动来源：既可由 $U = q_2 \varphi_1$ 直接得到，也可由库仑力积分 $W = -\int_{\infty}^{r} \frac{kq_1q_2}{r'^2}dr'$ 推出。)*
* **多点电荷总静电能（组装系统所需做的功 $W = U$）**：
  $$W = U = \sum_{i < j} \frac{k q_i q_j}{r_{ij}} = \frac{1}{2}\sum_{i=1}^{N} q_i \varphi_i$$
  * **操作口诀**：两两配对（$N$ 个电荷共 $C_N^2$ 对），每对只算一次，**电量 $q$ 必须带正负号**。结果为正代表外力克服斥力做功，结果为负代表电荷互相吸引释放能量。

### 1.2 连续带电体与电场能量密度（核心公式联动）
当电荷连续分布（如带电球体）时，无法“数对子”，必须通过**空间电场**求能量。

* **公式联动链条**：
  $$\text{电容器储能 } U = \frac{1}{2}CV^2 \xrightarrow[\text{代入 } V = Ed]{\text{代入 } C = \frac{\varepsilon_0 A}{d}} U = \frac{1}{2}\varepsilon_0 E^2 \cdot (Ad) \xrightarrow{\text{除以体积 } Ad} u = \frac{1}{2}\varepsilon_0 E^2 = \frac{1}{8\pi k}E^2$$
* **总能量积分公式（切洋葱法）**：
  $$U = \iiint u \, dV = \frac{1}{8\pi k} \iiint E^2 \, dV$$
  * 对球对称分布，取薄球壳体积微元 $dV = 4\pi r^2 \, dr$，化简为：
    $$U = \int_{0}^{\infty} \frac{1}{2k} E(r)^2 r^2 \, dr$$

### 1.3 必背经典球体储能结论
1. **均匀带电绝缘实心球**（半径 $R$，总电量 $Q$）：
   * 球内（$r < R$）：$E_{\text{内}} = \dfrac{kQ}{R^3}r \implies U_{\text{内}} = \dfrac{1}{10}\dfrac{kQ^2}{R}$
   * 球外（$r > R$）：$E_{\text{外}} = \dfrac{kQ}{r^2} \implies U_{\text{外}} = \dfrac{1}{2}\dfrac{kQ^2}{R}$
   * **总静电能**：
     $$U = \frac{3}{5}\frac{kQ^2}{R} = \frac{3Q^2}{20\pi\varepsilon_0 R}$$
2. **薄球壳 / 导体球**（内部 $E=0$，只有外部有电场）：
   $$U = \frac{1}{2}\frac{kQ^2}{R} = \frac{Q^2}{8\pi\varepsilon_0 R}$$

---

## 2. 静电平衡导体与接地（Conductors & Grounding）

### 2.1 导体三大铁律
1. **金属内部电场恒为零（$E_{\text{肉里}} = 0$）**：
   在金属壁内部作高斯面，包裹的总电荷必为 $0$。因此，**空腔内壁的感应电荷必然与空腔内部包裹的电荷等量异号**（完全屏蔽）。
2. **孤立导体电荷守恒（未接地时）**：
   $$Q_{\text{内表面}} + Q_{\text{外表面}} = Q_{\text{导体总电荷}}$$
3. **接地（Grounded）即零电势（$\varphi = 0$）**：
   导体一旦接地，电荷可与大地自由交换（不再守恒），唯一且最强的条件是：**该导体表面总电势 $\varphi = 0$**。

### 2.2 球壳电势叠加法则（防错核心）
计算多层同心球壳某处的总电势时，将**每一层球壳的贡献独立算出再代数相加**。对于单个带电量为 $q$、半径为 $R$ 的薄球壳：
* **站在球壳内部或表面（$r \le R$）** —— **高原平地法则**：
  $$\varphi = \frac{kq}{R} \quad (\text{分母用球壳自身半径 } R)$$
* **站在球壳外部（$r > R$）** —— **等效点电荷法则**：
  $$\varphi = \frac{kq}{r} \quad (\text{分母用测量点到球心的距离 } r\text{，绝不是两壳间距 } b-a)$$

---

## 3. 电容器（Capacitance）与串并联

### 3.1 电容定义与万能三步推导法
* **定义式**：$C = \dfrac{Q}{V}$（电容只取决于几何尺寸与介质，与 $Q, V$ 无关）。
* **任意形状电容推导 3 步走**：
  1. 假设两极板带等量异号电荷 $+Q$ 和 $-Q$；
  2. 用高斯定理求出两极板之间的电场分布 $E(r)$；
  3. 沿电场线积分求电势差 $V = \int E \, dr$，代入 $C = \dfrac{Q}{V}$ 消去 $Q$。

### 3.2 三大经典几何电容公式

| 几何结构 | 电容公式 $C$ | 关键记忆点 |
| :--- | :--- | :--- |
| **平行板电容器**（面积 $A$，间距 $d$） | $C = \dfrac{\varepsilon_0 A}{d}$ | 面积越大越能装，间距越小越能装 |
| **同轴圆柱电缆**（内半径 $a$，外半径 $b$，长 $L$） | $C = \dfrac{2\pi\varepsilon_0 L}{\ln(b/a)}$ | 单位长度电容：$C' = \dfrac{2\pi\varepsilon_0}{\ln(b/a)}$（注意 $b>a \implies \ln\frac{b}{a}>0$） |
| **孤立导体球**（半径 $R$，另一极在无穷远） | $C = 4\pi\varepsilon_0 R = \dfrac{R}{k}$ | 半径越大，容电量越大 |

### 3.3 电容器储能与“断电/通电”抉择
$$U = \frac{1}{2}CV^2 = \frac{Q^2}{2C} = \frac{1}{2}QV$$
* **断开电池（Isolated / Charged then disconnected）**：**电荷 $Q$ 恒定不变** $\implies$ 必须用 **$U = \dfrac{Q^2}{2C}$**（此时插金属板或电介质使 $C$ 增大，能量 $U$ 反而**减小**，差值转化为热能/机械功损失）。
* **接通电池（Connected to a battery）**：**电压 $V$ 恒定不变** $\implies$ 必须用 **$U = \dfrac{1}{2}CV^2$**（$C$ 增大，能量 $U$ 增大）。

### 3.4 串并联判断与电路化简技巧
* **并联（Parallel）**：两极板分别接在一起（**电压 $V$ 相等**） $\implies C_{\text{eq}} = C_1 + C_2$
* **串联（Series）**：首尾顺次相连、中间无分叉（**电荷 $Q$ 相等**） $\implies \dfrac{1}{C_{\text{eq}}} = \dfrac{1}{C_1} + \dfrac{1}{C_2}$（两电容串联速算：$\dfrac{C_1 C_2}{C_1 + C_2}$）
* **电路图化简口诀**：**先砍悬空废枝**（不接电源的悬空端点视为断路，直接擦除），再从一端出发顺着电流找分叉。

---

## 4. 电介质（Dielectrics）

### 4.1 核心效应
在电容器极板间充满相对介电常数为 $\kappa$（或 $K_e$）的绝缘介质后：
* 电场减弱为原来的 $\dfrac{1}{\kappa}$：$E = \dfrac{E_0}{\kappa}$
* 电容放大为原来的 $\kappa$ 倍：**$C = \kappa C_0$**（即把公式里的 $\varepsilon_0$ 替换为 $\kappa\varepsilon_0$）。

### 4.2 复合电介质填充判断（核心考法）
1. **沿极板面积切分 / 沿电缆长度分段（左右并排）** $\implies$ 两部分承受相同电压 $\implies$ **并联（直接相加）**。
2. **沿电场方向分层 / 同轴电缆内外套层（里外叠放）** $\implies$ 电场线依次穿过两层 $\implies$ **串联（倒数相加）**。

---

## 5. 五大典型母题速查（解题模板）

### 母题 1：多点电荷组装做功
* **场景**：中心 $+q$，周围等边三角形顶点三个 $-q$（距中心 $R$）。
* **解法**：
  * 几何关系：外圈两两间距为 $\sqrt{3}R$。
  * 数对子（共 6 对）：3 对 $(+q, -q)$ 间距 $R$，3 对 $(-q, -q)$ 间距 $\sqrt{3}R$。
  * $W = 3\dfrac{k(+q)(-q)}{R} + 3\dfrac{k(-q)(-q)}{\sqrt{3}R} = \dfrac{kq^2}{R}(\sqrt{3}-3)$。

### 母题 2：同心导体球壳 + 接地求储能
* **场景**：内导体球（半径 $a$）接地，外薄球壳（半径 $b$）带电 $Q$，求系统静电能。
* **解法**：
  1. 设内球感应电荷为 $q_a$，利用接地 $\varphi(a) = 0$：
     $$\frac{kq_a}{a} + \frac{kQ}{b} = 0 \implies q_a = -\frac{a}{b}Q$$
  2. 套用 $U = \frac{1}{2}q_a\varphi(a) + \frac{1}{2}Q\varphi(b)$（第一项为 $0$）：
     $$\varphi(b) = \frac{kq_a}{b} + \frac{kQ}{b} = \frac{kQ(b-a)}{b^2} \implies U = \frac{1}{2}Q\varphi(b) = \frac{Q^2}{8\pi\varepsilon_0}\left(\frac{b-a}{b^2}\right)$$

### 母题 3：空心金属管屏蔽 + 面电荷密度
* **场景**：电中性厚壁空心金属管（内半径 $R_1$，外半径 $R_2$，长 $L$），轴心穿有线密度为 $\lambda$ 的带电细丝。
* **解法**：
  1. 金属壁内 $E=0 \implies$ 内壁感应电荷 $Q_{\text{内}} = -\lambda L \implies \sigma_1 = \dfrac{-\lambda L}{2\pi R_1 L} = -\dfrac{\lambda}{2\pi R_1}$。
  2. 导体整体电中性 $\implies$ 外壁电荷 $Q_{\text{外}} = +\lambda L \implies \sigma_2 = \dfrac{+\lambda L}{2\pi R_2 L} = +\dfrac{\lambda}{2\pi R_2}$。

### 母题 4：电容器插入金属导体求能量损失
* **场景**：带电量为 $Q$ 的孤立同轴圆柱电容器（$R_1, R_2$），在空隙中同轴插入两个厚度为 $d$ 的金属圆筒（内半径分别为 $b, c$），以及一个插在 $R_1$ 内部的圆筒（半径 $a < R_1$）。
* **解法**：
  1. $a < R_1$ 位于零电场区，**完全无效，忽略**。
  2. 金属筒内部 $E=0$，相当于将原本 $[R_1, R_2]$ 的空隙切割为三段串联圆柱电容：$[R_1, b]$、$[b+d, c]$、$[c+d, R_2]$。
  3. 断开电源 $Q$ 不变，用 $U_{\text{lost}} = \dfrac{Q^2}{2C_i} - \dfrac{Q^2}{2C_f}$，对数相减消去 $R_1, R_2$：
     $$U_{\text{lost}} = \frac{Q^2}{4\pi\varepsilon_0 L}\ln\left(\frac{(b+d)(c+d)}{bc}\right)$$

### 母题 5：同轴电缆复合电介质填充（内外半径 $a, b$）
* **情况 A（左右分段填充）**：长度 $\alpha L$ 填 $\kappa_1$，剩余 $(1-\alpha)L$ 填 $\kappa_2$ $\implies$ **并联**：
  $$C' = \frac{2\pi\varepsilon_0 \left[\alpha\kappa_1 + (1-\alpha)\kappa_2\right]}{\ln(b/a)}$$
* **情况 B（内外套层填充）**：半径 $a \to r_m$ 填 $\kappa_1$，半径 $r_m \to b$ 填 $\kappa_2$ $\implies$ **串联**：
  $$\frac{1}{C'} = \frac{1}{2\pi\varepsilon_0}\left[\frac{\ln(r_m/a)}{\kappa_1} + \frac{\ln(b/r_m)}{\kappa_2}\right]$$