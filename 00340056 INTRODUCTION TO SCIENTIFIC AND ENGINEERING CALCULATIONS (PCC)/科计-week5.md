# 线性方程组的迭代解法：Jacobi、Gauss–Seidel 与 SOR

> **课程**：GTIIT Course 034056 — Introduction to Scientific and Engineering Calculations  
> **涵盖范围**：Lecture 7（Iterative Methods for Linear Systems） & Lecture 8（Convergence of Iterative Methods and SOR）

---

## 一、为什么要使用迭代法？（背景与动机）

### 1. 工程中的线性方程组 $A\mathbf{x} = \mathbf{b}$
在科学与工程计算中，大量物理守恒定律与离散化模型最终都会转化为 $n$ 个未知数的线性方程组 $A\mathbf{x} = \mathbf{b}$：
- **结构力学（Structures）**：桁架每个节点的受力平衡 $\sum F_x = 0, \sum F_y = 0$，求解各杆件内力。
- **电路分析（Circuits）**：每个节点的电流守恒（基尔霍夫定律 + 欧姆定律 $I = (V_i - V_j)/R$），求解各节点电压 $V_i$。
- **微分方程数值解（Differential Equations）**：在网格 $t_i = ih$ 上用差分近似二阶导数 $y''(t_i) \approx \frac{y_{i-1} - 2y_i + y_{i+1}}{h^2}$，将 $y'' = -g$ 转化为每个网格点上的线性方程 $y_{i-1} - 2y_i + y_{i+1} = -gh^2$。
- **化学配平（Chemistry）**：根据元素原子守恒列线性方程（如甲烷燃烧 $x_1\text{CH}_4 + x_2\text{O}_2 \to x_3\text{CO}_2 + x_4\text{H}_2\text{O}$）。

### 2. 为什么不用高斯消元法？
工程中遇到的线性方程组通常具备两大特点：**规模极大**（$n$ 动辄几千到上百万）且**高度稀疏（Sparse）**（矩阵 $A$ 中绝大多数元素为 $0$）。
- **高斯消元法（直接法）**：总运算量约为 $\frac{n^3}{3}$ 次。当 $n = 10^6$ 时，即便计算机每秒执行 $10^9$ 次运算，也需要运行 **约 10 年**。
- **迭代法（Iterative Methods）**：借鉴求解单变量方程 $f(x)=0$ 时的**不动点迭代**思想——先猜一个初始解 $\mathbf{x}^{(0)}$，然后一轮一轮地修正它，生成序列 $\mathbf{x}^{(1)}, \mathbf{x}^{(2)}, \dots$，期望 $\mathbf{x}^{(k)} \to \mathbf{x}$。
  - **一次 Sweep（扫描）**：将所有 $n$ 个未知数全部更新一遍称为一次 Sweep。
  - 对于稀疏矩阵，每次 Sweep 只需对**非零元素**做少量运算，速度极快。

---

## 二、核心思想与矩阵拆分（Matrix Splitting）

### 1. 分量改写思路
对于线性方程组 $A\mathbf{x} = \mathbf{b}$，第 $i$ 个方程为：
$$a_{i1}x_1 + a_{i2}x_2 + \dots + a_{ii}x_i + \dots + a_{in}x_n = b_i$$

只要主对角线元素 $a_{ii} \neq 0$，就把 $x_i$ 留在等式左边，其余所有项移到右边并除以 $a_{ii}$：
$$x_i = \frac{1}{a_{ii}} \left( b_i - \sum_{j \neq i} a_{ij}x_j \right), \quad i = 1, \dots, n$$

### 2. 矩阵拆分：$A = D - L - U$
为了统一分析各类迭代法，我们将系数矩阵 $A$ 拆分为三个部分：
$$A = D - L - U$$
- **$D$（Diagonal）**：仅保留 $A$ 的主对角线元素，其余全为 $0$。
- **$-L$（Strictly Lower）**：$A$ 主对角线**下方**的部分（注意带负号，因此 **$L$ 等于对角线下方元素全部取反**）。
- **$-U$（Strictly Upper）**：$A$ 主对角线**上方**的部分（同理，**$U$ 等于对角线上方元素全部取反**）。
- **记忆技巧**：$L + U = D - A$（把 $A$ 的主对角线清零，非对角线元素全部变号）。

---

## 三、Jacobi 迭代法（雅可比法）

### 1. 通俗原理与公式
**核心原则：全用旧值，同步更新。**  
在计算第 $k$ 轮的新值 $\mathbf{x}^{(k)}$ 时，右边代入的全部是上一轮（第 $k-1$ 轮）的旧值 $\mathbf{x}^{(k-1)}$。
- **优点**：每个未知数的更新互相独立，非常适合**并行计算**。
- **缺点**：需要维护两个数组（`old` 和 `new`），且收敛通常较慢。

**分量公式**：
$$x_i^{(k)} = \frac{1}{a_{ii}} \left( b_i - \sum_{j \neq i} a_{ij}x_j^{(k-1)} \right), \quad i = 1, \dots, n$$

**矩阵形式**：
由 $(D - L - U)\mathbf{x} = \mathbf{b}$ 得 $D\mathbf{x}^{(k)} = (L + U)\mathbf{x}^{(k-1)} + \mathbf{b}$，两边左乘 $D^{-1}$：
$$\mathbf{x}^{(k)} = T_j \mathbf{x}^{(k-1)} + \mathbf{c}_j, \quad \text{其中 } T_j = D^{-1}(L + U), \quad \mathbf{c}_j = D^{-1}\mathbf{b}$$

### 2. 伪代码（Algorithm 7.1）

```text
INPUT:  n; entries a_ij of A; b; XO = x(0); TOL; N0
OUTPUT: approximate solution x, or failure

Step 1: Set k = 1.
Step 2: While k <= N0 do Steps 3-6:
Step 3:    For i = 1, ..., n set
              x_i = (b_i - sum_{j != i} a_ij * XO_j) / a_ii
Step 4:    If ||x - XO||_inf < TOL * ||x||_inf then
              OUTPUT(x); STOP. (Success)
Step 5:    Set k = k + 1.
Step 6:    For i = 1, ..., n set XO_i = x_i.
Step 7: OUTPUT('Method failed'); STOP.
```

### 3. 详细例题 1：Example 7.1（二元方程组手算与误差规律）

**题目**：用 Jacobi 法求解方程组（精确解为 $\mathbf{x} = (1, 1)$），初始猜测 $\mathbf{x}^{(0)} = (0, 0)$：
$$\begin{cases} E_1: 4x_1 + x_2 = 5 \\ E_2: 2x_1 + 3x_2 = 5 \end{cases}$$

**解题过程**：
1. **改写迭代公式**：
   $$x_1^{(k)} = \frac{1}{4}\left(5 - x_2^{(k-1)}\right), \qquad x_2^{(k)} = \frac{1}{3}\left(5 - 2x_1^{(k-1)}\right)$$
2. **逐轮迭代**：
   - **Sweep 1（代入 $(0, 0)$）**：
     - $x_1^{(1)} = \frac{1}{4}(5 - 0) = \frac{5}{4} = 1.25$
     - $x_2^{(1)} = \frac{1}{3}(5 - 2 \times 0) = \frac{5}{3} \approx 1.667$
     - 误差 $\mathbf{e}^{(1)} = \mathbf{x}^{(1)} - (1, 1) = (\frac{1}{4}, \frac{2}{3}) \approx (0.25, 0.667)$
   - **Sweep 2（代入 $(\frac{5}{4}, \frac{5}{3})$）**：
     - $x_1^{(2)} = \frac{1}{4}(5 - \frac{5}{3}) = \frac{5}{6} \approx 0.833$
     - $x_2^{(2)} = \frac{1}{3}(5 - 2 \times \frac{5}{4}) = \frac{5}{6} \approx 0.833$
     - 误差 $\mathbf{e}^{(2)} = (-\frac{1}{6}, -\frac{1}{6}) \approx (-0.167, -0.167)$
   - **Sweep 3（代入 $(\frac{5}{6}, \frac{5}{6})$）**：
     - $x_1^{(3)} = \frac{1}{4}(5 - \frac{5}{6}) = \frac{25}{24} \approx 1.042$
     - $x_2^{(3)} = \frac{1}{3}(5 - 2 \times \frac{5}{6}) = \frac{10}{9} \approx 1.111$
     - 误差 $\mathbf{e}^{(3)} = (\frac{1}{24}, \frac{1}{9}) \approx (0.042, 0.111)$
3. **误差缩放推导**：
   由于精确解 $(1, 1)$ 满足 $1 = \frac{1}{4}(5 - 1)$ 和 $1 = \frac{1}{3}(5 - 2 \cdot 1)$，用迭代式减去精确解式子（消去常数 $5$）：
   $$e_1^{(k)} = -\frac{1}{4}e_2^{(k-1)}, \qquad e_2^{(k)} = -\frac{2}{3}e_1^{(k-1)}$$
   联立两轮：
   $$e_1^{(k)} = -\frac{1}{4}\left(-\frac{2}{3}e_1^{(k-2)}\right) = \frac{1}{6}e_1^{(k-2)}, \qquad e_2^{(k)} = \frac{1}{6}e_2^{(k-2)}$$
   **结论**：Jacobi 法在此例中呈锯齿状（zigzag）逼近 $(1, 1)$，**每 2 轮误差缩小为原来的 $\frac{1}{6}$**。

### 4. 详细例题 2：Example 7.2（四元方程组矩阵形式与停机准则）

**题目**：从 $\mathbf{x}^{(0)} = \mathbf{0}$ 开始，用 Jacobi 矩阵形式求解（真实解 $(1, 2, -1, 1)$）：
$$A = \begin{bmatrix} 10 & -1 & 2 & 0 \\ -1 & 11 & -1 & 3 \\ 2 & -1 & 10 & -1 \\ 0 & 3 & -1 & 8 \end{bmatrix}, \qquad \mathbf{b} = \begin{bmatrix} 6 \\ 25 \\ -11 \\ 15 \end{bmatrix}$$

**解题过程**：
1. **构造 $D$ 与 $L+U$**：
   $$D = \text{diag}(10, 11, 10, 8), \qquad L + U = D - A = \begin{bmatrix} 0 & 1 & -2 & 0 \\ 1 & 0 & 1 & -3 \\ -2 & 1 & 0 & 1 \\ 0 & -3 & 1 & 0 \end{bmatrix}$$
2. **构造 $T_j$ 与 $\mathbf{c}_j$**（将 $L+U$ 和 $\mathbf{b}$ 的第 $i$ 行除以 $a_{ii}$）：
   $$T_j = \begin{bmatrix} 0 & \frac{1}{10} & -\frac{2}{10} & 0 \\ \frac{1}{11} & 0 & \frac{1}{11} & -\frac{3}{11} \\ -\frac{2}{10} & \frac{1}{10} & 0 & \frac{1}{10} \\ 0 & -\frac{3}{8} & \frac{1}{8} & 0 \end{bmatrix}, \qquad \mathbf{c}_j = \begin{bmatrix} \frac{6}{10} \\ \frac{25}{11} \\ -\frac{11}{10} \\ \frac{15}{8} \end{bmatrix} \approx \begin{bmatrix} 0.6 \\ 2.2727 \\ -1.1 \\ 1.875 \end{bmatrix}$$
3. **迭代计算**：
   - **Sweep 1**：$\mathbf{x}^{(1)} = T_j \mathbf{0} + \mathbf{c}_j = \mathbf{c}_j \approx (0.6, 2.2727, -1.1, 1.875)$。
   - **Sweep 2**：$\mathbf{x}^{(2)} = T_j \mathbf{x}^{(1)} + \mathbf{c}_j$：
     - $x_1^{(2)} = \frac{1}{10}(2.2727) - \frac{2}{10}(-1.1) + 0.6 \approx 1.0473$
     - 同理得 $\mathbf{x}^{(2)} \approx (1.0473, 1.7159, -0.8052, 0.8852)$。
4. **停机准则（Stopping Test）**：
   实际问题不知道精确解，使用**无穷范数** $\Vert{}\mathbf{x}\Vert{}_\infty = \max_i \vert{}x_i\vert{}$ 衡量相对变化量，满足以下条件时停止：
   $$\frac{\Vert{}\mathbf{x}^{(k)} - \mathbf{x}^{(k-1)}\Vert{}_\infty}{\Vert{}\mathbf{x}^{(k)}\Vert{}_\infty} < \text{TOL} \quad (\text{如 } 10^{-3})$$
   - 第 1 轮：最大变化 $\frac{25}{11}$，分母 $\frac{25}{11}$，比值 $= 1$。
   - 第 2 轮：最大变化 $\vert{}0.8852 - 1.875\vert{} \approx 0.990$，分母 $\Vert{}\mathbf{x}^{(2)}\Vert{}_\infty \approx 1.716$，比值 $\approx 0.577$。
   - 第 9 轮：比值首次降至 $0.000888 < 10^{-3}$，停止迭代，输出 $\mathbf{x}^{(9)} \approx (0.9997, 2.0004, -1.0004, 1.0006)$。

---

## 四、Gauss–Seidel 迭代法（高斯–赛德尔法）

### 1. 通俗原理与公式
**核心原则：有新用新，滚雪球更新。**  
在计算第 $k$ 轮的 $x_i^{(k)}$ 时，前面的 $x_1^{(k)}, \dots, x_{i-1}^{(k)}$ 刚刚算出来（通常更准确），立刻将其代入公式使用；后面的 $x_{i+1}^{(k-1)}, \dots, x_n^{(k-1)}$ 还没算到，继续用旧值。
- **优点**：通常比 Jacobi 收敛更快（几何路径为“阶梯状 staircase”），且**只需 1 个数组**原地覆盖更新。
- **缺点**：必须严格按顺序 $i=1 \to n$ 串行计算，无法直接并行。

**分量公式**：
$$x_i^{(k)} = \frac{1}{a_{ii}} \left( b_i - \underbrace{\sum_{j < i} a_{ij}x_j^{(k)}}_{\text{本轮新值}} - \underbrace{\sum_{j > i} a_{ij}x_j^{(k-1)}}_{\text{上轮旧值}} \right), \quad i = 1, \dots, n$$

**矩阵形式**：
将包含新值的下三角部分 $-L$ 留在左边：$(D - L)\mathbf{x}^{(k)} = U\mathbf{x}^{(k-1)} + \mathbf{b}$，两边左乘 $(D - L)^{-1}$：
$$\mathbf{x}^{(k)} = T_g \mathbf{x}^{(k-1)} + \mathbf{c}_g, \quad \text{其中 } T_g = (D - L)^{-1}U, \quad \mathbf{c}_g = (D - L)^{-1}\mathbf{b}$$

### 2. 伪代码（Algorithm 7.2）

```text
INPUT:  n; entries a_ij of A; b; XO = x(0); TOL; N0
OUTPUT: approximate solution x, or failure

Step 1: Set k = 1.
Step 2: While k <= N0 do Steps 3-6:
Step 3:    For i = 1, ..., n set
              x_i = (b_i - sum_{j < i} a_ij * x_j - sum_{j > i} a_ij * XO_j) / a_ii
Step 4:    If ||x - XO||_inf < TOL * ||x||_inf then
              OUTPUT(x); STOP. (Success)
Step 5:    Set k = k + 1.
Step 6:    For i = 1, ..., n set XO_i = x_i.
Step 7: OUTPUT('Method failed'); STOP.
```

### 3. 详细例题 3：Example 7.1 对比（速度翻倍）
方程组 $\begin{cases} 4x_1 + x_2 = 5 \\ 2x_1 + 3x_2 = 5 \end{cases}$，迭代公式改为：
$$x_1^{(k)} = \frac{1}{4}\left(5 - x_2^{(k-1)}\right), \qquad x_2^{(k)} = \frac{1}{3}\left(5 - 2x_1^{(k)}\right)$$
- **误差推导**：
  $$e_1^{(k)} = -\frac{1}{4}e_2^{(k-1)}, \qquad e_2^{(k)} = -\frac{2}{3}e_1^{(k)} = -\frac{2}{3}\left(-\frac{1}{4}e_2^{(k-1)}\right) = \frac{1}{6}e_2^{(k-1)}$$
- **对比结论**：Gauss–Seidel **每 1 轮**就将误差缩小为 $\frac{1}{6}$（Jacobi 需 2 轮）。达到 $10^{-6}$ 精度，Gauss–Seidel 仅需 **8 轮**，而 Jacobi 需要 **16 轮**。

### 4. 详细例题 4：Practice 7.2（三元方程组手算）

**题目**：从 $\mathbf{x}^{(0)} = (0, 0, 0)$ 开始，用 Gauss–Seidel 迭代 3 轮求解（真实解 $(1, 2, 3)$）：
$$\begin{cases} 10x_1 + x_2 + x_3 = 15 \\ x_1 + 10x_2 + x_3 = 24 \\ x_1 + x_2 + 10x_3 = 33 \end{cases}$$

**改写公式**：
$$x_1^{(k)} = \frac{1}{10}\left(15 - x_2^{(k-1)} - x_3^{(k-1)}\right), \quad x_2^{(k)} = \frac{1}{10}\left(24 - x_1^{(k)} - x_3^{(k-1)}\right), \quad x_3^{(k)} = \frac{1}{10}\left(33 - x_1^{(k)} - x_2^{(k)}\right)$$

**手算步骤**：
- **Sweep 1（$k=1$）**：
  1. $x_1^{(1)} = \frac{1}{10}(15 - 0 - 0) = 1.5$
  2. $x_2^{(1)} = \frac{1}{10}(24 - \mathbf{1.5} - 0) = 2.25$
  3. $x_3^{(1)} = \frac{1}{10}(33 - \mathbf{1.5} - \mathbf{2.25}) = 2.925$
- **Sweep 2（$k=2$）**：
  1. $x_1^{(2)} = \frac{1}{10}(15 - 2.25 - 2.925) = 0.9825$
  2. $x_2^{(2)} = \frac{1}{10}(24 - \mathbf{0.9825} - 2.925) = 2.00925 \approx 2.0093$
  3. $x_3^{(2)} = \frac{1}{10}(33 - \mathbf{0.9825} - \mathbf{2.00925}) = 3.000825 \approx 3.0008$
- **Sweep 3（$k=3$）**：$\mathbf{x}^{(3)} \approx (0.9990, 2.0000, 3.0001)$，最大误差仅 $0.0010$。

---

## 五、收敛性理论与误差分析（Lecture 8 核心）

### 1. 误差递推公式
所有定常迭代法都可统一写为 $\mathbf{x}^{(k)} = T\mathbf{x}^{(k-1)} + \mathbf{c}$。由于精确解 $\mathbf{x}$ 满足不动点方程 $\mathbf{x} = T\mathbf{x} + \mathbf{c}$，两式相减消去 $\mathbf{c}$，得到误差向量 $\mathbf{e}^{(k)} = \mathbf{x}^{(k)} - \mathbf{x}$ 的递推式：
$$\mathbf{e}^{(k)} = T\mathbf{e}^{(k-1)} = T^2\mathbf{e}^{(k-2)} = \dots = T^k\mathbf{e}^{(0)}$$
因此，迭代是否收敛、收敛多快，完全取决于矩阵的高次幂 $T^k$ 是否趋于零矩阵。

### 2. 向量范数与矩阵范数（Norms）

#### （1）向量范数（Definition 8.1 & Theorem 8.1）
衡量向量大小的尺子，满足非负性、齐次性 $\Vert{}\alpha\mathbf{x}\Vert{} = \vert{}\alpha\vert{}\Vert{}\mathbf{x}\Vert{}$ 和三角不等式 $\Vert{}\mathbf{x}+\mathbf{y}\Vert{} \le \Vert{}\mathbf{x}\Vert{} + \Vert{}\mathbf{y}\Vert{}$：
- **2-范数（欧氏长度）**：$\Vert{}\mathbf{x}\Vert{}_2 = \sqrt{x_1^2 + x_2^2 + \dots + x_n^2}$
- **无穷范数（最大绝对分量）**：$\Vert{}\mathbf{x}\Vert{}_\infty = \max_i \vert{}x_i\vert{}$
- **等价性（Theorem 8.1）**：对任意 $\mathbf{v} \in \mathbb{R}^n$，恒有：
  $$\Vert{}\mathbf{v}\Vert{}_\infty \le \Vert{}\mathbf{v}\Vert{}_2 \le \sqrt{n}\Vert{}\mathbf{v}\Vert{}_\infty$$
  这意味着在判断收敛性（$\Vert{}\mathbf{x}^{(k)} - \mathbf{x}\Vert{} \to 0$）时，2-范数和 $\infty$-范数是完全等价的。

#### （2）自然矩阵范数（Definition 8.3 & Theorem 8.2）
矩阵 $A$ 对单位向量的最大拉伸倍数：$\Vert{}A\Vert{} = \max_{\Vert{}\mathbf{x}\Vert{}=1} \Vert{}A\mathbf{x}\Vert{}$。  
核心性质：$\Vert{}A\mathbf{z}\Vert{} \le \Vert{}A\Vert{}\Vert{}\mathbf{z}\Vert{}$，且 $\Vert{}AB\Vert{} \le \Vert{}A\Vert{}\Vert{}B\Vert{}$。
- **矩阵的无穷范数（Theorem 8.2，必考计算公式）**：**最大绝对行和**
  $$\Vert{}A\Vert{}_\infty = \max_i \sum_{j=1}^n \vert{}a_{ij}\vert{}$$
  *示例*：$T_j = \begin{bmatrix} 0 & -\frac{1}{4} \\ -\frac{2}{3} & 0 \end{bmatrix}$，行绝对值和分别为 $\frac{1}{4}$ 和 $\frac{2}{3}$，故 $\Vert{}T_j\Vert{}_\infty = \frac{2}{3}$。

### 3. 特征值与谱半径（Eigenvalues & Spectral Radius）
- **特征值与特征向量（Definition 8.4）**：若非零向量 $\mathbf{v}$ 满足 $A\mathbf{v} = \lambda\mathbf{v}$，则 $\lambda$ 是特征值，通过求解特征方程 $\det(A - \lambda I) = 0$ 获得。
- **谱半径（Definition 8.5）**：所有特征值模长中的最大值（复数 $\vert{}\alpha + \beta i\vert{} = \sqrt{\alpha^2 + \beta^2}$）：
  $$\rho(A) = \max_i \vert{}\lambda_i\vert{}$$
- **重要定理（Theorem 8.3）**：
  1. 对任意自然矩阵范数，均有 $\rho(A) \le \Vert{}A\Vert{}$。
  2. 矩阵的 2-范数公式：$\Vert{}A\Vert{}_2 = \sqrt{\rho(A^T A)}$。

### 4. 收敛的三大核心判据

#### （1）充要条件：谱半径 $\rho(T) < 1$（Theorem 8.4 & Theorem 8.5）
> **Theorem 8.5**：迭代格式 $\mathbf{x}^{(k)} = T\mathbf{x}^{(k-1)} + \mathbf{c}$ 对**任意初始猜测 $\mathbf{x}^{(0)}$** 均收敛到唯一解，**当且仅当 $\rho(T) < 1$**。

- **渐近收敛速度**：每经过 1 轮迭代，误差大约乘以 $\rho(T)$。
- **每多精确 1 位小数所需的迭代轮数 $m$**：令 $\rho(T)^m = 0.1$，解得：
  $$m = \frac{-1}{\log_{10} \rho(T)}$$

**用谱半径解释 Example 7.1 的三种情况**：
| 方法 | 迭代矩阵 $T$ | 特征值 $\lambda$ | 谱半径 $\rho(T)$ | 每精确 1 位小数所需轮数 $m$ | 结论 |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Jacobi** | $\begin{bmatrix} 0 & -\frac{1}{4} \\ -\frac{2}{3} & 0 \end{bmatrix}$ | $\pm\frac{1}{\sqrt{6}} \approx \pm 0.408$ | $0.408$ | $\approx 2.6$ 轮 | 收敛（两轮缩 $\frac{1}{6}$） |
| **Gauss–Seidel** | $\begin{bmatrix} 0 & -\frac{1}{4} \\ 0 & \frac{1}{6} \end{bmatrix}$ | $0, \frac{1}{6}$ | $\frac{1}{6} \approx 0.167$ | $\approx 1.3$ 轮 | 收敛（每轮缩 $\frac{1}{6}$） |
| **交换方程顺序后的 GS** | $\begin{bmatrix} 0 & -\frac{3}{2} \\ 0 & 6 \end{bmatrix}$ | $0, 6$ | $6$ | — | **发散**（每轮放大 6 倍） |

#### （2）保底误差界估计（Theorem 8.6）
若存在某个自然范数满足 $\Vert{}T\Vert{} < 1$，则迭代必定收敛，且第 $k$ 轮误差满足：
$$\Vert{}\mathbf{x} - \mathbf{x}^{(k)}\Vert{} \le \Vert{}T\Vert{}^k \Vert{}\mathbf{x} - \mathbf{x}^{(0)}\Vert{}, \qquad \Vert{}\mathbf{x} - \mathbf{x}^{(k)}\Vert{} \le \frac{\Vert{}T\Vert{}^k}{1 - \Vert{}T\Vert{}} \Vert{}\mathbf{x}^{(1)} - \mathbf{x}^{(0)}\Vert{}$$
- *Example 7.1 应用*：已知 $\Vert{}T_j\Vert{}_\infty = \frac{2}{3}$，$\Vert{}\mathbf{x}^{(1)} - \mathbf{x}^{(0)}\Vert{}_\infty = \frac{5}{3}$，代入得误差上界 $5\left(\frac{2}{3}\right)^k$。要保证误差 $< 10^{-3}$，需解 $5(2/3)^k \le 10^{-3} \implies k = 22$ 轮（实际误差在第 8 轮就达标，因为范数界通常比较保守）。

#### （3）充分条件：严格对角占优（Theorem 8.7）
> **Theorem 8.7**：若矩阵 $A$ 是**严格对角占优（Strictly Diagonally Dominant）**的，即对每一行 $i$ 都有：
> $$\vert{}a_{ii}\vert{} > \sum_{j \neq i} \vert{}a_{ij}\vert{}$$
> 则 **Jacobi 和 Gauss–Seidel 对任意初始值均必定收敛**。

- **实用策略**：解方程前，尽量通过**交换行顺序**把系数绝对值最大的项放到主对角线上。
- **重要提醒**：严格对角占优**只是充分条件，不是必要条件**。不满足对角占优时，迭代仍可能收敛，且 Gauss–Seidel 并不一定总是比 Jacobi 更好！

### 5. 反直觉经典例题：Example 8.1（Jacobi 收敛，但 Gauss–Seidel 发散）

**题目**：$A = \begin{bmatrix} 2 & 4 & -4 \\ 3 & 3 & 3 \\ 10 & 10 & 5 \end{bmatrix}, \mathbf{b} = \begin{bmatrix} 2 \\ 9 \\ 25 \end{bmatrix}$，精确解 $(1, 1, 1)$，初始值 $\mathbf{0}$。该矩阵不满足对角占优。

1. **Jacobi 分析**：
   $$T_j = D^{-1}(L+U) = \begin{bmatrix} 0 & -2 & 2 \\ -1 & 0 & -1 \\ -2 & -2 & 0 \end{bmatrix}$$
   求特征方程：$\det(T_j - \lambda I) = -\lambda(\lambda^2 - 2) + 2(\lambda - 2) + 2(2 - 2\lambda) = -\lambda^3 = 0$。  
   三个特征值全为 $0$，即 **$\rho(T_j) = 0$**！从 $(0,0,0)$ 出发，仅经过 3 轮就精准命中 $(1, 1, 1)$：$(0,0,0) \to (1,3,5) \to (5,-3,-3) \to (1,1,1)$。
2. **Gauss–Seidel 分析**：
   迭代式为 $x_1 = 1 - 2x_2 + 2x_3, \; x_2 = 3 - x_1 - x_3, \; x_3 = 5 - 2x_1 - 2x_2$。  
   从 $(0,0,0)$ 出发：$(1, 2, -1) \to (-5, 9, -3) \to (-23, 29, -7) \to (-71, 81, -15)$，彻底发散，因为 **$\rho(T_g) = 2 > 1$**。
3. **核心教训**：决定收敛与否的唯一标准是 **$\rho(T)$**，而不是方法的名字。

---

## 六、SOR 超松弛迭代法（Successive Over-Relaxation）

### 1. 通俗原理与推导
在 Gauss–Seidel 算出的临时新值 $\tilde{x}_i^{(k)}$ 基础上，把原本的前进步长 $(\tilde{x}_i^{(k)} - x_i^{(k-1)})$ **拉伸 $\omega$ 倍**：
$$x_i^{(k)} = x_i^{(k-1)} + \omega\left(\tilde{x}_i^{(k)} - x_i^{(k-1)}\right) = (1 - \omega)x_i^{(k-1)} + \omega \tilde{x}_i^{(k)}$$
- $\omega = 1$：退化为标准的 **Gauss–Seidel** 法。
- $1 < \omega < 2$：**超松弛（Over-relaxation）**，拉大步子以加速收敛。
- $0 < \omega < 1$：**低松弛（Under-relaxation）**，缩小步子以帮助发散的系统恢复稳定。

**分量公式**：
$$x_i^{(k)} = (1 - \omega)x_i^{(k-1)} + \frac{\omega}{a_{ii}} \left( b_i - \sum_{j < i} a_{ij}x_j^{(k)} - \sum_{j > i} a_{ij}x_j^{(k-1)} \right)$$

**矩阵形式**：
$$(D - \omega L)\mathbf{x}^{(k)} = \left[(1 - \omega)D + \omega U\right]\mathbf{x}^{(k-1)} + \omega\mathbf{b}$$
$$\mathbf{x}^{(k)} = T_\omega \mathbf{x}^{(k-1)} + \mathbf{c}_\omega, \quad T_\omega = (D - \omega L)^{-1}\left[(1 - \omega)D + \omega U\right], \quad \mathbf{c}_\omega = \omega(D - \omega L)^{-1}\mathbf{b}$$

### 2. 伪代码（Algorithm 8.1）

```text
INPUT:  n; a_ij; b; XO = x(0); omega; TOL; N0
OUTPUT: approximate solution x, or failure

Step 1: Set k = 1.
Step 2: While k <= N0 do Steps 3-6:
Step 3:    For i = 1, ..., n set
              x_i = (1 - omega) * XO_i + omega * (b_i
                    - sum_{j < i} a_ij * x_j
                    - sum_{j > i} a_ij * XO_j) / a_ii
Step 4:    If ||x - XO||_inf < TOL * ||x||_inf then
              OUTPUT(x); STOP. (Success)
Step 5:    Set k = k + 1.
Step 6:    For i = 1, ..., n set XO_i = x_i.
Step 7: OUTPUT('Method failed'); STOP.
```

### 3. 详细例题 5：Example 8.2（SOR 手算与加速效果）

**题目**：求解方程组（真实解 $(3, 4, -5)$），取 $\omega = 1.25$，从 $\mathbf{x}^{(0)} = (1, 1, 1)$ 出发：
$$\begin{cases} 4x_1 + 3x_2 = 24 \\ 3x_1 + 4x_2 - x_3 = 30 \\ -x_2 + 4x_3 = -24 \end{cases}$$

**Sweep 1 手算步骤**：
1. **求 $x_1^{(1)}$**：
   - GS 临时值：$\tilde{x}_1 = \frac{1}{4}(24 - 3 \times 1) = 5.25$
   - SOR 加权：$x_1^{(1)} = (1 - 1.25)(1) + 1.25(5.25) = -0.25 + 6.5625 = \mathbf{6.3125}$
2. **求 $x_2^{(1)}$**（立刻使用 $x_1^{(1)} = 6.3125$ 和旧值 $x_3^{(0)} = 1$）：
   - GS 临时值：$\tilde{x}_2 = \frac{1}{4}(30 - 3 \times \mathbf{6.3125} + 1) = 3.015625$
   - SOR 加权：$x_2^{(1)} = (1 - 1.25)(1) + 1.25(3.015625) \approx \mathbf{3.5195}$
3. **求 $x_3^{(1)}$**（立刻使用 $x_2^{(1)} = 3.51953$）：
   - GS 临时值：$\tilde{x}_3 = \frac{1}{4}(-24 + \mathbf{3.51953}) = -5.1201$
   - SOR 加权：$x_3^{(1)} = (1 - 1.25)(1) + 1.25(-5.1201) \approx \mathbf{-6.6501}$

**结果与加速效果对比**：
- Sweep 1 得 $\mathbf{x}^{(1)} \approx (6.3125, 3.5195, -6.6501)$；Sweep 2 得 $\mathbf{x}^{(2)} \approx (2.6223, 3.9585, -4.6004)$。
- **矩阵构建技巧**：求 $T_\omega$ 和 $\mathbf{c}_\omega$ 时无需硬算 $(D - \omega L)^{-1}$，因为 $D - \omega L$ 是下三角矩阵，直接从第 1 行开始，把 $x_1^{(k)}$ 关于旧值的表达式代入第 2 行，再代入第 3 行，即可逐行写出 $T_\omega$ 和 $\mathbf{c}_\omega$。
- **加速对比**：此题中 Gauss–Seidel 的 $\rho(T_g) = 0.625$（需 **34 轮**达 7 位小数精度）；而 SOR（$\omega = 1.25$）将谱半径大幅压低至 $\rho(T_\omega) = 0.25$（仅需 **14 轮**达 7 位小数精度）。

---

## 七、进阶补充考点（Supplementary）

### 1. SOR 收敛的 $\omega$ 范围（Theorem 8.8）
- **必要条件**：由于 $\det(T_\omega) = \prod \lambda_i = (1 - \omega)^n$，若想让所有 $\vert{}\lambda_i\vert{} < 1$，**必须满足 $0 < \omega < 2$**。
- **充分条件**：若 $A$ 为**对称正定矩阵（Positive Definite）**，则对任意 $0 < \omega < 2$，SOR 均保证收敛。

### 2. 最佳松弛因子 $\omega^*$ 公式（Theorem 8.9）
若 $A$ 是**对称正定的三对角矩阵（Tridiagonal）**，则不仅有 $\rho(T_g) = \rho(T_j)^2$，且最优松弛因子 $\omega^*$ 可直接由 Jacobi 谱半径算得：
$$\omega^* = \frac{2}{1 + \sqrt{1 - \rho(T_j)^2}}, \qquad \text{此时最小谱半径为 } \rho(T_{\omega^*}) = \omega^* - 1$$
*Example 8.2 验证*：$\rho(T_j)^2 = \rho(T_g) = 0.625 \implies \omega^* = \frac{2}{1 + \sqrt{1 - 0.625}} \approx 1.24$（非常接近题中选取的 $1.25$）。

### 3. 残差（Residual）与条件数（Condition Number）
- **残差定义（Definition 8.7）**：将近似解 $\tilde{\mathbf{x}}$ 代回原方程的偏差 $\mathbf{r} = \mathbf{b} - A\tilde{\mathbf{x}}$。
- **常见陷阱**：**残差极小 $\neq$ 真实误差极小！** 当方程组对应的直线（或超平面）几乎平行时，极小的残差（如 $0.0002$）背后可能隐藏着巨大的真实误差（如 $2$）。
- **条件数（Theorem 8.10）**：定义 $K(A) = \|A\| \|A^{-1}\|$，它将残差与真实误差联系起来：
  $$\frac{\|\tilde{\mathbf{x}} - \mathbf{x}\|}{\|\mathbf{x}\|} \le K(A) \frac{\|\mathbf{r}\|}{\|\mathbf{b}\|}$$
  当 $K(A)$ 很大（病态矩阵，Ill-conditioned）时，不能仅靠小残差断定解已经精确。

---

## 八、三大迭代法终极对比表

| 特性 | Jacobi 方法 | Gauss–Seidel 方法 | SOR 方法（超松弛） |
| :--- | :--- | :--- | :--- |
| **更新策略** | 全用上一轮旧值 | 算出新值立刻使用 | 在 GS 步长基础上拉伸 $\omega$ 倍 |
| **迭代矩阵 $T$** | $D^{-1}(L + U)$ | $(D - L)^{-1}U$ | $(D - \omega L)^{-1}[(1 - \omega)D + \omega U]$ |
| **常数向量 $\mathbf{c}$** | $D^{-1}\mathbf{b}$ | $(D - L)^{-1}\mathbf{b}$ | $\omega(D - \omega L)^{-1}\mathbf{b}$ |
| **内存数组需求** | 2 个（`old` 与 `new`） | 1 个（原地覆盖） | 1 个（原地覆盖） |
| **并行计算能力** | 极佳（各分量独立） | 差（必须按序串行） | 差（必须按序串行） |
| **收敛充要条件** | $\rho(T_j) < 1$ | $\rho(T_g) < 1$ | $\rho(T_\omega) < 1$（必有 $0 < \omega < 2$） |
| **典型收敛速度** | 较慢 | 较快（常比 Jacobi 快一倍） | 最快（选好 $1 < \omega < 2$ 时） |