<style>body { font-size: 18px; line-height: 1.8; }</style>

# 第5章 列维-奇维塔联络

为了将测地线与协变导数作为研究黎曼几何的工具，显然需要一种方法来挑选出黎曼流形上反映度量性质的特定联络。在本章中，以 \(\mathbb{R}^n\) 的子流形上的切联络为例，我们描述了在每个黎曼流形上确定唯一联络的两个性质。第一个性质——与度量相容——易于理解。第二个性质——对称性——则稍显神秘；但它的动机在于：它是不变定义的，并且切联络总是满足它。事实证明，这两个条件足以确定一个唯一的联络，它关联于任何黎曼或伪黎曼度量，被称为**列维-奇维塔联络** （Levi-Civita connection），以20世纪早期的意大利微分几何学家图利奥·列维-奇维塔命名。

在定义了列维-奇维塔联络之后，我们将研究**指数映射** （exponential map），它方便地编码了测地线的集体行为，并使我们能够研究当初始点和初始速度变化时测地线如何变化。在建立了该映射的性质之后，我们引入**法邻域** （normal neighborhoods）和**法坐标** （normal coordinates），它们是研究一点附近局部几何性质的基本计算和理论工具。然后，我们引入研究子流形附近性质的类似概念：**管状邻域** （tubular neighborhoods）和**费米坐标** （Fermi coordinates）。最后，我们回到三种主要的模型黎曼流形，确定它们的测地线。

除特别说明外，本章的结果和证明不涉及度量的正定性，因此同样适用于黎曼流形和伪黎曼流形。

## 5.1 回顾切联络（The Tangential Connection Revisited）

我们最终要证明，在每个黎曼流形上存在一个自然的联络，特别适合黎曼几何中的计算。由于我们对黎曼流形的大部分直觉来自对 \(\mathbb{R}^n\) 中具有诱导度量的子流形的研究，让我们首先考察这种情况。

设 \(M \hookrightarrow \mathbb{R}^n\) 是一个嵌入子流形。作为指导原则，考虑第4章开头提到的想法：\(M\) 中的测地线应该"尽可能直"。使这一点严谨化的一个合理方式是要求测地线在切于流形的方向上没有加速度，换言之，其加速度向量在 \(TM\) 上的正交投影为零。

在例4.9中定义的**切联络** （tangential connection）非常适合这项任务，因为它通过在 \(\mathbb{R}^n\) 中取普通导数然后正交投影到 \(TM\) 上来计算 \(M\) 上的协变导数。

计算沿 \(M\) 中曲线的切联络的协变导数很容易。假设 \(\gamma: I \to M\) 是一条光滑曲线。那么 \(\gamma\) 既可以视为 \(M\) 中的光滑曲线，也可以视为 \(\mathbb{R}^n\) 中的光滑曲线；一个沿 \(\gamma\) 取值于 \(TM\) 的光滑向量场 \(V\) 既可以视为沿 \(M\) 中 \(\gamma\) 的向量场，也可以视为沿 \(\mathbb{R}^n\) 中 \(\gamma\) 的向量场。记 \(\bar{D}_t V\) 为 \(V\) 沿 \(\gamma\)（作为 \(\mathbb{R}^n\) 中的曲线）关于欧氏联络 \(\bar{\nabla}\) 的协变导数，记 \(D_t^{\top} V\) 为 \(V\) 沿 \(\gamma\)（作为 \(M\) 中的曲线）关于切联络 \(\nabla^{\top}\) 的协变导数。下一个命题表明这两个协变导数之间有简单的关系。

**命题 5.1.** 设 \(M \hookrightarrow \mathbb{R}^n\) 是一个嵌入子流形，\(\gamma: I \to M\) 是 \(M\) 中的光滑曲线，\(V\) 是沿 \(\gamma\) 取值于 \(TM\) 的光滑向量场。则对每个 \(t \in I\),

\[ D_t^{\top}V(t) = \big(\bar{D}_t V(t)\big)^\top. \] 

**证明.** 取任意 \(t_0 \in I\)。由命题2.14，在 \(\mathbb{R}^n\) 中 \(\gamma(t_0)\) 的某邻域 \(U\) 上存在一个适配的 \(TM\) 的标准正交基，即 \(T\mathbb{R}^n\) 的局部标准正交基 \((E_1, \dots, E_n)\)，使得 \((E_1, \dots, E_k)\) 限制到 \(M \cap U\) 上的点为 \(TM\) 的标准正交基（其中 \(k = \dim M\)）。若 \(\varepsilon > 0\) 足够小使得 \(\gamma\big((t_0 - \varepsilon, t_0 + \varepsilon)\big) \subset U\)，则在 \(t \in (t_0 - \varepsilon, t_0 + \varepsilon)\) 上可写

\[ V(t) = V^1(t) E_1\big|_{\gamma(t)} + \cdots + V^k(t) E_k\big|_{\gamma(t)}, \] 

其中 \(V^1, \dots, V^k: (t_0 - \varepsilon, t_0 + \varepsilon) \to \mathbb{R}\) 是光滑函数。由公式(4.15)得

\[ \begin{aligned} \big(\bar{D}_t V(t)\big)^\top &= \Big(\sum_{i=1}^k \big[ \dot{V}^i(t) E_i|_{\gamma(t)} + V^i(t) \bar{\nabla}_{\gamma'(t)} E_i|_{\gamma(t)} \big] \Big)^\top \\\ &= \sum_{i=1}^k \big[ \dot{V}^i(t) E_i|_{\gamma(t)} + V^i(t) \big(\bar{\nabla}_{\gamma'(t)} E_i|_{\gamma(t)}\big)^\top \big] \\\ &= \sum_{i=1}^k \big[ \dot{V}^i(t) E_i|_{\gamma(t)} + V^i(t) \nabla^{\top}_{\gamma'(t)} E_i|_{\gamma(t)} \big] \\\ &= D_t^{\top} V(t). \quad \blacksquare \end{aligned} \]

**推论 5.2.** 设 \(M \hookrightarrow \mathbb{R}^n\) 是一个嵌入子流形。光滑曲线 \(\gamma: I \to M\) 是关于 \(M\) 上切联络的测地线，当且仅当它的普通加速度 \(\gamma''(t)\) 对所有 \(t \in I\) 正交于 \(T_{\gamma(t)}M\)。

**证明.** 如例4.8所述，\(\mathbb{R}^n\) 上欧氏联络的联络系数全为零。因此由(4.15)可知，\(\gamma'\) 沿 \(\gamma\) 的欧氏协变导数就是其普通加速度：\(\bar{D}_t \gamma'(t) = \gamma''(t)\)。推论由命题5.1立即推出。\(\blacksquare\)

这些考虑也可以推广到伪黎曼流形。设 \(\mathbb{R}^{r,s}\) 为签名 \((r,s)\) 的伪欧氏空间。若 \(M \hookrightarrow \mathbb{R}^{r,s}\) 是一个嵌入的黎曼或伪黎曼子流形，则对每个 \(p \in M\)，切空间 \(T_p \mathbb{R}^{r,s}\) 分解为直和 \(T_p M \oplus N_p M\)，其中 \(N_p M = (T_p M)^\perp\) 是关于 \(\bar{q}_{(r,s)}\) 的正交补。记 \(\big(\;\big)^\top: T_p \mathbb{R}^{r,s} \to T_p M\) 为 \(\bar{q}_{(r,s)}\)-正交投影，并在 \(M\) 上定义切联络 \(\nabla^{\top}\) 为

\[ \nabla^{\top}_X Y = \big(\bar{\nabla}_{\tilde{X}} \tilde{Y}\big)^\top, \] 

其中 \(\tilde{X}, \tilde{Y}\) 是 \(X, Y\) 到 \(M\) 的某邻域上的光滑延拓，\(\bar{\nabla}\) 是 \(\mathbb{R}^{r,s}\) 上的普通欧氏联络。由与欧氏情形相同的论证，这是一个良定义的联络，且下一个命题的证明与推论5.2完全相同。

**命题 5.3.** 设 \(M\) 是伪欧氏空间 \(\mathbb{R}^{r,s}\) 中的嵌入黎曼或伪黎曼子流形。光滑曲线 \(\gamma: I \to M\) 是关于 \(\nabla^{\top}\) 的测地线，当且仅当 \(\gamma''(t)\) 对所有 \(t \in I\) 是 \(\bar{q}_{(r,s)}\)-正交于 \(T_{\gamma(t)}M\) 的。

**练习 5.4.** 证明上述命题。

## 5.2 抽象黎曼流形上的联络

约翰·纳什有一条著名的（且困难的）定理 [Nas56] 说，每个光滑流形上的黎曼度量都可以实现为到某欧氏空间中的嵌入所诱导的度量。该定理后来由罗伯特·格林 [Gre70] 和克里斯·J·S·克拉克 [Cla70] 独立推广到伪黎曼度量。因此，在某种意义上，我们不会失去一般性，只需研究欧氏和伪欧氏空间中的子流形及其诱导度量，切联络就足够了。然而，当我们试图理解黎曼流形的内蕴性质时，嵌入引入了大量无关的信息，有时实际上使判断哪些几何性质仅依赖于度量变得更加困难。本章的任务是区分切联络的一些重要性质，这些性质对抽象黎曼或伪黎曼流形上的联络有意义，并利用它们在抽象情形中挑出一个唯一的联络。

### 度量联络（Metric Connections）

\(\mathbb{R}^n\) 上的欧氏联络关于欧氏度量有一个非常好的性质：它满足乘积法则

\[ \bar{\nabla}_X \langle Y, Z \rangle = \langle \bar{\nabla}_X Y, Z \rangle + \langle Y, \bar{\nabla}_X Z \rangle, \] 

你可以通过标准基的计算轻松验证。（在此公式中，左边表示将实值函数 \(\langle Y, Z \rangle\) 视为 \((0,0)\)-张量场的协变导数，实际上就是 \(X\langle Y, Z \rangle\)，由性质4.15(ii)保证。）欧氏联络关于 \(\mathbb{R}^{r,s}\) 上的伪欧氏度量也有同样的性质。几乎直接可得，黎曼或伪黎曼子流形上的切联络满足相同的乘积法则，如果我们现在将所有的向量场理解为切于 \(M\)，并将内积理解为关于 \(M\) 上的诱导度量（见命题5.8）。

这个性质在抽象黎曼或伪黎曼流形上也是有意义的。设 \(g\) 是光滑流形 \(M\)（带或不带边界）上的黎曼或伪黎曼度量。称 \(TM\) 上的联络 \(\nabla\) 与 \(g\) **相容** ，或称为**度量联络** （metric connection），如果它对所有 \(X, Y, Z \in \mathfrak{X}(M)\) 满足以下乘积法则：

\[ \nabla_X \langle Y, Z \rangle = \langle \nabla_X Y, Z \rangle + \langle Y, \nabla_X Z \rangle. \tag{5.1} \] 

接下来的命题给出了与度量相容的若干等价刻画，其中任何一个都可以作为定义。

**命题 5.5（度量联络的刻画）.** 设 \((M, g)\) 是黎曼或伪黎曼流形（带或不带边界），\(\nabla\) 是 \(TM\) 上的联络。以下条件等价：

  1. (a) \(\nabla\) 与 \(g\) 相容：\(\nabla_X \langle Y, Z \rangle = \langle \nabla_X Y, Z \rangle + \langle Y, \nabla_X Z \rangle\).
  2. (b) \(g\) 关于 \(\nabla\) 平行：\(\nabla g \equiv 0\).
  3. (c) 在任意光滑局部标架 \((E_i)\) 下，\(\nabla\) 的联络系数满足 \[ \Gamma_{ki}^l g_{lj} + \Gamma_{kj}^l g_{il} = E_k(g_{ij}). \tag{5.2} \]
  4. (d) 若 \(V, W\) 是沿任意光滑曲线 \(\gamma\) 的光滑向量场，则 \[ \frac{d}{dt} \langle V, W \rangle = \langle D_t V, W \rangle + \langle V, D_t W \rangle. \tag{5.3} \]
  5. (e) 若 \(V, W\) 是沿光滑曲线 \(\gamma\) 的平行向量场，则 \(\langle V, W \rangle\) 沿 \(\gamma\) 为常数。
  6. (f) 对任意光滑曲线 \(\gamma\)，沿 \(\gamma\) 的每个平行移动映射都是线性等距。
  7. (g) 对任意光滑曲线 \(\gamma\)，\(\gamma\) 上一点处的每个标准正交基都可以延拓为沿 \(\gamma\) 的平行标准正交标架（图5.1）。



**证明.** 首先证明 (a) \(\Leftrightarrow\) (b)。由(4.14)和(4.12)，对称2-张量 \(g\) 的全协变导数为

\[ (\nabla g)(Y, Z; X) = (\nabla_X g)(Y, Z) = X(g(Y, Z)) - g(\nabla_X Y, Z) - g(Y, \nabla_X Z). \] 

这对所有 \(X, Y, Z\) 为零当且仅当(5.1)对所有 \(X, Y, Z\) 成立。

为证 (b) \(\Leftrightarrow\) (c)，注意命题4.18表明在光滑局部标架 \((E_i)\) 下 \(\nabla g\) 的分量为

\[ g_{ij;k} = E_k(g_{ij}) - \Gamma_{ki}^l g_{lj} - \Gamma_{kj}^l g_{il}, \] 

它们全为零当且仅当(5.2)成立。

接下来证 (a) \(\Rightarrow\) (d)。假设 (a)，设 \(V, W\) 是沿光滑曲线 \(\gamma: I \to M\) 的光滑向量场。取 \(t_0 \in I\)，在 \(\gamma(t_0)\) 附近取坐标 \((x^i)\)，并写 \(V = V^i \partial_i\), \(W = W^j \partial_j\)，其中 \(V^i, W^j: I \to \mathbb{R}\) 为光滑函数。将(5.1)应用于可延拓向量场 \(\partial_i, \partial_j\)，得

\[ \begin{aligned} \frac{d}{dt} \langle V, W \rangle &= \frac{d}{dt} \big( V^i W^j \langle \partial_i, \partial_j \rangle \big) \\\ &= \big( \dot{V}^i W^j + V^i \dot{W}^j \big) \langle \partial_i, \partial_j \rangle + V^i W^j \big( \langle \nabla_{\gamma'(t)} \partial_i, \partial_j \rangle + \langle \partial_i, \nabla_{\gamma'(t)} \partial_j \rangle \big) \\\ &= \langle D_t V, W \rangle + \langle V, D_t W \rangle, \end{aligned} \] 

这证明了 (d)。反之，若 (d) 成立，则特别地对沿 \(\gamma\) 的可延拓向量场也成立，由定理4.24的(iii)即得 (a)。

现在证 (d) \(\Rightarrow\) (e) \(\Rightarrow\) (f) \(\Rightarrow\) (g) \(\Rightarrow\) (d)。首先假设 (d) 成立。若 \(V, W\) 沿 \(\gamma\) 平行，则(5.3)表明 \(\langle V, W \rangle\) 关于 \(t\) 的导数为零，因此沿 \(\gamma\) 为常数。

现在假设 (e)。取任意向量 \(v_0, w_0 \in T_{\gamma(t_0)} M\)，设 \(V, W\) 是它们沿 \(\gamma\) 的平行移动，从而 \(V(t_0) = v_0\), \(W(t_0) = w_0\), \(P_{\gamma, t_0}^{t_1} v_0 = V(t_1)\), \(P_{\gamma, t_0}^{t_1} w_0 = W(t_1)\)。由于 \(\langle V, W \rangle\) 沿 \(\gamma\) 为常数，有

\[ \langle P_{\gamma, t_0}^{t_1} v_0, P_{\gamma, t_0}^{t_1} w_0 \rangle = \langle V(t_1), W(t_1) \rangle = \langle V(t_0), W(t_0) \rangle = \langle v_0, w_0 \rangle, \] 

故 \(P_{\gamma, t_0}^{t_1}\) 是线性等距。

其次，假设 (f)，设 \(\gamma: I \to M\) 是光滑曲线，\((b_i)\) 是某 \(t_0 \in I\) 处 \(T_{\gamma(t_0)} M\) 的标准正交基。通过平行移动将每个 \(b_i\) 延拓为沿 \(\gamma\) 的光滑平行向量场 \(E_i\)，由平行移动是线性等距的假设保证所得的 \(n\) 元组 \((E_i)\) 在 \(\gamma\) 的所有点处都是标准正交标架。

最后，假设 (g) 成立，设 \((E_i)\) 是沿 \(\gamma\) 的平行标准正交标架。给定沿 \(\gamma\) 的光滑向量场 \(V, W\)，可在此标架下表示为 \(V = V^i E_i\), \(W = W^j E_j\)。由于标架是标准正交的，度量系数 \(g_{ij} = \langle E_i, E_j \rangle\) 沿 \(\gamma\) 为常数（\(\pm 1\) 或 \(0\)）；又因为标架是平行的，有 \(D_t V = \dot{V}^i E_i\), \(D_t W = \dot{W}^i E_i\)。因此(5.3)的两边都化为

\[ g_{ij} \big( \dot{V}^i W^j + V^i \dot{W}^j \big). \tag{5.4} \] 

这证明了 (d)。\(\blacksquare\)

**推论 5.6.** 设 \((M, g)\) 是黎曼或伪黎曼流形（带或不带边界），\(\nabla\) 是 \(M\) 上的度量联络，\(\gamma: I \to M\) 是光滑曲线。

  1. (a) \(|\gamma'(t)|\) 为常数当且仅当 \(D_t \gamma'(t)\) 对所有 \(t \in I\) 正交于 \(\gamma'(t)\).
  2. (b) 若 \(\gamma\) 是测地线，则 \(|\gamma'(t)|\) 为常数。



**练习 5.7.** 证明上述推论。

**命题 5.8.** 若 \(M\) 是 \(\mathbb{R}^n\) 或 \(\mathbb{R}^{r,s}\) 中的嵌入黎曼或伪黎曼子流形，则 \(M\) 上的切联络与诱导的黎曼或伪黎曼度量相容。

**证明.** 我们将证明 \(\nabla^{\top}\) 满足(5.1)。设 \(X, Y, Z \in \mathfrak{X}(M)\)，并设 \(\tilde{X}, \tilde{Y}, \tilde{Z}\) 是它们到 \(\mathbb{R}^n\) 或 \(\mathbb{R}^{r,s}\) 的某开子集上的光滑延拓。在 \(M\) 的点处，有

\[ \begin{aligned} \nabla^{\top}_X \langle Y, Z \rangle &= X \langle Y, Z \rangle = \tilde{X} \langle \tilde{Y}, \tilde{Z} \rangle \\\ &= \bar{\nabla}_{\tilde{X}} \langle \tilde{Y}, \tilde{Z} \rangle \\\ &= \langle \bar{\nabla}_{\tilde{X}} \tilde{Y}, \tilde{Z} \rangle + \langle \tilde{Y}, \bar{\nabla}_{\tilde{X}} \tilde{Z} \rangle \\\ &= \langle (\bar{\nabla}_{\tilde{X}} \tilde{Y})^\top, \tilde{Z} \rangle + \langle \tilde{Y}, (\bar{\nabla}_{\tilde{X}} \tilde{Z})^\top \rangle \\\ &= \langle \nabla^{\top}_X Y, Z \rangle + \langle Y, \nabla^{\top}_X Z \rangle, \end{aligned} \] 

其中倒数第二个等式成立是因为 \(\tilde{Z}, \tilde{Y}\) 切于 \(M\). \(\blacksquare\)

### 对称联络（Symmetric Connections）

事实证明，每个抽象黎曼或伪黎曼流形上存在许多不同的度量联络（见问题5-1），因此仅要求与度量相容不足以确定唯一的联络。为此，我们转向切联络的另一个关键性质。回顾欧氏联络的定义(4.3)。该定义右边的表达式与李括号的坐标表达式的一部分相似：

\[ [X, Y]^i = X(Y^i) - Y(X^i). \] 

事实上，李括号公式中的两项恰好是 \(\bar{\nabla}_X Y\) 和 \(\bar{\nabla}_Y X\) 的坐标表达式。因此，欧氏联络满足以下对所有光滑向量场 \(X, Y\) 成立的恒等式：

\[ \bar{\nabla}_X Y - \bar{\nabla}_Y X = [X, Y]. \] 

这个表达式的好处是它与坐标无关，并且对切丛上的每个联络都有意义。我们称光滑流形切丛上的联络 \(\nabla\) 是**对称的** （symmetric），如果

\[ \nabla_X Y - \nabla_Y X = [X, Y] \quad \text{对所有 } X, Y \in \mathfrak{X}(M). \] 

对称条件也可以用联络的**挠张量** （torsion tensor）来表达（在问题4-6中引入）；这是一个光滑的 \((1,2)\)-张量场 \(\tau: \mathfrak{X}(M) \times \mathfrak{X}(M) \to \mathfrak{X}(M)\)，定义为

\[ \tau(X, Y) = \nabla_X Y - \nabla_Y X - [X, Y]. \] 

因此，联络 \(\nabla\) 是对称的当且仅当其挠张量恒为零。由问题4-6的结果可知，联络是对称的当且仅当其在每个坐标标架下的联络系数满足 \(\Gamma_{ij}^k = \Gamma_{ji}^k\)；这就是"对称"一词的来源。

**命题 5.9.** 若 \(M\) 是（伪）欧氏空间中的嵌入（伪）黎曼子流形，则 \(M\) 上的切联络是对称的。

**证明.** 设 \(M\) 是 \(\mathbb{R}^n\) 中的嵌入黎曼或伪黎曼子流形，其中 \(\mathbb{R}^n\) 赋予欧氏度量或伪欧氏度量 \(\bar{q}_{(r,s)}\), \(r + s = n\)。设 \(X, Y \in \mathfrak{X}(M)\)，\(\tilde{X}, \tilde{Y}\) 是它们到周围空间某开子集的光滑延拓。若 \(\iota: M \hookrightarrow \mathbb{R}^n\) 表示包含映射，则 \(X, Y\) 分别与 \(\tilde{X}, \tilde{Y}\) 是 \(\iota\)-相关的，从而由李括号的自然性（命题A.39），\([X, Y]\) 与 \([\tilde{X}, \tilde{Y}]\) 是 \(\iota\)-相关的。特别地，\([\tilde{X}, \tilde{Y}]\) 切于 \(M\)，且限制到 \(M\) 上等于 \([X, Y]\)。因此，

\[ \begin{aligned} \nabla^{\top}_X Y - \nabla^{\top}_Y X &= \big( \bar{\nabla}_{\tilde{X}} \tilde{Y}|_M - \bar{\nabla}_{\tilde{Y}} \tilde{X}|_M \big)^\top \\\ &= \big( [\tilde{X}, \tilde{Y}]|_M \big)^\top \\\ &= [\tilde{X}, \tilde{Y}]|_M \\\ &= [X, Y]. \quad \blacksquare \end{aligned} \]

最后两个命题表明，如果我们希望在每个黎曼或伪黎曼流形上挑出一个联络，使其在流形作为 \(\mathbb{R}^n\) 或 \(\mathbb{R}^{r,s}\) 中具有诱导度量的嵌入子流形呈现时与切联络一致，那么我们至少需要该联络与度量相容且对称。令人愉快的事实是，这两个条件足以确定唯一的联络。

**定理 5.10（黎曼几何基本定理）.** 设 \((M, g)\) 是黎曼或伪黎曼流形（带或不带边界）。存在 \(TM\) 上唯一的联络 \(\nabla\)，它既与 \(g\) 相容又对称。这个联络称为 \(g\) 的**列维-奇维塔联络** （Levi-Civita connection）（当 \(g\) 正定时，也称为**黎曼联络** ）。

**证明.** 先证唯一性，通过推导 \(\nabla\) 的公式。假设 \(\nabla\) 是这样的联络，设 \(X, Y, Z \in \mathfrak{X}(M)\)。将相容性方程对 \(X, Y, Z\) 进行循环置换写三次：

\[ \begin{aligned} X\langle Y, Z \rangle &= \langle \nabla_X Y, Z \rangle + \langle Y, \nabla_X Z \rangle, \\\ Y\langle Z, X \rangle &= \langle \nabla_Y Z, X \rangle + \langle Z, \nabla_Y X \rangle, \\\ Z\langle X, Y \rangle &= \langle \nabla_Z X, Y \rangle + \langle X, \nabla_Z Y \rangle. \end{aligned} \] 

利用对称性条件改写每行最后一项，得

\[ \begin{aligned} X\langle Y, Z \rangle &= \langle \nabla_X Y, Z \rangle + \langle Y, \nabla_Z X \rangle + \langle Y, [X, Z] \rangle, \\\ Y\langle Z, X \rangle &= \langle \nabla_Y Z, X \rangle + \langle Z, \nabla_X Y \rangle + \langle Z, [Y, X] \rangle, \\\ Z\langle X, Y \rangle &= \langle \nabla_Z X, Y \rangle + \langle X, \nabla_Y Z \rangle + \langle X, [Z, Y] \rangle. \end{aligned} \] 

将前两个方程相加减去第三个，得

\[ X\langle Y, Z \rangle + Y\langle Z, X \rangle - Z\langle X, Y \rangle = 2\langle \nabla_X Y, Z \rangle + \langle Y, [X, Z] \rangle + \langle Z, [Y, X] \rangle - \langle X, [Z, Y] \rangle. \] 

最后解出 \(\langle \nabla_X Y, Z \rangle\): 

\[ \langle \nabla_X Y, Z \rangle = \frac{1}{2} \Big( X\langle Y, Z \rangle + Y\langle Z, X \rangle - Z\langle X, Y \rangle \- \langle Y, [X, Z] \rangle - \langle Z, [Y, X] \rangle + \langle X, [Z, Y] \rangle \Big). \tag{5.5} \] 

现在设 \(\nabla^1\) 和 \(\nabla^2\) 是 \(TM\) 上两个对称且与 \(g\) 相容的联络。由于(5.5)的右边不依赖于联络，可知 \(\langle \nabla^1_X Y - \nabla^2_X Y, Z \rangle = 0\) 对所有 \(X, Y, Z\) 成立。这只有在 \(\nabla^1_X Y = \nabla^2_X Y\) 对所有 \(X, Y\) 成立时才可能，故 \(\nabla^1 = \nabla^2\).

为证存在性，我们使用(5.5)的坐标版本。只需要证明这样的联络在每个坐标卡中存在，因为唯一性保证了不同坐标卡中的联络在重叠区域一致。

设 \((U, (x^i))\) 是任意光滑局部坐标卡。将(5.5)应用于坐标向量场（其李括号为零），得

\[ \langle \nabla_{\partial_i} \partial_j, \partial_l \rangle = \frac{1}{2} \big( \partial_i \langle \partial_j, \partial_l \rangle + \partial_j \langle \partial_l, \partial_i \rangle - \partial_l \langle \partial_i, \partial_j \rangle \big). \tag{5.6} \] 

回忆度量系数和联络系数的定义：

\[ g_{ij} = \langle \partial_i, \partial_j \rangle, \quad \nabla_{\partial_i} \partial_j = \Gamma_{ij}^m \partial_m. \] 

代入(5.6)得

\[ \Gamma_{ij}^m g_{ml} = \frac{1}{2} \big( \partial_i g_{jl} + \partial_j g_{il} - \partial_l g_{ij} \big). \tag{5.7} \] 

最后，两边乘以逆矩阵 \(g^{kl}\) 并注意到 \(g_{ml} g^{kl} = \delta_m^k\)，得

\[ \Gamma_{ij}^k = \frac{1}{2} g^{kl} \big( \partial_i g_{jl} + \partial_j g_{il} - \partial_l g_{ij} \big). \tag{5.8} \] 

该公式显然在每个坐标卡中定义了一个联络，且由公式易见 \(\Gamma_{ij}^k = \Gamma_{ji}^k\)，因此该联络是由问题4-6(b)所保证的对称联络。还需验证与度量相容。两次使用(5.7)，得

\[ \begin{aligned} \Gamma_{ki}^l g_{lj} + \Gamma_{kj}^l g_{il} &= \frac{1}{2} \big( \partial_k g_{ij} + \partial_i g_{kj} - \partial_j g_{ki} \big) + \frac{1}{2} \big( \partial_k g_{ji} + \partial_j g_{ki} - \partial_i g_{kj} \big) \\\ &= \partial_k g_{ij}. \end{aligned} \] 

由命题5.5(c)，这表明 \(\nabla\) 与 \(g\) 相容。\(\blacksquare\)

这个证明的一个额外收获是，它给出了在各种情况下计算列维-奇维塔联络的显式公式。

**推论 5.11（列维-奇维塔联络的公式）.** 设 \((M, g)\) 是黎曼或伪黎曼流形（带或不带边界），\(\nabla\) 是其列维-奇维塔联络。

  1. (a) **用向量场表示：** 若 \(X, Y, Z\) 是 \(M\) 上的光滑向量场，则

\[ \langle \nabla_X Y, Z \rangle = \frac{1}{2} \Big( X\langle Y, Z \rangle + Y\langle Z, X \rangle - Z\langle X, Y \rangle \- \langle Y, [X, Z] \rangle - \langle Z, [Y, X] \rangle + \langle X, [Z, Y] \rangle \Big). \tag{5.9} \] 

（这称为 **Koszul 公式** 。）

  2. (b) **坐标表示：** 在 \(M\) 的任意光滑坐标卡中，列维-奇维塔联络的系数为

\[ \Gamma_{ij}^k = \frac{1}{2} g^{kl} \big( \partial_i g_{jl} + \partial_j g_{il} - \partial_l g_{ij} \big). \tag{5.10} \] 
  3. (c) **局部标架表示：** 设 \((E_i)\) 是开子集 \(U \subset M\) 上的光滑局部标架，并设 \(c_{ij}^k: U \to \mathbb{R}\) 是 \(n^3\) 个光滑函数，定义为

\[ [E_i, E_j] = c_{ij}^k E_k. \tag{5.11} \] 

则该标架下列维-奇维塔联络的系数为

\[ \Gamma_{ij}^k = \frac{1}{2} g^{kl} \Big( E_i g_{jl} + E_j g_{il} - E_l g_{ij} \- g_{jm} c_{il}^m - g_{lm} c_{ji}^m + g_{im} c_{lj}^m \Big). \tag{5.12} \] 
  4. (d) **局部标准正交标架表示：** 若 \(g\) 是黎曼度量，\((E_i)\) 是光滑局部标准正交标架，且 \(c_{ij}^k\) 由(5.11)定义，则

\[ \Gamma_{ij}^k = \frac{1}{2} \big( c_{ij}^k - c_{j\;i}^{\;k} - c_{i\;j}^{\;k} \big). \tag{5.13} \] 



**证明.** 我们已在定理5.10的证明中推导了(5.9)和(5.10)。为证(5.12)，将公式(5.9)应用于 \(X = E_i\), \(Y = E_j\), \(Z = E_l\)，得

\[ \Gamma_{ij}^q g_{ql} = \langle \nabla_{E_i} E_j, E_l \rangle = \frac{1}{2} \Big( E_i g_{jl} + E_j g_{il} - E_l g_{ij} \- g_{jm} c_{il}^m - g_{lm} c_{ji}^m + g_{im} c_{lj}^m \Big). \] 

两边乘以 \(g^{kl}\) 并化简得(5.12)。最后，在(d)的假设下，\(g_{ij} = \delta_{ij}\)，故(5.12)在重排并利用 \(c_{ij}^k\) 关于 \(i, j\) 的反称性后化简为(5.13)。\(\blacksquare\)

从现在起，在每个黎曼或伪黎曼流形上，我们将始终使用列维-奇维塔联络，不再另行说明。关于此联络的测地线称为**黎曼（或伪黎曼）测地线** ，或者在不引起混淆时简称为"测地线"。列维-奇维塔联络在坐标下的联络系数 \(\Gamma_{ij}^k\)（由(5.10)给出）称为 \(g\) 的**克里斯托费尔符号** （Christoffel symbols）。

下一个命题表明，在欧氏或伪欧氏空间的嵌入子流形的情形下，这些联络是熟知的。

**命题 5.12.**

  1. (a) （伪）欧氏空间上的列维-奇维塔联络等于欧氏联络。
  2. (b) 设 \(M\) 是（伪）欧氏空间中的嵌入（伪）黎曼子流形。则 \(M\) 上的列维-奇维塔联络等于切联络 \(\nabla^{\top}\).



**证明.** 我们之前在本章中观察到欧氏联络是对称的且与欧氏度量 \(\bar{g}\) 和伪欧氏度量 \(\bar{q}_{(r,s)}\) 相容，这证明了 (a)。(b) 由命题5.8和5.9推出。\(\blacksquare\)

定义的一个重要推论是，由于列维-奇维塔联络是以与坐标无关的方式定义的，它们在等距下表现良好。回顾联络的回撤的定义（见引理4.37）。

**命题 5.13（列维-奇维塔联络的自然性）.** 设 \((M, g)\) 和 \((\tilde{M}, \tilde{g})\) 是黎曼或伪黎曼流形（带或不带边界），记 \(\nabla\) 为 \(g\) 的列维-奇维塔联络，\(\tilde{\nabla}\) 为 \(\tilde{g}\) 的列维-奇维塔联络。若 \(\varphi: M \to \tilde{M}\) 是一个等距，则 \(\varphi^* \tilde{\nabla} = \nabla\).

**证明.** 由列维-奇维塔联络的唯一性，只需证明回撤联络 \(\varphi^* \tilde{\nabla}\) 是对称的且与 \(g\) 相容。\(\varphi\) 是等距意味着对任意 \(X, Y \in \mathfrak{X}(M)\) 和 \(p \in M\)，

\[ \langle Y_p, Z_p \rangle = \langle d\varphi_p(Y_p), d\varphi_p(Z_p) \rangle = \langle (\varphi_* Y)_{\varphi(p)}, (\varphi_* Z)_{\varphi(p)} \rangle, \] 

即 \(\langle Y, Z \rangle = \langle \varphi_* Y, \varphi_* Z \rangle \circ \varphi\). 因此，

\[ \begin{aligned} X\langle Y, Z \rangle &= X\big( \langle \varphi_* Y, \varphi_* Z \rangle \circ \varphi \big) \\\ &= \big( (\varphi_* X) \langle \varphi_* Y, \varphi_* Z \rangle \big) \circ \varphi \\\ &= \big( \langle \tilde{\nabla}_{\varphi_* X} (\varphi_* Y), \varphi_* Z \rangle + \langle \varphi_* Y, \tilde{\nabla}_{\varphi_* X} (\varphi_* Z) \rangle \big) \circ \varphi \\\ &= \langle (\varphi^{-1})_* \tilde{\nabla}_{\varphi_* X} (\varphi_* Y), Z \rangle + \langle Y, (\varphi^{-1})_* \tilde{\nabla}_{\varphi_* X} (\varphi_* Z) \rangle \\\ &= \langle (\varphi^* \tilde{\nabla})_X Y, Z \rangle + \langle Y, (\varphi^* \tilde{\nabla})_X Z \rangle, \end{aligned} \] 

这表明回撤联络与 \(g\) 相容。对称性证明如下：

\[ \begin{aligned} (\varphi^* \tilde{\nabla})_X Y - (\varphi^* \tilde{\nabla})_Y X &= (\varphi^{-1})_* \big( \tilde{\nabla}_{\varphi_* X} (\varphi_* Y) - \tilde{\nabla}_{\varphi_* Y} (\varphi_* X) \big) \\\ &= (\varphi^{-1})_* [\varphi_* X, \varphi_* Y] \\\ &= [X, Y]. \quad \blacksquare \end{aligned} \]

**推论 5.14（测地线的自然性）.** 设 \((M, g)\) 和 \((\tilde{M}, \tilde{g})\) 是黎曼或伪黎曼流形（带或不带边界），且 \(\varphi: M \to \tilde{M}\) 是一个局部等距。若 \(\gamma\) 是 \(M\) 中的测地线，则 \(\varphi \circ \gamma\) 是 \(\tilde{M}\) 中的测地线。

**证明.** 这是命题4.38的直接推论，因为测地线是局部性质。\(\blacksquare\)

与切丛上的每个联络一样，列维-奇维塔联络在所有张量丛上诱导联络。

**命题 5.15.** 设 \((M, g)\) 是黎曼或伪黎曼流形。由列维-奇维塔联络在每个张量丛上诱导的联络与张量上的诱导内积相容，即对每个向量场 \(X\) 和每一对光滑张量场 \(F, G \in \Gamma(T^{(k, l)}TM)\)，有

\[ X\langle F, G \rangle = \langle \nabla_X F, G \rangle + \langle F, \nabla_X G \rangle. \] 

**证明.** 由于每个张量场可以写成向量场和/或余向量场的张量积之和，考虑 \(F = \alpha_1 \otimes \cdots \otimes \alpha_{k+l}\) 和 \(G = \beta_1 \otimes \cdots \otimes \beta_{k+l}\) 的情形即可，其中 \(\alpha_i, \beta_i\) 是适当的协变或逆变1-张量场。在此情形下，公式由(2.15)通过常规计算得到。\(\blacksquare\)

**命题 5.16.** 设 \((M, g)\) 是定向黎曼流形。\(g\) 的黎曼体积形式关于列维-奇维塔联络是平行的。

**证明.** 取任意 \(p \in M\) 和 \(v \in T_p M\)，设 \(\gamma: (-\varepsilon, \varepsilon) \to M\) 是满足 \(\gamma(0) = p\), \(\gamma'(0) = v\) 的光滑曲线。设 \((E_1, \dots, E_n)\) 是沿 \(\gamma\) 的平行定向标准正交标架。由于 \(dV_g(E_1, \dots, E_n) \equiv 1\) 且沿 \(\gamma\) 有 \(D_t E_i \equiv 0\)，公式(4.12)表明 \(\nabla_v (dV_g) = D_t (dV_g)|_{t=0} = 0\). \(\blacksquare\)

**命题 5.17.** 音乐同构与全协变导数算子可交换：若 \(F\) 是任何在某个逆变指标位置上有光滑张量场，且 \(\flat\) 表示降低该指标的操作，则

\[ \nabla (F^\flat) = (\nabla F)^\flat. \tag{5.14} \] 

类似地，若 \(G\) 在某个协变指标位置上，且 \(\sharp\) 表示提升该指标的操作，则

\[ \nabla (G^\sharp) = (\nabla G)^\sharp. \tag{5.15} \] 

**证明.** 第27页的讨论表明 \(F^\flat = \operatorname{tr}(F \otimes g)\)，其中迹取在 \(F \otimes g\) 的第 \(i\) 个和最后一个指标上。由于 \(g\) 是平行的，对每个向量场 \(X\) 有 \(\nabla_X (F \otimes g) = (\nabla_X F) \otimes g\)。又因为 \(\nabla_X\) 与迹运算可交换，因此

\[ \nabla_X (F^\flat) = \nabla_X \big( \operatorname{tr}(F \otimes g) \big) = \operatorname{tr} \big( (\nabla_X F) \otimes g \big) = (\nabla_X F)^\flat. \] 

这表明当 \(X\) 插入(5.14)两边的最后一个指标位置时结果相等。由于 \(X\) 是任意的，这证明了(5.14)。

因为升调和降调算子在应用到同一指标位置时互为逆运算，将 \(F = G^\sharp\) 代入(5.14)并对两边应用 \(\sharp\) 即得(5.15)。\(\blacksquare\)

## 5.3 指数映射（The Exponential Map）

在本节中，设 \((M, g)\) 是 \(n\) 维黎曼或伪黎曼流形，配备其列维-奇维塔联络。推论4.28表明，每个初始点 \(p \in M\) 和每个初始速度向量 \(v \in T_p M\) 决定了唯一的极大测地线 \(\gamma_v\)。为加深对测地线的理解，我们需要研究它们的集体行为，特别是解决以下问题：当我们改变初始点或初始速度时，测地线如何变化？测地线对初始数据的依赖性编码在一个从切丛到流形的映射中，这个映射称为**指数映射** （exponential map），它的性质对黎曼几何的进一步研究至关重要。

（值得注意的是，指数映射的存在性和命题5.19中表达的基本性质对 \(TM\) 上的每个联络都成立，而不仅限于列维-奇维塔联络。为简单起见，我们在此只关注后者，因为这是我们所需要的一切。我们还限制在无边流形上，以避免测地线碰到边界的复杂情况。）

下一个引理表明，具有成比例初始速度的测地线之间存在简单的关系。

**引理 5.18（缩放引理）.** 对每个 \(p \in M\), \(v \in T_p M\) 以及 \(c, t \in \mathbb{R}\),

\[ \gamma_{cv}(t) = \gamma_v(ct), \tag{5.16} \] 

只要其中一边有定义。

**证明.** 若 \(c = 0\)，则(5.16)两边对所有 \(t \in \mathbb{R}\) 都等于 \(p\)，故可假设 \(c \neq 0\)。只需证明 \(\gamma_{cv}(t)\) 存在且(5.16)在右边有定义时成立。（反之，代入 \(v = c_0 v_0\), \(t = c_0 t'\), \(c = 1/c_0\) 的相同论证可得当仅左边已知有定义时的结论。）

设 \(\gamma_v\) 的极大定义域为开区间 \(I \subset \mathbb{R}\)。记 \(\gamma = \gamma_v\)，定义新曲线 \(\tilde{\gamma}: c^{-1} I \to M\) 为 \(\tilde{\gamma}(t) = \gamma(ct)\)，其中 \(c^{-1} I = \{ c^{-1} t : t \in I \}\)。我们将证明 \(\tilde{\gamma}\) 是以 \(p\) 为起点、以 \(cv\) 为初始速度的测地线；由唯一性和极大性可知它必等于 \(\gamma_{cv}\)。

由定义直接可得 \(\tilde{\gamma}(0) = \gamma(0) = p\)。取 \(M\) 上的任意光滑局部坐标，将 \(\gamma\) 的坐标表示写为 \(\gamma(t) = (\gamma^1(t), \dots, \gamma^n(t))\)；链式法则给出

\[ \dot{\tilde{\gamma}}^i(t) = \frac{d}{dt} \gamma^i(ct) = c \dot{\gamma}^i(ct). \] 

特别地，\(\tilde{\gamma}'(0) = c \gamma'(0) = cv\).

记 \(D_t\) 和 \(\tilde{D}_t\) 分别为沿 \(\gamma\) 和 \(\tilde{\gamma}\) 的协变导数算子。在坐标中再次使用链式法则，

\[ \begin{aligned} \tilde{D}_t \tilde{\gamma}'(t) &= \Big( \ddot{\tilde{\gamma}}^k(t) + \Gamma_{ij}^k(\tilde{\gamma}(t)) \dot{\tilde{\gamma}}^i(t) \dot{\tilde{\gamma}}^j(t) \Big) \partial_k \\\ &= \Big( c^2 \ddot{\gamma}^k(ct) + c^2 \Gamma_{ij}^k(\gamma(ct)) \dot{\gamma}^i(ct) \dot{\gamma}^j(ct) \Big) \partial_k \\\ &= c^2 D_t \gamma'(ct) = 0. \end{aligned} \] 

因此 \(\tilde{\gamma}\) 是测地线，故 \(\tilde{\gamma} = \gamma_{cv}\)，如所述。\(\blacksquare\)

映射 \(v \mapsto \gamma_v\) 定义了从 \(TM\) 到测地线集合的一个映射。更重要的是，通过缩放引理，我们可以定义一个从（某子集）切丛到流形本身的映射，它将 \(T_p M\) 中过原点的每条直线映为一条测地线。

定义子集 \(\mathcal{E} \subset TM\)，称为**指数映射的定义域** ，为

\[ \mathcal{E} = \{ v \in TM : \gamma_v \text{ 在包含 } [0, 1] \text{ 的区间上有定义} \}, \] 

然后定义**指数映射** （exponential map）\(\exp: \mathcal{E} \to M\) 为

\[ \exp(v) = \gamma_v(1). \] 

对每个 \(p \in M\)，**\(p\) 处的限制指数映射** （restricted exponential map at \(p\)）记为 \(\exp_p\)，是 \(\exp\) 限制到集合 \(\mathcal{E}_p = \mathcal{E} \cap T_p M\) 上的映射。

黎曼流形的指数映射不应与李群的指数映射混淆。两者在双不变度量下有密切联系（见问题5-8），但一般而言不必相同。为避免混淆，我们总用 \(\exp_G\) 表示李群 \(G\) 的指数映射，而将无修饰的 \(\exp\) 保留给黎曼指数映射。

下一个命题描述了指数映射的一些基本特征。回忆向量空间 \(V\) 的子集 \(S\) 称为关于点 \(x \in S\) 是**星形的** （star-shaped），如果对每个 \(y \in S\)，从 \(x\) 到 \(y\) 的线段都包含在 \(S\) 中。

**命题 5.19（指数映射的性质）.** 设 \((M, g)\) 是黎曼或伪黎曼流形，\(\exp: \mathcal{E} \to M\) 是其指数映射。

  1. (a) \(\mathcal{E}\) 是 \(TM\) 中包含零截面像的开子集，且每个集合 \(\mathcal{E}_p \subset T_p M\) 关于 \(0\) 是星形的。
  2. (b) 对每个 \(v \in TM\)，测地线 \(\gamma_v\) 由下式给出 \[ \gamma_v(t) = \exp(tv), \tag{5.17} \] 

只要两边有定义。

  3. (c) 指数映射是光滑的。
  4. (d) 对每个点 \(p \in M\)，微分 \(d(\exp_p)_0: T_0(T_p M) \cong T_p M \to T_p M\) 在通常的 \(T_0(T_p M)\) 与 \(T_p M\) 的等同下是 \(T_p M\) 的恒等映射。



**证明.** 记 \(n = \dim M\). 缩放引理中取 \(t = 1\) 精确地说明 \(\exp(cv) = \gamma_{cv}(1) = \gamma_v(c)\) 当任一边有定义时；这就是 (b)。此外，若 \(v \in \mathcal{E}_p\)，由定义 \(\gamma_v\) 至少在 \([0, 1]\) 上有定义。因此对 \(0 \leq t \leq 1\)，缩放引理说

\[ \exp_p(tv) = \gamma_{tv}(1) = \gamma_v(t) \] 

有定义。这表明 \(\mathcal{E}_p\) 关于 \(0\) 是星形的。

接下来我们将证明 \(\mathcal{E}\) 是开的且 \(\exp\) 是光滑的。为此，我们重访测地线存在唯一性定理（定理4.27）的证明，并以更不变的方式重新表述。设 \((x^i)\) 是开集 \(U \subset M\) 上的任意光滑局部坐标，\(\pi: TM \to M\) 是投影，\((x^i, v^i)\) 是 \(\pi^{-1}(U) \subset TM\) 上相应的自然坐标（见第384页）。在这些坐标下，公式(4.18)定义了 \(\pi^{-1}(U)\) 上的光滑向量场 \(G\)。\(G\) 的积分曲线是满足由(4.17)给出的常微分方程组的曲线 \(\Gamma(t) = (x^1(t), \dots, x^n(t), v^1(t), \dots, v^n(t))\)，这等价于在代换 \(v^k = \dot{x}^k\) 下的测地线方程，正如我们在定理4.27的证明中所观察到的。用更不变的说法，\(\pi^{-1}(U)\) 上 \(G\) 的每条积分曲线在 \(\pi: TM \to M\) 下投影为一条测地线（在坐标下 \(\pi(x, v) = x\)）；反之，\(U\) 中的每条测地线 \(\gamma(t) = (x^1(t), \dots, x^n(t))\) 通过设 \(v^i(t) = \dot{x}^i(t)\) 提升为 \(\pi^{-1}(U)\) 上 \(G\) 的一条积分曲线。

\(G\) 的重要性在于它实际上在 \(TM\) 的整体空间上定义了一个全局向量场，称为**测地线向量场** （geodesic vector field）。我们可以通过计算 \(G\) 的分量在坐标变换下的变换法则并证明它在每个坐标卡中取相同形式来验证这一点；但幸运的是，有一种方法可以避免那繁琐的计算。关键观察——将在下面证明——是 \(G\) 作用于函数 \(f \in C^\infty(TM)\) 的方式为

\[ G f(p, v) = \frac{d}{dt}\Big|_{t=0} f\big( \gamma_v(t), \gamma'_v(t) \big). \tag{5.18} \] 

（此处及方便时，我们根据是否希望强调 \(v\) 所切的点，互换使用符号 \((p, v)\) 和 \(v\) 表示 \(T_p M\) 中的元素。）由于此公式与坐标无关，它表明由(4.18)在不同坐标系统中给出的 \(G\) 的各种定义是一致的。

为证 \(G\) 满足(5.18)，将测地线 \(\gamma_v(t)\) 的分量记为 \(x^i(t)\)，其速度的分量记为 \(v^i(t) = \dot{x}^i(t)\)。使用链式法则和形如(4.17)的测地线方程，可将(5.18)的右边写为

\[ \begin{aligned} &\Big( \frac{\partial f}{\partial x^k}(x(t), v(t)) \dot{x}^k(t) + \frac{\partial f}{\partial v^k}(x(t), v(t)) \dot{v}^k(t) \Big)\Big|_{t=0} \\\ &= \frac{\partial f}{\partial x^k}(p, v) v^k - \frac{\partial f}{\partial v^k}(p, v) v^i v^j \Gamma_{ij}^k(p) \\\ &= G f(p, v). \end{aligned} \] 

流的基本定理（定理A.42）表明，存在开集 \(\mathcal{D} \subset \mathbb{R} \times TM\) 包含 \(\{0\} \times TM\) 和一个光滑映射 \(\Theta: \mathcal{D} \to TM\)，使得每条曲线 \(\Theta_{(p, v)}(t) = \Theta(t, (p, v))\) 是从 \((p, v)\) 出发的 \(G\) 的唯一极大积分曲线，定义在包含 \(0\) 的开区间上。

现在设 \((p, v) \in \mathcal{E}\)。这意味着测地线 \(\gamma_v\) 至少在区间 \([0, 1]\) 上有定义，因此从 \((p, v) \in TM\) 出发的 \(G\) 的积分曲线也在 \([0, 1]\) 上有定义。由于 \((1, (p, v)) \in \mathcal{D}\)，存在 \(\mathbb{R} \times TM\) 中 \((1, (p, v))\) 的一个邻域，在其上 \(G\) 的流有定义。特别地，这意味着存在 \((p, v)\) 的一个邻域，在其上流在 \(t \in [0, 1]\) 上存在，因此在其上指数映射有定义。这表明 \(\mathcal{E}\) 是开集。

由于测地线是 \(G\) 的积分曲线的投影，指数映射可表达为

\[ \exp_p(v) = \gamma_v(1) = \pi \circ \Theta(1, (p, v)), \] 

只要右边有定义，因此 \(\exp_p(v)\) 是 \((p, v)\) 的光滑函数。

为计算 \(d(\exp_p)_0(v)\)（对任意向量 \(v \in T_p M\)），只需选取 \(T_p M\) 中从 \(0\) 出发、初始速度为 \(v\) 的曲线 \(\sigma\)，然后计算 \(\exp_p \circ \sigma\) 的初始速度。方便的曲线是 \(\sigma(t) = t v\)，这给出

\[ d(\exp_p)_0(v) = \frac{d}{dt}\Big|_{t=0} (\exp_p \circ \sigma)(t) = \frac{d}{dt}\Big|_{t=0} \exp_p(tv) = \frac{d}{dt}\Big|_{t=0} \gamma_v(t) = v. \] 

因此 \(d(\exp_p)_0\) 是恒等映射。\(\blacksquare\)

关于测地线自然性的推论5.14转化为指数映射的以下重要性质。

**命题 5.20（指数映射的自然性）.** 设 \((M, g)\) 和 \((\tilde{M}, \tilde{g})\) 是黎曼或伪黎曼流形，且 \(\varphi: M \to \tilde{M}\) 是局部等距。则对每个 \(p \in M\)，以下图表交换：

\[ \begin{CD} \mathcal{E}_p @>{d\varphi_p}>> \tilde{\mathcal{E}}_{\varphi(p)} \\\ @V{\exp_p}VV @VV{\exp_{\varphi(p)}}V \\\ M @>{\varphi}>> \tilde{M} \end{CD} \] 

其中 \(\mathcal{E}_p \subset T_p M\) 和 \(\tilde{\mathcal{E}}_{\varphi(p)} \subset T_{\varphi(p)} \tilde{M}\) 分别为限制指数映射 \(\exp_p\)（关于 \(g\)）和 \(\exp_{\varphi(p)}\)（关于 \(\tilde{g}\)）的定义域。

**练习 5.21.** 证明命题5.20。

指数映射自然性的一个重要推论是以下命题，它表明连通流形上的局部等距完全由它们在单点处的值和微分决定。

**命题 5.22.** 设 \((M, g)\) 和 \((\tilde{M}, \tilde{g})\) 是黎曼或伪黎曼流形，其中 \(M\) 连通。假设 \(\varphi, \psi: M \to \tilde{M}\) 是局部等距，且对某点 \(p \in M\)，有 \(\varphi(p) = \psi(p)\) 及 \(d\varphi_p = d\psi_p\)。则 \(\varphi = \psi\).

**证明.** 见问题5-10。\(\blacksquare\)

黎曼或伪黎曼流形 \((M, g)\) 称为**测地完备的** （geodesically complete），如果每条极大测地线对所有 \(t \in \mathbb{R}\) 有定义，等价地，如果指数映射的定义域是整个 \(TM\)。构造非测地完备的流形很容易；例如，在 \(\mathbb{R}^n\) 的每个真开子集中配备欧氏度量或伪欧氏度量，都存在在有限时间内到达边界的测地线。类似地，在由球面通过球极投影得到的度量 \(\sigma^* \bar{g}\) 下的 \(\mathbb{R}^n\) 上，存在在有限时间内趋于无穷的测地线。测地完备流形是黎曼或伪黎曼几何中研究全局问题的自然设定；从第6章开始，我们将主要关注它们。

## 5.4 法邻域和法坐标（Normal Neighborhoods and Normal Coordinates）

继续设 \((M, g)\) 是 \(n\) 维黎曼或伪黎曼流形（无边）。回忆对每个 \(p \in M\)，限制指数映射 \(\exp_p\) 将开子集 \(\mathcal{E}_p \subset T_p M\) 光滑地映入 \(M\)。由于 \(d(\exp_p)_0\) 是可逆的，反函数定理保证存在 \(T_p M\) 中原点的邻域 \(V\) 和 \(M\) 中 \(p\) 的邻域 \(U\)，使得 \(\exp_p: V \to U\) 是一个微分同胚。满足 \(U\) 是 \(\exp_p\) 下 \(T_p M\) 中 \(0\) 的星形邻域的微分同胚像的 \(p \in M\) 的邻域，称为 \(p\) 的**法邻域** （normal neighborhood）。

每个 \(T_p M\) 的标准正交基 \((b_i)\) 确定一个基同构 \(B: \mathbb{R}^n \to T_p M\)，定义为 \(B(x^1, \dots, x^n) = x^i b_i\)。若 \(U = \exp_p(V)\) 是 \(p\) 的法邻域，我们可以将此同构与指数映射结合，得到一个光滑坐标映射

\[ \varphi = B^{-1} \circ (\exp_p|_V)^{-1}: U \to \mathbb{R}^n. \] 

这样的坐标称为（黎曼或伪黎曼）**法坐标** （normal coordinates），中心在 \(p\).

**命题 5.23（法坐标的唯一性）.** 设 \((M, g)\) 是黎曼或伪黎曼 \(n\) 维流形，\(p \in M\)，\(U\) 是 \(p\) 的法邻域。对 \(U\) 上中心在 \(p\) 的每个法坐标卡，坐标基在 \(p\) 处是标准正交的；反之，对 \(T_p M\) 的每个标准正交基 \((b_i)\)，\(U\) 上存在唯一的法坐标卡 \((x^i)\) 使得 \(\partial_i|_p = b_i\)，\(i = 1, \dots, n\)。在黎曼情形，任意两个法坐标卡 \((x^i)\) 和 \((\tilde{x}^j)\) 之间的关系为

\[ \tilde{x}^j = A_i^j x^i \tag{5.19} \] 

其中矩阵 \((A_i^j) \in O(n)\) 是常数。

**证明.** 设 \(\varphi\) 是 \(U\) 上中心在 \(p\) 的法坐标卡，坐标函数为 \((x^i)\)。由定义，这意味着 \(\varphi = B^{-1} \circ \exp_p^{-1}\)，其中 \(B: \mathbb{R}^n \to T_p M\) 是由某个标准正交基 \((b_i)\) 确定的基同构。注意 \(d\varphi_p^{-1} = d(\exp_p)_0 \circ dB_0 = B\)，因为 \(d(\exp_p)_0\) 是恒等映射且 \(B\) 是线性的。因此 \(\partial_i|_p = d\varphi_p^{-1}(\partial_i|_0) = B(\partial_i|_0) = b_i\)，这表明坐标基在 \(p\) 处是标准正交的。反之，\(T_p M\) 的每个标准正交基 \((b_i)\) 给出基同构 \(B\)，从而给出法坐标卡 \(\varphi = B^{-1} \circ \exp_p^{-1}\)，由上述计算满足 \(\partial_i|_p = b_i\)。

若 \(\tilde{\varphi} = \tilde{B}^{-1} \circ \exp_p^{-1}\) 是另一个这样的坐标卡，则

\[ \tilde{\varphi} \circ \varphi^{-1} = \tilde{B}^{-1} \circ \exp_p^{-1} \circ \exp_p \circ B = \tilde{B}^{-1} \circ B, \] 

这是 \(\mathbb{R}^n\) 的一个线性等距，因此在 \(\mathbb{R}^n\) 的标准坐标下有形式 (5.19)。由于 \((\tilde{x}^j)\) 和 \((x^i)\) 是同一坐标当且仅当矩阵 \((A_i^j)\) 是单位矩阵，这表明与给定标准正交基关联的法坐标卡是唯一的。\(\blacksquare\)

**命题 5.24（法坐标的性质）.** 设 \((M, g)\) 是黎曼或伪黎曼 \(n\) 维流形，\((U, (x^i))\) 是中心在 \(p \in M\) 的任意法坐标卡。

  1. (a) \(p\) 的坐标为 \((0, \dots, 0)\).
  2. (b) 度量在 \(p\) 处的分量为 \(g_{ij} = \delta_{ij}\)（若 \(g\) 是黎曼度量）或 \(g_{ij} = \pm \delta_{ij}\)（伪黎曼情形）。
  3. (c) 对每个 \(v = v^i \partial_i|_p \in T_p M\)，以 \(p\) 为起点、初始速度为 \(v\) 的测地线 \(\gamma_v\) 在法坐标下由直线表示： \[ \gamma_v(t) = (t v^1, \dots, t v^n), \tag{5.20} \] 

只要 \(t\) 在某个包含 \(0\) 的区间 \(I\) 内且 \(\gamma_v(I) \subset U\).

  4. (d) 在这些坐标下，克里斯托费尔符号在 \(p\) 处为零。
  5. (e) \(g_{ij}\) 的所有一阶偏导数在 \(p\) 处为零。



**证明.** (a) 直接由法坐标的定义得出；(b) 和 (c) 由命题5.23和5.19(b)推出。

为证 (d)，设 \(v = v^i \partial_i|_p \in T_p M\) 是任意的。测地线 \(\gamma_v(t) = (t v^1, \dots, t v^n)\) 的测地线方程(4.16)简化为

\[ \Gamma_{ij}^k(tv) v^i v^j = 0. \] 

在 \(t = 0\) 处求值表明，对每个指标 \(k\) 和每个向量 \(v\)，有 \(\Gamma_{ij}^k(0) v^i v^j = 0\)。特别地，取 \(v = \partial_a\)（固定 \(a\)）得 \(\Gamma_{aa}^k = 0\)（不对 \(a\) 求和）。对任意固定的指标对 \(a, b\)，代入 \(v = \partial_a + \partial_b\) 和 \(v = \partial_b - \partial_a\) 并相减，也得到 \(\Gamma_{ab}^k = 0\) 在 \(p\) 处对所有 \(a, b, k\) 成立。最后，(e) 由 (d) 结合 (5.2)（取 \(E_k = \partial_k\)）推出。\(\blacksquare\)

由于在法邻域中由简洁公式(5.20)给出，从 \(p\) 出发且位于 \(p\) 的法邻域内的测地线称为**径向测地线** （radial geodesics）。（但要注意，不经过 \(p\) 的测地线在法坐标下通常没有简单的形式。）

### 管状邻域和费米坐标（Tubular Neighborhoods and Fermi Coordinates）

指数映射和法坐标使我们对从一点出发的测地线的行为有了深入理解。在本节中，我们将这些构造推广到从任意嵌入子流形出发的测地线。我们限制在黎曼情形，因为我们将使用黎曼距离函数。

设 \((M, g)\) 是黎曼流形，\(P \subset M\) 是嵌入子流形，\(\pi: NP \to P\) 是 \(P\) 在 \(M\) 中的法丛。记 \(\mathcal{E} \subset TM\) 为 \(M\) 的指数映射的定义域，并设 \(\mathcal{E}_P = \mathcal{E} \cap NP\)。记 \(\mathbf{E}: \mathcal{E}_P \to M\) 为 \(\exp\)（\(M\) 的指数映射）限制到 \(\mathcal{E}_P\) 上的映射。我们称 \(\mathbf{E}\) 为 \(M\) 中 \(P\) 的**法指数映射** （normal exponential map）。

\(M\) 中 \(P\) 的一个**法邻域** （normal neighborhood）是开子集 \(U \subset M\)，它是 \(\mathbf{E}\) 下某开子集 \(V \subset \mathcal{E}_P\) 的微分同胚像，且 \(V\) 与每个纤维 \(N_x P\) 的交集关于 \(0\) 是星形的。我们主要对以下类型的法邻域感兴趣：\(P\) 在 \(M\) 中的法邻域称为**管状邻域** （tubular neighborhood），如果它是 \(\mathbf{E}\) 下形如

\[ V = \{ (x, v) \in NP : |v|_g < \delta(x) \} \tag{5.21} \] 

的子集 \(V \subset \mathcal{E}_P\) 的微分同胚像，其中 \(\delta: P \to \mathbb{R}\) 是某个正连续函数（图5.3）。若 \(U\) 是常数函数 \(\delta(x) \equiv \varepsilon\) 的这种集合 \(V\) 的微分同胚像，则称 \(U\) 是半径为 \(\varepsilon\) 的**一致管状邻域** （uniform tubular neighborhood），或简称为 \(\varepsilon\)-**管状邻域** 。

**定理 5.25（管状邻域定理）.** 设 \((M, g)\) 是黎曼流形。\(M\) 的每个嵌入子流形在 \(M\) 中都有管状邻域，且每个紧致子流形都存在一致管状邻域。

**证明.** 设 \(P \subset M\) 是嵌入子流形，令 \(P_0 \subset NP\) 为子集 \(\{(x, 0) : x \in P\}\)（\(NP\) 零截面的像）。首先证明法指数映射 \(\mathbf{E}\) 在 \(P_0\) 的某邻域上是局部微分同胚。由反函数定理，只需证明在每个点 \((x, 0) \in P_0\) 处微分 \(d\mathbf{E}_{(x, 0)}\) 是双射。\(\mathbf{E}\) 限制到 \(P_0\) 上正是微分同胚 \(P_0 \to P\) 后接嵌入 \(P \hookrightarrow M\)，因此 \(d\mathbf{E}_{(x, 0)}\) 将子空间 \(T_{(x, 0)} P_0 \subset T_{(x, 0)} NP\) 同构地映到 \(T_x P\)。另一方面，在纤维 \(N_x P\) 上，\(\mathbf{E}\) 与限制指数映射 \(\exp_x\) 一致，后者在 \(0\) 附近是微分同胚，因此 \(d\mathbf{E}_{(x, 0)}\) 将 \(T_{(x, 0)} (N_x P) \subset T_{(x, 0)} NP\) 同构地映到 \(N_x P\)。由于 \(T_x M = T_x P \oplus N_x P\)，这表明 \(d\mathbf{E}_{(x, 0)}\) 是满射，因此由维数原因它是双射。于是 \(\mathbf{E}\) 在 \(NP\) 中 \((x, 0)\) 的某邻域上是微分同胚，我们可以取该邻域为

\[ V_\delta(x) = \{ (x', v') \in NP : d_g(x, x') < \delta,\; |v'|_g < \delta \} \tag{5.22} \] 

对某 \(\delta > 0\) 成立。（这里利用了 \(P\) 嵌入于 \(M\)，从而具有子空间拓扑。）

为完成证明，需要证明存在形如(5.21)的集合 \(V \subset \mathcal{E}_P\)，使得 \(\mathbf{E}\) 在其上是到像的微分同胚。对每个点 \(x \in P\)，定义

\[ \sigma(x) = \sup\{ \delta \leq 1 : \mathbf{E} \text{ 是从 } V_\delta(x) \text{ 到其像的微分同胚} \}. \tag{5.23} \] 

前一段的论证表明对每个 \(x\)，\(\sigma(x) > 0\)。注意 \(\mathbf{E}\) 在整个集合 \(V_{\sigma(x)}(x)\) 上是单射，因为其中的任意两点 \((x_1, v_1), (x_2, v_2)\) 都属于某个 \(\delta < \sigma(x)\) 的 \(V_\delta(x)\)。由于它是单射的局部微分同胚，\(\mathbf{E}\) 实际上是从 \(V_{\sigma(x)}(x)\) 到其像的微分同胚。

接下来证明函数 \(\sigma: P \to \mathbb{R}\) 是连续的。对任意 \(x, x' \in P\)，若 \(d_g(x, x') < \sigma(x)\)，则三角不等式表明对 \(\delta = \sigma(x) - d_g(x, x')\) 有 \(V_\delta(x') \subset V_{\sigma(x)}(x)\)，这意味着 \(\sigma(x') \geq \sigma(x) - d_g(x, x')\)，即

\[ \sigma(x) - \sigma(x') \leq d_g(x, x'). \tag{5.24} \] 

若 \(d_g(x, x') \geq \sigma(x)\)，则(5.24)平凡成立。交换 \(x\) 和 \(x'\) 的角色得到类似的不等式，表明 \(|\sigma(x) - \sigma(x')| \leq d_g(x, x')\)，因此 \(\sigma\) 连续。

设

\[ V = \Big\{ (x, v) \in NP : |v|_g < \frac{1}{2} \sigma(x) \Big\}, \] 

这是 \(NP\) 中包含 \(P_0\) 的开子集。证明 \(\mathbf{E}\) 在 \(V\) 上是单射。假设 \((x, v)\) 和 \((x', v')\) 是 \(V\) 中的点且 \(\mathbf{E}(x, v) = \mathbf{E}(x', v')\)（图5.4）。不妨设 \(\sigma(x') \leq \sigma(x)\)。由于 \(\exp_x(v) = \exp_{x'}(v')\)，存在一条从 \(x\) 到 \(x'\) 的长度为 \(|v|_g + |v'|_g\) 的容许曲线，因此

\[ d_g(x, x') \leq |v|_g + |v'|_g < \frac{1}{2} \sigma(x) + \frac{1}{2} \sigma(x') \leq \sigma(x). \] 

所以 \((x, v)\) 和 \((x', v')\) 都在 \(V_{\sigma(x)}(x)\) 中。由于 \(\mathbf{E}\) 在此集合上是单射，这意味着 \((x, v) = (x', v')\)。

集合 \(U = \mathbf{E}(V)\) 在 \(M\) 中是开的，因为 \(\mathbf{E}|_V\) 是局部微分同胚从而是开映射，且 \(\mathbf{E}: V \to U\) 是微分同胚。因此 \(U\) 是 \(P\) 的管状邻域。

最后，若 \(P\) 是紧致的，则连续函数 \(\frac{1}{2}\sigma\) 在 \(P\) 上达到最小值 \(\varepsilon > 0\)，故 \(U\) 包含半径为 \(\varepsilon\) 的一致管状邻域。\(\blacksquare\)

### 费米坐标（Fermi Coordinates）

现在我们将构造管状邻域上的坐标，类似于一点附近的黎曼法坐标。设 \(P\) 是黎曼 \(n\) 维流形 \((M, g)\) 中的 \(p\) 维嵌入子流形，\(U \subset M\) 是 \(P\) 的法邻域，使得 \(U = \mathbf{E}(V)\) 对某适当的开子集 \(V \subset NP\) 成立。

设 \((W_0, \psi)\) 是 \(P\) 的光滑坐标卡，\((E_1, \dots, E_{n-p})\) 是法丛 \(NP\) 的局部标准正交标架；必要时缩小 \(W_0\)，可设坐标和局部标架定义在 \(P\) 的同一开子集 \(W_0\) 上。记 \(\tilde{W}_0 = \psi(W_0) \subset \mathbb{R}^p\)，并设 \(NP|_{W_0}\) 是 \(W_0\) 上的法丛部分。坐标映射 \(\psi\) 和标架 \((E_j)\) 给出微分同胚

\[ B: \tilde{W}_0 \times \mathbb{R}^{n-p} \to NP|_{W_0}, \] \[ B(x^1, \dots, x^p, v^1, \dots, v^{n-p}) = \big( q, v^1 E_1|_q + \cdots + v^{n-p} E_{n-p}|_q \big), \] 

其中 \(q = \psi^{-1}(x^1, \dots, x^p)\)。设 \(V_0 = V \cap NP|_{W_0} \subset NP\) 和 \(U_0 = \mathbf{E}(V_0) \subset M\)，定义光滑坐标映射 \(\varphi: U_0 \to \mathbb{R}^n\) 为

\[ \varphi = B^{-1} \circ (\mathbf{E}|_{V_0})^{-1}. \] 

该坐标映射也可写为

\[ \mathbf{E}\big( q, v^1 E_1|_q + \cdots + v^{n-p} E_{n-p}|_q \big) \mapsto \big( x^1(q), \dots, x^p(q), v^1, \dots, v^{n-p} \big). \tag{5.25} \] 

这种形式的坐标称为**费米坐标** （Fermi coordinates），以意大利物理学家恩里科·费米（Enrico Fermi, 1901–1954）命名，他首先在 \(P\) 为 \(M\) 中测地线像的特殊情形下引入了它们。阿尔弗雷德·格雷 [Gra82] 首先将其推广到一般子流形。（关于管状邻域几何的详细研究，见 [Gra04].）

以下是费米坐标的命题5.24的类比。

**命题 5.26（费米坐标的性质）.** 设 \(P\) 是黎曼 \(n\) 维流形 \((M, g)\) 中的 \(p\) 维嵌入子流形，\(U\) 是 \(P\) 在 \(M\) 中的法邻域，\((x^1, \dots, x^p, v^1, \dots, v^{n-p})\) 是开子集 \(U_0 \subset U\) 上的费米坐标。为方便起见，也记 \(x^{p+j} = v^j\)，\(j = 1, \dots, n-p\).

  1. (a) \(P \cap U_0\) 是 \(x^{p+1} = \cdots = x^n = 0\) 的点的集合。
  2. (b) 在每个点 \(q \in P \cap U_0\) 处，度量分量满足： \[ g_{ij} = g_{ji} = \begin{cases} 0, & 1 \leq i \leq p,\; p+1 \leq j \leq n; \\\ \delta_{ij}, & p+1 \leq i, j \leq n. \end{cases} \]
  3. (c) 对每个 \(q \in P \cap U_0\) 和每个 \(v = v^1 E_1|_q + \cdots + v^{n-p} E_{n-p}|_q \in N_q P\)，以 \(q\) 为起点、初始速度为 \(v\) 的测地线 \(\gamma_v\) 的坐标表达式为 \[ \gamma_v(t) = \big( x^1(q), \dots, x^p(q), t v^1, \dots, t v^{n-p} \big). \]
  4. (d) 在每个点 \(q \in P \cap U_0\) 处，若 \(p+1 \leq i, j \leq n\)，则克里斯托费尔符号 \(\Gamma_{ij}^k = 0\).
  5. (e) 在每个点 \(q \in P \cap U_0\) 处，当 \(p+1 \leq i, j, k \leq n\) 时，偏导数 \(\partial_i g_{jk}(q) = 0\).



**证明.** 见问题5-18。\(\blacksquare\)

* * *

— 第5章第1-3节结束 —
