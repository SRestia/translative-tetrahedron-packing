# 四面体与立方八面体的最密平移堆积

Shuo Zhang（独立研究者，ORCID 0009-0001-3612-7703）· 2026 年 12 月 22 日预印本

**Abstract.** We prove that the densest packing of three-dimensional space by translates of a tetrahedron has density $18/49$, and that the densest packing by translates of a cuboctahedron has density $45/49$. The translation vectors are arbitrary: no lattice or periodicity assumption is made. Both values are attained by lattice packings. This confirms a two-part conjecture stated by Zong in 2012. The proof exhibits a compactly supported function, a rational combination of translated cubic B-splines, for which the Fourier linear programming bound is sharp. The two sign conditions are verified by exact integer arithmetic with programs supplied with the paper.

**定理。** 设 $T$ 是正四面体，$C$ 是立方八面体。只许平移，允许任意局部有限的平移向量集 $X$，各平移体的内部两两不交。则
$$
 \delta^t(T)=\frac{18}{49},\qquad \delta^t(C)=\frac{45}{49}.
$$
这里 $\delta^t$ 是球窗体积上密度在所有这样的堆积中的上确界。上界对球心一致，两界均由格堆积达到。

平移堆积密度在仿射变换下不变，故第一式对任意非退化四面体成立。

这两个等式是 [Zong，2012，第 3 页](https://arxiv.org/pdf/1208.0420v1#page=3) 提出的猜想，也是其后 [Conjecture A，第 2 页](https://arxiv.org/pdf/1805.02222#page=2) 中的四面体和立方八面体两项。Conjecture A 的第三项（正八面体，$18/19$）不在本文范围内。格堆积的最优值由 [Hoylman，1970](https://doi.org/10.1090/S0002-9904-1970-12400-4) 确定。对一般平移堆积，此前的上界见 [Dostert 等](https://arxiv.org/abs/1510.02331) 与第 5 节。证明的关键是一个有限支撑的有理权函数。它与中心三次样条卷积后，恰好使平移堆积的 Fourier 线性规划界取等。下面把两个连续域上的符号问题都化为有限的整数检验。随文的文本证书和两个验证程序是证明的一部分。

## 1　几何归约与达到下界的格

统一作相似变换并平移参考点，取正四面体
$$
 T_0=\operatorname{conv}\{(\epsilon_1,\epsilon_2,\epsilon_3):
 \epsilon_i=\pm1,\ \epsilon_1\epsilon_2\epsilon_3=1\}.
$$
其体积为 $8/3$。半差体 $(T_0-T_0)/2$ 是顶点两两半差的凸包，非零半差恰为 $(1,1,0)$ 的所有带符号排列。这些点也是立方体 $[-1,1]^3$ 按 $\|x\|_1\le2$ 截角所得多面体 $C$ 的全部顶点。切去的八个角各体积 $1/6$，故 $|C|=20/3$。

对任意凸体 $D$，两平移 $D+x,D+y$ 内部相交当且仅当
$x-y\in\operatorname{int}D-\operatorname{int}D=\operatorname{int}(D-D)$。
这里等式来自左侧的开凸集在 $D-D$ 中稠密。取 $D=3T_0$ 或 $3C$，差体均为
$$
 K=6C=\{u:\|u\|_\infty\le6,\ \|u\|_1\le12\}.
$$
所以这两种体使用完全相同的容许中心集，体积分别为 $72,180$。

### 格与接触点

设 $\Lambda=\langle(1,1,6),(0,7,7),(0,0,28)\rangle_{\mathbb Z}$，余体积为 $196$。对于整数点 $\lambda=(x,y,z)$，令 $u=(x,y,-z)$。则
$$
 \lambda\in\Lambda
 \iff
 u_1\equiv u_2\equiv u_3\pmod7,\qquad
 u_1+u_2+u_3\equiv0\pmod4.
$$
三个基向量均满足上述同余。前两个模 $7$ 的约束给出指数 $49$，在此子格上求和模 $4$ 仍满射（例如 $u=(1,1,1)$ 的和为 $3$），故总指数恰为 $196$。

若 $\|\lambda\|_\infty\le6$，整体取反后可设公共剩余为 $r\in\{0,1,2,3\}$。当 $r=0$ 时只有零点。其余情形每个 $u_i$ 为 $r$ 或 $r-7$。若后者出现 $k$ 次，则
$0\equiv3r-7k\equiv k-r\pmod4$，故 $k=r$。
所得非零向量的坐标绝对值降序排列分别为
$(6,1,1),(5,5,2),(4,4,4)$，连同取反共 $2(3+3+1)=14$ 个。第一种只满足一个坐标面等号，后两种只满足一个斜面等号，故均在 $\partial K$ 的面相对内部。特别地 $\Lambda\cap\operatorname{int}K=\{0\}$。格堆积的点密度为 $1/196$，故两种体的密度分别达到 $18/49,45/49$。

## 2　辅助函数与上界

令 $B=\mathbf 1_{[-1/2,1/2]}^{*4}$，即四重卷积。它非负，属于 $C^2$，支撑在 $[-2,2]$。以 $e^{-2\pi i x\cdot\xi}$ 为 Fourier 核，$\widehat B(t)=(\sin(\pi t)/(\pi t))^4$，在 $t=0$ 取值 1。

[certificate.txt](https://github.com/SRestia/translative-tetrahedron-packing/blob/main/certificate/certificate.txt) 每行给出一个整数三元组 $a\ge b\ge c\ge0$ 和一个有理数。将这个有理数赋给 $(a,b,c)$ 的每一个不同带符号排列，未列点赋零，得 $\mu:\mathbb Z^3\to\mathbb Q$。420 个轨道共 14423 个非零权格点，最大坐标绝对值为 13，最大 $\ell^1$ 范数为 26。记 $D$ 为权重分母的最小公倍数。置
$$
 f(x)=\sum_v\mu(v)\prod_{i=1}^3 B(x_i-v_i),\qquad
 M(\xi)=\sum_v\mu(v)e^{-2\pi i v\cdot\xi}.
$$
则 $f$ 支撑在 $[-15,15]^3$，$M$ 实值且各坐标以 1 为周期，$\widehat f(\xi)=M(\xi)\prod_i\widehat B(\xi_i)$。两个函数均在任意变号及坐标置换下不变。

先作整数检验。映射
$$
 \phi(x,y,z)=(y-x\bmod7,\ z-y-5x\bmod28)
$$
满射到 $\mathbb Z/7\times\mathbb Z/28$，由格基可见核为 $\Lambda$。将 $D\mu(v)$ 及 $Dv\mu(v)$ 按 $\phi(v)$ 分组求和，196 组各得 $D$ 和零向量。因此 $\widehat f(0)=196$。又由 $6B(0)=4,\ 6B(\pm1)=1$ 及其余整点取值为零，精确核得
$$
 216 f(0)=64\mu_{000}+96\mu_{100}+48\mu_{110}+8\mu_{111}=216.
$$
这些检验由 [verify_frequency.py](https://github.com/SRestia/translative-tetrahedron-packing/blob/main/certificate/verify_frequency.py) 开头执行。下两节将分别证明
$$
 \tag{A} M(\xi)\ge0\quad(\xi\in\mathbb R^3),
$$
$$
 \tag{B} f(x)\le0\quad(x\notin\operatorname{int}K).
$$
先说明它们怎样推出定理。由 (A) 有 $\widehat f\ge0$。由样条变换公式又有 $|\widehat f(\xi)|\ll(1+\|\xi\|_\infty)^{-4}$，故在三维满秩格上绝对可和。对 $L>0$，连续周期化 $\sum_{\ell\in L\mathbb Z^3}f(t+\ell)$ 局部是有限和。它在频率 $k\in L^{-1}\mathbb Z^3$ 的 Fourier 系数为 $L^{-3}\widehat f(k)$，相应级数绝对一致收敛，故由唯一性逐点等于该周期化。

任取边长 $s$ 的轴平行半开立方体 $Q$，写 $Y=X\cap Q,\ N=\#Y,\ L=s+12$。对 $x,y\in Y$ 及 $0\ne\ell\in L\mathbb Z^3$，有 $\|x-y+\ell\|_\infty\ge12$。于是只有 $x=y,\ell=0$ 可在下式的实域和中贡献正值。由 (B)、Poisson 求和及右边保留零频项，
$$
 N\ge\sum_{x,y\in Y}\sum_{\ell\in L\mathbb Z^3} f(x-y+\ell)
 =L^{-3}\sum_{k\in L^{-1}\mathbb Z^3}\widehat f(k)
 \left|\sum_{x\in Y} e^{2\pi i k\cdot x}\right|^2
 \ge 196L^{-3}N^2.
$$
故 $N\le(s+12)^3/196$，包括 $N=0$。用这样的立方体平铺空间，与球 $B_R(u)$ 相交者的并含于 $B_{R+\sqrt3s}(u)$，故
$$
 \sup_u\frac{\#(X\cap B_R(u))}{|B_R|}\le
 \frac{(1+12/s)^3}{196}(1+\sqrt3s/R)^3 .
$$
先取 $R\to\infty$ 的上极限，再令 $s\to\infty$。对 $E=3T_0,3C$，取 $E\subset B_d(0)$，则窗内所占体积至多 $|E|\#(X\cap B_{R+d}(u))$，给出所需上界 $72/196$ 和 $180/196$。此论证没有对 $X$ 加周期性或密度极限存在的假设。

## 3　频域非负性

令 $X_i=\cos(2\pi\xi_i)$，在本节 $X$ 表示这三个余弦坐标。用 $T_j(\cos t)=\cos(jt)$，合并符号后有
$$
 M(\xi)=P(X)=
 \sum_{p=(a,b,c),\ a\ge b\ge c\ge0}\mu_{abc}\,2^{\#\{i:p_i\ne0\}}
 \sum_{q\in\mathrm{Perm}(p)}\prod_{i=1}^3 T_{q_i}(X_i).
$$
只取互异排列。故 $P$ 是在 $[-1,1]^3$ 上待检验的对称有理多项式，每轴次数至多 13。下面各项与 [verify_frequency.py](https://github.com/SRestia/translative-tetrahedron-packing/blob/main/certificate/verify_frequency.py) 对应。

### Bernstein 换基

在任一闭区间上用仿射参数 $t\in[0,1]$，取 $b_{i,n}(t)=\binom ni t^i(1-t)^{n-i}$。用恒等式
$$
 t^j=\sum_{i=j}^n \frac{\binom ij}{\binom nj} b_{i,n}(t)
$$
换基。各轴基函数非负且和为 1，故多项式的值是张量系数的凸组合，矩阵多项式亦然。程序的 `matrix` 先对 $T_i$ 在原变量求指定阶导数，再代入 $(a+(b-a)t)/s$，并用 $s^{13}\operatorname{lcm}_{j}\binom{13}{j}$ 清除分母。`coefficients` 在三个轴依次乘换基矩阵，返回整数张量及相应正分母。这里以及正定检验皆用任意精度整数。

### 对偶零点与端面

由格基可知，$\Lambda^*/\mathbb Z^3$ 的非零元恰为 $z/28$，其中 $z\in\{0,\ldots,27\}^3\setminus\{0\}$ 满足
$$
 z_1+z_2+6z_3\equiv0\pmod {28},\qquad z_2+z_3\equiv0\pmod4.
$$
对这样的非平凡字符，按第 2 节的陪集等式求和，得到 $M(z/28)=0$ 且 $\nabla M(z/28)=0$。195 个分子逐坐标取 $\min(z_i,28-z_i)$ 后降序排列为 27 类，见 [frequency.log](https://github.com/SRestia/translative-tetrahedron-packing/blob/main/certificate/frequency.log)。由对称性，每个代表 $k$ 给出
$$
 p_i=\cos(\pi k_i/14),\quad P(p)=0,\qquad
 \partial_iP(p)=0\quad(i\in I=\{i:0<k_i<14\}),
$$
其中最后一步用链式法则和对应正弦非零。

置 $S=2^{30}$。程序中的整数 $c_0,\ldots,c_{14}$ 满足 $c_0=S,c_{14}=-S$。对 $1\le j\le13$，用递推
$$
 V_0=1,\quad V_1=2u,\quad V_n=2uV_{n-1}-S^2V_{n-2}
$$
检验 $V_{13}(c_j-1)V_{13}(c_j+1)<0$。区间 $[c_j-1,c_j+1]$ 严格降序、互不相交并在 $(-S,S)$ 内。由于 $V_{13}(u)=S^{13}U_{13}(u/S)$ 且 $U_{13}(\cos t)=\sin(14t)/\sin t$，由次数和根的顺序可知 $|c_j/S-\cos(\pi j/14)|<1/S$。

函数 `local` 取各轴中心 $c_{k_i}/S$，半宽统一为 $1/8192$，截于 $[-1,1]$，所得闭盒包含 $p$。检验如下两件事。

1. 每个 $k_i=0$ 的方向，$\partial_iP$ 的全盒 Bernstein 系数严格负，每个 $k_i=14$ 的方向严格正。因此把这些坐标逐一固定到对应端点 $p_i$ 只会使函数值不增。
2. 固定后，若 $I\ne\varnothing$，取 $H=(\partial_i\partial_jP)_{i,j\in I}$ 的 Bernstein 矩阵系数。固定在上端点取第 13 层，下端点取第 0 层。各分量提升到同一多重次数并通分，逐一检查每个系数矩阵的顺序主子式为正。于是 $H$ 在该面正定。

在所得面上从 $p$ 沿线段积分，利用零值和自由方向零梯度，得 $P\ge0$。若无自由坐标则已到达 $p$。27 类全部通过，取不同排列得到 98 个已证闭盒。无需假设已知全部零点。

### 全覆盖

只须覆盖 $X_1\ge X_2\ge X_3$。各轴等分成 16 段，取指标降序的 816 个闭盒。每个有序点均可逐轴用同一取整规则选择所属区间，最右端点取最后一段。对每个初始盒的精确 Bernstein 系数乘 $2^{48}$ 后向下取整，作为同一尺度的下界。`visit` 只在以下情形停止。

* 某相邻坐标的前一上端严格小于后一的下端，故盒不与有序域相交。
* 全部下界非负。
* 整个闭盒含于某个已证零点盒内。

其余盒循环沿三个轴在中点二分。`split` 在每根系数列上反复用相邻两数的平均替代，逐层首项和逆序末项分别给左右半段的 de Casteljau 系数。每次平均均向下取整，由单调性继续给出下界。程序逐初始盒检查整数绝对值小于 $2^{61}$，此界在取整平均后保持，故有符号 64 位相加不会溢出。区间端点用 $1/S$ 为单位的整数表示，二分前检查长度为正偶数。两闭子盒共用中点。

实际二分 9068 次，最大深度 39。9884 个叶盒中，519 个与有序域分离，9272 个由系数通过，93 个由零点盒通过。由此证得 (A)。

## 4　实域非正性

设 $K=\{x:\|x\|_\infty\le6,\ \|x\|_1\le12\}$，$B$ 为支撑 $[-2,2]$ 的中心三次基数 B 样条，证书按任意符号与置换展开，未列权重为零。则
$$
 f(x)=\sum_v\mu(v)\prod_{i=1}^3 B(x_i-v_i)\le0
 \qquad(x\notin\operatorname{int}K).
$$

**证明。** 令 $D$ 为权重分母的最小公倍数，验证 $F=216D f$ 的符号。$B$ 非负且 $C^2$。对 $0\le t\le1$，$6B(t-j)$ 的单项式系数按行从常数到三次项，按列取 $j=-1,0,1,2$，为
$$
 P_B=\begin{pmatrix}
 1&4&1&0\\-3&0&3&0\\3&-6&3&0\\-1&3&-3&1
 \end{pmatrix}.
$$
于是顶点 $u\in\mathbb Z^3$ 出发、沿三个符号 $\sigma_i\in\{\pm1\}$ 的闭单位格，令 $x_i=u_i+\sigma_i t_i$，其 $F$ 的单项式系数由 $D\mu(u+\sigma\odot j)$ 经 $P_B^{\otimes3}$ 得到，其中 $\odot$ 是逐坐标相乘。其余项即使在格界也为零。[验证程序](https://github.com/SRestia/translative-tetrahedron-packing/blob/main/certificate/verify_physical.py) 相应函数为 `stencil`、`tensor`。

### 零点邻域

`neighborhoods` 取 [physical.log](https://github.com/SRestia/translative-tetrahedron-packing/blob/main/certificate/physical.log) 中列出的 11 个整数点及其坐标置换作为局部检验的候选。此表无需先验穷尽所有零点，其余区域全部经过下文的全域检验。每个代表 $z$ 的八个相邻格分别按上式展开，令 $h_i=x_i-z_i$，乘上相应的符号幂后得到
$F(z+h)=\sum_\alpha c_\alpha h^\alpha$。下面各判据在八片都成立，且 $C^2$ 保证跨片可沿线段使用导数。

* $z=(4,4,4),(5,5,2)$ 时，取 $T$ 的两行为 $e_1-e_3,e_2-e_3$，向外移动方向取 $e_q=e_3$。
* $z=(6,1,1)$ 时，取 $T$ 的两行为 $e_2,e_3$，向外移动方向取 $e_q=e_1$。
* 其余候选点取 $T=I_3$，无需检验向外导数。

程序 `local_test` 对每片检查 $F(z)=0$ 和 $T\nabla F(z)=0$。取 $\rho=1/m$，其中 $m$ 从 2 起逐次倍增，直至下述检验通过。记 $H=-\nabla^2F(z)$，并令
$$
 R_{ij}=\sum_{|\alpha|\ge3}|c_\alpha|\alpha_i(\alpha_j-\delta_{ij})\rho^{|\alpha|-2},
 \qquad U=|T|R|T|^{\mathsf T}
$$
（绝对值逐项取）。当 $\|h\|_\infty\le\rho$，$-\nabla^2 F(z+h)$ 相对 $H$ 的逐项误差至多 $R$。据 $2|y_i y_j|\le y_i^2+y_j^2$，有
$$
 -T\nabla^2 F(z+h)T^{\mathsf T}
 \succeq THT^{\mathsf T}-\operatorname{diag}(U\mathbf1).
$$
程序对右式检验顺序主子式全正。若指定 $q$，再检验
$$
 (\partial_q F)(z)+
 \sum_{|\alpha|\ge2}|c_\alpha|\alpha_q\rho^{|\alpha|-1}<0.
$$
这些量统一乘以 $m^9$ 后只用整数运算。

以下半径均按最大范数计。取 $T=I_3$ 时，沿从 $z$ 出发的线段可知整个半径 $\rho$ 的闭立方体上 $F\le0$。接触点处同理得经过 $z$ 的接触平面在此立方体内 $F\le0$。因 $\rho\le1/2$，对 $(6,1,1)$，局部外侧等价于 $x_1\ge6$，从 $x_1=6$ 沿 $e_1$ 向外，函数递减。对两类斜面接触点，只采用半径 $r=\rho/2$ 的闭立方体，其中外侧等价于 $\sum_i x_i\ge12$。令 $y=(x_1,x_2,12-x_1-x_2)$，则 $\|y-z\|_\infty\le2r=\rho$，从 $y$ 到 $x$ 的线段留在已检验的大立方体内并沿 $e_3$ 向外，故 $F(x)\le F(y)\le0$。置换由对称性处理。

### 其余区域的全覆盖

只需考虑 $x_1\ge x_2\ge x_3\ge0$。证书中最大坐标为 13，故 $x_1\ge15$ 时函数为零。先看严格外部 $x_1>6$ 或 $\sum x_i>12$。逐坐标向下取整，得到单位格下角 $14\ge a\ge b\ge c\ge0$。若 $a<6$ 且 $a+b+c+3\le12$，该格无严格外部点，可跳过。每个边界点均由径向外扩趋近，故最终由连续性包括所有边界。若格内所用的 64 个局部权重均非正，已由样条非负性得证。

在余下格中，若 $a\ge6$ 或 $a+b+c\ge12$，直接使用单位格坐标 $t=x-(a,b,c)$，三向次数为 $(3,3,3)$。否则 $e=12-a-b-c$ 等于 1 或 2，取 $s=\sum x_i-12$，则
$$
 0\le t_1,t_2\le1,\qquad 0\le s\le2,\qquad
 t_3=e+s-t_1-t_2\in[0,1].
$$
`cut_coordinates` 令 $s=2w$ 展开，三向次数至多 $(6,6,3)$。细分跟踪的是 $s$ 的物理区间，等分它与等分 $w$ 等价。对每个子盒按上述仿射式取 $t_3$ 的精确范围。仅当下端大于 1 或上端小于 0 时才据此排除。多项式在片外的延拓不用于断言其他片的符号。

`bernstein` 按每轴次数 $n$ 用矩阵 $\binom ij/\binom nj$ 把幂系数变成 Bernstein 系数（$i<j$ 时取零），各轴乘正的公分母。所有系数非正即由 Bernstein 基非负得证。否则，若盒在片外或其像整体落入上述有效邻域，亦可结束。余盒逐轴循环中分，`halves` 给出的左半矩阵为 $2^{n-i}\binom ij$，右半矩阵同时反转行列，均是中点 de Casteljau 变换乘上正因子 $2^n$。`cover` 对每次中分均加入两个闭子盒，端点用有理数表示，无舍入或开边界遗漏。若深度达到 90 仍未处理即报错。

实际 680 格中，40 格无严格外部点，173 格由局部权重非正处理。其余 458 个普通格与 9 个斜切格经 3310 次二分，最大深度 51。3777 个叶盒中，3678 个系数非正，56 个在片外，43 个由邻域处理。三个接触代表 $(4,4,4),(5,5,2),(6,1,1)$ 最终使用的半径依次为 $1/32768,1/16384,1/256$。这就证明了 (B)，从而由第 1、2 节得到定理。$\square$

## 5　复算说明与相关工作

在仓库的 `certificate` 目录，以启用断言的 Python 运行下列两条命令。实测环境为 Python 3.13.9、NumPy 2.3.5，第二个程序仅需标准库。

    python verify_frequency.py
    python -I verify_physical.py

两者均读取同一份 [certificate.txt](https://github.com/SRestia/translative-tetrahedron-packing/blob/main/certificate/certificate.txt)，SHA-256 为

    90544ae7761daa46f14bfa3b7a9ae2a548aebac2bd61135112680985ea24d6d8

应正常退出且分别输出 `A OK` 与 `EXACT F OK`，计数见 [frequency.log](https://github.com/SRestia/translative-tetrahedron-packing/blob/main/certificate/frequency.log) 和 [physical.log](https://github.com/SRestia/translative-tetrahedron-packing/blob/main/certificate/physical.log)。复核只需这份数据与两段程序，无须重建求解过程。

[Anders Houlberg，2026 年 12 月 21 日预印本 v1.0.0](https://doi.org/10.5281/zenodo.25494357) 的定理 1.1 对同一平移问题分别给出 $0.367565074$ 和 $0.918912684$。其第 2 节用相同的差体归约和 Fourier 线性规划框架，定理 2.1 假设 Schwartz 正则性。这里直接对紧支撑三次样条证得所需的求和公式。本文的取等结果不涉及该文备注 5.1 中特定次数层级的渐近收敛问题，也不包含允许转动的情形。
