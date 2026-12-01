# LinkageKinematics 算式

本ライブラリが実装している数式をまとめる。式中の記号は実装（`src/LinkageKinematics`）の型・変数名と対応させてある。
数式は GitHub の Markdown 数式（MathJax）で表示できる形で書いている。

- [0. 記号と規約](#0-記号と規約)
- [1. 回転行列](#1-回転行列)
- [2. クォータニオン](#2-クォータニオン)
- [3. 剛体変換（親子座標系の変換）](#3-剛体変換親子座標系の変換)
- [4. ツイストとレンチ](#4-ツイストとレンチ)
- [5. 座標系ツリー](#5-座標系ツリー)
- [6. 関節と DH パラメータ](#6-関節と-dh-パラメータ)
- [7. シリアルチェーンの順運動学とヤコビアン](#7-シリアルチェーンの順運動学とヤコビアン)
- [8. 逆運動学](#8-逆運動学)
- [9. 4 節リンク](#9-4-節リンク)
- [10. 幾何補助関数](#10-幾何補助関数)
- [11. 数値計算上の注意](#11-数値計算上の注意)
- [参考文献](#参考文献)

---

## 0. 記号と規約

| 記号 | 意味 | 実装 |
|---|---|---|
| ${}^{a}\boldsymbol{p}$ | 座標系 $a$ で表した点・ベクトル | `Vec3` |
| ${}^{a}R_{b}$ | 座標系 $b$ の各軸を $a$ で表した回転行列 | `Mat3` |
| ${}^{a}T_{b}$ | $b$（子）の量を $a$（親）で表す剛体変換 | `Transform`（`T_a_b`） |
| $[\boldsymbol{v}]_\times$ | 歪対称行列（$[\boldsymbol{v}]_\times \boldsymbol{u} = \boldsymbol{v} \times \boldsymbol{u}$） | `Mat3.Skew` |
| $(\cdot)^\vee$ | 歪対称行列からベクトルを取り出す演算 | `Mat3.Unskew` |
| $\boldsymbol{q}$ | 関節変位ベクトル（可動関節のみ、根元から順） | `double[]` |
| $c_\theta,\ s_\theta$ | $\cos\theta,\ \sin\theta$ | |

**規約**

- 角度はすべてラジアン。度との変換は $\theta_\text{rad} = \theta_\text{deg}\cdot\pi/180$（`AngleUtil.Rad` / `Deg`）。
- ツイスト・ヤコビアン・姿勢誤差の成分順は **並進が先、回転が後** $[\boldsymbol{v};\ \boldsymbol{\omega}]$。
- 行列成分は 0 始まりで $r_{ij}$（実装の `Mij`）と書く。

歪対称行列とその逆：

```math
[\boldsymbol{v}]_\times =
\begin{bmatrix} 0 & -v_z & v_y \\ v_z & 0 & -v_x \\ -v_y & v_x & 0 \end{bmatrix},
\qquad
M^\vee = \tfrac12 \left( m_{21}-m_{12},\ m_{02}-m_{20},\ m_{10}-m_{01} \right)
```

$M^\vee$ は $M$ の反対称部分 $\tfrac12(M - M^\top)$ のみを用いる。

角度の正規化（`AngleUtil.WrapPi`）：$\theta$ を $(-\pi, \pi]$ に写す。2 角度の差は $\operatorname{wrap}(\theta_a - \theta_b)$（`AngleUtil.Difference`）。

---

## 1. 回転行列

実装：`Rotation`

### 1.1 基本軸まわりの回転

```math
R_x(\theta) = \begin{bmatrix} 1 & 0 & 0 \\ 0 & c_\theta & -s_\theta \\ 0 & s_\theta & c_\theta \end{bmatrix},\quad
R_y(\theta) = \begin{bmatrix} c_\theta & 0 & s_\theta \\ 0 & 1 & 0 \\ -s_\theta & 0 & c_\theta \end{bmatrix},\quad
R_z(\theta) = \begin{bmatrix} c_\theta & -s_\theta & 0 \\ s_\theta & c_\theta & 0 \\ 0 & 0 & 1 \end{bmatrix}
```

### 1.2 任意軸まわりの回転（ロドリゲスの公式）

実装：`Rotation.AxisAngle`。単位軸 $\boldsymbol{k}$（入力は正規化される）、角度 $\theta$：

```math
R = I + \sin\theta\,[\boldsymbol{k}]_\times + (1-\cos\theta)\,[\boldsymbol{k}]_\times^2
```

### 1.3 回転行列 → 軸・角度

実装：`Rotation.ToAxisAngle`。$\theta \in [0, \pi]$ を返す。

$R - R^\top = 2\sin\theta\,[\boldsymbol{k}]_\times$、$\operatorname{tr}R = 1 + 2\cos\theta$ より

```math
\boldsymbol{w} = R^\vee = \sin\theta\,\boldsymbol{k}, \qquad
\theta = \operatorname{atan2}\!\left( \lVert \boldsymbol{w} \rVert,\ \frac{\operatorname{tr}R - 1}{2} \right), \qquad
\boldsymbol{k} = \frac{\boldsymbol{w}}{\lVert \boldsymbol{w} \rVert}
```

- $\lVert\boldsymbol{w}\rVert = 0$ かつ $\cos\theta > 0$（恒等回転）のときは $\theta = 0$、$\boldsymbol{k} = \boldsymbol{e}_x$ を返す。
- **$\theta \approx \pi$（$\pi - \theta < 10^{-4}$）** では $\boldsymbol{w}$ が 0 に近づき軸が不定になるため、$R \approx 2\boldsymbol{k}\boldsymbol{k}^\top - I$ を使う。対角成分 $\tfrac12(r_{ii}+1) = k_i^2$ のうち最大のもの（例：$x$）から

```math
k_x = \sqrt{\tfrac12(r_{00}+1)},\qquad
k_y = \frac{r_{01}+r_{10}}{4k_x},\qquad
k_z = \frac{r_{02}+r_{20}}{4k_x}
```

$y$・$z$ が最大の場合も同様。$\pi$ から僅かにずれている場合は $\boldsymbol{w}\cdot\boldsymbol{k} \ge 0$ となるよう符号を揃える。

### 1.4 回転ベクトル

実装：`Rotation.FromRotationVector` / `ToRotationVector`

```math
\boldsymbol{\phi} = \theta\,\boldsymbol{k} \quad (\lVert\boldsymbol{\phi}\rVert \le \pi), \qquad
R = \exp([\boldsymbol{\phi}]_\times) = \text{1.2 の式で } \boldsymbol{k} = \boldsymbol{\phi}/\lVert\boldsymbol{\phi}\rVert,\ \theta = \lVert\boldsymbol{\phi}\rVert
```

### 1.5 ロール・ピッチ・ヨー

実装：`Rotation.FromRpy` / `ToRpy`。固定軸 $X \to Y \to Z$ の順の回転（URDF と同じ）。ロール $\phi$、ピッチ $\theta$、ヨー $\psi$：

```math
R = R_z(\psi)\,R_y(\theta)\,R_x(\phi) =
\begin{bmatrix}
c_\psi c_\theta & c_\psi s_\theta s_\phi - s_\psi c_\phi & c_\psi s_\theta c_\phi + s_\psi s_\phi \\
s_\psi c_\theta & s_\psi s_\theta s_\phi + c_\psi c_\phi & s_\psi s_\theta c_\phi - c_\psi s_\phi \\
-s_\theta & c_\theta s_\phi & c_\theta c_\phi
\end{bmatrix}
```

逆変換（$\theta \in [-\pi/2, \pi/2]$）：

```math
\theta = \operatorname{atan2}\!\left(-r_{20},\ \sqrt{r_{00}^2 + r_{10}^2}\right),\qquad
\phi = \operatorname{atan2}(r_{21},\ r_{22}),\qquad
\psi = \operatorname{atan2}(r_{10},\ r_{00})
```

**ジンバルロック**（$\sqrt{r_{00}^2+r_{10}^2} \le 10^{-9}$、すなわち $\theta = \pm\pi/2$）では $\phi$ と $\psi$ が分離できない。このとき 1 行目・2 行目は $\phi \mp \psi$ のみに依存するので、$\phi = 0$ と置いて

```math
\psi = \operatorname{atan2}(-r_{01},\ r_{11})
```

### 1.6 直交化・判定・角距離

**直交化**（`Rotation.Orthonormalize`）：列 $\boldsymbol{c}_0, \boldsymbol{c}_1$ に対するグラム・シュミット法（第 1 列を優先）。

```math
\boldsymbol{x} = \frac{\boldsymbol{c}_0}{\lVert\boldsymbol{c}_0\rVert},\qquad
\boldsymbol{y} = \frac{\boldsymbol{c}_1 - (\boldsymbol{x}\cdot\boldsymbol{c}_1)\boldsymbol{x}}{\lVert\cdot\rVert},\qquad
\boldsymbol{z} = \boldsymbol{x}\times\boldsymbol{y},\qquad
R' = [\boldsymbol{x}\ \boldsymbol{y}\ \boldsymbol{z}]
```

**判定**（`Rotation.IsRotation`）：$R^\top R = I$ かつ $\det R = +1$（各成分・行列式とも許容誤差内）。

**2 回転の角距離**（`Rotation.AngleBetween`）：$\theta\!\left(R_a^\top R_b\right) \in [0, \pi]$（1.3 の $\theta$）。

---

## 2. クォータニオン

実装：`Quat`。$q = w + x\,i + y\,j + z\,k$。回転を表すのは単位クォータニオンで、$q$ と $-q$ は同じ回転。

**軸角から**（`Quat.FromAxisAngle`）：

```math
q = \left( \cos\tfrac{\theta}{2},\ \boldsymbol{k}\sin\tfrac{\theta}{2} \right)
```

**回転行列へ**（`Quat.ToMatrix`、計算前に正規化する）：

```math
R = \begin{bmatrix}
1-2(y^2+z^2) & 2(xy-wz) & 2(xz+wy) \\
2(xy+wz) & 1-2(x^2+z^2) & 2(yz-wx) \\
2(xz-wy) & 2(yz+wx) & 1-2(x^2+y^2)
\end{bmatrix}
```

**回転行列から**（`Quat.FromMatrix`、Shepperd 法）：数値的に最も大きい成分から計算して桁落ちを避ける。

| 条件 | $s$ | $w$ | $x$ | $y$ | $z$ |
|---|---|---|---|---|---|
| $\operatorname{tr}R > 0$ | $2\sqrt{\operatorname{tr}R + 1}$ | $s/4$ | $(r_{21}-r_{12})/s$ | $(r_{02}-r_{20})/s$ | $(r_{10}-r_{01})/s$ |
| $r_{00}$ が最大 | $2\sqrt{1+r_{00}-r_{11}-r_{22}}$ | $(r_{21}-r_{12})/s$ | $s/4$ | $(r_{01}+r_{10})/s$ | $(r_{02}+r_{20})/s$ |
| $r_{11}$ が最大 | $2\sqrt{1+r_{11}-r_{00}-r_{22}}$ | $(r_{02}-r_{20})/s$ | $(r_{01}+r_{10})/s$ | $s/4$ | $(r_{12}+r_{21})/s$ |
| $r_{22}$ が最大 | $2\sqrt{1+r_{22}-r_{00}-r_{11}}$ | $(r_{10}-r_{01})/s$ | $(r_{02}+r_{20})/s$ | $(r_{12}+r_{21})/s$ | $s/4$ |

結果は正規化し、$w \ge 0$ に揃える。

**積**（ハミルトン積。$q_a q_b$ は「$q_b$ の後に $q_a$ を適用」で $R(q_a q_b) = R(q_a)R(q_b)$）：

```math
q_a q_b = \left( w_a w_b - \boldsymbol{u}_a\cdot\boldsymbol{u}_b,\ \ w_a\boldsymbol{u}_b + w_b\boldsymbol{u}_a + \boldsymbol{u}_a\times\boldsymbol{u}_b \right),
\qquad \boldsymbol{u} = (x, y, z)
```

**球面線形補間**（`Quat.Slerp`）：$d = q_a\cdot q_b$。$d < 0$ なら $q_b \leftarrow -q_b,\ d \leftarrow -d$（最短経路側を通す）。

```math
\Omega = \arccos d,\qquad
\operatorname{slerp}(q_a, q_b; t) = \frac{\sin((1-t)\Omega)}{\sin\Omega}\,q_a + \frac{\sin(t\Omega)}{\sin\Omega}\,q_b
```

$d > 0.9995$（$\Omega$ が小さく $\sin\Omega \approx 0$）のときは線形補間して正規化する。

---

## 3. 剛体変換（親子座標系の変換）

実装：`Transform`

### 3.1 定義

```math
{}^{a}T_{b} = \begin{bmatrix} {}^{a}R_{b} & {}^{a}\boldsymbol{p}_{b} \\ \boldsymbol{0}^\top & 1 \end{bmatrix}
```

- ${}^{a}R_{b}$（`R`）：子座標系 $b$ の各軸を親座標系 $a$ で表したもの（列ベクトル）
- ${}^{a}\boldsymbol{p}_{b}$（`P`）：子座標系の原点の親座標系での位置

4×4 行列との相互変換は `ToMatrix4` / `FromMatrix4`（読込時に回転部の直交性を検査）。

### 3.2 点とベクトルの変換

| 操作 | 式 | 実装 |
|---|---|---|
| 点：子 → 親 | ${}^{a}\boldsymbol{p} = {}^{a}R_{b}\,{}^{b}\boldsymbol{p} + {}^{a}\boldsymbol{p}_{b}$ | `TransformPoint` |
| 方向：子 → 親 | ${}^{a}\boldsymbol{v} = {}^{a}R_{b}\,{}^{b}\boldsymbol{v}$（並進の影響なし） | `TransformVector` |
| 点：親 → 子 | ${}^{b}\boldsymbol{p} = {}^{a}R_{b}^\top\left({}^{a}\boldsymbol{p} - {}^{a}\boldsymbol{p}_{b}\right)$ | `InverseTransformPoint` |
| 方向：親 → 子 | ${}^{b}\boldsymbol{v} = {}^{a}R_{b}^\top\,{}^{a}\boldsymbol{v}$ | `InverseTransformVector` |

### 3.3 合成・逆・相対変換

**合成**（`operator *`）：

```math
{}^{a}T_{c} = {}^{a}T_{b}\,{}^{b}T_{c}
\quad\Longleftrightarrow\quad
{}^{a}R_{c} = {}^{a}R_{b}\,{}^{b}R_{c},\qquad
{}^{a}\boldsymbol{p}_{c} = {}^{a}R_{b}\,{}^{b}\boldsymbol{p}_{c} + {}^{a}\boldsymbol{p}_{b}
```

**逆**（`Inverse`）：回転行列の直交性 $R^{-1} = R^\top$ を使い、一般の逆行列計算を避ける。

```math
{}^{b}T_{a} = \left({}^{a}T_{b}\right)^{-1} = \begin{bmatrix} R^\top & -R^\top\boldsymbol{p} \\ \boldsymbol{0}^\top & 1 \end{bmatrix}
```

**相対変換**（`Transform.Relative`）：共通座標系 $w$ から見た 2 姿勢から

```math
{}^{a}T_{b} = \left({}^{w}T_{a}\right)^{-1}\,{}^{w}T_{b}
```

### 3.4 補間

実装：`Transform.Interpolate`。位置は線形、回転はクォータニオンの Slerp（2 章）。

```math
\boldsymbol{p}(t) = (1-t)\,\boldsymbol{p}_a + t\,\boldsymbol{p}_b,\qquad
R(t) = R\!\left(\operatorname{slerp}(q(R_a), q(R_b); t)\right)
```

---

## 4. ツイストとレンチ

実装：`Twist`, `Wrench`, `Transform.TransformTwist` / `TransformWrench` / `Adjoint`

### 4.1 ツイスト（速度）

ツイスト $\mathcal{V} = (\boldsymbol{v}, \boldsymbol{\omega})$。$\boldsymbol{v}$ は参照点（通常は座標系原点）の速度。

同じ剛体上の別の点（参照点からの位置 $\boldsymbol{r}$）の速度（`Twist.VelocityAt`）：

```math
\boldsymbol{v}_q = \boldsymbol{v} + \boldsymbol{\omega}\times\boldsymbol{r}
```

子座標系 $b$（参照点 = $b$ 原点）で表したツイストを、親座標系 $a$（参照点 = $a$ 原点）で表す：

```math
{}^{a}\boldsymbol{\omega} = R\,{}^{b}\boldsymbol{\omega},\qquad
{}^{a}\boldsymbol{v} = R\,{}^{b}\boldsymbol{v} + \boldsymbol{p}\times\left(R\,{}^{b}\boldsymbol{\omega}\right)
```

行列で書くと随伴変換 $\mathrm{Ad}_T$（6×6）：

```math
\begin{bmatrix} {}^{a}\boldsymbol{v} \\ {}^{a}\boldsymbol{\omega} \end{bmatrix}
= \mathrm{Ad}_{{}^{a}T_{b}}
\begin{bmatrix} {}^{b}\boldsymbol{v} \\ {}^{b}\boldsymbol{\omega} \end{bmatrix},
\qquad
\mathrm{Ad}_T = \begin{bmatrix} R & [\boldsymbol{p}]_\times R \\ 0 & R \end{bmatrix}
```

### 4.2 レンチ（力）

レンチ $\mathcal{F} = (\boldsymbol{f}, \boldsymbol{m})$。$\boldsymbol{m}$ は参照点まわりのモーメント。

```math
{}^{a}\boldsymbol{f} = R\,{}^{b}\boldsymbol{f},\qquad
{}^{a}\boldsymbol{m} = R\,{}^{b}\boldsymbol{m} + \boldsymbol{p}\times\left(R\,{}^{b}\boldsymbol{f}\right)
```

ツイストとレンチの変換は、仕事率 $P = \boldsymbol{v}\cdot\boldsymbol{f} + \boldsymbol{\omega}\cdot\boldsymbol{m}$ がどの座標系でも等しくなるように対になっている（テスト `Wrench_PreservesPower`）。

---

## 5. 座標系ツリー

実装：`FrameTree`。各座標系 $n$ は親 $\pi(n)$ からの変換 ${}^{\pi(n)}T_{n}$ を保持する。

ルート $r$ から $n$ までの経路 $r = f_0 \to f_1 \to \dots \to f_k = n$ について（`GetWorld`）：

```math
{}^{r}T_{n} = {}^{f_0}T_{f_1}\,{}^{f_1}T_{f_2}\cdots{}^{f_{k-1}}T_{f_k}
```

任意の 2 座標系間（`GetTransform(from, to)`）と点の変換（`ConvertPoint(p, source, target)`）：

```math
{}^{\text{from}}T_{\text{to}} = \left({}^{r}T_{\text{from}}\right)^{-1}{}^{r}T_{\text{to}},\qquad
{}^{\text{target}}\boldsymbol{p} = {}^{\text{target}}T_{\text{source}}\ {}^{\text{source}}\boldsymbol{p}
```

---

## 6. 関節と DH パラメータ

実装：`Joint`, `Dh`

### 6.1 関節の変換

親リンク座標系 $i-1$ から子リンク座標系 $i$ への変換を 3 つの積で表す：

```math
{}^{i-1}T_{i}(q) = O\ M(q)\ E
```

| 記号 | 意味 | 実装 |
|---|---|---|
| $O$ | 親リンク座標系 → 関節座標系の固定変換（URDF の `<origin>`） | `Joint.Origin` |
| $M(q)$ | 関節座標系で表した単位軸 $\boldsymbol{a}$ まわり／方向の可動変換 | `Joint.Motion` |
| $E$ | 可動後 → 子リンク座標系の固定変換（DH 表現用、通常は $I$） | `Joint.Tip` |
| $q_0$ | 変位のオフセット（実変位は $q + q_0$） | `Joint.Offset` |

```math
M_\text{revolute}(q) = \begin{bmatrix} R(\boldsymbol{a}, q+q_0) & \boldsymbol{0} \\ \boldsymbol{0}^\top & 1 \end{bmatrix},\qquad
M_\text{prismatic}(q) = \begin{bmatrix} I & (q+q_0)\,\boldsymbol{a} \\ \boldsymbol{0}^\top & 1 \end{bmatrix},\qquad
M_\text{fixed} = I
```

$R(\boldsymbol{a}, \theta)$ は 1.2 のロドリゲスの公式。可動範囲の制限は $q \leftarrow \min(\max(q, q_\min), q_\max)$（`Joint.Clamp`、判定は $q$ に対して行い $q_0$ は含めない）。

### 6.2 DH パラメータ

実装：`Dh.Standard` / `Dh.Modified`。パラメータはリンク長 $a$、ねじれ角 $\alpha$、オフセット $d$、関節角 $\theta$。

**標準 DH**：

```math
T = R_z(\theta)\,\mathrm{Trans}_z(d)\,\mathrm{Trans}_x(a)\,R_x(\alpha) =
\begin{bmatrix}
c_\theta & -s_\theta c_\alpha & s_\theta s_\alpha & a c_\theta \\
s_\theta & c_\theta c_\alpha & -c_\theta s_\alpha & a s_\theta \\
0 & s_\alpha & c_\alpha & d \\
0 & 0 & 0 & 1
\end{bmatrix}
```

**修正 DH（Craig）**：

```math
T = R_x(\alpha)\,\mathrm{Trans}_x(a)\,R_z(\theta)\,\mathrm{Trans}_z(d) =
\begin{bmatrix}
c_\theta & -s_\theta & 0 & a \\
s_\theta c_\alpha & c_\theta c_\alpha & -s_\alpha & -d s_\alpha \\
s_\theta s_\alpha & c_\theta s_\alpha & c_\alpha & d c_\alpha \\
0 & 0 & 0 & 1
\end{bmatrix}
```

### 6.3 DH から関節への対応

実装：`Joint.FromDh`。可動軸は常に $\boldsymbol{a} = \boldsymbol{e}_z$。回転関節では $\theta$、直動関節では $d$ がオフセット $q_0$ になる。

| 規約 | 種類 | $O$ | $M(q)$ | $E$ | $q_0$ |
|---|---|---|---|---|---|
| 標準 | 回転 | $I$ | $R_z(q+\theta)$ | $(R_x(\alpha),\ (a, 0, d))$ | $\theta$ |
| 標準 | 直動 | $R_z(\theta)$ | $\mathrm{Trans}_z(q+d)$ | $(R_x(\alpha),\ (a, 0, 0))$ | $d$ |
| 修正 | 回転 | $(R_x(\alpha),\ (a, 0, 0))$ | $R_z(q+\theta)$ | $\mathrm{Trans}_z(d)$ | $\theta$ |
| 修正 | 直動 | $(R_x(\alpha),\ (a, 0, 0))\,R_z(\theta)$ | $\mathrm{Trans}_z(q+d)$ | $I$ | $d$ |

$R_z$ と $\mathrm{Trans}_z$ は同じ軸なので可換であり、可動部を上表の位置に移しても 6.2 の式と一致する（テスト `DhJoint_MatchesDhMatrix`）。

---

## 7. シリアルチェーンの順運動学とヤコビアン

実装：`SerialChain`, `Kinematics`

### 7.1 順運動学

実装：`SerialChain.ForwardKinematics`。ワールド → 根元 ${}^{w}T_{\text{base}}$（`Base`）、最終リンク → ツール先端 ${}^{n}T_{\text{tool}}$（`Tool`）として

```math
{}^{w}T_{\text{tool}}(\boldsymbol{q}) = {}^{w}T_{\text{base}} \left( \prod_{i=1}^{n} O_i\,M_i(q_i)\,E_i \right) {}^{n}T_{\text{tool}}
```

固定関節は $M_i = I$ で、$\boldsymbol{q}$ の要素を消費しない。各リンク座標系のワールド姿勢（`LinkFrames`）は上の積を途中の $i$ で打ち切ったもの（$\cdot\,{}^{n}T_{\text{tool}}$ は含まない）。

### 7.2 幾何ヤコビアン

実装：`SerialChain.Jacobian`。ワールド座標系で表し、参照点はツール先端 $\boldsymbol{p}_e$。

```math
\begin{bmatrix} \boldsymbol{v}_e \\ \boldsymbol{\omega}_e \end{bmatrix} = J(\boldsymbol{q})\,\dot{\boldsymbol{q}},\qquad J \in \mathbb{R}^{6\times n}
```

関節 $i$ の可動後の座標系 $F_i = {}^{w}T_{i-1}\,O_i\,M_i(q_i)$ について、回転軸（直動方向）と軸上の点を

```math
\boldsymbol{z}_i = R_{F_i}\,\boldsymbol{a}_i,\qquad \boldsymbol{p}_i = \boldsymbol{p}_{F_i}
```

とすると（回転・並進のどちらでも、可動によって軸の向きと軸上の点は変わらない）、第 $i$ 列は

```math
J_i^\text{revolute} = \begin{bmatrix} \boldsymbol{z}_i \times (\boldsymbol{p}_e - \boldsymbol{p}_i) \\ \boldsymbol{z}_i \end{bmatrix},\qquad
J_i^\text{prismatic} = \begin{bmatrix} \boldsymbol{z}_i \\ \boldsymbol{0} \end{bmatrix}
```

### 7.3 数値ヤコビアン（検証用）

実装：`Kinematics.NumericJacobian`。中心差分、刻み $h = 10^{-6}$。$\boldsymbol{e}(\cdot,\cdot)$ は 8.1 の姿勢誤差。

```math
J_i \approx \frac{\boldsymbol{e}\!\left(T(\boldsymbol{q} - h\boldsymbol{e}_i),\ T(\boldsymbol{q} + h\boldsymbol{e}_i)\right)}{2h}
```

回転成分の誤差はワールド座標系の回転ベクトルなので、7.2 の幾何ヤコビアンと同じ定義になる（テスト `Jacobian_MatchesNumeric`）。

### 7.4 可操作度

実装：`Kinematics.Manipulability`（吉川の可操作度）

```math
w = \sqrt{\det\!\left(J J^\top\right)}
```

特異姿勢で $w = 0$。丸め誤差で $\det < 0$ になった場合は 0 とする。例：リンク長 $l_1, l_2$ の平面 2 リンク（並進 2 行のみ）では $w = l_1 l_2 \lvert\sin q_2\rvert$。

---

## 8. 逆運動学

実装：`InverseKinematics.Solve`, `IkOptions`

### 8.1 姿勢誤差

実装：`Kinematics.PoseError`。現在 $T_c$ から目標 $T_t$ への誤差をワールド座標系で表す。

```math
\boldsymbol{e} = \begin{bmatrix} \boldsymbol{e}_p \\ \boldsymbol{e}_o \end{bmatrix} =
\begin{bmatrix} \boldsymbol{p}_t - \boldsymbol{p}_c \\ \boldsymbol{\phi}\!\left(R_t R_c^\top\right) \end{bmatrix}
```

$\boldsymbol{\phi}(\cdot)$ は 1.4 の回転ベクトル。

### 8.2 減衰最小二乗法

各反復で次の $\Delta\boldsymbol{q}$ を求める（Levenberg–Marquardt 型）：

```math
\Delta\boldsymbol{q} = \arg\min_{\Delta\boldsymbol{q}} \lVert J\Delta\boldsymbol{q} - \boldsymbol{e} \rVert^2 + \lambda^2 \lVert \Delta\boldsymbol{q} \rVert^2
= J^\top \left( J J^\top + \lambda^2 I \right)^{-1} \boldsymbol{e}
```

$\lambda$ は特異点付近で $\Delta\boldsymbol{q}$ が発散するのを防ぐ。$(JJ^\top + \lambda^2 I)$ は 6×6（位置のみなら 3×3）の正定値行列で、部分ピボット付きガウス消去（`MatrixMath.Solve`）で解く。

更新とステップ制限：

```math
\Delta\boldsymbol{q} \leftarrow \Delta\boldsymbol{q}\cdot\min\!\left(1,\ \frac{s_\max}{\lVert\Delta\boldsymbol{q}\rVert}\right),\qquad
\boldsymbol{q} \leftarrow \operatorname{clamp}(\boldsymbol{q} + \Delta\boldsymbol{q})
```

収束判定：$\lVert\boldsymbol{e}_p\rVert \le \varepsilon_p$ かつ $\lVert\boldsymbol{e}_o\rVert \le \varepsilon_o$。`PositionOnly` では $J$・$\boldsymbol{e}$ の上 3 行のみを使い、$\boldsymbol{e}_o$ は判定しない。

| パラメータ | 記号 | 既定値 | 実装 |
|---|---|---|---|
| 減衰係数 | $\lambda$ | 0.01 | `Damping` |
| 最大ステップ | $s_\max$ | 0.2 | `MaxStep` |
| 位置許容誤差 | $\varepsilon_p$ | $10^{-6}$ | `PositionTolerance` |
| 姿勢許容誤差 | $\varepsilon_o$ | $10^{-6}$ rad | `OrientationTolerance` |
| 最大反復回数 | | 200 | `MaxIterations` |

数値解法なので、到達不能な目標では誤差最小の姿勢で止まり `Converged = false` を返す。解は初期値に依存する（複数解のどれに収束するかは初期値次第）。

---

## 9. 4 節リンク

実装：`FourBarLinkage`, `FourBarState`

### 9.1 配置と記号

機構座標系 ${}^{w}T_{m}$（`Frame`）の $XY$ 平面を機構平面とし、固定ピボット A を原点、D を $+X$ 軸上に置く。

| 記号 | 節 | 長さ | 実装 |
|---|---|---|---|
| AD | 固定節 | $d$ | `Ground` |
| AB | 入力節（クランク） | $a$ | `Crank` |
| BC | 中間節（カプラ） | $b$ | `Coupler` |
| DC | 出力節（ロッカー） | $c$ | `Rocker` |

$\theta_2, \theta_3, \theta_4$ はそれぞれ AB, BC, DC の向きを機構座標系 $+X$ から $Z$ 軸まわりに測った角度（`CrankAngle`, `CouplerAngle`, `RockerAngle`）。

**ピボット指定からの配置**（`FourBarLinkage.FromPivots`）：ワールド座標の A, D と平面法線 $\boldsymbol{n}$ から

```math
\boldsymbol{x} = \frac{D - A}{\lVert D - A \rVert},\qquad
\boldsymbol{z} = \frac{\boldsymbol{n} - (\boldsymbol{n}\cdot\boldsymbol{x})\boldsymbol{x}}{\lVert\cdot\rVert},\qquad
\boldsymbol{y} = \boldsymbol{z}\times\boldsymbol{x},\qquad
{}^{w}T_{m} = \left([\boldsymbol{x}\ \boldsymbol{y}\ \boldsymbol{z}],\ A\right),\qquad
d = \lVert D - A \rVert
```

### 9.2 位置解析

実装：`TrySolve` / `Solve`。機構座標系で

```math
A = (0, 0),\qquad D = (d, 0),\qquad B = (a\cos\theta_2,\ a\sin\theta_2)
```

C は「B 中心・半径 $b$」と「D 中心・半径 $c$」の 2 円の交点（10.1）：

```math
L = \lVert D - B \rVert,\qquad
h = \frac{b^2 - c^2 + L^2}{2L},\qquad
k = \sqrt{b^2 - h^2},
```

```math
\boldsymbol{e} = \frac{D - B}{L},\qquad \boldsymbol{n} = (-e_y,\ e_x),\qquad
C = B + h\,\boldsymbol{e} \pm k\,\boldsymbol{n}
```

**組み立て条件**：$\lvert b - c \rvert \le L \le b + c$。満たさなければ `TrySolve` は `false`。ここで

```math
L^2 = a^2 + d^2 - 2ad\cos\theta_2
```

**組立姿勢（`FourBarBranch`）**：符号 $+$（C が有向線分 B→D の左側）を `Open`、$-$ を `Crossed` とする。$0 < \theta_2 < \pi$ では Open が凸四角形になる。

C が B→D のどちら側にあるかは $\left((D-B)\times(C-B)\right)_z$ の符号で決まり、$-\sin(\theta_3 - \theta_4)$ に比例する。この符号は $k = 0$（$\theta_3 \equiv \theta_4 \pmod{\pi}$、トグル位置）でしか変わらないので、トグル位置を通らない連続運動では組立姿勢が保たれる。

節の角度：

```math
\theta_3 = \operatorname{atan2}(C_y - B_y,\ C_x - B_x),\qquad
\theta_4 = \operatorname{atan2}(C_y,\ C_x - d)
```

ワールド座標の点は ${}^{w}T_{m}$ で変換する（$z = 0$）。

### 9.3 速度解析

実装：`AngularVelocities`。複素数表示のループ閉合式

```math
a e^{i\theta_2} + b e^{i\theta_3} - c e^{i\theta_4} - d = 0
```

を時間微分すると（$\omega_j = \dot\theta_j$）

```math
a\omega_2 e^{i\theta_2} + b\omega_3 e^{i\theta_3} = c\omega_4 e^{i\theta_4}
```

両辺に $e^{-i\theta_4}$ を掛けて虚部をとると $\omega_3$ が、$e^{-i\theta_3}$ を掛けて虚部をとると $\omega_4$ が求まる：

```math
\omega_3 = \frac{a\,\omega_2 \sin(\theta_4 - \theta_2)}{b \sin(\theta_3 - \theta_4)},\qquad
\omega_4 = \frac{a\,\omega_2 \sin(\theta_3 - \theta_2)}{c \sin(\theta_3 - \theta_4)}
```

角速度ベクトルは機構平面の法線方向で、ワールド座標系では $\omega_j\,{}^{w}R_{m}\boldsymbol{e}_z$。トグル位置（$\sin(\theta_3 - \theta_4) = 0$）では分母が 0 になり、例外を投げる。

### 9.4 伝達角

実装：`FourBarState.TransmissionAngle`。中間節と出力節のなす角 $\mu = \angle BCD \in [0, \pi]$：

```math
\mu = \angle\left(B - C,\ D - C\right),\qquad
\cos\mu = \frac{b^2 + c^2 - L^2}{2bc}
```

$\mu$ が $90^\circ$ に近いほど力の伝達が良い。設計の目安は $40^\circ \le \mu \le 140^\circ$ 程度。

### 9.5 グラスホフの条件

実装：`Classify`。最短節 $s$、最長節 $l$、残り 2 節 $p, q$ について

| 条件 | 最短節 | 分類 | `GrashofType` |
|---|---|---|---|
| $s + l < p + q$ | クランク $a$ | クランク・ロッカー | `CrankRocker` |
| $s + l < p + q$ | 固定節 $d$ | 両クランク | `DoubleCrank` |
| $s + l < p + q$ | 出力節 $c$ | ロッカー・クランク | `RockerCrank` |
| $s + l < p + q$ | 中間節 $b$ | グラスホフ両てこ | `GrashofDoubleRocker` |
| $s + l > p + q$ | — | 非グラスホフ（三重てこ） | `TripleRocker` |
| $s + l = p + q$ | — | 変位点機構 | `ChangePoint` |

等号の判定には許容誤差 $10^{-12}\max(1,\ a+b+c+d)$ を使う。

### 9.6 各節の座標系とカプラ曲線

```math
{}^{w}T_{\text{crank}} = {}^{w}T_{m}\left(R_z(\theta_2),\ A\right),\quad
{}^{w}T_{\text{coupler}} = {}^{w}T_{m}\left(R_z(\theta_3),\ B\right),\quad
{}^{w}T_{\text{rocker}} = {}^{w}T_{m}\left(R_z(\theta_4),\ D\right)
```

各座標系の $X$ 軸は A→B, B→C, D→C の向き。中間節上の点 $(u, v)$（$u$：B→C 方向、$v$：それに直交する方向）のワールド座標（`CouplerPoint`）：

```math
P = {}^{w}T_{\text{coupler}}\,(u,\ v,\ 0)
```

カプラ曲線（`CouplerCurve`）は $\theta_2 = 2\pi i/N\ (i = 0, \dots, N-1)$ で $P$ を求めた点列。組み立て不能な $\theta_2$ はとばす。

---

## 10. 幾何補助関数

実装：`Geometry`

### 10.1 2 円の交点

実装：`TryCircleIntersection`。中心 $\boldsymbol{c}_1, \boldsymbol{c}_2$、半径 $r_1, r_2$：

```math
L = \lVert\boldsymbol{c}_2 - \boldsymbol{c}_1\rVert,\quad
h = \frac{r_1^2 - r_2^2 + L^2}{2L},\quad
k = \sqrt{\max(r_1^2 - h^2,\ 0)},\quad
\boldsymbol{e} = \frac{\boldsymbol{c}_2 - \boldsymbol{c}_1}{L},\quad
\boldsymbol{n} = (-e_y,\ e_x)
```

```math
\boldsymbol{p}_\text{left} = \boldsymbol{c}_1 + h\boldsymbol{e} + k\boldsymbol{n},\qquad
\boldsymbol{p}_\text{right} = \boldsymbol{c}_1 + h\boldsymbol{e} - k\boldsymbol{n}
```

$h$ は $\boldsymbol{c}_1$ から弦の中点までの距離、$k$ は弦の半分の長さ。$L = 0$（同心）、$L > r_1 + r_2$、$L < \lvert r_1 - r_2\rvert$ のときは交点なし。

### 10.2 点と直線

実装：`ClosestPointOnLine` / `DistancePointToLine`。直線が点 $\boldsymbol{o}$ を通り方向 $\boldsymbol{u}$（単位化する）のとき

```math
\boldsymbol{p}' = \boldsymbol{o} + \left((\boldsymbol{p} - \boldsymbol{o})\cdot\boldsymbol{u}\right)\boldsymbol{u},\qquad
\text{距離} = \lVert\boldsymbol{p} - \boldsymbol{p}'\rVert
```

### 10.3 余弦定理

実装：`AngleFromSides`。辺 $b, c$ に挟まれた角（辺 $a$ の対角）：

```math
\gamma = \arccos\!\left(\frac{b^2 + c^2 - a^2}{2bc}\right)
```

引数は丸め誤差に備えて $[-1, 1]$ に制限する。

### 10.4 2 ベクトルのなす角

実装：`Vec3.AngleBetween`

```math
\angle(\boldsymbol{a}, \boldsymbol{b}) = \operatorname{atan2}\!\left(\lVert\boldsymbol{a}\times\boldsymbol{b}\rVert,\ \boldsymbol{a}\cdot\boldsymbol{b}\right)
```

---

## 11. 数値計算上の注意

- **角度は atan2 で求める。** $\arccos$ は引数が $\pm1$ 付近で傾きが無限大になり、$\theta \approx 0$ の分解能が約 $\sqrt{2\varepsilon_\text{mach}} \approx 1.5\times10^{-8}$ rad に落ちる。軸角（1.3）・なす角（10.4）では $\sin$ と $\cos$ の両方を atan2 に渡すことで全域で相対精度を保つ。この精度は数値ヤコビアン（7.3）と IK の収束判定（8.2）で必要になる。
- **回転行列の逆は転置で求める**（3.3）。一般の逆行列計算より速く、直交性も崩れにくい。
- **回転行列の積を繰り返すと直交性がずれる。** 長時間の積分などでは `Rotation.Orthonormalize` で補正する。
- **特異点・トグル位置**：ヤコビアンの特異点では減衰項 $\lambda$ で発散を防ぐ（8.2）。4 節リンクのトグル位置では角速度が定まらないため例外を投げる（9.3）。

| 用途 | 許容誤差 | 実装 |
|---|---|---|
| 恒等回転の判定 | $\lVert R^\vee\rVert < 10^{-300}$ かつ $\cos\theta > 0$ | `Rotation.ToAxisAngle` |
| $\theta \approx \pi$ の判定 | $\pi - \theta < 10^{-4}$ | `Rotation.ToAxisAngle` |
| ジンバルロックの判定 | $\sqrt{r_{00}^2 + r_{10}^2} \le 10^{-9}$ | `Rotation.ToRpy` |
| Slerp → 線形補間への切替 | $q_a\cdot q_b > 0.9995$ | `Quat.Slerp` |
| 特異行列の判定 | ピボット $< 10^{-14}$ | `MatrixMath.Solve` |
| 2 円の交点 | $10^{-12}$ | `Geometry.TryCircleIntersection` |
| トグル位置の判定 | $\lvert\sin(\theta_3 - \theta_4)\rvert < 10^{-12}$ | `FourBarLinkage.AngularVelocities` |

---

## 参考文献

- K. M. Lynch, F. C. Park, *Modern Robotics: Mechanics, Planning, and Control*, Cambridge University Press, 2017.（剛体変換、ツイスト・レンチ、随伴変換、幾何ヤコビアン）
- J. J. Craig, *Introduction to Robotics: Mechanics and Control*, 4th ed., Pearson, 2017.（修正 DH）
- J. Denavit, R. S. Hartenberg, "A kinematic notation for lower-pair mechanisms based on matrices," *ASME J. Applied Mechanics*, 22, 1955.（標準 DH）
- S. W. Shepperd, "Quaternion from rotation matrix," *J. Guidance and Control*, 1(3), 1978.
- K. Shoemake, "Animating rotation with quaternion curves," *SIGGRAPH '85*, 1985.（Slerp）
- 吉川恒夫, 『ロボット制御基礎論』, コロナ社, 1988.（可操作度）
- C. W. Wampler, "Manipulator inverse kinematic solutions based on vector formulations and damped least-squares methods," *IEEE Trans. SMC*, 16(1), 1986.
- Y. Nakamura, H. Hanafusa, "Inverse kinematic solutions with singularity robustness for robot manipulator control," *ASME J. Dyn. Sys., Meas., Control*, 108(3), 1986.
- R. L. Norton, *Design of Machinery*, 6th ed., McGraw-Hill, 2019.（4 節リンクの位置・速度解析、グラスホフの条件、伝達角）
