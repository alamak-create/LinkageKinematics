# LinkageKinematics

3D リンク機構（シリアルアーム・4 節リンク）の座標変換・運動学ライブラリ（C#, netstandard2.0）。

実装している数式は [docs/formulas.md](docs/formulas.md) にまとめてある。

## 規約

- 角度はすべて **ラジアン**（度との変換は `AngleUtil.Rad()` / `AngleUtil.Deg()`）。
- `Transform` の命名: **`T_a_b` = b 座標系（子）の量を a 座標系（親）で表す変換**。
  - 連鎖: `T_a_c = T_a_b * T_b_c`、逆: `T_b_a = T_a_b.Inverse()`
  - 点: `p_a = T_a_b.TransformPoint(p_b)`、方向: `T_a_b.TransformVector(v_b)`（並進なし）
- RPY は `R = Rz(yaw)·Ry(pitch)·Rx(roll)`（URDF と同じ）。
- ツイスト・ヤコビアンの成分順は `[v; ω]`（並進が先）。

## 構成

| 分類 | 型 | 主な機能 |
|---|---|---|
| 基本 | `Vec3`, `Mat3`, `Quat` | ベクトル・行列・クォータニオン演算 |
| 回転 | `Rotation` | RotX/Y/Z, 軸角, 回転ベクトル, RPY, 直交化 |
| 座標変換 | `Transform` | 合成・逆・点/ベクトル変換・相対変換・補間・随伴・ツイスト/レンチ変換・4×4 行列入出力 |
| 座標系ツリー | `FrameTree` | 名前付き親子座標系、任意 2 座標系間の変換 |
| シリアル | `Joint`, `Dh`, `SerialChain` | 回転/直動/固定関節, 標準/修正 DH, 順運動学, 各リンク座標系, 幾何ヤコビアン |
| | `Kinematics`, `InverseKinematics` | 姿勢誤差, 可操作度, 数値ヤコビアン, 減衰最小二乗 IK |
| 閉ループ | `FourBarLinkage` | 位置解析（開/交差）, 角速度, 伝達角, グラスホフ分類, カプラ曲線, 各節の座標系 |
| 幾何 | `Geometry` | 2 円の交点, 点と直線, 余弦定理 |

## 使用例

```csharp
using LinkageKinematics;

// 座標変換
var T_world_base = Transform.FromXyzRpy(0.5, 0, 0.2, 0, 0, AngleUtil.Rad(90));
Vec3 pWorld = T_world_base.TransformPoint(new Vec3(0.1, 0, 0));

// シリアルアーム（DH）
var arm = new SerialChain()
    .Add(Joint.FromDh("j1", JointType.Revolute, a: 0,    alpha: Math.PI / 2, d: 0.3, theta: 0))
    .Add(Joint.FromDh("j2", JointType.Revolute, a: 0.4,  alpha: 0,           d: 0,   theta: 0))
    .Add(Joint.FromDh("j3", JointType.Revolute, a: 0.35, alpha: 0,           d: 0,   theta: 0));
Transform tcp = arm.ForwardKinematics(new[] { 0.1, 0.5, -0.3 });
double[,] J = arm.Jacobian(new[] { 0.1, 0.5, -0.3 });
IkResult ik = InverseKinematics.Solve(arm, tcp, new double[3], new IkOptions { PositionOnly = true });

// 4 節リンク（任意平面に配置）
var fb = FourBarLinkage.FromPivots(a: Vec3.Zero, d: new Vec3(0.07, 0, 0), planeNormal: Vec3.UnitZ,
                                   crank: 0.02, coupler: 0.06, rocker: 0.05);
FourBarState s = fb.Solve(AngleUtil.Rad(30), FourBarBranch.Open);
var (w3, w4) = fb.AngularVelocities(s, omega2: 10.0);
```

## テスト

```
dotnet test
```
