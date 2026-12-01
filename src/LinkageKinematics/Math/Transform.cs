using System;
using System.Globalization;

namespace LinkageKinematics
{
    /// <summary>
    /// 剛体変換（同次変換行列 4×4 と等価）。
    /// <para>
    /// 命名規約: T_a_b は「b 座標系（子）で表した点・ベクトルを a 座標系（親）で表す」変換。
    /// R は子座標系の各軸を親座標系で表した回転行列、P は子座標系原点の親座標系での位置。
    /// </para>
    /// <para>連鎖: T_a_c = T_a_b * T_b_c 、 逆: T_b_a = T_a_b.Inverse()</para>
    /// </summary>
    public readonly struct Transform
    {
        /// <summary>回転部（親 ← 子）</summary>
        public Mat3 R { get; }

        /// <summary>並進部（子座標系原点の親座標系での位置）</summary>
        public Vec3 P { get; }

        /// <summary>回転と並進から生成する。</summary>
        public Transform(Mat3 r, Vec3 p) { R = r; P = p; }

        /// <summary>恒等変換</summary>
        public static Transform Identity => new Transform(Mat3.Identity, Vec3.Zero);

        // ---- 生成ヘルパ ----------------------------------------------------

        /// <summary>並進のみ</summary>
        public static Transform Translation(Vec3 p) => new Transform(Mat3.Identity, p);

        /// <summary>並進のみ</summary>
        public static Transform Translation(double x, double y, double z) => Translation(new Vec3(x, y, z));

        /// <summary>回転のみ</summary>
        public static Transform Rotation(Mat3 r) => new Transform(r, Vec3.Zero);

        /// <summary>X 軸まわり回転のみ</summary>
        public static Transform RotX(double angle) => Rotation(LinkageKinematics.Rotation.RotX(angle));

        /// <summary>Y 軸まわり回転のみ</summary>
        public static Transform RotY(double angle) => Rotation(LinkageKinematics.Rotation.RotY(angle));

        /// <summary>Z 軸まわり回転のみ</summary>
        public static Transform RotZ(double angle) => Rotation(LinkageKinematics.Rotation.RotZ(angle));

        /// <summary>位置と RPY から生成する（URDF の &lt;origin xyz rpy&gt; と同じ）。</summary>
        public static Transform FromXyzRpy(double x, double y, double z, double roll, double pitch, double yaw) =>
            new Transform(LinkageKinematics.Rotation.FromRpy(roll, pitch, yaw), new Vec3(x, y, z));

        /// <summary>位置とクォータニオンから生成する。</summary>
        public static Transform FromQuat(Quat q, Vec3 p) => new Transform(q.ToMatrix(), p);

        // ---- 演算 ----------------------------------------------------------

        /// <summary>合成 T_a_c = T_a_b * T_b_c</summary>
        public static Transform operator *(Transform a, Transform b) => new Transform(a.R * b.R, a.R * b.P + a.P);

        /// <summary>逆変換（Rᵀ, -RᵀP で計算するため一般逆行列より高速・高精度）。</summary>
        public Transform Inverse()
        {
            Mat3 rt = R.Transpose();
            return new Transform(rt, -(rt * P));
        }

        /// <summary>子座標系の点を親座標系に変換する（並進を含む）。p_a = T_a_b · p_b</summary>
        public Vec3 TransformPoint(Vec3 pChild) => R * pChild + P;

        /// <summary>子座標系の方向ベクトルを親座標系に変換する（回転のみ）。</summary>
        public Vec3 TransformVector(Vec3 vChild) => R * vChild;

        /// <summary>親座標系の点を子座標系に変換する。p_b = T_a_b⁻¹ · p_a</summary>
        public Vec3 InverseTransformPoint(Vec3 pParent) => R.Transpose() * (pParent - P);

        /// <summary>親座標系の方向ベクトルを子座標系に変換する。</summary>
        public Vec3 InverseTransformVector(Vec3 vParent) => R.Transpose() * vParent;

        /// <summary>
        /// 共通座標系（ワールド等）から見た 2 つの姿勢から相対変換を求める。
        /// T_a_b = T_w_a⁻¹ · T_w_b
        /// </summary>
        public static Transform Relative(Transform worldToA, Transform worldToB) => worldToA.Inverse() * worldToB;

        /// <summary>姿勢補間（位置は線形、回転は Slerp）。</summary>
        public static Transform Interpolate(Transform a, Transform b, double t)
        {
            Quat q = Quat.Slerp(Quat.FromMatrix(a.R), Quat.FromMatrix(b.R), t);
            return new Transform(q.ToMatrix(), Vec3.Lerp(a.P, b.P, t));
        }

        /// <summary>
        /// 子座標系で表したツイスト（速度・角速度、参照点 = 子原点）を親座標系（参照点 = 親原点）に変換する。
        /// ω_a = R ω_b,  v_a = R v_b + P × (R ω_b)
        /// </summary>
        public Twist TransformTwist(Twist t)
        {
            Vec3 w = R * t.Angular;
            return new Twist(R * t.Linear + Vec3.Cross(P, w), w);
        }

        /// <summary>
        /// 子座標系で表したレンチ（力・モーメント、作用点 = 子原点）を親座標系（モーメント点 = 親原点）に変換する。
        /// f_a = R f_b,  m_a = R m_b + P × (R f_b)
        /// </summary>
        public Wrench TransformWrench(Wrench w)
        {
            Vec3 f = R * w.Force;
            return new Wrench(f, R * w.Moment + Vec3.Cross(P, f));
        }

        /// <summary>
        /// 随伴変換行列 Ad_T（6×6）。ツイストを [v; ω] の順で並べたとき v_a = Ad · v_b。
        /// </summary>
        public double[,] Adjoint()
        {
            var ad = new double[6, 6];
            Mat3 pr = Mat3.Skew(P) * R;
            for (int r = 0; r < 3; r++)
                for (int c = 0; c < 3; c++)
                {
                    ad[r, c] = R[r, c];
                    ad[r, c + 3] = pr[r, c];
                    ad[r + 3, c + 3] = R[r, c];
                }
            return ad;
        }

        /// <summary>4×4 同次変換行列に変換する。</summary>
        public double[,] ToMatrix4()
        {
            var m = new double[4, 4];
            for (int r = 0; r < 3; r++)
            {
                for (int c = 0; c < 3; c++) m[r, c] = R[r, c];
                m[r, 3] = P[r];
            }
            m[3, 3] = 1;
            return m;
        }

        /// <summary>4×4 同次変換行列から生成する。validate=true なら回転部の直交性を検査する。</summary>
        public static Transform FromMatrix4(double[,] m, bool validate = true)
        {
            if (m == null) throw new ArgumentNullException(nameof(m));
            if (m.GetLength(0) != 4 || m.GetLength(1) != 4) throw new ArgumentException("4×4 行列が必要です。", nameof(m));
            var r = new Mat3(m[0, 0], m[0, 1], m[0, 2], m[1, 0], m[1, 1], m[1, 2], m[2, 0], m[2, 1], m[2, 2]);
            if (validate && !LinkageKinematics.Rotation.IsRotation(r, 1e-6))
                throw new ArgumentException("回転部が回転行列ではありません。", nameof(m));
            return new Transform(r, new Vec3(m[0, 3], m[1, 3], m[2, 3]));
        }

        /// <summary>回転・並進とも許容誤差内なら true。</summary>
        public bool ApproxEquals(Transform o, double tol = 1e-9) => R.ApproxEquals(o.R, tol) && P.ApproxEquals(o.P, tol);

        /// <inheritdoc />
        public override string ToString()
        {
            var (r, p, y) = LinkageKinematics.Rotation.ToRpy(R);
            return string.Format(CultureInfo.InvariantCulture, "Transform(P={0}, RPY[deg]=({1:G6}, {2:G6}, {3:G6}))",
                P, AngleUtil.Deg(r), AngleUtil.Deg(p), AngleUtil.Deg(y));
        }
    }
}
