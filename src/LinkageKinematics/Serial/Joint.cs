using System;

namespace LinkageKinematics
{
    /// <summary>関節の種類</summary>
    public enum JointType
    {
        /// <summary>回転関節（変位 q は角度 [rad]）</summary>
        Revolute,
        /// <summary>直動関節（変位 q は長さ）</summary>
        Prismatic,
        /// <summary>固定（自由度なし）</summary>
        Fixed,
    }

    /// <summary>DH パラメータの規約</summary>
    public enum DhConvention
    {
        /// <summary>標準 DH: T = RotZ(θ)·TransZ(d)·TransX(a)·RotX(α)</summary>
        Standard,
        /// <summary>修正 DH（Craig）: T = RotX(α)·TransX(a)·RotZ(θ)·TransZ(d)</summary>
        Modified,
    }

    /// <summary>
    /// 関節 1 つ分の幾何。親リンク座標系 → 子リンク座標系の変換は
    /// <c>Origin · Motion(q) · Tip</c> で表す。
    /// <list type="bullet">
    /// <item>Origin: 親リンク座標系から関節座標系への固定変換（URDF の &lt;origin&gt; 相当）</item>
    /// <item>Motion(q): 関節座標系で表した軸 Axis まわりの回転／軸方向の並進（q + Offset）</item>
    /// <item>Tip: 可動後の座標系から子リンク座標系への固定変換（DH 表現用、通常は恒等）</item>
    /// </list>
    /// </summary>
    public sealed class Joint
    {
        /// <summary>関節名</summary>
        public string Name { get; }
        /// <summary>関節の種類</summary>
        public JointType Type { get; }
        /// <summary>親リンク座標系 → 関節座標系</summary>
        public Transform Origin { get; }
        /// <summary>関節座標系で表した単位軸ベクトル</summary>
        public Vec3 Axis { get; }
        /// <summary>可動後 → 子リンク座標系</summary>
        public Transform Tip { get; }
        /// <summary>関節変位のオフセット（実際の変位 = q + Offset）</summary>
        public double Offset { get; }
        /// <summary>可動範囲下限（q の値で判定）</summary>
        public double MinPosition { get; }
        /// <summary>可動範囲上限（q の値で判定）</summary>
        public double MaxPosition { get; }

        /// <summary>自由度を持つ関節なら true。</summary>
        public bool IsMovable => Type != JointType.Fixed;

        /// <summary>汎用コンストラクタ。</summary>
        public Joint(string name, JointType type, Transform origin, Vec3 axis, Transform? tip = null,
                     double offset = 0.0, double minPosition = double.NegativeInfinity, double maxPosition = double.PositiveInfinity)
        {
            if (minPosition > maxPosition) throw new ArgumentException("可動範囲の下限が上限を超えています。");
            Name = name ?? "";
            Type = type;
            Origin = origin;
            Axis = type == JointType.Fixed ? Vec3.UnitZ : axis.Normalized();
            Tip = tip ?? Transform.Identity;
            Offset = offset;
            MinPosition = minPosition;
            MaxPosition = maxPosition;
        }

        /// <summary>回転関節を作る。</summary>
        public static Joint Revolute(string name, Transform origin, Vec3 axis,
                                     double min = double.NegativeInfinity, double max = double.PositiveInfinity) =>
            new Joint(name, JointType.Revolute, origin, axis, null, 0.0, min, max);

        /// <summary>直動関節を作る。</summary>
        public static Joint Prismatic(string name, Transform origin, Vec3 axis,
                                      double min = double.NegativeInfinity, double max = double.PositiveInfinity) =>
            new Joint(name, JointType.Prismatic, origin, axis, null, 0.0, min, max);

        /// <summary>固定関節を作る。</summary>
        public static Joint Fixed(string name, Transform origin) =>
            new Joint(name, JointType.Fixed, origin, Vec3.UnitZ);

        /// <summary>
        /// DH パラメータから関節を作る。回転関節では theta がオフセット、直動関節では d がオフセットになる。
        /// </summary>
        public static Joint FromDh(string name, JointType type, double a, double alpha, double d, double theta,
                                   DhConvention convention = DhConvention.Standard,
                                   double min = double.NegativeInfinity, double max = double.PositiveInfinity)
        {
            if (type == JointType.Fixed)
            {
                var t = convention == DhConvention.Standard ? Dh.Standard(a, alpha, d, theta) : Dh.Modified(a, alpha, d, theta);
                return Fixed(name, t);
            }

            bool revolute = type == JointType.Revolute;
            double offset = revolute ? theta : d;
            Transform origin, tip;
            if (convention == DhConvention.Standard)
            {
                // RotZ(θ)·TransZ(d) は同一軸なので可換。可動部を先頭に置く。
                origin = revolute ? Transform.Identity : Transform.RotZ(theta);
                tip = new Transform(Rotation.RotX(alpha), new Vec3(a, 0, revolute ? d : 0));
            }
            else
            {
                origin = new Transform(Rotation.RotX(alpha), new Vec3(a, 0, 0));
                if (!revolute) origin = origin * Transform.RotZ(theta);
                tip = revolute ? Transform.Translation(0, 0, d) : Transform.Identity;
            }
            return new Joint(name, type, origin, Vec3.UnitZ, tip, offset, min, max);
        }

        /// <summary>関節変位 q による可動部の変換（関節座標系基準）。</summary>
        public Transform Motion(double q)
        {
            double v = q + Offset;
            switch (Type)
            {
                case JointType.Revolute: return Transform.Rotation(Rotation.AxisAngle(Axis, v));
                case JointType.Prismatic: return Transform.Translation(Axis * v);
                default: return Transform.Identity;
            }
        }

        /// <summary>親リンク座標系 → 子リンク座標系 T_parent_child(q)</summary>
        public Transform LocalTransform(double q) => Origin * Motion(q) * Tip;

        /// <summary>q を可動範囲内に制限する。</summary>
        public double Clamp(double q) => AngleUtil.Clamp(q, MinPosition, MaxPosition);

        /// <summary>q が可動範囲内なら true。</summary>
        public bool IsWithinLimits(double q, double tol = 0.0) => q >= MinPosition - tol && q <= MaxPosition + tol;
    }

    /// <summary>DH パラメータによる単体の変換行列。</summary>
    public static class Dh
    {
        /// <summary>標準 DH: RotZ(θ)·TransZ(d)·TransX(a)·RotX(α)</summary>
        public static Transform Standard(double a, double alpha, double d, double theta) =>
            Transform.RotZ(theta) * Transform.Translation(0, 0, d) * Transform.Translation(a, 0, 0) * Transform.RotX(alpha);

        /// <summary>修正 DH（Craig）: RotX(α)·TransX(a)·RotZ(θ)·TransZ(d)</summary>
        public static Transform Modified(double a, double alpha, double d, double theta) =>
            Transform.RotX(alpha) * Transform.Translation(a, 0, 0) * Transform.RotZ(theta) * Transform.Translation(0, 0, d);
    }
}
