using System;
using System.Globalization;

namespace LinkageKinematics
{
    /// <summary>単位クォータニオン（W + Xi + Yj + Zk）による回転表現。</summary>
    public readonly struct Quat
    {
        /// <summary>実部</summary>
        public double W { get; }
#pragma warning disable CS1591
        public double X { get; }
        public double Y { get; }
        public double Z { get; }
#pragma warning restore CS1591

        /// <summary>成分を指定して生成する（正規化はしない）。</summary>
        public Quat(double w, double x, double y, double z) { W = w; X = x; Y = y; Z = z; }

        /// <summary>恒等回転</summary>
        public static Quat Identity => new Quat(1, 0, 0, 0);

        /// <summary>ノルム</summary>
        public double Norm => Math.Sqrt(W * W + X * X + Y * Y + Z * Z);

        /// <summary>正規化する。</summary>
        public Quat Normalized()
        {
            double n = Norm;
            return new Quat(W / n, X / n, Y / n, Z / n);
        }

        /// <summary>共役（単位クォータニオンでは逆回転）</summary>
        public Quat Conjugate() => new Quat(W, -X, -Y, -Z);

        /// <summary>内積</summary>
        public static double Dot(Quat a, Quat b) => a.W * b.W + a.X * b.X + a.Y * b.Y + a.Z * b.Z;

        /// <summary>軸角から生成する。</summary>
        public static Quat FromAxisAngle(Vec3 axis, double angle)
        {
            Vec3 k = axis.Normalized();
            double s = Math.Sin(angle * 0.5);
            return new Quat(Math.Cos(angle * 0.5), k.X * s, k.Y * s, k.Z * s);
        }

        /// <summary>回転行列から生成する（Shepperd 法、W ≥ 0 に揃える）。</summary>
        public static Quat FromMatrix(Mat3 m)
        {
            double tr = m.Trace;
            Quat q;
            if (tr > 0)
            {
                double s = Math.Sqrt(tr + 1.0) * 2;
                q = new Quat(0.25 * s, (m.M21 - m.M12) / s, (m.M02 - m.M20) / s, (m.M10 - m.M01) / s);
            }
            else if (m.M00 > m.M11 && m.M00 > m.M22)
            {
                double s = Math.Sqrt(1.0 + m.M00 - m.M11 - m.M22) * 2;
                q = new Quat((m.M21 - m.M12) / s, 0.25 * s, (m.M01 + m.M10) / s, (m.M02 + m.M20) / s);
            }
            else if (m.M11 > m.M22)
            {
                double s = Math.Sqrt(1.0 + m.M11 - m.M00 - m.M22) * 2;
                q = new Quat((m.M02 - m.M20) / s, (m.M01 + m.M10) / s, 0.25 * s, (m.M12 + m.M21) / s);
            }
            else
            {
                double s = Math.Sqrt(1.0 + m.M22 - m.M00 - m.M11) * 2;
                q = new Quat((m.M10 - m.M01) / s, (m.M02 + m.M20) / s, (m.M12 + m.M21) / s, 0.25 * s);
            }
            q = q.Normalized();
            return q.W < 0 ? new Quat(-q.W, -q.X, -q.Y, -q.Z) : q;
        }

        /// <summary>回転行列に変換する。</summary>
        public Mat3 ToMatrix()
        {
            Quat q = Normalized();
            double w = q.W, x = q.X, y = q.Y, z = q.Z;
            return new Mat3(
                1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y),
                2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x),
                2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y));
        }

        /// <summary>ベクトルを回転する。</summary>
        public Vec3 Rotate(Vec3 v) => ToMatrix() * v;

        /// <summary>球面線形補間（最短経路側を通る）。</summary>
        public static Quat Slerp(Quat a, Quat b, double t)
        {
            a = a.Normalized();
            b = b.Normalized();
            double d = Dot(a, b);
            if (d < 0) { b = new Quat(-b.W, -b.X, -b.Y, -b.Z); d = -d; }
            if (d > 0.9995)
            {
                return new Quat(a.W + (b.W - a.W) * t, a.X + (b.X - a.X) * t,
                                a.Y + (b.Y - a.Y) * t, a.Z + (b.Z - a.Z) * t).Normalized();
            }
            double th0 = Math.Acos(d), sin0 = Math.Sin(th0);
            double s0 = Math.Sin((1 - t) * th0) / sin0, s1 = Math.Sin(t * th0) / sin0;
            return new Quat(a.W * s0 + b.W * s1, a.X * s0 + b.X * s1, a.Y * s0 + b.Y * s1, a.Z * s0 + b.Z * s1);
        }

#pragma warning disable CS1591
        /// <summary>ハミルトン積（a·b は「b の後に a を適用」）</summary>
        public static Quat operator *(Quat a, Quat b) => new Quat(
            a.W * b.W - a.X * b.X - a.Y * b.Y - a.Z * b.Z,
            a.W * b.X + a.X * b.W + a.Y * b.Z - a.Z * b.Y,
            a.W * b.Y - a.X * b.Z + a.Y * b.W + a.Z * b.X,
            a.W * b.Z + a.X * b.Y - a.Y * b.X + a.Z * b.W);

        public override string ToString() => string.Format(CultureInfo.InvariantCulture,
            "(w={0:G6}, x={1:G6}, y={2:G6}, z={3:G6})", W, X, Y, Z);
#pragma warning restore CS1591
    }
}
