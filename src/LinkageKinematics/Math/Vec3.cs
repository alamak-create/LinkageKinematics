using System;
using System.Globalization;

namespace LinkageKinematics
{
    /// <summary>倍精度の 3 次元ベクトル。点・方向ベクトルの両方に使う。</summary>
    public readonly struct Vec3 : IEquatable<Vec3>
    {
        /// <summary>X 成分</summary>
        public double X { get; }
        /// <summary>Y 成分</summary>
        public double Y { get; }
        /// <summary>Z 成分</summary>
        public double Z { get; }

        /// <summary>成分を指定して生成する。</summary>
        public Vec3(double x, double y, double z) { X = x; Y = y; Z = z; }

        /// <summary>ゼロベクトル</summary>
        public static Vec3 Zero => new Vec3(0, 0, 0);
        /// <summary>X 軸単位ベクトル</summary>
        public static Vec3 UnitX => new Vec3(1, 0, 0);
        /// <summary>Y 軸単位ベクトル</summary>
        public static Vec3 UnitY => new Vec3(0, 1, 0);
        /// <summary>Z 軸単位ベクトル</summary>
        public static Vec3 UnitZ => new Vec3(0, 0, 1);

        /// <summary>添字 0,1,2 で成分を取得する。</summary>
        public double this[int i]
        {
            get
            {
                switch (i)
                {
                    case 0: return X;
                    case 1: return Y;
                    case 2: return Z;
                    default: throw new ArgumentOutOfRangeException(nameof(i));
                }
            }
        }

        /// <summary>ノルム（長さ）</summary>
        public double Norm => Math.Sqrt(X * X + Y * Y + Z * Z);

        /// <summary>ノルムの二乗</summary>
        public double NormSquared => X * X + Y * Y + Z * Z;

        /// <summary>単位ベクトル化する。ゼロベクトルでは例外。</summary>
        public Vec3 Normalized()
        {
            double n = Norm;
            if (n < 1e-15) throw new InvalidOperationException("ゼロベクトルは正規化できません。");
            return this / n;
        }

        /// <summary>内積</summary>
        public static double Dot(Vec3 a, Vec3 b) => a.X * b.X + a.Y * b.Y + a.Z * b.Z;

        /// <summary>外積 a × b</summary>
        public static Vec3 Cross(Vec3 a, Vec3 b) =>
            new Vec3(a.Y * b.Z - a.Z * b.Y, a.Z * b.X - a.X * b.Z, a.X * b.Y - a.Y * b.X);

        /// <summary>2 点間距離</summary>
        public static double Distance(Vec3 a, Vec3 b) => (a - b).Norm;

        /// <summary>2 ベクトルのなす角 [0, π]（atan2 を用いるため小角・π 付近でも高精度）。</summary>
        public static double AngleBetween(Vec3 a, Vec3 b) => Math.Atan2(Cross(a, b).Norm, Dot(a, b));

        /// <summary>線形補間 a + (b - a) t</summary>
        public static Vec3 Lerp(Vec3 a, Vec3 b, double t) => a + (b - a) * t;

        /// <summary>差のノルムが tol 以下なら true。</summary>
        public bool ApproxEquals(Vec3 other, double tol = 1e-9) => (this - other).Norm <= tol;

        /// <summary>配列 [X, Y, Z] に変換する。</summary>
        public double[] ToArray() => new[] { X, Y, Z };

#pragma warning disable CS1591
        public static Vec3 operator +(Vec3 a, Vec3 b) => new Vec3(a.X + b.X, a.Y + b.Y, a.Z + b.Z);
        public static Vec3 operator -(Vec3 a, Vec3 b) => new Vec3(a.X - b.X, a.Y - b.Y, a.Z - b.Z);
        public static Vec3 operator -(Vec3 a) => new Vec3(-a.X, -a.Y, -a.Z);
        public static Vec3 operator *(Vec3 a, double s) => new Vec3(a.X * s, a.Y * s, a.Z * s);
        public static Vec3 operator *(double s, Vec3 a) => a * s;
        public static Vec3 operator /(Vec3 a, double s) => new Vec3(a.X / s, a.Y / s, a.Z / s);
        public static bool operator ==(Vec3 a, Vec3 b) => a.Equals(b);
        public static bool operator !=(Vec3 a, Vec3 b) => !a.Equals(b);

        public bool Equals(Vec3 other) => X.Equals(other.X) && Y.Equals(other.Y) && Z.Equals(other.Z);
        public override bool Equals(object obj) => obj is Vec3 v && Equals(v);
        public override int GetHashCode()
        {
            unchecked { return ((X.GetHashCode() * 397) ^ Y.GetHashCode()) * 397 ^ Z.GetHashCode(); }
        }
        public override string ToString() =>
            string.Format(CultureInfo.InvariantCulture, "({0:G6}, {1:G6}, {2:G6})", X, Y, Z);
#pragma warning restore CS1591
    }
}
