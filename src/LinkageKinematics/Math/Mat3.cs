using System;
using System.Globalization;

namespace LinkageKinematics
{
    /// <summary>倍精度の 3×3 行列（主に回転行列として使う）。成分は行優先 Mrc。</summary>
    public readonly struct Mat3
    {
#pragma warning disable CS1591
        public double M00 { get; }
        public double M01 { get; }
        public double M02 { get; }
        public double M10 { get; }
        public double M11 { get; }
        public double M12 { get; }
        public double M20 { get; }
        public double M21 { get; }
        public double M22 { get; }
#pragma warning restore CS1591

        /// <summary>行優先で 9 成分を指定して生成する。</summary>
        public Mat3(double m00, double m01, double m02,
                    double m10, double m11, double m12,
                    double m20, double m21, double m22)
        {
            M00 = m00; M01 = m01; M02 = m02;
            M10 = m10; M11 = m11; M12 = m12;
            M20 = m20; M21 = m21; M22 = m22;
        }

        /// <summary>単位行列</summary>
        public static Mat3 Identity => new Mat3(1, 0, 0, 0, 1, 0, 0, 0, 1);

        /// <summary>零行列</summary>
        public static Mat3 Zero => new Mat3(0, 0, 0, 0, 0, 0, 0, 0, 0);

        /// <summary>添字 (行, 列) で成分を取得する。</summary>
        public double this[int r, int c]
        {
            get
            {
                switch (r * 3 + c)
                {
                    case 0: return M00; case 1: return M01; case 2: return M02;
                    case 3: return M10; case 4: return M11; case 5: return M12;
                    case 6: return M20; case 7: return M21; case 8: return M22;
                    default: throw new ArgumentOutOfRangeException();
                }
            }
        }

        /// <summary>列ベクトルから生成する（回転行列なら各列 = 子座標系の各軸を親座標系で表したもの）。</summary>
        public static Mat3 FromColumns(Vec3 c0, Vec3 c1, Vec3 c2) =>
            new Mat3(c0.X, c1.X, c2.X, c0.Y, c1.Y, c2.Y, c0.Z, c1.Z, c2.Z);

        /// <summary>行ベクトルから生成する。</summary>
        public static Mat3 FromRows(Vec3 r0, Vec3 r1, Vec3 r2) =>
            new Mat3(r0.X, r0.Y, r0.Z, r1.X, r1.Y, r1.Z, r2.X, r2.Y, r2.Z);

        /// <summary>c 列目のベクトル</summary>
        public Vec3 Column(int c) => new Vec3(this[0, c], this[1, c], this[2, c]);

        /// <summary>r 行目のベクトル</summary>
        public Vec3 Row(int r) => new Vec3(this[r, 0], this[r, 1], this[r, 2]);

        /// <summary>転置（回転行列では逆行列に等しい）</summary>
        public Mat3 Transpose() => new Mat3(M00, M10, M20, M01, M11, M21, M02, M12, M22);

        /// <summary>行列式</summary>
        public double Determinant() =>
            M00 * (M11 * M22 - M12 * M21) - M01 * (M10 * M22 - M12 * M20) + M02 * (M10 * M21 - M11 * M20);

        /// <summary>トレース</summary>
        public double Trace => M00 + M11 + M22;

        /// <summary>歪対称行列 [v]×（[v]× u = v × u）</summary>
        public static Mat3 Skew(Vec3 v) => new Mat3(0, -v.Z, v.Y, v.Z, 0, -v.X, -v.Y, v.X, 0);

        /// <summary>歪対称行列からベクトルを取り出す（非対称部分のみを用いる）。</summary>
        public static Vec3 Unskew(Mat3 s) =>
            new Vec3((s.M21 - s.M12) * 0.5, (s.M02 - s.M20) * 0.5, (s.M10 - s.M01) * 0.5);

        /// <summary>全成分の差の絶対値が tol 以下なら true。</summary>
        public bool ApproxEquals(Mat3 o, double tol = 1e-9)
        {
            for (int r = 0; r < 3; r++)
                for (int c = 0; c < 3; c++)
                    if (Math.Abs(this[r, c] - o[r, c]) > tol) return false;
            return true;
        }

        /// <summary>2 次元配列 [3,3] に変換する。</summary>
        public double[,] ToArray()
        {
            var a = new double[3, 3];
            for (int r = 0; r < 3; r++)
                for (int c = 0; c < 3; c++)
                    a[r, c] = this[r, c];
            return a;
        }

#pragma warning disable CS1591
        public static Mat3 operator *(Mat3 a, Mat3 b) => new Mat3(
            a.M00 * b.M00 + a.M01 * b.M10 + a.M02 * b.M20,
            a.M00 * b.M01 + a.M01 * b.M11 + a.M02 * b.M21,
            a.M00 * b.M02 + a.M01 * b.M12 + a.M02 * b.M22,
            a.M10 * b.M00 + a.M11 * b.M10 + a.M12 * b.M20,
            a.M10 * b.M01 + a.M11 * b.M11 + a.M12 * b.M21,
            a.M10 * b.M02 + a.M11 * b.M12 + a.M12 * b.M22,
            a.M20 * b.M00 + a.M21 * b.M10 + a.M22 * b.M20,
            a.M20 * b.M01 + a.M21 * b.M11 + a.M22 * b.M21,
            a.M20 * b.M02 + a.M21 * b.M12 + a.M22 * b.M22);

        public static Vec3 operator *(Mat3 m, Vec3 v) => new Vec3(
            m.M00 * v.X + m.M01 * v.Y + m.M02 * v.Z,
            m.M10 * v.X + m.M11 * v.Y + m.M12 * v.Z,
            m.M20 * v.X + m.M21 * v.Y + m.M22 * v.Z);

        public static Mat3 operator *(Mat3 m, double s) => new Mat3(
            m.M00 * s, m.M01 * s, m.M02 * s, m.M10 * s, m.M11 * s, m.M12 * s, m.M20 * s, m.M21 * s, m.M22 * s);

        public static Mat3 operator *(double s, Mat3 m) => m * s;

        public static Mat3 operator +(Mat3 a, Mat3 b) => new Mat3(
            a.M00 + b.M00, a.M01 + b.M01, a.M02 + b.M02,
            a.M10 + b.M10, a.M11 + b.M11, a.M12 + b.M12,
            a.M20 + b.M20, a.M21 + b.M21, a.M22 + b.M22);

        public static Mat3 operator -(Mat3 a, Mat3 b) => a + b * -1.0;

        public override string ToString() => string.Format(CultureInfo.InvariantCulture,
            "[[{0:G6}, {1:G6}, {2:G6}], [{3:G6}, {4:G6}, {5:G6}], [{6:G6}, {7:G6}, {8:G6}]]",
            M00, M01, M02, M10, M11, M12, M20, M21, M22);
#pragma warning restore CS1591
    }
}
