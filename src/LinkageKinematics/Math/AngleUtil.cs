using System;

namespace LinkageKinematics
{
    /// <summary>角度換算・正規化などの補助関数。ライブラリ内部の角度はすべてラジアン。</summary>
    public static class AngleUtil
    {
        /// <summary>度→ラジアン係数</summary>
        public const double DegToRad = Math.PI / 180.0;

        /// <summary>ラジアン→度係数</summary>
        public const double RadToDeg = 180.0 / Math.PI;

        /// <summary>度をラジアンに変換する。</summary>
        public static double Rad(double degrees) => degrees * DegToRad;

        /// <summary>ラジアンを度に変換する。</summary>
        public static double Deg(double radians) => radians * RadToDeg;

        /// <summary>角度を (-π, π] に正規化する。</summary>
        public static double WrapPi(double angle)
        {
            double a = Math.IEEERemainder(angle, 2.0 * Math.PI); // [-π, π]
            return a <= -Math.PI ? a + 2.0 * Math.PI : a;
        }

        /// <summary>角度を [0, 2π) に正規化する。</summary>
        public static double Wrap2Pi(double angle)
        {
            double a = angle % (2.0 * Math.PI);
            return a < 0 ? a + 2.0 * Math.PI : a;
        }

        /// <summary>2 角度の差 (a - b) を (-π, π] で返す。</summary>
        public static double Difference(double a, double b) => WrapPi(a - b);

        /// <summary>値を [min, max] に制限する。</summary>
        public static double Clamp(double v, double min, double max) => v < min ? min : (v > max ? max : v);
    }
}
