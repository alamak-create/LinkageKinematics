using System;

namespace LinkageKinematics
{
    /// <summary>閉ループ機構の位置解析などで使う幾何関数。</summary>
    public static class Geometry
    {
        /// <summary>
        /// 平面上の 2 円の交点。中心 c1→c2 の向きに対して左側の点を Left、右側を Right として返す。
        /// 交点がなければ false（接する場合は Left = Right）。
        /// </summary>
        public static bool TryCircleIntersection(double x1, double y1, double r1, double x2, double y2, double r2,
                                                 out (double X, double Y) left, out (double X, double Y) right,
                                                 double tol = 1e-12)
        {
            left = right = (double.NaN, double.NaN);
            double dx = x2 - x1, dy = y2 - y1;
            double L = Math.Sqrt(dx * dx + dy * dy);
            if (L < tol) return false;                                     // 同心
            if (L > r1 + r2 + tol || L < Math.Abs(r1 - r2) - tol) return false;
            double h = (r1 * r1 - r2 * r2 + L * L) / (2 * L);               // c1 から弦の中点まで
            double k = Math.Sqrt(Math.Max(r1 * r1 - h * h, 0.0));          // 弦の半分
            double ex = dx / L, ey = dy / L;
            double mx = x1 + h * ex, my = y1 + h * ey;
            left = (mx - k * ey, my + k * ex);
            right = (mx + k * ey, my - k * ex);
            return true;
        }

        /// <summary>点 p から直線（origin を通り方向 dir）への最近点</summary>
        public static Vec3 ClosestPointOnLine(Vec3 p, Vec3 origin, Vec3 dir)
        {
            Vec3 u = dir.Normalized();
            return origin + u * Vec3.Dot(p - origin, u);
        }

        /// <summary>点 p と直線（origin を通り方向 dir）の距離</summary>
        public static double DistancePointToLine(Vec3 p, Vec3 origin, Vec3 dir) =>
            Vec3.Distance(p, ClosestPointOnLine(p, origin, dir));

        /// <summary>
        /// 平面上の三角形の 3 辺から、辺 b と c に挟まれた角（辺 a の対角）を余弦定理で求める [0, π]。
        /// </summary>
        public static double AngleFromSides(double a, double b, double c) =>
            Math.Acos(AngleUtil.Clamp((b * b + c * c - a * a) / (2 * b * c), -1.0, 1.0));
    }
}
