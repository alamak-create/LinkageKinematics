using System;

namespace LinkageKinematics
{
    /// <summary>
    /// 回転行列の生成と各種表現（軸角・回転ベクトル・RPY）との相互変換。
    /// 回転行列 R_a_b は「b 座標系で表したベクトルを a 座標系で表す」行列。
    /// </summary>
    public static class Rotation
    {
        /// <summary>X 軸まわりの回転</summary>
        public static Mat3 RotX(double angle)
        {
            double c = Math.Cos(angle), s = Math.Sin(angle);
            return new Mat3(1, 0, 0, 0, c, -s, 0, s, c);
        }

        /// <summary>Y 軸まわりの回転</summary>
        public static Mat3 RotY(double angle)
        {
            double c = Math.Cos(angle), s = Math.Sin(angle);
            return new Mat3(c, 0, s, 0, 1, 0, -s, 0, c);
        }

        /// <summary>Z 軸まわりの回転</summary>
        public static Mat3 RotZ(double angle)
        {
            double c = Math.Cos(angle), s = Math.Sin(angle);
            return new Mat3(c, -s, 0, s, c, 0, 0, 0, 1);
        }

        /// <summary>任意軸まわりの回転（ロドリゲスの公式）。axis は正規化される。</summary>
        public static Mat3 AxisAngle(Vec3 axis, double angle)
        {
            Vec3 k = axis.Normalized();
            Mat3 K = Mat3.Skew(k);
            return Mat3.Identity + K * Math.Sin(angle) + K * K * (1.0 - Math.Cos(angle));
        }

        /// <summary>
        /// 回転行列を軸と角度 [0, π] に分解する。角度 0 のとき軸は UnitX。
        /// </summary>
        public static (Vec3 Axis, double Angle) ToAxisAngle(Mat3 R)
        {
            // sinθ = |vee(R)|, cosθ = (tr-1)/2 を atan2 に渡す（acos より小角で高精度）
            Vec3 wv = Mat3.Unskew(R);
            double sin = wv.Norm;
            double cos = (R.Trace - 1.0) * 0.5;
            double angle = Math.Atan2(sin, cos);

            if (sin < 1e-300 && cos > 0) return (Vec3.UnitX, 0.0);

            if (Math.PI - angle < 1e-4)
            {
                // θ ≈ π: R ≈ 2kkᵀ - I より対角成分から軸を求める
                double xx = (R.M00 + 1) * 0.5, yy = (R.M11 + 1) * 0.5, zz = (R.M22 + 1) * 0.5;
                Vec3 k;
                if (xx >= yy && xx >= zz)
                {
                    double x = Math.Sqrt(Math.Max(xx, 0));
                    k = new Vec3(x, (R.M01 + R.M10) / (4 * x), (R.M02 + R.M20) / (4 * x));
                }
                else if (yy >= zz)
                {
                    double y = Math.Sqrt(Math.Max(yy, 0));
                    k = new Vec3((R.M01 + R.M10) / (4 * y), y, (R.M12 + R.M21) / (4 * y));
                }
                else
                {
                    double z = Math.Sqrt(Math.Max(zz, 0));
                    k = new Vec3((R.M02 + R.M20) / (4 * z), (R.M12 + R.M21) / (4 * z), z);
                }
                // π から僅かにずれている場合の向きを非対称部分で補正
                if (Vec3.Dot(wv, k) < 0) k = -k;
                return (k.Normalized(), angle);
            }

            return (wv / sin, angle);
        }

        /// <summary>回転ベクトル（軸 × 角度）から回転行列を作る。</summary>
        public static Mat3 FromRotationVector(Vec3 v)
        {
            double angle = v.Norm;
            return angle < 1e-15 ? Mat3.Identity : AxisAngle(v / angle, angle);
        }

        /// <summary>回転行列を回転ベクトル（軸 × 角度, |v| ≤ π）に変換する。</summary>
        public static Vec3 ToRotationVector(Mat3 R)
        {
            var (axis, angle) = ToAxisAngle(R);
            return axis * angle;
        }

        /// <summary>
        /// ロール・ピッチ・ヨーから回転行列を作る。R = Rz(yaw)·Ry(pitch)·Rx(roll)
        /// （固定軸 X→Y→Z 回転、URDF と同じ規約）。
        /// </summary>
        public static Mat3 FromRpy(double roll, double pitch, double yaw) => RotZ(yaw) * RotY(pitch) * RotX(roll);

        /// <summary>
        /// 回転行列をロール・ピッチ・ヨーに分解する（<see cref="FromRpy"/> の逆）。
        /// pitch = ±π/2（ジンバルロック）では roll = 0 として yaw を返す。
        /// </summary>
        public static (double Roll, double Pitch, double Yaw) ToRpy(Mat3 R)
        {
            double cp = Math.Sqrt(R.M00 * R.M00 + R.M10 * R.M10);
            double pitch = Math.Atan2(-R.M20, cp);
            if (cp > 1e-9)
                return (Math.Atan2(R.M21, R.M22), pitch, Math.Atan2(R.M10, R.M00));
            return (0.0, pitch, Math.Atan2(-R.M01, R.M11));
        }

        /// <summary>直交行列かつ det = +1 なら true。</summary>
        public static bool IsRotation(Mat3 R, double tol = 1e-9) =>
            (R.Transpose() * R).ApproxEquals(Mat3.Identity, tol) && Math.Abs(R.Determinant() - 1.0) <= tol;

        /// <summary>数値誤差で崩れた回転行列をグラム・シュミット法で直交化する（第 1 列を優先）。</summary>
        public static Mat3 Orthonormalize(Mat3 R)
        {
            Vec3 x = R.Column(0).Normalized();
            Vec3 y = R.Column(1);
            y = (y - x * Vec3.Dot(x, y)).Normalized();
            Vec3 z = Vec3.Cross(x, y);
            return Mat3.FromColumns(x, y, z);
        }

        /// <summary>2 つの回転の間の角距離 [0, π]</summary>
        public static double AngleBetween(Mat3 a, Mat3 b) => ToAxisAngle(a.Transpose() * b).Angle;
    }
}
