using System;
using System.Collections.Generic;

namespace LinkageKinematics
{
    /// <summary>姿勢誤差・可操作度・数値ヤコビアンなどの運動学補助関数。</summary>
    public static class Kinematics
    {
        /// <summary>
        /// 現在姿勢から目標姿勢への誤差（6 要素、ワールド座標系表示）。
        /// [0..2] = 位置誤差 (target.P - current.P)、[3..5] = 回転誤差（R_target·R_currentᵀ の回転ベクトル）。
        /// </summary>
        public static double[] PoseError(Transform current, Transform target)
        {
            Vec3 dp = target.P - current.P;
            Vec3 dr = Rotation.ToRotationVector(target.R * current.R.Transpose());
            return new[] { dp.X, dp.Y, dp.Z, dr.X, dr.Y, dr.Z };
        }

        /// <summary>吉川の可操作度 √det(J·Jᵀ)</summary>
        public static double Manipulability(double[,] J)
        {
            double det = MatrixMath.Determinant(MatrixMath.Multiply(J, MatrixMath.Transpose(J)));
            return Math.Sqrt(Math.Max(det, 0.0));
        }

        /// <summary>
        /// 順運動学関数の中心差分による数値ヤコビアン（6 × n、幾何ヤコビアンと同じ定義）。検証用。
        /// </summary>
        public static double[,] NumericJacobian(Func<double[], Transform> fk, IReadOnlyList<double> q, double h = 1e-6)
        {
            int n = q.Count;
            var J = new double[6, n];
            for (int i = 0; i < n; i++)
            {
                double[] qp = new double[n], qm = new double[n];
                for (int k = 0; k < n; k++) { qp[k] = q[k]; qm[k] = q[k]; }
                qp[i] += h; qm[i] -= h;
                double[] e = PoseError(fk(qm), fk(qp));
                for (int r = 0; r < 6; r++) J[r, i] = e[r] / (2 * h);
            }
            return J;
        }
    }
}
