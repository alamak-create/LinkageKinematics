using System;
using System.Collections.Generic;
using System.Linq;

namespace LinkageKinematics
{
    /// <summary>数値逆運動学の設定</summary>
    public sealed class IkOptions
    {
        /// <summary>最大反復回数</summary>
        public int MaxIterations { get; set; } = 200;
        /// <summary>位置誤差の収束判定値</summary>
        public double PositionTolerance { get; set; } = 1e-6;
        /// <summary>姿勢誤差の収束判定値 [rad]</summary>
        public double OrientationTolerance { get; set; } = 1e-6;
        /// <summary>減衰最小二乗法の減衰係数 λ（特異点付近の安定化）</summary>
        public double Damping { get; set; } = 1e-2;
        /// <summary>1 反復あたりの関節変化量ノルムの上限</summary>
        public double MaxStep { get; set; } = 0.2;
        /// <summary>true なら位置のみ合わせる（姿勢は無視）</summary>
        public bool PositionOnly { get; set; }
        /// <summary>true なら各反復で可動範囲に制限する</summary>
        public bool ClampToLimits { get; set; } = true;
    }

    /// <summary>数値逆運動学の結果</summary>
    public sealed class IkResult
    {
        /// <summary>得られた関節変位</summary>
        public double[] Q { get; internal set; }
        /// <summary>収束したら true</summary>
        public bool Converged { get; internal set; }
        /// <summary>反復回数</summary>
        public int Iterations { get; internal set; }
        /// <summary>最終位置誤差</summary>
        public double PositionError { get; internal set; }
        /// <summary>最終姿勢誤差 [rad]</summary>
        public double OrientationError { get; internal set; }
    }

    /// <summary>逆運動学ソルバ</summary>
    public static class InverseKinematics
    {
        /// <summary>
        /// 減衰最小二乗法（Levenberg–Marquardt 型）で T_world_tool = target となる q を求める。
        /// Δq = Jᵀ (J Jᵀ + λ² I)⁻¹ e
        /// </summary>
        public static IkResult Solve(SerialChain chain, Transform target, IReadOnlyList<double> initialGuess,
                                     IkOptions options = null)
        {
            if (chain == null) throw new ArgumentNullException(nameof(chain));
            options = options ?? new IkOptions();
            double[] q = initialGuess.ToArray();
            if (options.ClampToLimits) q = chain.ClampToLimits(q);

            int rows = options.PositionOnly ? 3 : 6;
            double lambda2 = options.Damping * options.Damping;
            var result = new IkResult();

            for (int iter = 0; ; iter++)
            {
                double[] e6 = Kinematics.PoseError(chain.ForwardKinematics(q), target);
                double posErr = Math.Sqrt(e6[0] * e6[0] + e6[1] * e6[1] + e6[2] * e6[2]);
                double rotErr = Math.Sqrt(e6[3] * e6[3] + e6[4] * e6[4] + e6[5] * e6[5]);
                result.PositionError = posErr;
                result.OrientationError = rotErr;
                result.Iterations = iter;

                if (posErr <= options.PositionTolerance && (options.PositionOnly || rotErr <= options.OrientationTolerance))
                {
                    result.Converged = true;
                    break;
                }
                if (iter >= options.MaxIterations) break;

                double[,] J6 = chain.Jacobian(q);
                int n = q.Length;
                var J = new double[rows, n];
                var e = new double[rows];
                for (int r = 0; r < rows; r++)
                {
                    e[r] = e6[r];
                    for (int c = 0; c < n; c++) J[r, c] = J6[r, c];
                }

                double[,] A = MatrixMath.Multiply(J, MatrixMath.Transpose(J));
                for (int r = 0; r < rows; r++) A[r, r] += lambda2;
                double[] y = MatrixMath.Solve(A, e);
                double[] dq = MatrixMath.Multiply(MatrixMath.Transpose(J), y);

                double norm = MatrixMath.Norm(dq);
                double scale = norm > options.MaxStep ? options.MaxStep / norm : 1.0;
                for (int i = 0; i < n; i++) q[i] += dq[i] * scale;
                if (options.ClampToLimits) q = chain.ClampToLimits(q);
            }

            result.Q = q;
            return result;
        }
    }
}
