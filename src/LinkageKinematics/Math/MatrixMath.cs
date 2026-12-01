using System;

namespace LinkageKinematics
{
    /// <summary>ヤコビアン等で使う小規模密行列（double[,]）の演算。</summary>
    public static class MatrixMath
    {
        /// <summary>行列積 A·B</summary>
        public static double[,] Multiply(double[,] a, double[,] b)
        {
            int n = a.GetLength(0), m = a.GetLength(1), p = b.GetLength(1);
            if (b.GetLength(0) != m) throw new ArgumentException("行列の次元が一致しません。");
            var c = new double[n, p];
            for (int i = 0; i < n; i++)
                for (int k = 0; k < m; k++)
                {
                    double aik = a[i, k];
                    if (aik == 0) continue;
                    for (int j = 0; j < p; j++) c[i, j] += aik * b[k, j];
                }
            return c;
        }

        /// <summary>行列ベクトル積 A·x</summary>
        public static double[] Multiply(double[,] a, double[] x)
        {
            int n = a.GetLength(0), m = a.GetLength(1);
            if (x.Length != m) throw new ArgumentException("行列とベクトルの次元が一致しません。");
            var y = new double[n];
            for (int i = 0; i < n; i++)
            {
                double s = 0;
                for (int j = 0; j < m; j++) s += a[i, j] * x[j];
                y[i] = s;
            }
            return y;
        }

        /// <summary>転置</summary>
        public static double[,] Transpose(double[,] a)
        {
            int n = a.GetLength(0), m = a.GetLength(1);
            var t = new double[m, n];
            for (int i = 0; i < n; i++)
                for (int j = 0; j < m; j++) t[j, i] = a[i, j];
            return t;
        }

        /// <summary>連立一次方程式 A x = b を部分ピボット付きガウス消去で解く（A は正方）。</summary>
        public static double[] Solve(double[,] a, double[] b)
        {
            int n = a.GetLength(0);
            if (a.GetLength(1) != n || b.Length != n) throw new ArgumentException("正方行列と同次元のベクトルが必要です。");
            var m = (double[,])a.Clone();
            var x = (double[])b.Clone();
            for (int col = 0; col < n; col++)
            {
                int piv = col;
                for (int r = col + 1; r < n; r++)
                    if (Math.Abs(m[r, col]) > Math.Abs(m[piv, col])) piv = r;
                if (Math.Abs(m[piv, col]) < 1e-14) throw new InvalidOperationException("行列が特異です。");
                if (piv != col)
                {
                    for (int c = 0; c < n; c++) { double t = m[col, c]; m[col, c] = m[piv, c]; m[piv, c] = t; }
                    double tb = x[col]; x[col] = x[piv]; x[piv] = tb;
                }
                for (int r = col + 1; r < n; r++)
                {
                    double f = m[r, col] / m[col, col];
                    if (f == 0) continue;
                    for (int c = col; c < n; c++) m[r, c] -= f * m[col, c];
                    x[r] -= f * x[col];
                }
            }
            for (int r = n - 1; r >= 0; r--)
            {
                double s = x[r];
                for (int c = r + 1; c < n; c++) s -= m[r, c] * x[c];
                x[r] = s / m[r, r];
            }
            return x;
        }

        /// <summary>行列式（LU 分解）</summary>
        public static double Determinant(double[,] a)
        {
            int n = a.GetLength(0);
            if (a.GetLength(1) != n) throw new ArgumentException("正方行列が必要です。");
            var m = (double[,])a.Clone();
            double det = 1;
            for (int col = 0; col < n; col++)
            {
                int piv = col;
                for (int r = col + 1; r < n; r++)
                    if (Math.Abs(m[r, col]) > Math.Abs(m[piv, col])) piv = r;
                if (m[piv, col] == 0) return 0;
                if (piv != col)
                {
                    for (int c = 0; c < n; c++) { double t = m[col, c]; m[col, c] = m[piv, c]; m[piv, c] = t; }
                    det = -det;
                }
                det *= m[col, col];
                for (int r = col + 1; r < n; r++)
                {
                    double f = m[r, col] / m[col, col];
                    for (int c = col; c < n; c++) m[r, c] -= f * m[col, c];
                }
            }
            return det;
        }

        /// <summary>ベクトルのユークリッドノルム</summary>
        public static double Norm(double[] v)
        {
            double s = 0;
            foreach (double x in v) s += x * x;
            return Math.Sqrt(s);
        }
    }
}
