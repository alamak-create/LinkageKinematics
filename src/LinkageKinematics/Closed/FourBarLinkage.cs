using System;
using System.Collections.Generic;

namespace LinkageKinematics
{
    /// <summary>
    /// 4 節リンクの組立姿勢（同じ入力角に対する 2 解のどちらか）。
    /// 機構平面内で、有向線分 B→D の左側に C がある解を Open とする
    /// （0 &lt; θ2 &lt; π では凸四角形になる側）。トグル位置を通らない限り連続運動で保たれる。
    /// </summary>
    public enum FourBarBranch
    {
        /// <summary>開いた形（C が B→D の左側）</summary>
        Open,
        /// <summary>交差した形（C が B→D の右側）</summary>
        Crossed,
    }

    /// <summary>グラスホフの条件による分類</summary>
    public enum GrashofType
    {
        /// <summary>クランク・ロッカー（最短節 = クランク）</summary>
        CrankRocker,
        /// <summary>両クランク（最短節 = 固定節）</summary>
        DoubleCrank,
        /// <summary>ロッカー・クランク（最短節 = 出力節）</summary>
        RockerCrank,
        /// <summary>グラスホフ両てこ（最短節 = 中間節）</summary>
        GrashofDoubleRocker,
        /// <summary>非グラスホフ（三重てこ、どの節も一回転できない）</summary>
        TripleRocker,
        /// <summary>変位点機構（s + l = p + q、特異姿勢を持つ）</summary>
        ChangePoint,
    }

    /// <summary>
    /// 平面 4 節リンク（3D 空間内の任意平面に配置可能）。
    /// <para>
    /// 機構座標系（<see cref="Frame"/>）の XY 平面が機構平面。固定ピボット A を原点、D を +X 軸上 (Ground, 0, 0) に置く。
    /// 節: 固定節 AD = Ground, クランク AB = Crank, 中間節 BC = Coupler, 出力節 DC = Rocker。
    /// 角度 θ2, θ3, θ4 はそれぞれ AB, BC, DC の向きを機構座標系 +X から Z 軸まわりに測ったもの。
    /// </para>
    /// </summary>
    public sealed class FourBarLinkage
    {
        /// <summary>固定節長 |AD|</summary>
        public double Ground { get; }
        /// <summary>入力節（クランク）長 |AB|</summary>
        public double Crank { get; }
        /// <summary>中間節（カプラ）長 |BC|</summary>
        public double Coupler { get; }
        /// <summary>出力節（ロッカー）長 |DC|</summary>
        public double Rocker { get; }

        /// <summary>ワールド → 機構座標系 T_world_mech（原点 = A, X 軸 = A→D, Z 軸 = 平面法線）</summary>
        public Transform Frame { get; set; }

        /// <summary>節長と配置を指定して生成する。</summary>
        public FourBarLinkage(double ground, double crank, double coupler, double rocker, Transform? frame = null)
        {
            if (ground <= 0 || crank <= 0 || coupler <= 0 || rocker <= 0)
                throw new ArgumentException("節長は正の値が必要です。");
            Ground = ground; Crank = crank; Coupler = coupler; Rocker = rocker;
            Frame = frame ?? Transform.Identity;
        }

        /// <summary>
        /// ワールド座標の固定ピボット A, D と平面法線から機構を作る。
        /// </summary>
        public static FourBarLinkage FromPivots(Vec3 a, Vec3 d, Vec3 planeNormal, double crank, double coupler, double rocker)
        {
            Vec3 x = (d - a).Normalized();
            Vec3 z = (planeNormal - x * Vec3.Dot(planeNormal, x)).Normalized();
            Vec3 y = Vec3.Cross(z, x);
            var frame = new Transform(Mat3.FromColumns(x, y, z), a);
            return new FourBarLinkage(Vec3.Distance(a, d), crank, coupler, rocker, frame);
        }

        /// <summary>グラスホフの条件で機構を分類する。</summary>
        public GrashofType Classify(double tol = 1e-12)
        {
            var links = new[] { Ground, Crank, Coupler, Rocker };
            double s = double.MaxValue, l = double.MinValue, sum = 0;
            int si = 0;
            for (int i = 0; i < 4; i++)
            {
                sum += links[i];
                if (links[i] < s) { s = links[i]; si = i; }
                if (links[i] > l) l = links[i];
            }
            double pq = sum - s - l;
            if (Math.Abs(s + l - pq) <= tol * Math.Max(1.0, sum)) return GrashofType.ChangePoint;
            if (s + l > pq) return GrashofType.TripleRocker;
            switch (si)
            {
                case 0: return GrashofType.DoubleCrank;
                case 1: return GrashofType.CrankRocker;
                case 3: return GrashofType.RockerCrank;
                default: return GrashofType.GrashofDoubleRocker;
            }
        }

        /// <summary>入力角 θ2 での位置解析。組み立て不能なら false。</summary>
        public bool TrySolve(double crankAngle, FourBarBranch branch, out FourBarState state)
        {
            state = null;
            double bx = Crank * Math.Cos(crankAngle), by = Crank * Math.Sin(crankAngle);
            if (!Geometry.TryCircleIntersection(bx, by, Coupler, Ground, 0, Rocker, out var left, out var right, 1e-12))
                return false;
            var c = branch == FourBarBranch.Open ? left : right;

            double th3 = Math.Atan2(c.Y - by, c.X - bx);
            double th4 = Math.Atan2(c.Y, c.X - Ground);

            var lA = Vec3.Zero;
            var lB = new Vec3(bx, by, 0);
            var lC = new Vec3(c.X, c.Y, 0);
            var lD = new Vec3(Ground, 0, 0);
            Transform F = Frame;

            state = new FourBarState(
                branch, crankAngle, th3, th4,
                F.TransformPoint(lA), F.TransformPoint(lB), F.TransformPoint(lC), F.TransformPoint(lD),
                F * new Transform(Rotation.RotZ(crankAngle), lA),
                F * new Transform(Rotation.RotZ(th3), lB),
                F * new Transform(Rotation.RotZ(th4), lD),
                Vec3.AngleBetween(lB - lC, lD - lC));
            return true;
        }

        /// <summary>入力角 θ2 での位置解析。組み立て不能なら例外。</summary>
        public FourBarState Solve(double crankAngle, FourBarBranch branch = FourBarBranch.Open)
        {
            if (!TrySolve(crankAngle, branch, out var s))
                throw new InvalidOperationException($"θ2 = {AngleUtil.Deg(crankAngle):F3}° では組み立てできません。");
            return s;
        }

        /// <summary>
        /// 速度解析: クランク角速度 ω2 から中間節・出力節の角速度 (ω3, ω4) を求める（機構平面の法線まわり）。
        /// トグル位置（θ3 = θ4 mod π）では発散する。
        /// </summary>
        public (double Omega3, double Omega4) AngularVelocities(FourBarState s, double omega2)
        {
            double den = Math.Sin(s.CouplerAngle - s.RockerAngle);
            if (Math.Abs(den) < 1e-12) throw new InvalidOperationException("トグル位置のため速度が定まりません。");
            double w3 = Crank * omega2 * Math.Sin(s.RockerAngle - s.CrankAngle) / (Coupler * den);
            double w4 = Crank * omega2 * Math.Sin(s.CouplerAngle - s.CrankAngle) / (Rocker * den);
            return (w3, w4);
        }

        /// <summary>
        /// カプラ曲線: 中間節座標系 (u: B→C 方向, v: 直交方向) の点の軌跡をワールド座標で返す。
        /// 組み立て不能な入力角はスキップする。
        /// </summary>
        public List<Vec3> CouplerCurve(double u, double v, int samples = 360, FourBarBranch branch = FourBarBranch.Open)
        {
            var pts = new List<Vec3>(samples);
            for (int i = 0; i < samples; i++)
            {
                double th = 2 * Math.PI * i / samples;
                if (TrySolve(th, branch, out var s)) pts.Add(s.CouplerPoint(u, v));
            }
            return pts;
        }
    }

    /// <summary>4 節リンクのある入力角での解析結果（点・座標系はワールド座標）。</summary>
    public sealed class FourBarState
    {
        internal FourBarState(FourBarBranch branch, double th2, double th3, double th4,
                              Vec3 a, Vec3 b, Vec3 c, Vec3 d,
                              Transform crankFrame, Transform couplerFrame, Transform rockerFrame, double mu)
        {
            Branch = branch; CrankAngle = th2; CouplerAngle = th3; RockerAngle = th4;
            A = a; B = b; C = c; D = d;
            CrankFrame = crankFrame; CouplerFrame = couplerFrame; RockerFrame = rockerFrame;
            TransmissionAngle = mu;
        }

        /// <summary>組立姿勢</summary>
        public FourBarBranch Branch { get; }
        /// <summary>θ2: クランク角 [rad]</summary>
        public double CrankAngle { get; }
        /// <summary>θ3: 中間節角 [rad]</summary>
        public double CouplerAngle { get; }
        /// <summary>θ4: 出力節角 [rad]</summary>
        public double RockerAngle { get; }
        /// <summary>固定ピボット A（クランク側）</summary>
        public Vec3 A { get; }
        /// <summary>クランク・中間節の連結点 B</summary>
        public Vec3 B { get; }
        /// <summary>中間節・出力節の連結点 C</summary>
        public Vec3 C { get; }
        /// <summary>固定ピボット D（出力節側）</summary>
        public Vec3 D { get; }
        /// <summary>クランク座標系 T_world_crank（原点 A, X 軸 A→B）</summary>
        public Transform CrankFrame { get; }
        /// <summary>中間節座標系 T_world_coupler（原点 B, X 軸 B→C）</summary>
        public Transform CouplerFrame { get; }
        /// <summary>出力節座標系 T_world_rocker（原点 D, X 軸 D→C）</summary>
        public Transform RockerFrame { get; }
        /// <summary>伝達角 μ（中間節と出力節のなす角, [0, π]）。90° に近いほど力の伝達が良い。</summary>
        public double TransmissionAngle { get; }

        /// <summary>中間節上の点 (u, v)（中間節座標系）のワールド座標</summary>
        public Vec3 CouplerPoint(double u, double v) => CouplerFrame.TransformPoint(new Vec3(u, v, 0));
    }
}
