using System;
using System.Collections.Generic;
using System.Linq;

namespace LinkageKinematics
{
    /// <summary>
    /// シリアルリンク（開ループ）機構。関節を根元から順に並べる。
    /// 関節変位ベクトル q は可動関節（Fixed 以外）のみを根元から順に並べたもの。
    /// </summary>
    public sealed class SerialChain
    {
        private readonly List<Joint> _joints = new List<Joint>();

        /// <summary>関節一覧（Fixed を含む）</summary>
        public IReadOnlyList<Joint> Joints => _joints;

        /// <summary>ワールド座標系 → チェーン根元座標系 T_world_base</summary>
        public Transform Base { get; set; } = Transform.Identity;

        /// <summary>最終リンク座標系 → ツール先端（TCP）座標系 T_last_tool</summary>
        public Transform Tool { get; set; } = Transform.Identity;

        /// <summary>自由度（可動関節数）</summary>
        public int Dof => _joints.Count(j => j.IsMovable);

        /// <summary>空のチェーンを作る。</summary>
        public SerialChain() { }

        /// <summary>関節列からチェーンを作る。</summary>
        public SerialChain(IEnumerable<Joint> joints) { _joints.AddRange(joints); }

        /// <summary>関節を末端に追加する。</summary>
        public SerialChain Add(Joint joint)
        {
            _joints.Add(joint ?? throw new ArgumentNullException(nameof(joint)));
            return this;
        }

        /// <summary>順運動学: ワールドから見たツール先端の姿勢 T_world_tool(q)</summary>
        public Transform ForwardKinematics(IReadOnlyList<double> q) => Walk(q, null, null);

        /// <summary>
        /// 各関節の子リンク座標系のワールド姿勢（配列長 = Joints.Count、Base/Tool は含まない）。
        /// 描画やデバッグに使う。
        /// </summary>
        public Transform[] LinkFrames(IReadOnlyList<double> q)
        {
            var frames = new Transform[_joints.Count];
            Walk(q, frames, null);
            return frames;
        }

        /// <summary>jointIndex 番目の関節の子リンク上の点（リンク座標系表示）のワールド座標。</summary>
        public Vec3 PointOnLink(IReadOnlyList<double> q, int jointIndex, Vec3 pointInLink) =>
            LinkFrames(q)[jointIndex].TransformPoint(pointInLink);

        /// <summary>
        /// 幾何ヤコビアン（6 × Dof）。ワールド座標系表示、参照点はツール先端。
        /// 行は [vx, vy, vz, ωx, ωy, ωz]。
        /// </summary>
        public double[,] Jacobian(IReadOnlyList<double> q)
        {
            var axes = new List<(JointType Type, Vec3 Point, Vec3 Axis)>();
            Transform ee = Walk(q, null, axes);
            var J = new double[6, axes.Count];
            for (int i = 0; i < axes.Count; i++)
            {
                var (type, p, z) = axes[i];
                Vec3 v, w;
                if (type == JointType.Revolute) { v = Vec3.Cross(z, ee.P - p); w = z; }
                else { v = z; w = Vec3.Zero; }
                J[0, i] = v.X; J[1, i] = v.Y; J[2, i] = v.Z;
                J[3, i] = w.X; J[4, i] = w.Y; J[5, i] = w.Z;
            }
            return J;
        }

        /// <summary>各関節を可動範囲に制限した q を返す。</summary>
        public double[] ClampToLimits(IReadOnlyList<double> q)
        {
            CheckLength(q);
            var r = new double[q.Count];
            int k = 0;
            foreach (var j in _joints.Where(j => j.IsMovable)) { r[k] = j.Clamp(q[k]); k++; }
            return r;
        }

        /// <summary>全関節が可動範囲内なら true。</summary>
        public bool IsWithinLimits(IReadOnlyList<double> q, double tol = 0.0)
        {
            CheckLength(q);
            int k = 0;
            foreach (var j in _joints.Where(j => j.IsMovable))
                if (!j.IsWithinLimits(q[k++], tol)) return false;
            return true;
        }

        private Transform Walk(IReadOnlyList<double> q, Transform[] frames,
                               List<(JointType, Vec3, Vec3)> axes)
        {
            CheckLength(q);
            Transform t = Base;
            int k = 0;
            for (int i = 0; i < _joints.Count; i++)
            {
                Joint j = _joints[i];
                double qi = j.IsMovable ? q[k++] : 0.0;
                Transform tj = t * j.Origin * j.Motion(qi);
                // 回転・並進どちらでも関節座標系の軸方向・原点は可動によって軸上に留まる
                if (axes != null && j.IsMovable) axes.Add((j.Type, tj.P, tj.R * j.Axis));
                t = tj * j.Tip;
                if (frames != null) frames[i] = t;
            }
            return t * Tool;
        }

        private void CheckLength(IReadOnlyList<double> q)
        {
            if (q == null) throw new ArgumentNullException(nameof(q));
            if (q.Count != Dof) throw new ArgumentException($"関節変位の要素数 {q.Count} が自由度 {Dof} と一致しません。", nameof(q));
        }
    }
}
