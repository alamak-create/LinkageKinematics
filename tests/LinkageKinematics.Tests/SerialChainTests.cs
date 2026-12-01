using System;
using System.Linq;
using LinkageKinematics;
using Xunit;
using static LinkageKinematics.Tests.TestUtil;

namespace LinkageKinematics.Tests
{
    public class SerialChainTests
    {
        /// <summary>PUMA 風 6 軸アーム（標準 DH）</summary>
        private static SerialChain SixAxisArm(DhConvention conv = DhConvention.Standard)
        {
            double h = Math.PI / 2;
            var dh = new (double a, double alpha, double d)[]
            {
                (0, h, 0.30), (0.40, 0, 0), (0.05, h, 0), (0, -h, 0.35), (0, h, 0), (0, 0, 0.08),
            };
            var chain = new SerialChain();
            for (int i = 0; i < dh.Length; i++)
                chain.Add(Joint.FromDh($"j{i + 1}", JointType.Revolute, dh[i].a, dh[i].alpha, dh[i].d, 0, conv,
                                       -Math.PI, Math.PI));
            chain.Tool = Transform.Translation(0, 0, 0.05);
            return chain;
        }

        /// <summary>回転・直動・固定を含む URDF 風チェーン</summary>
        private static SerialChain MixedChain() => new SerialChain()
            .Add(Joint.Revolute("yaw", Transform.Translation(0, 0, 0.2), Vec3.UnitZ))
            .Add(Joint.Fixed("bracket", Transform.FromXyzRpy(0.1, 0, 0, 0, 0, 0.3)))
            .Add(Joint.Prismatic("lift", Transform.Identity, new Vec3(0, 0.3, 1)))
            .Add(Joint.Revolute("pitch", Transform.Translation(0, 0, 0.1), Vec3.UnitY))
            .Add(Joint.Revolute("roll", Transform.Translation(0.3, 0, 0), Vec3.UnitX));

        [Fact]
        public void TwoLinkPlanar_ForwardKinematics()
        {
            var chain = new SerialChain()
                .Add(Joint.Revolute("j1", Transform.Identity, Vec3.UnitZ))
                .Add(Joint.Revolute("j2", Transform.Translation(1.0, 0, 0), Vec3.UnitZ));
            chain.Tool = Transform.Translation(0.5, 0, 0);

            double q1 = 0.4, q2 = -1.1;
            Transform T = chain.ForwardKinematics(new[] { q1, q2 });
            Near(new Vec3(Math.Cos(q1) + 0.5 * Math.Cos(q1 + q2), Math.Sin(q1) + 0.5 * Math.Sin(q1 + q2), 0), T.P, 1e-12);
            Assert.True(T.R.ApproxEquals(Rotation.RotZ(q1 + q2), 1e-12));

            var frames = chain.LinkFrames(new[] { q1, q2 });
            Near(new Vec3(Math.Cos(q1), Math.Sin(q1), 0), frames[1].P, 1e-12);
        }

        [Fact]
        public void DhJoint_MatchesDhMatrix()
        {
            var rng = new Random(10);
            for (int i = 0; i < 50; i++)
            {
                double a = rng.NextDouble(), al = rng.NextDouble() * 3, d = rng.NextDouble(), th = rng.NextDouble() * 3;
                double q = rng.NextDouble() * 2 - 1;
                Near(Dh.Standard(a, al, d, th + q),
                     Joint.FromDh("", JointType.Revolute, a, al, d, th).LocalTransform(q), 1e-12);
                Near(Dh.Modified(a, al, d, th + q),
                     Joint.FromDh("", JointType.Revolute, a, al, d, th, DhConvention.Modified).LocalTransform(q), 1e-12);
                Near(Dh.Standard(a, al, d + q, th),
                     Joint.FromDh("", JointType.Prismatic, a, al, d, th).LocalTransform(q), 1e-12);
                Near(Dh.Modified(a, al, d + q, th),
                     Joint.FromDh("", JointType.Prismatic, a, al, d, th, DhConvention.Modified).LocalTransform(q), 1e-12);
            }
        }

        [Fact]
        public void Jacobian_MatchesNumeric()
        {
            var rng = new Random(11);
            foreach (var chain in new[] { SixAxisArm(), MixedChain() })
            {
                chain.Base = RandomTransform(rng);
                for (int k = 0; k < 20; k++)
                {
                    double[] q = Enumerable.Range(0, chain.Dof).Select(_ => rng.NextDouble() * 2 - 1).ToArray();
                    var Jn = Kinematics.NumericJacobian(x => chain.ForwardKinematics(x), q);
                    Near(Jn, chain.Jacobian(q), 1e-6);
                }
            }
        }

        [Fact]
        public void Manipulability_ZeroAtStretchedSingularity()
        {
            var chain = new SerialChain()
                .Add(Joint.Revolute("j1", Transform.Identity, Vec3.UnitZ))
                .Add(Joint.Revolute("j2", Transform.Translation(1, 0, 0), Vec3.UnitZ));
            chain.Tool = Transform.Translation(1, 0, 0);
            double[,] Jxy(double[] q)
            {
                var J = chain.Jacobian(q);
                return new double[,] { { J[0, 0], J[0, 1] }, { J[1, 0], J[1, 1] } };
            }
            Near(0.0, Kinematics.Manipulability(Jxy(new[] { 0.3, 0.0 })), 1e-7); // √(丸め誤差 1e-16) ≈ 1e-8
            Near(1.0, Kinematics.Manipulability(Jxy(new[] { 0.3, Math.PI / 2 })), 1e-12); // l1·l2·|sin q2|
        }

        [Fact]
        public void InverseKinematics_ConvergesToReachablePose()
        {
            var rng = new Random(12);
            var chain = SixAxisArm();
            int ok = 0;
            for (int k = 0; k < 20; k++)
            {
                double[] qTrue = Enumerable.Range(0, 6).Select(_ => (rng.NextDouble() * 2 - 1) * 1.5).ToArray();
                Transform target = chain.ForwardKinematics(qTrue);
                double[] q0 = qTrue.Select(x => x + (rng.NextDouble() * 2 - 1) * 0.3).ToArray();

                IkResult r = InverseKinematics.Solve(chain, target, q0);
                if (!r.Converged) continue;
                ok++;
                Near(target, chain.ForwardKinematics(r.Q), 1e-5);
            }
            Assert.True(ok >= 19, $"converged {ok}/20");
        }

        [Fact]
        public void InverseKinematics_PositionOnly()
        {
            var chain = MixedChain();
            // 到達可能な目標位置を既知の関節角から作り、姿勢は無関係な値にする
            var target = new Transform(Rotation.RotX(2.0), chain.ForwardKinematics(new[] { 0.7, 0.2, -0.4, 0.5 }).P);
            var r = InverseKinematics.Solve(chain, target, new double[chain.Dof],
                new IkOptions { PositionOnly = true, MaxIterations = 500 });
            Assert.True(r.Converged);
            Near(target.P, chain.ForwardKinematics(r.Q).P, 1e-5);
        }

        [Fact]
        public void JointLimits_AreRespected()
        {
            var chain = new SerialChain().Add(Joint.Revolute("j", Transform.Identity, Vec3.UnitZ, -0.5, 0.5));
            Assert.Equal(new[] { 0.5 }, chain.ClampToLimits(new[] { 2.0 }));
            Assert.False(chain.IsWithinLimits(new[] { -0.6 }));
            Assert.Throws<ArgumentException>(() => chain.ForwardKinematics(new[] { 0.0, 0.0 }));
        }
    }
}
