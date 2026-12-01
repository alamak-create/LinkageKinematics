using System;
using LinkageKinematics;
using Xunit;
using static LinkageKinematics.Tests.TestUtil;

namespace LinkageKinematics.Tests
{
    public class TransformTests
    {
        [Fact]
        public void ChildToParent_And_Back()
        {
            // 子座標系: 親から (1,2,0) 平行移動し Z まわり 90° 回転
            var T_p_c = new Transform(Rotation.RotZ(Math.PI / 2), new Vec3(1, 2, 0));
            var pChild = new Vec3(1, 0, 0);
            Vec3 pParent = T_p_c.TransformPoint(pChild);
            Near(new Vec3(1, 3, 0), pParent);
            Near(pChild, T_p_c.InverseTransformPoint(pParent));
            Near(new Vec3(0, 1, 0), T_p_c.TransformVector(pChild)); // 方向は並進の影響を受けない
        }

        [Fact]
        public void Inverse_And_Compose()
        {
            var rng = new Random(3);
            for (int i = 0; i < 100; i++)
            {
                Transform a = RandomTransform(rng), b = RandomTransform(rng), c = RandomTransform(rng);
                Near(Transform.Identity, a * a.Inverse(), 1e-12);
                Near((a * b) * c, a * (b * c), 1e-12);
                Assert.True(Rotation.IsRotation((a * b).R, 1e-12));
            }
        }

        [Fact]
        public void Compose_MatchesMatrix4Product()
        {
            var rng = new Random(4);
            Transform a = RandomTransform(rng), b = RandomTransform(rng);
            Near(MatrixMath.Multiply(a.ToMatrix4(), b.ToMatrix4()), (a * b).ToMatrix4(), 1e-12);
            Near(a, Transform.FromMatrix4(a.ToMatrix4()), 1e-15);
        }

        [Fact]
        public void Relative_GivesTransformBetweenFrames()
        {
            var rng = new Random(5);
            Transform wA = RandomTransform(rng), wB = RandomTransform(rng);
            Transform aB = Transform.Relative(wA, wB);
            Near(wB, wA * aB, 1e-12);
        }

        [Fact]
        public void Twist_MatchesAdjointAndRigidBodyVelocity()
        {
            var rng = new Random(6);
            Transform T = RandomTransform(rng);
            var tw = new Twist(RandomVec(rng), RandomVec(rng));
            Twist ta = T.TransformTwist(tw);
            double[] viaAd = MatrixMath.Multiply(T.Adjoint(), tw.ToArray());
            for (int i = 0; i < 6; i++) Near(viaAd[i], ta.ToArray()[i], 1e-12);

            // 子原点の速度は ta.VelocityAt(T.P) で、子座標系での v を回したものに一致する
            Near(T.R * tw.Linear, ta.VelocityAt(T.P), 1e-12);
        }

        [Fact]
        public void Wrench_PreservesPower()
        {
            var rng = new Random(7);
            Transform T = RandomTransform(rng);
            var tw = new Twist(RandomVec(rng), RandomVec(rng));
            var wr = new Wrench(RandomVec(rng), RandomVec(rng));
            double pChild = Vec3.Dot(tw.Linear, wr.Force) + Vec3.Dot(tw.Angular, wr.Moment);
            Twist ta = T.TransformTwist(tw);
            Wrench wa = T.TransformWrench(wr);
            double pParent = Vec3.Dot(ta.Linear, wa.Force) + Vec3.Dot(ta.Angular, wa.Moment);
            Near(pChild, pParent, 1e-12);
        }

        [Fact]
        public void Interpolate_Endpoints()
        {
            var rng = new Random(8);
            Transform a = RandomTransform(rng), b = RandomTransform(rng);
            Near(a, Transform.Interpolate(a, b, 0), 1e-12);
            Near(b, Transform.Interpolate(a, b, 1), 1e-12);
        }
    }

    public class FrameTreeTests
    {
        [Fact]
        public void ConvertsBetweenSiblingAndNestedFrames()
        {
            var tree = new FrameTree("world")
                .Add("base", "world", Transform.Translation(0, 0, 1))
                .Add("link1", "base", Transform.RotZ(Math.PI / 2))
                .Add("tool", "link1", Transform.Translation(0.5, 0, 0))
                .Add("camera", "world", Transform.Translation(2, 0, 0));

            Near(new Vec3(0, 0.5, 1), tree.GetWorld("tool").P, 1e-12);
            Near(new Vec3(-2, 0.5, 1), tree.ConvertPoint(Vec3.Zero, "tool", "camera"), 1e-12);
            Near(Vec3.UnitY, tree.ConvertVector(Vec3.UnitX, "tool", "world"), 1e-12);

            tree.SetLocal("link1", Transform.Identity);
            Near(new Vec3(0.5, 0, 1), tree.GetWorld("tool").P, 1e-12);
            Assert.Equal("base", tree.GetParent("link1"));
            Assert.Throws<ArgumentException>(() => tree.Add("tool", "world", Transform.Identity));
        }
    }
}
