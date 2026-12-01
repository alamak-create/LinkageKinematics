using System;
using LinkageKinematics;
using Xunit;
using static LinkageKinematics.Tests.TestUtil;

namespace LinkageKinematics.Tests
{
    public class FourBarTests
    {
        // クランク・ロッカー: s + l = 2 + 7 < 6 + 5
        private static FourBarLinkage CrankRocker(Transform? frame = null) => new FourBarLinkage(7, 2, 6, 5, frame);

        [Theory]
        [InlineData(7, 2, 6, 5, GrashofType.CrankRocker)]
        [InlineData(2, 7, 6, 5, GrashofType.DoubleCrank)]
        [InlineData(7, 5, 6, 2, GrashofType.RockerCrank)]
        [InlineData(7, 5, 2, 6, GrashofType.GrashofDoubleRocker)]
        [InlineData(4, 3, 5, 6.5, GrashofType.TripleRocker)]
        [InlineData(4, 2, 4, 2, GrashofType.ChangePoint)]
        public void Grashof_Classification(double d, double a, double b, double c, GrashofType expected) =>
            Assert.Equal(expected, new FourBarLinkage(d, a, b, c).Classify());

        [Fact]
        public void Solve_PreservesLinkLengths_ForAllCrankAngles_InArbitraryPlane()
        {
            var frame = new Transform(Rotation.FromRpy(0.4, -0.7, 1.2), new Vec3(1, -2, 3));
            var fb = CrankRocker(frame);
            Vec3 normal = frame.R.Column(2);
            for (int i = 0; i < 360; i++)
            {
                foreach (var br in new[] { FourBarBranch.Open, FourBarBranch.Crossed })
                {
                    var s = fb.Solve(AngleUtil.Rad(i), br);
                    Near(7, Vec3.Distance(s.A, s.D), 1e-9);
                    Near(2, Vec3.Distance(s.A, s.B), 1e-9);
                    Near(6, Vec3.Distance(s.B, s.C), 1e-9);
                    Near(5, Vec3.Distance(s.D, s.C), 1e-9);
                    Near(0, Vec3.Dot(s.C - s.A, normal), 1e-9); // 全点が機構平面上
                    Near(s.C, s.RockerFrame.TransformPoint(new Vec3(5, 0, 0)), 1e-9);
                    Near(s.C, s.CouplerPoint(6, 0), 1e-9);
                }
            }
        }

        [Fact]
        public void OpenBranch_IsConvexAtNinetyDegrees()
        {
            var s = CrankRocker().Solve(Math.PI / 2, FourBarBranch.Open);
            Assert.True(s.C.Y > 0);
            var x = CrankRocker().Solve(Math.PI / 2, FourBarBranch.Crossed);
            Assert.True(Vec3.Cross(x.D - x.B, x.C - x.B).Z < 0);
        }

        [Fact]
        public void AngularVelocities_MatchFiniteDifference()
        {
            var fb = CrankRocker();
            double h = 1e-6, w2 = 2.5;
            for (int deg = 5; deg < 360; deg += 25)
            {
                double th = AngleUtil.Rad(deg);
                var s = fb.Solve(th);
                var sp = fb.Solve(th + h);
                var sm = fb.Solve(th - h);
                var (w3, w4) = fb.AngularVelocities(s, w2);
                Near(AngleUtil.Difference(sp.CouplerAngle, sm.CouplerAngle) / (2 * h) * w2, w3, 1e-5);
                Near(AngleUtil.Difference(sp.RockerAngle, sm.RockerAngle) / (2 * h) * w2, w4, 1e-5);
            }
        }

        [Fact]
        public void TransmissionAngle_MatchesCosineLaw()
        {
            var fb = CrankRocker();
            var s = fb.Solve(AngleUtil.Rad(40));
            double bd = Vec3.Distance(s.B, s.D);
            Near(Geometry.AngleFromSides(bd, 6, 5), s.TransmissionAngle, 1e-9);
        }

        [Fact]
        public void NonAssemblable_ReturnsFalse()
        {
            var fb = new FourBarLinkage(4, 3, 5, 6.5); // 三重てこ: θ2 = 0 では |BD| = 1 < |b - c| = 1.5 で組めない
            Assert.False(fb.TrySolve(0, FourBarBranch.Open, out _));
            Assert.Throws<InvalidOperationException>(() => fb.Solve(0));
            Assert.True(fb.TrySolve(Math.PI / 2, FourBarBranch.Open, out _));
        }

        [Fact]
        public void FromPivots_PlacesMechanism()
        {
            var fb = FourBarLinkage.FromPivots(new Vec3(0, 0, 1), new Vec3(0, 7, 1), Vec3.UnitX, 2, 6, 5);
            var s = fb.Solve(0);
            Near(new Vec3(0, 2, 1), s.B, 1e-12);
            Near(7, fb.Ground, 1e-12);
            Assert.Equal(360, fb.CouplerCurve(3, 1).Count);
        }
    }
}
