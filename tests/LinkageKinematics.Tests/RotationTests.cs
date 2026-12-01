using System;
using LinkageKinematics;
using Xunit;
using static LinkageKinematics.Tests.TestUtil;

namespace LinkageKinematics.Tests
{
    public class RotationTests
    {
        [Fact]
        public void RotZ90_MapsXToY()
        {
            Near(Vec3.UnitY, Rotation.RotZ(Math.PI / 2) * Vec3.UnitX);
            Near(Vec3.UnitZ, Rotation.RotX(Math.PI / 2) * Vec3.UnitY);
            Near(Vec3.UnitX, Rotation.RotY(Math.PI / 2) * Vec3.UnitZ);
        }

        [Fact]
        public void AxisAngle_MatchesBasicRotations()
        {
            Assert.True(Rotation.AxisAngle(Vec3.UnitZ, 0.7).ApproxEquals(Rotation.RotZ(0.7)));
            Assert.True(Rotation.AxisAngle(new Vec3(0, 3, 0), -1.2).ApproxEquals(Rotation.RotY(-1.2)));
        }

        [Theory]
        [InlineData(0.0)]
        [InlineData(1e-8)]
        [InlineData(0.5)]
        [InlineData(2.0)]
        [InlineData(Math.PI - 1e-9)]
        [InlineData(Math.PI)]
        public void AxisAngle_RoundTrip(double angle)
        {
            var axis = new Vec3(1, -2, 0.5).Normalized();
            Mat3 R = Rotation.AxisAngle(axis, angle);
            var (a2, th2) = Rotation.ToAxisAngle(R);
            Assert.True(Rotation.AxisAngle(a2, th2).ApproxEquals(R, 1e-8));
            Near(angle, th2, 1e-7);
        }

        [Fact]
        public void Rpy_RoundTrip_Random()
        {
            var rng = new Random(1);
            for (int i = 0; i < 200; i++)
            {
                double r = (rng.NextDouble() * 2 - 1) * Math.PI;
                double p = (rng.NextDouble() * 2 - 1) * Math.PI / 2 * 0.999;
                double y = (rng.NextDouble() * 2 - 1) * Math.PI;
                var (r2, p2, y2) = Rotation.ToRpy(Rotation.FromRpy(r, p, y));
                Near(r, r2, 1e-9); Near(p, p2, 1e-9); Near(y, y2, 1e-9);
            }
        }

        [Theory]
        [InlineData(Math.PI / 2)]
        [InlineData(-Math.PI / 2)]
        public void Rpy_GimbalLock_ReconstructsSameMatrix(double pitch)
        {
            Mat3 R = Rotation.FromRpy(0.3, pitch, -0.8);
            var (r, p, y) = Rotation.ToRpy(R);
            Assert.True(Rotation.FromRpy(r, p, y).ApproxEquals(R, 1e-9));
        }

        [Fact]
        public void Quaternion_MatrixRoundTrip_AndComposition()
        {
            var rng = new Random(2);
            for (int i = 0; i < 200; i++)
            {
                Mat3 a = RandomRotation(rng), b = RandomRotation(rng);
                Quat qa = Quat.FromMatrix(a), qb = Quat.FromMatrix(b);
                Assert.True(qa.ToMatrix().ApproxEquals(a, 1e-12));
                Assert.True((qa * qb).ToMatrix().ApproxEquals(a * b, 1e-12));
            }
        }

        [Fact]
        public void Slerp_Halfway()
        {
            Quat a = Quat.Identity, b = Quat.FromAxisAngle(Vec3.UnitZ, 1.0);
            Assert.True(Quat.Slerp(a, b, 0.5).ToMatrix().ApproxEquals(Rotation.RotZ(0.5), 1e-12));
        }

        [Fact]
        public void Orthonormalize_FixesDrift()
        {
            Mat3 R = Rotation.FromRpy(0.1, 0.2, 0.3) + new Mat3(1e-4, 0, 0, 0, -1e-4, 2e-4, 0, 0, 0);
            Assert.False(Rotation.IsRotation(R));
            Assert.True(Rotation.IsRotation(Rotation.Orthonormalize(R)));
        }

        [Fact]
        public void WrapPi_Range()
        {
            Near(Math.PI, AngleUtil.WrapPi(-Math.PI));
            Near(-Math.PI / 2, AngleUtil.WrapPi(3 * Math.PI / 2));
            Near(0.1, AngleUtil.WrapPi(0.1 + 4 * Math.PI), 1e-12);
        }
    }
}
