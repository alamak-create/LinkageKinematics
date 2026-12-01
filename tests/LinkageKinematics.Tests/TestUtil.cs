using System;
using LinkageKinematics;
using Xunit;

namespace LinkageKinematics.Tests
{
    internal static class TestUtil
    {
        public static void Near(double expected, double actual, double tol = 1e-9) =>
            Assert.True(Math.Abs(expected - actual) <= tol, $"expected {expected}, actual {actual}, |diff| {Math.Abs(expected - actual)} > {tol}");

        public static void Near(Vec3 expected, Vec3 actual, double tol = 1e-9) =>
            Assert.True(expected.ApproxEquals(actual, tol), $"expected {expected}, actual {actual}");

        public static void Near(Transform expected, Transform actual, double tol = 1e-9) =>
            Assert.True(expected.ApproxEquals(actual, tol), $"expected {expected}, actual {actual}");

        public static void Near(double[,] expected, double[,] actual, double tol)
        {
            Assert.Equal(expected.GetLength(0), actual.GetLength(0));
            Assert.Equal(expected.GetLength(1), actual.GetLength(1));
            for (int r = 0; r < expected.GetLength(0); r++)
                for (int c = 0; c < expected.GetLength(1); c++)
                    Assert.True(Math.Abs(expected[r, c] - actual[r, c]) <= tol,
                        $"[{r},{c}] expected {expected[r, c]}, actual {actual[r, c]}");
        }

        public static Mat3 RandomRotation(Random rng) =>
            Rotation.AxisAngle(RandomVec(rng), rng.NextDouble() * Math.PI);

        public static Vec3 RandomVec(Random rng, double scale = 1.0) =>
            new Vec3(rng.NextDouble() * 2 - 1, rng.NextDouble() * 2 - 1, rng.NextDouble() * 2 - 1) * scale;

        public static Transform RandomTransform(Random rng) => new Transform(RandomRotation(rng), RandomVec(rng, 2.0));
    }
}
