namespace LinkageKinematics
{
    /// <summary>ツイスト（並進速度 + 角速度）。並進速度は参照点（通常は座標系原点）の速度。</summary>
    public readonly struct Twist
    {
        /// <summary>並進速度</summary>
        public Vec3 Linear { get; }
        /// <summary>角速度</summary>
        public Vec3 Angular { get; }

        /// <summary>生成する。</summary>
        public Twist(Vec3 linear, Vec3 angular) { Linear = linear; Angular = angular; }

        /// <summary>同じ剛体上の別の点 q の速度に参照点を移す: v_q = v + ω × (q - 参照点)</summary>
        public Vec3 VelocityAt(Vec3 offsetFromReference) => Linear + Vec3.Cross(Angular, offsetFromReference);

        /// <summary>[vx, vy, vz, ωx, ωy, ωz] 配列</summary>
        public double[] ToArray() => new[] { Linear.X, Linear.Y, Linear.Z, Angular.X, Angular.Y, Angular.Z };
    }

    /// <summary>レンチ（力 + モーメント）。モーメントは参照点（通常は座標系原点）まわり。</summary>
    public readonly struct Wrench
    {
        /// <summary>力</summary>
        public Vec3 Force { get; }
        /// <summary>モーメント</summary>
        public Vec3 Moment { get; }

        /// <summary>生成する。</summary>
        public Wrench(Vec3 force, Vec3 moment) { Force = force; Moment = moment; }

        /// <summary>[fx, fy, fz, mx, my, mz] 配列</summary>
        public double[] ToArray() => new[] { Force.X, Force.Y, Force.Z, Moment.X, Moment.Y, Moment.Z };
    }
}
