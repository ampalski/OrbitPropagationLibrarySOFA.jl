using ForwardDiff

@testset "JulianDate parameterization and eltype" begin
    d = ForwardDiff.Dual(0.25, 1.0)
    jd_f = JDate(SA[2451545.0, 0.25], :TT)
    jd_d = JDate(SA[2451545.0, d], :TT)
    mjd_d = MJDate(SA[51544.5, d], :TT)

    @test jd_f isa JDate{Float64}
    @test jd_d isa JDate{typeof(d)}
    @test mjd_d isa MJDate{typeof(d)}

    @test eltype(jd_f) === Float64
    @test eltype(typeof(jd_f)) === Float64
    @test eltype(jd_d) === typeof(d)
    @test eltype(typeof(jd_d)) === typeof(d)
    @test eltype(mjd_d) === typeof(d)
    @test eltype(typeof(mjd_d)) === typeof(d)

    # Outer AbstractVector constructors
    jd_vec = JDate([2451545.0, d], :TT)
    mjd_vec = MJDate([51544.5, d], :TT)
    @test jd_vec === jd_d
    @test mjd_vec === mjd_d

    # Conversions preserve type parameter
    @test jdate_to_mjdate(jd_d) isa MJDate{typeof(d)}
    @test mjdate_to_jdate(mjd_d) isa JDate{typeof(d)}
end

@testset "ForwardDiff Timing" begin
    h = 1.0e-6
    base_jd = 2453750.5
    base_frac = 0.5
    base_mjd = 53750.0

    # datevec2jdate w.r.t. seconds and full date vector
    f_dv_sec = s -> begin
        jd, _ = datevec2jdate([2024.0, 5.0, 29.0, 8.0, 40.0, s]; system = :UTC)
        return sum(jd.epoch)
    end
    @test isapprox(ForwardDiff.derivative(f_dv_sec, 30.0), 1.0 / 86400.0; rtol = 1.0e-12)

    dv0 = [2024.0, 5.0, 29.0, 8.0, 40.0, 30.0]
    g_dv = ForwardDiff.gradient(dv -> sum(datevec2jdate(dv; system = :UTC)[1].epoch), dv0)
    @test isapprox(g_dv[3], 1.0; rtol = 1.0e-12)
    @test isapprox(g_dv[4], 1.0 / 24.0; rtol = 1.0e-12)
    @test isapprox(g_dv[5], 1.0 / 1440.0; rtol = 1.0e-12)
    @test isapprox(g_dv[6], 1.0 / 86400.0; rtol = 1.0e-12)

    # jdate2datevec w.r.t. epoch
    for sys in (:UTC, :TT)
        df_jd = ForwardDiff.derivative(
            t -> jdate2datevec(JDate(SA[base_jd, t], sys))[6], base_frac
        )
        df_mjd = ForwardDiff.derivative(
            t -> jdate2datevec(MJDate(SA[base_mjd, t], sys))[6], base_frac
        )
        @test isapprox(df_jd, 86400.0; rtol = 1.0e-10)
        @test isapprox(df_mjd, 86400.0; rtol = 1.0e-10)
    end

    # fixdatevec with Vector and SVector
    dv_over = [2024.0, 5.0, 29.0, 25.0, 40.0, 30.0]
    J_fix_vec = ForwardDiff.jacobian(fixdatevec, dv_over)
    J_fix_sv = ForwardDiff.jacobian(x -> fixdatevec(SVector{6}(x)), dv_over)
    @test J_fix_vec == J_fix_sv
    @test isapprox(J_fix_sv[6, 6], 1.0; atol = 1.0e-12)

    # juliancentury
    @test isapprox(
        ForwardDiff.derivative(t -> juliancentury(JDate(SA[base_jd, t], :TT)), base_frac),
        1.0 / 36525.0;
        rtol = 1.0e-12,
    )

    # convert_jd across systems (including smooth TT -> TDB)
    for target in (:UT1, :TAI, :TT)
        d_conv = ForwardDiff.derivative(
            t -> sum(convert_jd(JDate(SA[base_jd, t], :UTC), target).epoch), base_frac
        )
        @test isapprox(d_conv, 1.0; rtol = 1.0e-12)
    end
    f_tdb = t -> convert_jd(JDate(SA[base_jd, t], :TT), :TDB).epoch[2]
    d_tdb_ad = ForwardDiff.derivative(f_tdb, base_frac)
    d_tdb_fd = (f_tdb(base_frac + h) - f_tdb(base_frac - h)) / (2 * h)
    @test isapprox(d_tdb_ad, d_tdb_fd; rtol = 1.0e-9)

    # gmst (82, 00, 06), gast (94), eqeq94 (JDate & MJDate)
    for model in (82, 00, 06)
        f_gmst = t -> gmst(JDate(SA[base_jd, t], :UT1); model = model)
        d_ad = ForwardDiff.derivative(f_gmst, base_frac)
        d_fd = (f_gmst(base_frac + h) - f_gmst(base_frac - h)) / (2 * h)
        @test isapprox(d_ad, d_fd; rtol = 1.0e-7)
    end

    f_gast = t -> gast(JDate(SA[base_jd, t], :UT1); model = 94)
    @test isapprox(
        ForwardDiff.derivative(f_gast, base_frac),
        (f_gast(base_frac + h) - f_gast(base_frac - h)) / (2 * h);
        rtol = 1.0e-7,
    )

    # eqeq94 on both JDate and MJDate (also regression-tests MJDate conversion)
    f_eq_jd = t -> OrbitPropagationLibrarySOFA.eqeq94(JDate(SA[base_jd, t], :TT))
    f_eq_mjd = t -> OrbitPropagationLibrarySOFA.eqeq94(MJDate(SA[base_mjd, t], :TT))
    d_eq_jd = ForwardDiff.derivative(f_eq_jd, base_frac)
    d_eq_mjd = ForwardDiff.derivative(f_eq_mjd, base_frac)
    d_eq_fd = (f_eq_jd(base_frac + h) - f_eq_jd(base_frac - h)) / (2 * h)
    @test isapprox(d_eq_jd, d_eq_mjd; rtol = 1.0e-12)
    @test isapprox(d_eq_jd, d_eq_fd; rtol = 1.0e-6)
end

@testset "ForwardDiff Coordinates" begin
    h = 1.0e-5
    jd_utc, _ = datevec2jdate([2004.0, 4.0, 6.0, 7.0, 51.0, 28.386009]; system = :UTC)
    jd_ut1 = convert_jd(jd_utc, :UT1)
    jd_tt = convert_jd(jd_utc, :TT)

    pos = SA[-1033.479383, 7901.2952754, 6380.3565958]
    vel = SA[-3.22563652, -2.87245145, 5.531924446]

    # obl, nutationterms, precessionterms w.r.t. epoch
    # Use a 1-day step for obl (smooth century-scale polynomial, avoids float cancellation)
    h_obl = 1.0
    for model in (80, 06)
        f_obl = t -> OrbitPropagationLibrarySOFA.obl(
            JDate(SA[jd_tt.epoch[1], t], :TT); model = model
        )
        @test isapprox(
            ForwardDiff.derivative(f_obl, jd_tt.epoch[2]),
            (f_obl(jd_tt.epoch[2] + h_obl) - f_obl(jd_tt.epoch[2] - h_obl)) / (2 * h_obl);
            rtol = 1.0e-7,
        )
    end

    f_nut = t -> SVector(
        OrbitPropagationLibrarySOFA.nutationterms(JDate(SA[jd_tt.epoch[1], t], :TT))
    )
    @test isapprox(
        ForwardDiff.derivative(f_nut, jd_tt.epoch[2]),
        (f_nut(jd_tt.epoch[2] + h) - f_nut(jd_tt.epoch[2] - h)) / (2 * h);
        rtol = 1.0e-6,
    )

    f_prec = t -> SVector(
        OrbitPropagationLibrarySOFA.precessionterms(JDate(SA[jd_tt.epoch[1], t], :TT))
    )
    @test isapprox(
        ForwardDiff.derivative(f_prec, jd_tt.epoch[2]),
        (f_prec(jd_tt.epoch[2] + h) - f_prec(jd_tt.epoch[2] - h)) / (2 * h);
        rtol = 1.0e-6,
    )

    # Pairwise rotation Jacobians w.r.t. state vector match exact rotation matrices
    @test isapprox(
        ForwardDiff.jacobian(r -> itrf2pef76(SVector{3}(r), jd_utc), pos),
        itrf2pef76_matrix(jd_utc);
        atol = 1.0e-12,
    )
    @test isapprox(
        ForwardDiff.jacobian(r -> pef2itrf76(SVector{3}(r), jd_utc), pos),
        itrf2pef76_matrix(jd_utc)';
        atol = 1.0e-12,
    )
    @test isapprox(
        ForwardDiff.jacobian(r -> pef2tod76(SVector{3}(r), jd_ut1), pos),
        pef2tod76_matrix(jd_ut1);
        atol = 1.0e-12,
    )
    @test isapprox(
        ForwardDiff.jacobian(r -> tod2pef76(SVector{3}(r), jd_ut1), pos),
        pef2tod76_matrix(jd_ut1)';
        atol = 1.0e-12,
    )
    @test isapprox(
        ForwardDiff.jacobian(r -> tod2mod76(SVector{3}(r), jd_tt), pos),
        tod2mod76_matrix(jd_tt);
        atol = 1.0e-12,
    )
    @test isapprox(
        ForwardDiff.jacobian(r -> mod2tod76(SVector{3}(r), jd_tt), pos),
        tod2mod76_matrix(jd_tt)';
        atol = 1.0e-12,
    )
    @test isapprox(
        ForwardDiff.jacobian(r -> mod2j200076(SVector{3}(r), jd_tt), pos),
        mod2j200076_matrix(jd_tt);
        atol = 1.0e-12,
    )
    @test isapprox(
        ForwardDiff.jacobian(r -> j20002mod76(SVector{3}(r), jd_tt), pos),
        mod2j200076_matrix(jd_tt)';
        atol = 1.0e-12,
    )
    @test isapprox(
        ForwardDiff.jacobian(r -> teme2tod(SVector{3}(r), jd_tt), pos),
        teme2tod_matrix(jd_tt);
        atol = 1.0e-12,
    )
    @test isapprox(
        ForwardDiff.jacobian(r -> tod2teme(SVector{3}(r), jd_tt), pos),
        teme2tod_matrix(jd_tt)';
        atol = 1.0e-12,
    )

    # Velocity transforms with mixed Dual / Float64 arguments
    R = pef2tod76_matrix(jd_ut1)
    @test isapprox(
        ForwardDiff.jacobian(v -> pef2tod76_vel(SVector{3}(v), pos, jd_ut1), vel),
        R;
        atol = 1.0e-12,
    )
    @test isapprox(
        ForwardDiff.jacobian(v -> tod2pef76_vel(SVector{3}(v), pos, jd_ut1), vel),
        R';
        atol = 1.0e-12,
    )
    # dv_TOD / dr_PEF = R * [omega]_x (linear in pos, so h = 1.0 is exact up to float roundoff)
    h_pos = 1.0
    J_v_r = ForwardDiff.jacobian(r -> pef2tod76_vel(vel, SVector{3}(r), jd_ut1), pos)
    J_v_r_fd = reduce(
        hcat,
        [
            (
                pef2tod76_vel(vel, pos + h_pos * SVector{3}(i == 1, i == 2, i == 3), jd_ut1) -
                pef2tod76_vel(vel, pos - h_pos * SVector{3}(i == 1, i == 2, i == 3), jd_ut1)
            ) / (2 * h_pos) for i in 1:3
        ],
    )
    @test isapprox(J_v_r, J_v_r_fd; rtol = 1.0e-10)

    # Time derivatives of pairwise transforms
    f_pef2tod_t = t -> pef2tod76(pos, JDate(SA[jd_ut1.epoch[1], t], :UT1))
    @test isapprox(
        ForwardDiff.derivative(f_pef2tod_t, jd_ut1.epoch[2]),
        (f_pef2tod_t(jd_ut1.epoch[2] + h) - f_pef2tod_t(jd_ut1.epoch[2] - h)) / (2 * h);
        rtol = 1.0e-6,
    )
    f_pef2tod_vel_t = t -> pef2tod76_vel(vel, pos, JDate(SA[jd_ut1.epoch[1], t], :UT1))
    @test isapprox(
        ForwardDiff.derivative(f_pef2tod_vel_t, jd_ut1.epoch[2]),
        (
            f_pef2tod_vel_t(jd_ut1.epoch[2] + h) - f_pef2tod_vel_t(jd_ut1.epoch[2] - h)
        ) / (2 * h);
        rtol = 1.0e-6,
    )
end

@testset "ForwardDiff CoordinateConversions" begin
    h = 1.0e-5
    jd_utc, _ = datevec2jdate([2004.0, 4.0, 6.0, 7.0, 51.0, 28.386009]; system = :UTC)
    jd_ut1 = convert_jd(jd_utc, :UT1)
    jd_tt = convert_jd(jd_utc, :TT)

    pos_sv = SA[-1033.479383, 7901.2952754, 6380.3565958]
    vel_sv = SA[-3.22563652, -2.87245145, 5.531924446]
    state_sv = vcat(pos_sv, vel_sv)
    pos_vec = Vector(pos_sv)
    vel_vec = Vector(vel_sv)
    state_vec = Vector(state_sv)

    # Full chain rotation matrix ITRF -> J2000
    Q_itrf2j2k =
        mod2j200076_matrix(jd_tt) *
        tod2mod76_matrix(jd_tt) *
        pef2tod76_matrix(jd_ut1) *
        itrf2pef76_matrix(jd_utc)

    # Return types preserved for Dual inputs
    d_pos_sv = ForwardDiff.Dual.(pos_sv, 1.0)
    d_vel_sv = ForwardDiff.Dual.(vel_sv, 1.0)
    d_state_sv = ForwardDiff.Dual.(state_sv, 1.0)
    @test convert_pos(d_pos_sv, :ITRF, :J2000, jd_utc) isa SVector{3, <:ForwardDiff.Dual}
    @test convert_pos(Vector(d_pos_sv), :ITRF, :J2000, jd_utc) isa Vector{<:ForwardDiff.Dual}
    @test convert_pos(d_pos_sv, :J2000, :J2000, jd_utc) isa SVector{3, <:ForwardDiff.Dual}

    p_out, v_out = convert_posvel(d_pos_sv, d_vel_sv, :ITRF, :J2000, jd_utc)
    @test p_out isa SVector{3, <:ForwardDiff.Dual}
    @test v_out isa SVector{3, <:ForwardDiff.Dual}
    p_vout, v_vout = convert_posvel(Vector(d_pos_sv), Vector(d_vel_sv), :ITRF, :J2000, jd_utc)
    @test p_vout isa Vector{<:ForwardDiff.Dual}
    @test v_vout isa Vector{<:ForwardDiff.Dual}

    @test convert_vel(d_pos_sv, d_vel_sv, :ITRF, :J2000, jd_utc) isa
        SVector{3, <:ForwardDiff.Dual}
    @test convert_state(d_state_sv, :ITRF, :J2000, jd_utc) isa
        SVector{6, <:ForwardDiff.Dual}
    @test convert_state(Vector(d_state_sv), :ITRF, :J2000, jd_utc) isa
        Vector{<:ForwardDiff.Dual}

    # Mixed Dual/Float64 pos and vel in convert_posvel
    p_mix, v_mix = convert_posvel(d_pos_sv, vel_sv, :ITRF, :J2000, jd_utc)
    @test p_mix isa SVector{3, <:ForwardDiff.Dual}
    @test v_mix isa SVector{3, <:ForwardDiff.Dual}

    # State Jacobians: convert_pos and convert_state (SVector & Vector)
    @test isapprox(
        ForwardDiff.jacobian(r -> convert_pos(SVector{3}(r), :ITRF, :J2000, jd_utc), pos_sv),
        Q_itrf2j2k;
        atol = 1.0e-11,
    )
    @test isapprox(
        ForwardDiff.jacobian(r -> convert_pos(r, :ITRF, :J2000, jd_utc), pos_vec),
        Q_itrf2j2k;
        atol = 1.0e-11,
    )
    @test isapprox(
        ForwardDiff.jacobian(r -> convert_pos(SVector{3}(r), :J2000, :ITRF, jd_utc), pos_sv),
        Q_itrf2j2k';
        atol = 1.0e-11,
    )

    # TEME <-> J2000 Jacobian
    Q_teme2j2k =
        mod2j200076_matrix(jd_tt) * tod2mod76_matrix(jd_tt) * teme2tod_matrix(jd_tt)
    @test isapprox(
        ForwardDiff.jacobian(r -> convert_pos(SVector{3}(r), :TEME, :J2000, jd_utc), pos_sv),
        Q_teme2j2k;
        atol = 1.0e-11,
    )
    @test isapprox(
        ForwardDiff.jacobian(r -> convert_pos(SVector{3}(r), :J2000, :TEME, jd_utc), pos_sv),
        Q_teme2j2k';
        atol = 1.0e-11,
    )

    # convert_state Jacobian w.r.t. 6-state (SVector & Vector) vs finite differences
    J_state_sv = ForwardDiff.jacobian(
        x -> convert_state(SVector{6}(x), :ITRF, :J2000, jd_utc), state_sv
    )
    J_state_vec = ForwardDiff.jacobian(
        x -> convert_state(x, :ITRF, :J2000, jd_utc), state_vec
    )
    @test isapprox(J_state_sv, J_state_vec; atol = 1.0e-12)
    @test isapprox(J_state_sv[1:3, 1:3], Q_itrf2j2k; atol = 1.0e-11)
    @test isapprox(J_state_sv[1:3, 4:6], zeros(3, 3); atol = 1.0e-12)
    @test isapprox(J_state_sv[4:6, 4:6], Q_itrf2j2k; atol = 1.0e-11)

    # Float64 state + Dual epoch (time derivative of convert_state)
    f_state_t = t -> convert_state(
        state_sv, :ITRF, :J2000, JDate(SA[jd_utc.epoch[1], t], :UTC)
    )
    d_state_ad = ForwardDiff.derivative(f_state_t, jd_utc.epoch[2])
    d_state_fd = (f_state_t(jd_utc.epoch[2] + h) - f_state_t(jd_utc.epoch[2] - h)) / (2 * h)
    @test isapprox(d_state_ad, d_state_fd; rtol = 1.0e-6)

    # Joint Dual state + Dual epoch (7-element input [pos; vel; frac_day])
    x0 = vcat(state_vec, jd_utc.epoch[2])
    f_joint = x -> convert_state(
        SVector{6}(x[1], x[2], x[3], x[4], x[5], x[6]),
        :ITRF,
        :J2000,
        JDate(SA[jd_utc.epoch[1], x[7]], :UTC),
    )
    J_joint = ForwardDiff.jacobian(f_joint, x0)
    @test isapprox(J_joint[:, 1:6], J_state_sv; atol = 1.0e-11)
    @test isapprox(J_joint[:, 7], d_state_ad; rtol = 1.0e-11)

    # Second-order derivatives (nested Duals)
    f_gmst_2 = t -> gmst(JDate(SA[jd_ut1.epoch[1], t], :UT1); model = 82)
    d2_gmst_ad = ForwardDiff.derivative(
        t -> ForwardDiff.derivative(f_gmst_2, t), jd_ut1.epoch[2]
    )
    d2_gmst_fd = (
        f_gmst_2(jd_ut1.epoch[2] + h) - 2 * f_gmst_2(jd_ut1.epoch[2]) +
        f_gmst_2(jd_ut1.epoch[2] - h)
    ) / h^2
    @test isapprox(d2_gmst_ad, d2_gmst_fd; atol = 1.0e-4)

    f_norm2 = x -> begin
        r_j2k = convert_pos(
            SVector{3}(x[1], x[2], x[3]),
            :ITRF,
            :J2000,
            JDate(SA[jd_utc.epoch[1], x[4]], :UTC),
        )
        return r_j2k[1]
    end
    H_ad = ForwardDiff.hessian(f_norm2, vcat(pos_vec, jd_utc.epoch[2]))
    @test all(isfinite, H_ad)
    @test isapprox(H_ad[1:3, 1:3], zeros(3, 3); atol = 1.0e-12)

    # Type stability (@inferred) with Duals
    d_t = ForwardDiff.Dual(jd_utc.epoch[2], 1.0)
    jd_d = JDate(SA[jd_utc.epoch[1], d_t], :UTC)
    @test @inferred(gmst(jd_d; model = 82)) isa ForwardDiff.Dual
    @test @inferred(convert_pos(d_pos_sv, :ITRF, :J2000, jd_utc)) isa
        SVector{3, <:ForwardDiff.Dual}
    @test @inferred(convert_pos(pos_sv, :ITRF, :J2000, jd_d)) isa
        SVector{3, <:ForwardDiff.Dual}
    @test @inferred(convert_state(d_state_sv, :ITRF, :J2000, jd_utc)) isa
        SVector{6, <:ForwardDiff.Dual}
    @test @inferred(convert_state(state_sv, :ITRF, :J2000, jd_d)) isa
        SVector{6, <:ForwardDiff.Dual}
end
