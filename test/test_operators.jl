# Operator benchmarks OP-001/002/003/005/006 (periodic Fourier) and OP-004
# mixed SBP/Fourier behavior.
# Oracles are closed-form and never call the production operator under test.

using SpectralOperators, Test, LinearAlgebra, Random, Statistics

relL2(a, b) = norm(a .- b) / norm(b)

struct OffsetSbpVector{T,V<:AbstractVector{T}} <: AbstractVector{T}
    data::V
    first_index::Int
end

Base.size(v::OffsetSbpVector) = size(v.data)
Base.axes(v::OffsetSbpVector) = (v.first_index:(v.first_index+length(v.data)-1),)
Base.IndexStyle(::Type{<:OffsetSbpVector}) = IndexLinear()
Base.getindex(v::OffsetSbpVector, i::Int) = v.data[i-v.first_index+1]
Base.setindex!(v::OffsetSbpVector, x, i::Int) = (v.data[i-v.first_index+1] = x)

struct OffsetSbpMatrix{T,V<:AbstractMatrix{T}} <: AbstractMatrix{T}
    data::V
    first_i::Int
    first_j::Int
end

Base.size(A::OffsetSbpMatrix) = size(A.data)
Base.axes(A::OffsetSbpMatrix) =
    (A.first_i:(A.first_i+size(A.data, 1)-1), A.first_j:(A.first_j+size(A.data, 2)-1))
Base.IndexStyle(::Type{<:OffsetSbpMatrix}) = IndexCartesian()
Base.getindex(A::OffsetSbpMatrix, i::Int, j::Int) = A.data[i-A.first_i+1, j-A.first_j+1]
Base.setindex!(A::OffsetSbpMatrix, x, i::Int, j::Int) = (A.data[i-A.first_i+1, j-A.first_j+1] = x)

# Build f = sin(kx x) cos(ky y) cos(kz z) and exact ∂x f on a 2π^D grid (integer modes).
function sincos_field(::Type{T}, n::NTuple{D,Int}, modes::NTuple{D,Int}) where {T,D}
    L = ntuple(_ -> T(2π), D)
    g = FourierGrid(n, L)
    f = Array{T,D}(undef, n)
    dfx = similar(f)
    @inbounds for I in CartesianIndices(f)
        t = Tuple(I)
        x = (t[1] - 1) * g.dx[1]
        val = sin(modes[1] * x)
        dval = modes[1] * cos(modes[1] * x)
        if D >= 2
            y = (t[2] - 1) * g.dx[2]
            val *= cos(modes[2] * y)
            dval *= cos(modes[2] * y)
        end
        if D >= 3
            z = (t[3] - 1) * g.dx[3]
            val *= cos(modes[3] * z)
            dval *= cos(modes[3] * z)
        end
        f[I] = val
        dfx[I] = dval
    end
    return g, f, dfx
end

@testset "OP-001 periodic scalar derivative" begin
    for (T, tol) in ((Float64, 1e-11), (Float32, 1e-5))
        for (n, modes) in (((16,), (3,)), ((16, 16), (3, 2)), ((12, 16, 8), (2, 3, 2)))
            g, f, dfx = sincos_field(T, n, modes)
            out = similar(f)
            deriv!(out, f, g, 1)
            e = relL2(out, dfx)
            @test e < tol
        end
    end
end

@testset "OP-002 div(curl)=0" begin
    Random.seed!(1)
    for T in (Float64, Float32)
        tol = T == Float64 ? 1e-10 : 1e-3
        for n in ((16,), (16, 16), (8, 12, 16))
            D = length(n)
            L = ntuple(_ -> T(2π), D)
            g = FourierGrid(n, L)
            A = ntuple(_ -> randn(T, n...), 3)
            B = ntuple(_ -> similar(first(A)), 3)
            curl!(B, A, g)
            divB = similar(B[1])
            divergence!(divB, B, g)
            kmax = maximum(maximum(abs, g.kvec[d]) for d = 1:D)
            resid = norm(divB) / (kmax * norm(B[1]) + eps(T))
            @test resid < tol
        end
    end
end

@testset "closed-form 3D curl oracle" begin
    T = Float64
    n = (16, 16, 16)
    g = FourierGrid(n, ntuple(_ -> T(2π), 3))
    A = ntuple(_ -> zeros(T, n...), 3)
    exact = ntuple(_ -> zeros(T, n...), 3)
    @inbounds for I in CartesianIndices(A[1])
        i, j, k = Tuple(I)
        x = (i - 1) * g.dx[1]
        y = (j - 1) * g.dx[2]
        z = (k - 1) * g.dx[3]
        A[1][I] = sin(y)
        A[2][I] = sin(z)
        A[3][I] = sin(x)
        exact[1][I] = -cos(z)
        exact[2][I] = -cos(x)
        exact[3][I] = -cos(y)
    end
    out = ntuple(_ -> similar(A[1]), 3)
    curl!(out, A, g)
    for c = 1:3
        @test norm(out[c] .- exact[c]) / norm(exact[c]) < 1e-11
    end
end

@testset "closed-form reduced curl oracles" begin
    T = Float64

    n1 = (16,)
    g1 = FourierGrid(n1, (T(2π),))
    A1 = ntuple(_ -> zeros(T, n1...), 3)
    exact1 = ntuple(_ -> zeros(T, n1...), 3)
    @inbounds for I in CartesianIndices(A1[1])
        i = Tuple(I)[1]
        x = (i - 1) * g1.dx[1]
        A1[2][I] = sin(2x)
        A1[3][I] = cos(3x)
        exact1[2][I] = 3sin(3x)
        exact1[3][I] = 2cos(2x)
    end
    out1 = ntuple(_ -> similar(A1[1]), 3)
    curl!(out1, A1, g1)
    for c = 1:3
        @test norm(out1[c] .- exact1[c]) / (norm(exact1[c]) + eps(T)) < 1e-11
    end

    n2 = (16, 16)
    g2 = FourierGrid(n2, (T(2π), T(2π)))
    A2 = ntuple(_ -> zeros(T, n2...), 3)
    exact2 = ntuple(_ -> zeros(T, n2...), 3)
    @inbounds for I in CartesianIndices(A2[1])
        i, j = Tuple(I)
        x = (i - 1) * g2.dx[1]
        y = (j - 1) * g2.dx[2]
        A2[1][I] = sin(y)
        A2[2][I] = cos(x)
        A2[3][I] = sin(x) + cos(y)
        exact2[1][I] = -sin(y)
        exact2[2][I] = -cos(x)
        exact2[3][I] = -sin(x) - cos(y)
    end
    out2 = ntuple(_ -> similar(A2[1]), 3)
    curl!(out2, A2, g2)
    for c = 1:3
        @test norm(out2[c] .- exact2[c]) / norm(exact2[c]) < 1e-11
    end
end

@testset "OP-003 divergence-free projection" begin
    Random.seed!(2)
    for T in (Float64, Float32)
        tol = T == Float64 ? 1e-10 : 1e-3
        for n in ((16,), (16, 16), (8, 12, 16))
            D = length(n)
            L = ntuple(_ -> T(2π), D)
            g = FourierGrid(n, L)
            # transverse part (already divergence-free) + uniform background
            A = ntuple(_ -> randn(T, n...), 3)
            Btrans = ntuple(_ -> similar(first(A)), 3)
            curl!(Btrans, A, g)
            bg = (T(0.7), T(-0.3), T(1.1))
            target = ntuple(c -> Btrans[c] .+ bg[c], 3)
            # add a longitudinal (gradient) part that projection must remove
            φ = randn(T, n...)
            gradφ = ntuple(_ -> similar(φ), D)
            gradient!(gradφ, φ, g)
            B = ntuple(c -> copy(target[c]), 3)
            for c = 1:D
                B[c] .+= gradφ[c]
            end
            project_divfree!(B, g)
            # longitudinal removed → recover transverse + background
            err = norm(B[1] .- target[1]) + norm(B[2] .- target[2]) + norm(B[3] .- target[3])
            scale = norm(target[1]) + norm(target[2]) + norm(target[3])
            @test err / scale < tol
            # result is divergence-free
            divB = similar(B[1])
            divergence!(divB, B, g)
            kmax = maximum(maximum(abs, g.kvec[d]) for d = 1:D)
            @test norm(divB) / (kmax * scale + eps(T)) < tol
            # k=0 mean preserved on every component
            for c = 1:3
                @test isapprox(mean(B[c]), bg[c]; atol = (T == Float64 ? 1e-10 : 1e-3))
            end
        end
    end
end

@testset "OP-005 discrete integration by parts" begin
    Random.seed!(3)
    for T in (Float64, Float32)
        tol = T == Float64 ? 1e-10 : 1e-4
        for n in ((16,), (16, 16), (8, 12, 16))
            D = length(n)
            L = ntuple(_ -> T(2π), D)
            g = FourierGrid(n, L)
            f = randn(T, n...)
            h = randn(T, n...)
            for j = 1:D
                lhs = dot(f, deriv(h, g, j))
                rhs = -dot(deriv(f, g, j), h)
                @test abs(lhs - rhs) / (abs(lhs) + abs(rhs) + eps(T)) < tol
            end
        end
    end
end

@testset "OP-006 Nyquist handling" begin
    for T in (Float64, Float32)
        n = (16,)
        g = FourierGrid(n, (T(2π),))
        # pure Nyquist mode cos(N/2 · 2π x / L) = (-1)^i : unrepresentable derivative → 0
        f = T[(-1.0)^(i - 1) for i = 1:n[1]]
        out = deriv!(similar(f), f, g, 1)
        @test maximum(abs, out) < (T == Float64 ? 1e-10 : 1e-4)
        # real input → real output (deriv! returns a real array by construction)
        @test eltype(out) == T
        # a resolved mode is still differentiated correctly
        g2, fr, dfx = sincos_field(T, n, (3,))
        @test relL2(deriv(fr, g2, 1), dfx) < (T == Float64 ? 1e-11 : 1e-5)
    end
end

@testset "mixed SBP/Fourier operator" begin
    T = Float64
    n = 17
    Lx = T(2)
    s = SBP1D(n, Lx)
    x = range(zero(T), Lx; length = n)

    f = collect(sin.(π .* x ./ Lx))
    exact = collect((π / Lx) .* cos.(π .* x ./ Lx))
    out = similar(f)
    sbp_deriv!(out, f, s)
    @test norm(out[2:(end-1)] .- exact[2:(end-1)]) / norm(exact[2:(end-1)]) < 2e-2

    u = collect(cos.(2π .* x ./ Lx))
    v = collect(sin.(π .* x ./ Lx))
    Du = sbp_deriv(u, s)
    Dv = sbp_deriv(v, s)
    lhs = dot(u .* s.H, Dv) + dot(Du .* s.H, v)
    rhs = u[end] * v[end] - u[1] * v[1]
    @test isapprox(lhs, rhs; atol = 100eps(T), rtol = 100eps(T))

    f2 = repeat(f, 1, 3)
    out2 = similar(f2)
    sbp_deriv_x!(out2, f2, s)
    @test out2[:, 1] ≈ out
    @test out2[:, 2] ≈ out

    ny = 24
    Ly = T(2π)
    y = range(zero(T), Ly; length = ny + 1)[1:(end-1)]
    fy = repeat(reshape(collect(sin.(3 .* y)), 1, ny), 4, 1)
    dy = similar(fy)
    fourier_deriv_y!(dy, fy, Ly)
    @test norm(dy .- repeat(reshape(collect(3 .* cos.(3 .* y)), 1, ny), 4, 1)) / norm(dy) < 1e-12
end

@testset "mixed Fourier-y accepts Real lengths" begin
    T = Float32
    ny = 24
    Ly = 2π
    y = T.(range(0.0, Ly; length = ny + 1)[1:(end-1)])
    fy = repeat(reshape(sin.(T(3) .* y), 1, ny), 4, 1)
    exact = repeat(reshape(T(3) .* cos.(T(3) .* y), 1, ny), 4, 1)

    dy = similar(fy)
    fourier_deriv_y!(dy, fy, Ly)
    @test eltype(dy) === T
    @test norm(dy .- exact) / norm(exact) < 1e-5

    work = FourierDerivYWorkspace(fy, Ly)
    fill!(dy, zero(T))
    fourier_deriv_y!(dy, fy, work)
    @test work.Ly isa T
    @test norm(dy .- exact) / norm(exact) < 1e-5
end

@testset "defensive shape and alias checks" begin
    T = Float64
    g = FourierGrid((8, 8), (T(2π), T(2π)))
    f = randn(T, g.n...)
    out = similar(f)

    @test_throws ArgumentError FourierGrid((0,), (T(1),))
    @test_throws ArgumentError FourierGrid((8,), (zero(T),))
    @test_throws ArgumentError FourierGrid((8,), (T(Inf),))
    @test_throws ArgumentError FourierGrid((8,), (T(NaN),))
    @test_throws ArgumentError FourierGrid((8,), (Float16(1),))
    @test_throws ArgumentError FourierGrid((8,), (BigFloat(1),))
    @test_throws ArgumentError FourierGrid((4,), (Float32(1e-38),))
    @test_throws DimensionMismatch FourierGrid((8, 8), (T(1),))
    @test_throws DimensionMismatch FourierGrid((8,), (T(1), T(1)))
    tiny_singleton = FourierGrid((1,), (nextfloat(0.0f0),))
    @test tiny_singleton.dx == (nextfloat(0.0f0),)
    @test tiny_singleton.kfull == (Float32[0],)
    @test deriv(ones(Float32, 1), tiny_singleton, 1) == Float32[0]
    @test_throws ArgumentError deriv!(out, f, g, 3)
    @test_throws DimensionMismatch deriv!(zeros(T, 7, 8), f, g, 1)
    @test_throws DimensionMismatch gradient!((zeros(T, 7, 8), similar(f)), f, g)
    @test_throws ArgumentError gradient!((out, out), f, g)
    @test_throws ArgumentError divergence!(similar(f), (f,), g)
    @test_throws ArgumentError divergence!(similar(f), (randn(Float32, g.n...), f), g)
    @test_throws DimensionMismatch laplacian!(zeros(T, 7, 8), f, g)

    offset_f = OffsetSbpMatrix(copy(f), 0, 1)
    offset_out = OffsetSbpMatrix(similar(f), 0, 1)
    @test_throws DimensionMismatch deriv!(out, offset_f, g, 1)
    @test_throws DimensionMismatch deriv!(offset_out, f, g, 1)
    @test_throws DimensionMismatch gradient!((offset_out, similar(f)), f, g)
    @test_throws DimensionMismatch gradient!((similar(f), similar(f)), offset_f, g)
    @test_throws DimensionMismatch divergence!(offset_out, (f, f), g)
    @test_throws DimensionMismatch divergence!(similar(f), (offset_f, f), g)
    @test_throws DimensionMismatch laplacian!(similar(f), offset_f, g)
    @test_throws DimensionMismatch laplacian!(offset_out, f, g)
    @test_throws DimensionMismatch exp_filter!(offset_f, g)
    @test_throws DimensionMismatch dealias_two_thirds!(offset_f, g)

    A = ntuple(_ -> randn(T, g.n...), 3)
    B = ntuple(_ -> similar(f), 3)
    curl!(B, A, g)
    @test_throws ArgumentError curl!(A, A, g)
    @test_throws ArgumentError curl!((B[1], B[1], B[3]), A, g)
    @test_throws DimensionMismatch curl!((zeros(T, 7, 8), B[2], B[3]), A, g)
    @test_throws DimensionMismatch curl!((offset_out, B[2], B[3]), A, g)
    @test_throws DimensionMismatch curl!(B, (offset_f, A[2], A[3]), g)

    P = ntuple(_ -> randn(T, g.n...), 3)
    project_divfree!(P, g)
    @test_throws ArgumentError project_divfree!((P[1], P[1], P[3]), g)
    @test_throws DimensionMismatch project_divfree!((zeros(T, 7, 8), P[2], P[3]), g)
    @test_throws DimensionMismatch project_divfree!((offset_f, P[2], P[3]), g)
    g4 = FourierGrid((4, 4, 4, 4), ntuple(_ -> T(1), 4))
    A4 = ntuple(_ -> zeros(T, g4.n...), 3)
    B4 = ntuple(_ -> zeros(T, g4.n...), 3)
    @test_throws ArgumentError curl!(B4, A4, g4)
    @test_throws ArgumentError project_divfree!(B4, g4)

    @test_throws ArgumentError SBP1D(2, T(1))
    @test_throws ArgumentError SBP1D(4, zero(T))
    @test_throws ArgumentError SBP1D(4, -one(T))
    @test_throws ArgumentError SBP1D(4, T(Inf))
    @test_throws ArgumentError SBP1D(4, T(NaN))
    @test_throws ArgumentError SBP1D(3, nextfloat(0.0f0))
    s = SBP1D(4, T(1))
    @test_throws DimensionMismatch sbp_deriv!(zeros(T, 3), zeros(T, 4), s)
    @test_throws DimensionMismatch sbp_deriv!(zeros(T, 4), zeros(T, 3), s)
    v = zeros(T, 4)
    @test_throws ArgumentError sbp_deriv!(v, v, s)
    offset_v = OffsetSbpVector(zeros(T, 4), -2)
    @test_throws DimensionMismatch sbp_deriv!(zeros(T, 4), offset_v, s)
    @test_throws DimensionMismatch sbp_deriv!(offset_v, zeros(T, 4), s)
    @test_throws DimensionMismatch sbp_deriv_x!(zeros(T, 3, 2), zeros(T, 4, 2), s)
    @test_throws DimensionMismatch sbp_deriv_x!(zeros(T, 4, 2), zeros(T, 3, 2), s)
    m = zeros(T, 4, 2)
    @test_throws ArgumentError sbp_deriv_x!(m, m, s)
    offset_m = OffsetSbpMatrix(zeros(T, 4, 2), -1, 1)
    @test_throws DimensionMismatch sbp_deriv_x!(zeros(T, 4, 2), offset_m, s)
    @test_throws DimensionMismatch sbp_deriv_x!(offset_m, zeros(T, 4, 2), s)
    offset_cols = OffsetSbpMatrix(zeros(T, 4, 2), 1, 0)
    @test_throws DimensionMismatch sbp_deriv_x!(zeros(T, 4, 2), offset_cols, s)
    @test_throws ArgumentError fourier_deriv_y!(zeros(T, 4, 2), zeros(T, 4, 2), zero(T))
    @test_throws DimensionMismatch fourier_deriv_y!(zeros(T, 4, 1), zeros(T, 4, 2), T(1))
    @test_throws ArgumentError FourierDerivYWorkspace(0, 2, T(1))
    @test_throws ArgumentError FourierDerivYWorkspace(2, 0, T(1))
    @test_throws ArgumentError FourierDerivYWorkspace(2, 2, zero(T))
    @test_throws ArgumentError FourierDerivYWorkspace(2, 2, Float16(1))
    @test_throws ArgumentError FourierDerivYWorkspace(2, 2, BigFloat(1))
    @test_throws ArgumentError FourierDerivYWorkspace(2, 4, Float32(1e-38))
    tiny_y = FourierDerivYWorkspace(2, 1, nextfloat(0.0f0))
    @test tiny_y.ky == Float32[0]
    wy = FourierDerivYWorkspace(4, 2, T(1))
    @test_throws DimensionMismatch fourier_deriv_y!(zeros(T, 4, 2), zeros(T, 3, 2), wy)
    @test_throws DimensionMismatch fourier_deriv_y!(zeros(T, 4, 1), zeros(T, 4, 2), wy)

    sw = BinomialSmoothWorkspace(g)
    @test_throws ArgumentError binomial_smooth!(copy(f), g, sw; passes = -1)
    @test_throws DimensionMismatch binomial_smooth!(zeros(T, 7, 8), g, sw; passes = 1)
    @test_throws DimensionMismatch binomial_smooth!(
        copy(f),
        g,
        BinomialSmoothWorkspace{T}(zeros(T, 1));
        passes = 1,
    )

    aliased_field = collect(T, 1:8)
    aliased_original = copy(aliased_field)
    g1 = FourierGrid((8,), (T(2π),))
    aliased_work = BinomialSmoothWorkspace{T}(aliased_field)
    @test_throws ArgumentError binomial_smooth!(aliased_field, g1, aliased_work; passes = 1)
    @test aliased_field == aliased_original
end

@testset "project_divfree! uses derivative-resolved Nyquist convention" begin
    T = Float64
    g = FourierGrid((8,), (T(2π),))
    nyquist = T[(-1)^(i - 1) for i = 1:8]
    B = (copy(nyquist), zeros(T, 8), zeros(T, 8))
    project_divfree!(B, g)
    @test B[1] == nyquist
    divB = similar(B[1])
    divergence!(divB, B, g)
    @test maximum(abs, divB) < 10eps(T)
end

@testset "dimensionless spectral operations remain stable at extreme Float32 scales" begin
    field = Float32[1, 0, -1, 0] # pure resolved m=±1 mode
    filtered_reference = copy(field)
    exp_filter!(filtered_reference, FourierGrid((4,), (1.0f0,)))

    for L in (1.0f38, 1.0f-37)
        g = FourierGrid((4,), (L,))

        B = (copy(field), zeros(Float32, 4), zeros(Float32, 4))
        project_divfree!(B, g)
        @test maximum(abs, B[1]) <= 8eps(Float32)

        filtered = copy(field)
        exp_filter!(filtered, g)
        @test all(isfinite, filtered)
        @test filtered ≈ filtered_reference rtol = 8eps(Float32)

        lap = fill(7.0f0, 4)
        if L < one(Float32)
            @test_throws ArgumentError laplacian!(lap, zeros(Float32, 4), g)
            @test lap == fill(7.0f0, 4) # rejected before output mutation
        else
            laplacian!(lap, zeros(Float32, 4), g)
            @test all(iszero, lap)
        end
    end
end

@testset "extreme-scale spectral amplitudes remain representable" begin
    # Although k^2 underflows in Float32, the Laplacian remains normal and
    # representable when the coefficient is scaled before the second product.
    L = 1.0f38
    amplitude = 1.0f38
    g = FourierGrid((4,), (L,))
    f = Float32[amplitude, 0, -amplitude, 0]
    out = similar(f)
    laplacian!(out, f, g)
    expected_peak = setprecision(256) do
        k = 2 * big(pi) / BigFloat(L)
        Float32(-(k * k) * BigFloat(amplitude))
    end
    @test !iszero(expected_peak)
    @test isapprox(out, Float32[expected_peak, 0, -expected_peak, 0]; rtol = 2eps(Float32))

    # This field is parallel to k=(1,1).  Each Fourier coefficient is finite,
    # but their unscaled projection dot product exceeds floatmax(Float64).
    n = (3, 3)
    gp = FourierGrid(n, (2π, 2π))
    high = 2.5e307
    parallel = [high * cos(2π * ((i - 1) + (j - 1)) / 3) for i = 1:3, j = 1:3]
    B = (copy(parallel), copy(parallel), zeros(n))
    project_divfree!(B, gp)
    @test all(all(isfinite, component) for component in B)
    @test maximum(abs, B[1]) / high <= 32eps(Float64)
    @test maximum(abs, B[2]) / high <= 32eps(Float64)
end

@testset "FFT-backed operators scale finite high-amplitude inputs" begin
    for (T, high) in ((Float64, 1.0e308), (Float32, 1.0f38))
        N = 16
        g = FourierGrid((N,), (T(2π),))
        uniform = fill(T(high), N)
        out = similar(uniform)
        tolerance = T(64) * eps(T)

        deriv!(out, uniform, g, 1)
        @test all(isfinite, out)
        @test maximum(abs, out) / high <= tolerance

        gradient!((out,), uniform, g)
        @test all(isfinite, out)
        @test maximum(abs, out) / high <= tolerance

        divergence!(out, (uniform,), g)
        @test all(isfinite, out)
        @test maximum(abs, out) / high <= tolerance

        curl_out = ntuple(_ -> similar(uniform), 3)
        curl!(curl_out, (uniform, uniform, uniform), g)
        @test all(all(isfinite, component) for component in curl_out)
        @test maximum(maximum(abs, component) for component in curl_out) / high <= tolerance

        laplacian!(out, uniform, g)
        @test all(isfinite, out)
        @test maximum(abs, out) / high <= tolerance

        projected = (copy(uniform), copy(uniform), copy(uniform))
        project_divfree!(projected, g)
        @test all(all(isfinite, component) for component in projected)
        @test all(isapprox(projected[c], uniform; rtol = tolerance) for c = 1:3)

        filtered = copy(uniform)
        exp_filter!(filtered, g)
        @test all(isfinite, filtered)
        @test isapprox(filtered, uniform; rtol = tolerance)

        dealiased = copy(uniform)
        dealias_two_thirds!(dealiased, g)
        @test all(isfinite, dealiased)
        @test isapprox(dealiased, uniform; rtol = tolerance)

        transverse = fill(T(high), 2, N)
        transverse_out = similar(transverse)
        transverse_work = FourierDerivYWorkspace(transverse, T(2π))
        fourier_deriv_y!(transverse_out, transverse, transverse_work)
        @test all(isfinite, transverse_out)
        @test maximum(abs, transverse_out) / high <= tolerance
    end

    g = FourierGrid((8,), (2π,))
    poisoned = zeros(8)
    poisoned[1] = Inf
    sentinel = fill(7.0, 8)
    @test_throws ArgumentError deriv!(sentinel, poisoned, g, 1)
    @test sentinel == fill(7.0, 8)
    @test_throws ArgumentError exp_filter!(poisoned, g)
    @test isinf(poisoned[1])

    # The forward transform is representable here, but the k and k^2 spectral
    # products are not unless the input scale includes the operator gain.
    N = 16
    k = 100.0
    L = 2π / k
    x = (0:(N-1)) .* (L / N)
    gk = FourierGrid((N,), (L,))
    first_amplitude = 1e306
    ffirst = first_amplitude .* sin.(k .* x)
    first = similar(ffirst)
    deriv!(first, ffirst, gk, 1)
    @test all(isfinite, first)
    @test isapprox(first, (first_amplitude * k) .* cos.(k .* x); rtol = 64eps())

    second_amplitude = 1e304
    fsecond = second_amplitude .* sin.(k .* x)
    second = similar(fsecond)
    laplacian!(second, fsecond, gk)
    @test all(isfinite, second)
    @test isapprox(second, -(second_amplitude * k^2) .* sin.(k .* x); rtol = 128eps())

    # A common vector scale must not silently erase a nonzero component whose
    # dynamic range cannot be represented after scaling.
    gtiny = FourierGrid((4, 1), (2π, 1.0))
    tiny = nextfloat(0.0)
    mixed = (fill(1e308, 4, 1), reshape([tiny, 0.0, -tiny, 0.0], 4, 1), zeros(4, 1))
    mixed_before = copy.(mixed)
    @test_throws ArgumentError project_divfree!(mixed, gtiny)
    @test mixed == mixed_before
end

@testset "D1 curl scale uses active components and retains validation" begin
    for (T, ek, ebig, esmall) in ((Float32, 60, 120, -100), (Float64, 500, 1000, -800))
        g = FourierGrid((4,), (ldexp(T(2π), -ek),))
        k = ldexp(one(T), ek)
        @test g.kvec[1][2] == k
        large, small = ldexp(one(T), ebig), ldexp(one(T), esmall)
        A = (large .* T[1, -1, 1, -1], zeros(T, 4), small .* T[0, 1, 0, -1])
        before = copy.(A)
        @test all(all(isfinite, component) for component in A)
        @test all(all(x -> iszero(x) || abs(x) >= floatmin(T), component) for component in A)
        # Admission controls use the unchanged scale helper, not an FFT oracle.
        old_scale = SpectralOperators._fft_input_scale(A, 3, g, k)
        active_scale = SpectralOperators._fft_input_scale((A[2], A[3]), 2, g, k)
        @test old_scale > one(T) && isone(active_scale)
        @test iszero(small / old_scale)
        out = ntuple(_ -> zeros(T, 4), 3)
        @test curl!(out, A, g) === out
        # Independent quarter-wave derivative: -D_x A3, normal in both widths.
        amplitude = ldexp(one(T), esmall + ek)
        @test amplitude >= floatmin(T)
        expected = -amplitude .* T[1, 0, -1, 0]
        @test maximum(abs, out[2]) >= amplitude / T(2)
        @test maximum(abs, out[2] .- expected) <= T(64) * eps(T) * amplitude
        @test all(iszero, out[1]) && all(iszero, out[3])
        control = ntuple(_ -> zeros(T, 4), 3)
        curl!(control, (zeros(T, 4), A[2], A[3]), g)
        @test out == control
        @test A == before
        for bad in (T(NaN), T(Inf), -T(Inf))
            poisoned = (fill(bad, 4), A[2], A[3])
            input_before = copy.(poisoned)
            sentinel = ntuple(_ -> fill(T(7), 4), 3)
            @test_throws ArgumentError curl!(sentinel, poisoned, g)
            @test all(all(==(T(7)), component) for component in sentinel)
            @test isequal(poisoned, input_before)
        end
        @test_throws ArgumentError curl!((A[1], control[2], control[3]), A, g)
        # A huge *active component* still selects the common scale and must
        # reject lost tiny active input, even when its own derivative is zero.
        active_wide = (zeros(T, 4), fill(large, 4), A[3])
        @test_throws ArgumentError curl!(out, active_wide, g)
    end
end

@testset "project_divfree! preserves absent-axis components" begin
    Random.seed!(4)
    for T in (Float64, Float32)
        g1 = FourierGrid((16,), (T(2π),))
        B1 = ntuple(_ -> randn(T, g1.n...), 3)
        B1y = copy(B1[2])
        B1z = copy(B1[3])
        project_divfree!(B1, g1)
        @test B1[2] == B1y
        @test B1[3] == B1z

        g2 = FourierGrid((16, 16), (T(2π), T(2π)))
        B2 = ntuple(_ -> randn(T, g2.n...), 3)
        B2z = copy(B2[3])
        project_divfree!(B2, g2)
        @test B2[3] == B2z

        divB = similar(B2[1])
        divergence!(divB, B2, g2)
        scale = maximum(abs, B2[1]) + maximum(abs, B2[2]) + eps(T)
        @test maximum(abs, divB) / scale < (T == Float64 ? 1e-10 : 1e-3)
    end
end

@testset "binomial smoothing, $T" for T in (Float32, Float64)
    # One pass spreads a unit as (1, 2, 1)/4 along each axis, two passes as (1, 4, 6, 4, 1)/16.
    g = FourierGrid((6, 8), (T(1), T(2)))
    spread(n, weights) = T[get(weights, 1 + min(i, n - i), 0) for i = 0:(n-1)]
    for (passes, weights) in ((0, (1,)), (1, (1 / 2, 1 / 4)), (2, (3 / 8, 1 / 4, 1 / 16)))
        f = zeros(T, g.n)
        f[1, 1] = 1
        @test binomial_smooth!(f, g; passes) === f
        @test f == spread(6, weights) * spread(8, weights)'
    end
    # A uniform field stays, a wave of three cells keeps a quarter and one of two cells vanishes.
    dx = T(1 / 4)
    for (angle, factor) in ((0, 1), (2T(π) / 3, 1 / 4), (T(π), 0)), passes = 1:3
        @test smoothing_transfer(angle / dx, dx; passes) ≈ factor^passes atol = 4eps(T)
    end
    @test smoothing_transfer(T(1), dx; passes = 0) == 1
    @test_throws ArgumentError smoothing_transfer(T(1), dx; passes = -1)
    @test_throws ArgumentError binomial_smooth!(zeros(T, g.n), g; passes = -1)
    @test_throws DimensionMismatch binomial_smooth!(zeros(T, 8, 6), g)
end

@testset "binomial smoothing N=2 periodic stencil" begin
    T = Float64
    g = FourierGrid((2,), (T(2π),))
    f = T[1, -1]
    binomial_smooth!(f, g, BinomialSmoothWorkspace(g); passes = 1)
    @test maximum(abs, f) < 10eps(T)
end

@testset "serial FFT storage roles reject before mutation" begin
    reject_unchanged = function (call, fields, g)
        storage = (fields..., g.cbuf, g.tbuf, g.abuf, g.sbuf, g.midx..., g.kfull..., g.ik..., g.kvec...)
        before = copy.(storage)
        @test_throws ArgumentError call()
        @test isequal(storage, before)
    end
    for T in (Float32, Float64)
        for D = 1:3
            g = FourierGrid(ntuple(_ -> 4, D), ntuple(_ -> T(2π), D))
            realview = buffer -> reshape(view(reinterpret(T, vec(buffer)), 1:length(g.cbuf)), g.n)
            f, out = ones(T, g.n), zeros(T, g.n)
            grad = ntuple(_ -> zeros(T, g.n), D)
            A = ntuple(_ -> ones(T, g.n), 3)
            B = ntuple(_ -> zeros(T, g.n), 3)
            for buffer in (g.cbuf, g.tbuf)
                bad = realview(buffer)
                reject_unchanged(() -> deriv!(out, bad, g, 1), (out, bad), g)
                reject_unchanged(() -> deriv!(bad, f, g, 1), (bad, f), g)
                reject_unchanged(() -> gradient!(grad, bad, g), (grad..., bad), g)
                early = ntuple(j -> j == 1 ? bad : grad[j], D)
                reject_unchanged(() -> gradient!(early, f, g), (early..., f), g)
            end
            for buffer in (g.cbuf, g.abuf)
                bad = realview(buffer)
                pending = ntuple(j -> j == D ? bad : f, D)
                reject_unchanged(() -> divergence!(out, pending, g), (out, pending...), g)
                reject_unchanged(() -> divergence!(bad, ntuple(_ -> f, D), g), (bad, f), g)
            end
            scratch = if D == 1
                (g.cbuf, g.abuf)
            elseif D == 2
                (g.cbuf, g.tbuf, g.abuf)
            else
                (g.cbuf, g.tbuf, g.abuf, g.sbuf)
            end
            for buffer in scratch
                bad = realview(buffer)
                pending = (A[1], A[2], bad)
                reject_unchanged(() -> curl!(B, pending, g), (B..., pending...), g)
                if D == 1
                    inactive = (bad, A[2], A[3])
                    reject_unchanged(() -> curl!(B, inactive, g), (B..., inactive...), g)
                end
                early = (bad, B[2], B[3])
                reject_unchanged(() -> curl!(early, A, g), (early..., A...), g)
            end
            for buffer in ntuple(j -> (g.cbuf, g.tbuf, g.abuf)[j], D)
                # Component 3 is unchanged in D1/2, but must survive scratch writes.
                field = (copy(f), copy(f), realview(buffer))
                reject_unchanged(() -> project_divfree!(field, g), field, g)
            end
        end
        g = FourierGrid((4,), (T(2π),))
        realview = buffer -> view(reinterpret(T, buffer), 1:4)
        bad, f, out = realview(g.cbuf), ones(T, 4), zeros(T, 4)
        reject_unchanged(() -> laplacian!(out, bad, g), (out, bad), g)
        reject_unchanged(() -> laplacian!(bad, f, g), (bad, f), g)
        reject_unchanged(() -> nyquist_channel!(out, bad, g, 1), (out, bad), g)
        reject_unchanged(() -> nyquist_channel!(bad, f, g, 1), (bad, f), g)
        reject_unchanged(() -> exp_filter!(bad, g), (bad,), g)
        reject_unchanged(() -> dealias_two_thirds!(bad, g), (bad,), g)
        for metadata in (g.midx, g.kfull, g.ik, g.kvec)
            badout = realview(metadata[1])
            reject_unchanged(() -> laplacian!(badout, f, g), (badout, f), g)
        end
        odd = FourierGrid((5,), (T(2π),))
        oddout = odd.kfull[1]
        reject_unchanged(() -> nyquist_channel!(oddout, ones(T, 5), odd, 1), (oddout,), odd)
    end
end

@testset "serial FFT storage roles preserve supported sharing" begin
    for T in (Float32, Float64)
        g = FourierGrid((4,), (T(2π),))
        wave, slope = T[0, 1, 0, -1], T[1, 0, -1, 0]
        # Partial scalar input/output overlap is safe after the input copy.
        backing = vcat(wave, zero(T))
        input, output = view(backing, 1:4), view(backing, 2:5)
        deriv!(output, input, g, 1)
        @test output ≈ slope rtol = 64eps(T) atol = 64eps(T)
        same = copy(wave)
        laplacian!(same, same, g)
        @test same ≈ -wave rtol = 64eps(T) atol = 64eps(T)
        nyquist = T[1, -1, 1, -1]
        nyquist_channel!(nyquist, nyquist, g, 1)
        @test nyquist ≈ T(2) .* T[1, -1, 1, -1] rtol = 64eps(T)
        # Neither of these buffers is mutated by deriv!.
        unused_input = view(reinterpret(T, g.abuf), 1:4)
        unused_output = view(reinterpret(T, g.sbuf), 1:4)
        unused_input .= wave
        deriv!(unused_output, unused_input, g, 1)
        @test unused_output ≈ slope rtol = 64eps(T) atol = 64eps(T)
        transverse = view(reinterpret(T, g.tbuf), 1:4)
        transverse .= wave
        curled = (unused_output, zeros(T, 4), zeros(T, 4))
        curl!(curled, (ones(T, 4), transverse, zeros(T, 4)), g)
        @test all(iszero, curled[1]) && all(iszero, curled[2])
        @test curled[3] ≈ slope rtol = 64eps(T) atol = 64eps(T)
        # Readonly metadata inputs and unused divergence extras are permitted.
        metadata_before = copy(g.kfull[1])
        expected = deriv(copy(metadata_before), g, 1)
        deriv!(output, g.kfull[1], g, 1)
        @test output == expected && g.kfull[1] == metadata_before
        divergence!(output, (wave, view(reinterpret(T, g.cbuf), 1:4)), g)
        @test output ≈ slope rtol = 64eps(T) atol = 64eps(T)
        absent = (copy(wave), g.kfull[1], unused_input)
        absent_before = (copy(absent[2]), copy(absent[3]))
        project_divfree!(absent, g)
        @test (absent[2], absent[3]) == absent_before
        odd = FourierGrid((5,), (T(2π),))
        oddfield = view(reinterpret(T, odd.cbuf), 1:5)
        oddfield .= one(T)
        nyquist_channel!(oddfield, oddfield, odd, 1)
        @test all(iszero, oddfield)
        g2 = FourierGrid((4, 4), (T(2π), T(2π)))
        field = repeat(reshape(wave, 4, 1), 1, 4)
        expected2 = repeat(reshape(slope, 4, 1), 1, 4)
        grad = (field, zeros(T, 4, 4))
        gradient!(grad, field, g2)
        @test grad[1] ≈ expected2 rtol = 64eps(T) atol = 64eps(T)
        @test all(iszero, grad[2])
        field .= repeat(reshape(wave, 4, 1), 1, 4)
        divergence!(field, (field, field), g2)
        @test field ≈ expected2 rtol = 64eps(T) atol = 64eps(T)
        exp_filter!(field, g2)
        dealias_two_thirds!(field, g2)
        @test all(isfinite, field)
    end
end

@testset "operators allocate nothing in steady state" begin
    T = Float64
    n = (16, 16, 16)
    g = FourierGrid(n, ntuple(_ -> T(2π), 3))
    f = randn(T, n...)
    out = similar(f)
    grad = ntuple(_ -> similar(f), 3)
    A = ntuple(_ -> randn(T, n...), 3)
    B = ntuple(_ -> similar(f), 3)
    divB = similar(f)
    lap = similar(f)
    filt = copy(f)
    smooth = copy(f)
    smooth_work = BinomialSmoothWorkspace(g)
    my = randn(T, 16, 16)
    dy = similar(my)
    ywork = FourierDerivYWorkspace(my, T(2π))
    s = SBP1D(16, T(1))
    fx = randn(T, 16)
    dfx = similar(fx)
    mx = randn(T, 16, 8)
    dmx = similar(mx)
    deriv!(out, f, g, 1)
    gradient!(grad, f, g)
    curl!(B, A, g)
    divergence!(divB, B, g)
    laplacian!(lap, f, g)
    exp_filter!(filt, g)
    filt .= f
    dealias_two_thirds!(filt, g)
    binomial_smooth!(smooth, g, smooth_work; passes = 1)
    fourier_deriv_y!(dy, my, ywork)
    sbp_deriv!(dfx, fx, s)
    sbp_deriv_x!(dmx, mx, s)
    project_divfree!(B, g)   # warm up
    @test (@allocated deriv!(out, f, g, 1)) == 0
    @test (@allocated gradient!(grad, f, g)) == 0
    @test (@allocated curl!(B, A, g)) == 0
    g1 = FourierGrid((16,), (T(2π),))
    A1 = ntuple(_ -> copy(fx), 3)
    B1 = ntuple(_ -> zeros(T, 16), 3)
    curl!(B1, A1, g1)
    @test (@allocated curl!(B1, A1, g1)) == 0
    @test (@allocated divergence!(divB, B, g)) == 0
    @test (@allocated laplacian!(lap, f, g)) == 0
    filt .= f
    @test (@allocated exp_filter!(filt, g)) == 0
    filt .= f
    @test (@allocated dealias_two_thirds!(filt, g)) == 0
    smooth .= f
    @test (@allocated binomial_smooth!(smooth, g, smooth_work; passes = 1)) == 0
    @test (@allocated binomial_smooth!(smooth, g, smooth_work; passes = 0)) == 0
    @test (@allocated fourier_deriv_y!(dy, my, ywork)) == 0
    @test (@allocated sbp_deriv!(dfx, fx, s)) == 0
    @test (@allocated sbp_deriv_x!(dmx, mx, s)) == 0
    @test (@allocated project_divfree!(B, g)) == 0
end

@testset "laplacian! includes the Nyquist mode (even N)" begin
    # Regression: ∇² is an even derivative, so the Nyquist mode must get −k_nyq²·f,
    # not 0. The first-derivative kvec zeroes Nyquist; laplacian! must not reuse it.
    g = FourierGrid((8,), (2π,))
    f = Float64[(-1)^(i - 1) for i = 1:8]          # pure Nyquist mode
    out = similar(f)
    laplacian!(out, f, g)
    knyq = 2π * (8 ÷ 2) / 2π                        # = 4
    @test out ≈ (-knyq^2) .* f rtol = 1e-10        # was identically 0 before the fix
end
