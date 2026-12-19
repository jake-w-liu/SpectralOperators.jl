# differential_operators.jl — periodic Fourier ∂/∇/∇·/∇×/∇².

# Canonical curl geometry: positive then negative directional term per output.
const _CURL_COMPONENT_TERMS = (
    ((input = 3, axis = 2, sign = 1), (input = 2, axis = 3, sign = -1)),
    ((input = 1, axis = 3, sign = 1), (input = 3, axis = 1, sign = -1)),
    ((input = 2, axis = 1, sign = 1), (input = 1, axis = 2, sign = -1)),
)

# D1 keeps the y negative term and z positive term of the same geometry owner.
@inline _d1_curl_terms() = ((), (_CURL_COMPONENT_TERMS[2][2],), (_CURL_COMPONENT_TERMS[3][1],))

# Scalar rows retain the array kernels' product association and zero additions.
@inline _ik_store_value(hat::Complex{T}, ik::Complex{T}) where {T} = hat * ik
@inline _ik_scaled_value(sign::T, hat::Complex{T}, ik::Complex{T}) where {T} = sign * hat * ik
@inline _ik_accum_value(acc::Complex{T}, sign::T, hat::Complex{T}, ik::Complex{T}) where {T} =
    acc + sign * hat * ik

"""
    _apply_ik_store!(dst, hat, ikj, j)

Apply the first-derivative multiplier using global logical indices.
See `docs/FOURIER_BACKEND_CONTRACT.md` for metadata and alias preconditions.
"""
@inline function _apply_ik_store!(
    dst::AbstractArray{Complex{T},D},
    fhat::AbstractArray{Complex{T},D},
    ikj::Vector{Complex{T}},
    j::Int,
) where {D,T}
    _require_mode_input(dst, fhat)
    _require_mode_axis(dst, ikj, j)
    @inbounds for I in CartesianIndices(dst)
        dst[I] = _ik_store_value(fhat[I], ikj[I[j]])
    end
    return dst
end

"""
    _apply_ik_store_scaled!(dst, hat, ikj, j, s)

Store the ordered product `s * hat[I] * ikj[I[j]]` on global logical indices.
"""
@inline function _apply_ik_store_scaled!(
    dst::AbstractArray{Complex{T},D},
    fhat::AbstractArray{Complex{T},D},
    ikj::Vector{Complex{T}},
    j::Int,
    s::T,
) where {D,T}
    _require_mode_input(dst, fhat)
    _require_mode_axis(dst, ikj, j)
    @inbounds for I in CartesianIndices(dst)
        dst[I] = _ik_scaled_value(s, fhat[I], ikj[I[j]])
    end
    return dst
end

# acc[I] += s * f̂[I] * (i k_j)
"""
    _apply_ik_accum!(dst, hat, ikj, j, s)

Accumulate the ordered product `s * hat[I] * ikj[I[j]]`.
"""
@inline function _apply_ik_accum!(
    acc::AbstractArray{Complex{T},D},
    fhat::AbstractArray{Complex{T},D},
    ikj::Vector{Complex{T}},
    j::Int,
    s::T,
) where {D,T}
    _require_mode_input(acc, fhat)
    _require_mode_axis(acc, ikj, j)
    @inbounds for I in CartesianIndices(acc)
        acc[I] = _ik_accum_value(acc[I], s, fhat[I], ikj[I[j]])
    end
    return acc
end

# acc .+= s * ∂_j(field). cbuf is scratch.
@inline function _accum_deriv!(
    acc::AbstractArray{Complex{T},D},
    field::AbstractArray{T,D},
    g::FourierGrid{D,T},
    j::Int,
    s::T,
    input_scale::T,
) where {D,T}
    _copy_fft_input!(g.cbuf, field, input_scale)
    g.plan * g.cbuf
    _apply_ik_accum!(acc, g.cbuf, g.ik[j], j, s)
    return acc
end

@inline function _forward_field!(
    dst::AbstractArray{Complex{T},D},
    field::AbstractArray{T,D},
    g::FourierGrid{D,T},
    input_scale::T,
) where {D,T}
    _copy_fft_input!(dst, field, input_scale)
    g.plan * dst
    return dst
end

"""
    _curl_component_store!(dst, plus, plus_ik, plus_axis, minus, minus_ik, minus_axis)

Store the difference of two derivative products on global logical indices.
"""
@inline function _curl_component_store!(
    dst::AbstractArray{Complex{T},D},
    plus_hat::AbstractArray{Complex{T},D},
    plus_ik::Vector{Complex{T}},
    plus_axis::Int,
    minus_hat::AbstractArray{Complex{T},D},
    minus_ik::Vector{Complex{T}},
    minus_axis::Int,
) where {D,T}
    _require_mode_input(dst, plus_hat)
    _require_mode_input(dst, minus_hat)
    _require_mode_axis(dst, plus_ik, plus_axis)
    _require_mode_axis(dst, minus_ik, minus_axis)
    @inbounds for I in CartesianIndices(dst)
        dst[I] = plus_hat[I] * plus_ik[I[plus_axis]] - minus_hat[I] * minus_ik[I[minus_axis]]
    end
    return dst
end

"""
    deriv!(out, f, g, j)

In-place first derivative of scalar field `f` along axis `j` (1≤j≤D). `out` and
`f` may alias.
"""
function deriv!(
    out::AbstractArray{T,D},
    f::AbstractArray{T,D},
    g::FourierGrid{D,T},
    j::Int,
) where {D,T}
    1 <= j <= D || throw(ArgumentError("axis $j out of range 1:$D"))
    _require_grid_array(:input, f, g)
    _require_grid_array(:output, out, g)
    _require_real_fft_storage((f,), (out,), (g.cbuf, g.tbuf), g)
    gain = maximum(abs, g.kvec[j])
    input_scale = _prepare_fft_input!(g.cbuf, f, gain)
    g.plan * g.cbuf
    _apply_ik_store!(g.tbuf, g.cbuf, g.ik[j], j)
    g.iplan * g.tbuf
    _store_fft_output!(out, g.tbuf, input_scale)
    return out
end

"Allocating convenience wrapper for [`deriv!`](@ref)."
deriv(f::AbstractArray{T,D}, g::FourierGrid{D,T}, j::Int) where {D,T} = deriv!(similar(f), f, g, j)

"""
    nyquist_channel!(out, f, g, j)

Store `k_N P_N f`, where `P_N` is the orthogonal projection onto the Nyquist
mode of axis `j` and `k_N = π/Δx_j`. Odd axis lengths have no Nyquist mode and
produce zero. Other axes retain all their modes. `out` and `f` may alias.

This real channel completes the positive quadratic form of the full spectral
Laplacian: `-⟨f, ∇²f⟩ = Σ_j (‖∂_j f‖² + ‖k_N P_N f‖²)`. The existing
first derivative omits Nyquist; this channel is its energy complement, not an
odd derivative of the unresolved sine partner. It is an alternating sum along
axis `j`, so it needs no transform. It uses the grid's shared FFT scratch and has
the same finite-input/range contract as [`deriv!`](@ref).
"""
function nyquist_channel!(
    out::AbstractArray{T,D},
    f::AbstractArray{T,D},
    g::FourierGrid{D,T},
    j::Int,
) where {D,T}
    1 <= j <= D || throw(ArgumentError("axis $j out of range 1:$D"))
    _require_grid_array(:input, f, g)
    _require_grid_array(:output, out, g)
    _require_real_fft_storage((f,), (out,), isodd(g.n[j]) ? () : (g.cbuf,), g)
    if isodd(g.n[j])
        all(isfinite, f) || throw(ArgumentError("spectral operator input values must be finite"))
        return fill!(out, zero(T))
    end
    mode = g.n[j] ÷ 2 + 1
    kN = g.kfull[j][mode]
    input_scale = _prepare_fft_input!(g.cbuf, f, kN)
    # Collect each line's alternating sum in its first entry before any output
    # is written, so that `out` may alias `f`.
    line(I) = CartesianIndex(ntuple(d -> d == j ? 1 : I[d], Val(D)))
    @inbounds for I in CartesianIndices(g.cbuf)
        isone(I[j]) && continue
        value = g.cbuf[I]
        g.cbuf[line(I)] += isodd(I[j]) ? value : -value
    end
    factor = kN / g.n[j]
    @inbounds for I in CartesianIndices(g.cbuf)
        value = factor * real(g.cbuf[line(I)])
        out[I] = (isodd(I[j]) ? value : -value) * input_scale
    end
    return out
end

"""
    gradient!(out::NTuple{D}, f, g)

Gradient of scalar field `f`; `out[j]` receives ∂_j f. One forward FFT, D inverses.
"""
function gradient!(
    out::Tuple{Vararg{AbstractArray{T,D},D}},
    f::AbstractArray{T,D},
    g::FourierGrid{D,T},
) where {D,T}
    _require_grid_array(:input, f, g)
    for j = 1:D
        _require_grid_array(:output, j, out[j], g)
    end
    for j = 1:(D-1), k = (j+1):D
        Base.mightalias(out[j], out[k]) &&
            throw(ArgumentError("gradient! output components must not alias each other"))
    end
    _require_real_fft_storage((f,), out, (g.cbuf, g.tbuf), g)
    gain = maximum(d -> maximum(abs, g.kvec[d]), 1:D)
    input_scale = _prepare_fft_input!(g.cbuf, f, gain)
    g.plan * g.cbuf                      # cbuf = f̂, reused for every axis
    for j = 1:D
        _apply_ik_store!(g.tbuf, g.cbuf, g.ik[j], j)
        g.iplan * g.tbuf
        _store_fft_output!(out[j], g.tbuf, input_scale)
    end
    return out
end

"""
    divergence!(out, v::NTuple{N}, g)

Divergence Σ_{j=1}^{D} ∂_j v[j] of a vector field. Only the first `D` (spatial)
components are used, so a 3-component velocity field works in any dimension.
"""
function divergence!(out::AbstractArray{T,D}, v, g::FourierGrid{D,T}) where {D,T}
    length(v) >= D || throw(ArgumentError("divergence! needs at least $D vector components"))
    _require_grid_array(:output, out, g)
    for j = 1:D
        _require_grid_array(:input, j, v[j], g)
    end
    _require_real_fft_storage(ntuple(j -> v[j], D), (out,), (g.cbuf, g.abuf), g)
    gain = sum(d -> maximum(abs, g.kvec[d]), 1:D)
    isfinite(gain) ||
        throw(ArgumentError("divergence spectral multiplier bound is not representable as $T"))
    input_scale = _fft_input_scale(v, D, g, gain)
    fill!(g.abuf, zero(Complex{T}))
    for j = 1:D
        _accum_deriv!(g.abuf, v[j], g, j, one(T), input_scale)
    end
    g.iplan * g.abuf
    _store_fft_output!(out, g.abuf, input_scale)
    return out
end

"""
    curl!(out::NTuple{3}, A::NTuple{3}, g)

Curl of a 3-component vector field `A` whose components vary over the `D`
spatial axes (derivatives along absent axes are zero — the standard reduced curl
for 1D/2D). `out` must be distinct from `A`. In 1D only the active
components `A[2]`/`A[3]` choose the common FFT scale; `A[1]` must still be
finite. Changing this scale can change floating-point rounding.
"""
function curl!(
    out::Tuple{Vararg{AbstractArray{T,D},3}},
    A::Tuple{Vararg{AbstractArray{T,D},3}},
    g::FourierGrid{D,T},
) where {D,T}
    D <= 3 || throw(ArgumentError("curl! supports spatial dimension D ≤ 3; got $D"))
    for c = 1:3
        _require_grid_array(:output, c, out[c], g)
        _require_grid_array(:input, c, A[c], g)
    end
    for c = 1:2, d = (c+1):3
        Base.mightalias(out[c], out[d]) &&
            throw(ArgumentError("curl! output components must not alias each other"))
    end
    for c = 1:3, d = 1:3
        Base.mightalias(out[c], A[d]) &&
            throw(ArgumentError("curl! output components must not alias input components"))
    end
    scratch = if D == 1
        (g.cbuf, g.abuf)
    elseif D == 2
        (g.cbuf, g.tbuf, g.abuf)
    else
        (g.cbuf, g.tbuf, g.abuf, g.sbuf)
    end
    _require_real_fft_storage(A, out, scratch, g)
    gain = sum(d -> maximum(abs, g.kvec[d]), 1:D)
    isfinite(gain) ||
        throw(ArgumentError("curl spectral multiplier bound is not representable as $T"))
    xp, xm = _CURL_COMPONENT_TERMS[1]
    yp, ym = _CURL_COMPONENT_TERMS[2]
    zp, zm = _CURL_COMPONENT_TERMS[3]
    if D == 1
        d1 = _d1_curl_terms()
        ym, zp = d1[2][1], d1[3][1]
        all(isfinite, A[1]) || throw(ArgumentError("spectral operator input values must be finite"))
        input_scale = _fft_input_scale((A[zp.input], A[ym.input]), 2, g, gain)
    else
        input_scale = _fft_input_scale(A, 3, g, gain)
    end
    o = one(T)
    m = -one(T)
    if D == 1
        fill!(out[1], zero(T))
        fill!(g.abuf, zero(Complex{T}))
        _accum_deriv!(g.abuf, A[ym.input], g, ym.axis, ifelse(ym.sign == 1, o, m), input_scale)
        g.iplan * g.abuf
        _store_fft_output!(out[2], g.abuf, input_scale)
        fill!(g.abuf, zero(Complex{T}))
        _accum_deriv!(g.abuf, A[zp.input], g, zp.axis, ifelse(zp.sign == 1, o, m), input_scale)
        g.iplan * g.abuf
        _store_fft_output!(out[3], g.abuf, input_scale)
        return out
    elseif D == 2
        _forward_field!(g.cbuf, A[xp.input], g, input_scale)
        _apply_ik_store!(g.tbuf, g.cbuf, g.ik[xp.axis], xp.axis)
        g.iplan * g.tbuf
        _store_fft_output!(out[1], g.tbuf, input_scale)
        _apply_ik_store_scaled!(g.tbuf, g.cbuf, g.ik[ym.axis], ym.axis, m)
        g.iplan * g.tbuf
        _store_fft_output!(out[2], g.tbuf, input_scale)
        fill!(g.abuf, zero(Complex{T}))
        _accum_deriv!(g.abuf, A[zp.input], g, zp.axis, o, input_scale)
        _accum_deriv!(g.abuf, A[zm.input], g, zm.axis, m, input_scale)
        g.iplan * g.abuf
        _store_fft_output!(out[3], g.abuf, input_scale)
        return out
    end
    _forward_field!(g.cbuf, A[1], g, input_scale)
    _forward_field!(g.tbuf, A[2], g, input_scale)
    _forward_field!(g.abuf, A[3], g, input_scale)
    hats = (g.cbuf, g.tbuf, g.abuf)

    # (curl A)_x = ∂_y A_z - ∂_z A_y
    _curl_component_store!(
        g.sbuf,
        hats[xp.input],
        g.ik[xp.axis],
        xp.axis,
        hats[xm.input],
        g.ik[xm.axis],
        xm.axis,
    )
    g.iplan * g.sbuf
    _store_fft_output!(out[1], g.sbuf, input_scale)

    # (curl A)_y = ∂_z A_x - ∂_x A_z
    _curl_component_store!(
        g.sbuf,
        hats[yp.input],
        g.ik[yp.axis],
        yp.axis,
        hats[ym.input],
        g.ik[ym.axis],
        ym.axis,
    )
    g.iplan * g.sbuf
    _store_fft_output!(out[2], g.sbuf, input_scale)

    # (curl A)_z = ∂_x A_y - ∂_y A_x
    _curl_component_store!(
        g.sbuf,
        hats[zp.input],
        g.ik[zp.axis],
        zp.axis,
        hats[zm.input],
        g.ik[zm.axis],
        zm.axis,
    )
    g.iplan * g.sbuf
    _store_fft_output!(out[3], g.sbuf, input_scale)
    return out
end

"""
    _laplacian_gain(kfull)

Return the full-grid Laplacian gain bound, rejecting an overflowing squared bound.
Metadata is the full nonempty tuple produced by `_fourier_metadata`.
"""
@inline function _laplacian_gain(kfull::Tuple{Vector{T},Vararg{Vector{T}}}) where {T}
    D = length(kfull)
    scale = zero(T)
    @inbounds for d = 1:D
        scale = max(scale, maximum(abs, kfull[d]))
    end
    iszero(scale) && return zero(T)

    scaled_k2max = zero(T)
    @inbounds for d = 1:D
        axismax = maximum(abs, kfull[d])
        ratio = axismax / scale
        scaled_k2max += ratio * ratio
    end
    # Use a strict bound so rounding in the componentwise square-and-sum below
    # cannot cross floatmax(T).
    scale < sqrt(floatmax(T) / scaled_k2max) || throw(
        ArgumentError(
            "squared Laplacian wavenumbers would overflow $T; " *
            "rescale the domain or use a wider floating-point type",
        ),
    )
    return (scale * scale) * scaled_k2max
end

"""
    laplacian!(out, f, g)

Spectral Laplacian ∇²f = −|k|² f̂ (periodic). Used for hyperresistivity and
diffusion terms. Throws an `ArgumentError` before mutating `out` when the
largest squared grid wavenumber would overflow the grid element type.
"""
function laplacian!(out::AbstractArray{T,D}, f::AbstractArray{T,D}, g::FourierGrid{D,T}) where {D,T}
    _require_grid_array(:input, f, g)
    _require_grid_array(:output, out, g)
    _require_real_fft_storage((f,), (out,), (g.cbuf,), g)
    gain = _laplacian_gain(g.kfull)
    input_scale = _prepare_fft_input!(g.cbuf, f, gain)
    g.plan * g.cbuf
    _apply_laplacian_multiplier!(g.cbuf, g.kfull)
    g.iplan * g.cbuf
    _store_fft_output!(out, g.cbuf, input_scale)
    return out
end

"""
    _apply_laplacian_multiplier!(hat, kfull)

Apply the existing ordered sum of `-(hat*k)*k` in place, including full Nyquist.
The caller checks `_laplacian_gain` before transforming.
"""
@inline function _apply_laplacian_multiplier!(
    hat::AbstractArray{Complex{T},D},
    kfull::NTuple{D,Vector{T}},
) where {D,T}
    _require_mode_metadata(hat, kfull)
    @inbounds for I in CartesianIndices(hat)
        fhat = hat[I]
        lap = zero(Complex{T})
        for d = 1:D
            kk = kfull[d][I[d]]
            # Form the product in an order that preserves a representable
            # fhat*kk^2 when kk^2 alone underflows.
            lap -= (fhat * kk) * kk
        end
        hat[I] = lap
    end
    return hat
end
