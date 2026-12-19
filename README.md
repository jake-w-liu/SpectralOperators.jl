# SpectralOperators.jl

Reusable Julia operators for periodic Fourier grids and mixed SBP/Fourier
discretizations.

<!-- This package is the shared numerical-operator layer used by the sibling
`FourierPSTD.jl` and `HybridPlasmaPIC.jl` packages in this workspace. It has no dependency
on either solver package and does not use solver-global mutable state. -->

## Features

- Collocated periodic `FourierGrid` workspaces in 1D, 2D, and 3D.
- In-place first derivatives, gradient, divergence, curl, Laplacian, and
  divergence-free projection.
- Exponential spectral filtering and Orszag two-thirds dealiasing.
- FFTW wisdom import/export helper and FFT-friendly 7-smooth grid-size helper.
- Periodic binomial smoothing with the analytic transfer function exposed.
- A second-order SBP first derivative in `x` plus Fourier derivative in `y` for
  mixed non-periodic/periodic plasma-shock operators.

## Installation

For local development from this workspace:

```julia
using Pkg
Pkg.develop(path = "/path/to/SpectralOperators.jl")
```


## Quick Start

```julia
using SpectralOperators
using LinearAlgebra

n = (64,)
L = (2 * pi,)
g = FourierGrid(n, L)

x = [((i - 1) * g.dx[1]) for i in 1:n[1]]
f = sin.(3 .* x)

dfdx = deriv(f, g, 1)
exact = 3 .* cos.(3 .* x)

@assert norm(dfdx .- exact) / norm(exact) < 1e-12
```

For repeated use, prefer the in-place API:

```julia
out = similar(f)
deriv!(out, f, g, 1)
```

`FourierGrid` owns FFT plans and scratch arrays. Reuse it for repeated operator
calls on the same grid shape and element type. FFT-backed operators support
`Float32` and `Float64` fields, reject non-finite input values, and rescale
finite near-range inputs when needed to keep unnormalized FFTs and spectral
multipliers representable. Inputs whose nonzero dynamic range cannot survive
that rescaling are rejected instead of being silently truncated to zero.

## Vector Operators

```julia
g = FourierGrid((32, 32, 32), (2 * pi, 2 * pi, 2 * pi))
f = randn(Float64, g.n...)

grad = ntuple(_ -> similar(f), 3)
gradient!(grad, f, g)

A = ntuple(_ -> randn(Float64, g.n...), 3)
B = ntuple(_ -> similar(f), 3)
curl!(B, A, g)

divB = similar(f)
divergence!(divB, B, g)
```

`curl!` requires output component arrays that do not alias each other or the
input component arrays. This avoids silent overwrite of components that are
still needed for later curl components. In 1D it differentiates only `A[2]`
and `A[3]`, so those two components choose the common FFT input scale. `A[1]`
still passes all finite/type/shape/alias checks. This removes irrelevant
longitudinal amplitude from transverse headroom; active rescaling loss still
rejects. Inputs whose selected scale changes can round differently. The
[hosted tests](https://github.com/jake-w-liu/SpectralOperators.jl/actions/runs/50459127634)
cover this selection.

Serial Fourier operations reject real input/output storage overlapping the scratch
they mutate, and reject writable outputs overlapping read-only grid metadata.
Aliases with unused scratch and read-only metadata inputs remain allowed; scalar
input/output sharing, supported vector sharing and in-place filters remain valid.
These checks run before scratch or output writes. See the
[storage contract](docs/FOURIER_BACKEND_CONTRACT.md#serial-real-field-storage).
The [hosted tests](https://github.com/jake-w-liu/SpectralOperators.jl/actions/runs/50459127634)
cover the rejected and permitted cases.

The qualified `SpectralOperators.foreach_curl_scaled_term!(consume, A, g, component)`
visits one component's signed normalized directional channels without restoring a
physical floating-point curl. It validates all three inputs before any FFT or
callback and returns a geometric callback count of 0–2. Each result is borrowed;
consume it immediately. Callers retain external scales through their complete
expression and own final conversion and transactional publication. This is a
separate represented-channel map with qualified FFT accuracy and additional
transforms; ordinary `curl!` keeps its schedule. See the
[scaled curl contract](docs/FOURIER_BACKEND_CONTRACT.md#borrowed-scaled-curl-terms).
The standalone API [passed its hosted tests](https://github.com/jake-w-liu/SpectralOperators.jl/actions/runs/50459127634).
It has no downstream user yet.

## Divergence-Free Projection

```julia
B = ntuple(_ -> randn(Float64, g.n...), 3)
project_divfree!(B, g)

divB = similar(B[1])
divergence!(divB, B, g)
```

The projection uses the same Nyquist-zeroed derivative wavenumbers as
`divergence!`: it keeps modes whose derivative wavenumber is zero unchanged and
removes the longitudinal component from derivative-resolved modes. Component
arrays must be distinct.

## Filters and Smoothing

```julia
field = randn(Float64, 64, 64)
g2 = FourierGrid((64, 64), (2 * pi, 2 * pi))

exp_filter!(field, g2; α = 36, p = 8)
dealias_two_thirds!(field, g2)
binomial_smooth!(field, g2; passes = 1)

smooth_work = BinomialSmoothWorkspace(g2)
binomial_smooth!(field, g2, smooth_work; passes = 1)

tf = smoothing_transfer(3.0, g2.dx[1]; passes = 2)
```

`exp_filter!`, `dealias_two_thirds!`, and `binomial_smooth!` preserve the mean
mode by construction. The workspace-backed smoothing overload avoids allocating
the line buffer in repeated calls.

## Mixed SBP/Fourier Operators

```julia
s = SBP1D(65, 1.0)
x = range(0.0, 1.0; length = s.n)
f = collect(sin.(pi .* x))

df = similar(f)
sbp_deriv!(df, f, s)

u = repeat(f, 1, 16)
dux = similar(u)
sbp_deriv_x!(dux, u, s)

duy = similar(u)
fourier_deriv_y!(duy, u, 2 * pi)

ywork = FourierDerivYWorkspace(u, 2 * pi)
fourier_deriv_y!(duy, u, ywork)
```

The SBP derivative is not an in-place transform: the output must not alias the
input. Reuse `FourierDerivYWorkspace` for repeated transverse Fourier
derivatives on the same matrix size.

## FFTW Wisdom

```julia
with_fftw_wisdom("fftw_wisdom.dat") do
    g = FourierGrid((128, 128), (2 * pi, 2 * pi))
    nothing
end
```

The helper imports wisdom if the file exists and attempts to export wisdom after
the block, even if the block throws. Import/export failures are non-fatal.

## Testing

From the package directory:

```julia
using Pkg
Pkg.test()
```

The test suite covers closed-form derivative oracles, spectral identities,
divergence-free projection, Nyquist handling, filters, dealiasing, FFTW wisdom,
binomial smoothing, mixed SBP/Fourier behavior, defensive shape and alias checks,
and steady-state zero allocation for the main periodic Fourier operators.

## Releases and verification

[General](https://github.com/JuliaRegistries/General/blob/master/S/SpectralOperators/Versions.toml)
owns registered version/tree records; [GitHub releases](https://github.com/jake-w-liu/SpectralOperators.jl/releases)
provide tags and release notes. The [verification record](docs/SCALED_FOURIER_VERIFICATION.md)
distinguishes checked package gates from downstream integration and resource limits.
For a new release, run the normal checks from a clean checkout, register the tested
commit, then tag that exact registered source.

## Backend integration

The [qualified Fourier backend contract](docs/FOURIER_BACKEND_CONTRACT.md) exposes
the serial metadata, range rules and mode multipliers for alternative FFT
transports using global logical array indices. It adds no transport dependency;
FFT execution, normalization and distributed failure agreement remain the
backend’s responsibility.

The shared range guard includes growth inside the unnormalized inverse before
its final normalization. It rescales extreme finite inputs and rejects a scale
that would erase a nonzero input. The [inverse-range repair record](docs/INVERSE_FFT_HEADROOM_REPAIR.md)
contains the independent finite-output convolution test and scope limits.

Directional borrowed scaled-data operators remove certified axis-null backgrounds
before the FFT. The [axis-conditioning record](docs/SCALED_AXIS_CONDITIONING_PLAN.md)
documents the exact-subtraction conditions, checked package gates and remaining
downstream and performance limits.

`nyquist_channel!(out, f, g, d)` supplies the real `k_N P_N f` channel
that completes the positive quadratic form of the full Laplacian alongside
`deriv!`, including mixed Nyquist modes. It reuses the grid FFT scratch;
see the docstring for its periodic energy identity.
