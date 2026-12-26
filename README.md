# LocalSignalAttributes.jl

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://arohatgi29.github.io/LocalSignalAttributes.jl/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://arohatgi29.github.io/LocalSignalAttributes.jl/dev/)
[![Build Status](https://github.com/arohatgi29/LocalSignalAttributes.jl/actions/workflows/RunTest.yml/badge.svg?branch=main)](https://github.com/arohatgi29/LocalSignalAttributes.jl/actions/workflows/RunTest.yml?query=branch%3Amain)
[![Docs](https://github.com/arohatgi29/LocalSignalAttributes.jl/actions/workflows/Documenter.yml/badge.svg?branch=main)](https://github.com/arohatgi29/LocalSignalAttributes.jl/actions/workflows/Documenter.yml?query=branch%3Amain)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

A Julia package for computing local attributes of signals, such as local frequency and local similarity. Local attributes measure signal characteristics in the neighborhood of each point, rather than instantaneously or over a whole window. They are computed by regularized inversion, with shaping regularization controlling their smoothness.

- Fomel, S., 2007, Local seismic attributes: *Geophysics*, 72(3), A29–A33.

## Functions

| Function | Purpose |
|---|---|
| `local_frequency` | Local frequency of a trace or a 2D section |
| `local_similarity` | Local similarity between two signals |
| `smooth_division` | Division regularized by smoothing |
| `warpscan`, `warpscan1` | Local similarity scan over stretch/squeeze factors (2D and 1D) |
| `warp1` | Warping with given stretch/squeeze factors |
| `autopick` | Automatic picking from a scan |
| `abalance` | Amplitude balancing |
| `smooth`, `smooth!` | Triangle smoothing |
| `conjgrad`, `conjgrad!` | Conjugate gradients with shaping regularization |

## Installation

```julia
julia> using Pkg

julia> Pkg.add("LocalSignalAttributes")

julia> using LocalSignalAttributes
```

## Documentation

https://arohatgi29.github.io/LocalSignalAttributes.jl/stable/

More information is available through the Julia package ecosystem:
https://juliahub.com/ui/Packages/LocalSignalAttributes

## Contribution

Contributions, bug reports, and suggestions are welcome.
If you would like to contribute, please feel free to open an issue or submit a pull request on GitHub.

For questions, collaboration inquiries, or feedback, please contact:
Akshika Rohatgi, akshikarohatgi@utexas.edu or Sergey Fomel, sergey.fomel@beg.utexas.edu