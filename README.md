# LocalSignalAttributes

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://arohatgi29.github.io/LocalSignalAttributes.jl/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://arohatgi29.github.io/LocalSignalAttributes.jl/dev/)
[![Build Status](https://github.com/arohatgi29/LocalSignalAttributes.jl/actions/workflows/RunTest.yml/badge.svg?branch=main)](https://github.com/arohatgi29/LocalSignalAttributes.jl/actions/workflows/RunTest.yml?query=branch%3Amain)
[![Docs](https://github.com/arohatgi29/LocalSignalAttributes.jl/actions/workflows/Documenter.yml/badge.svg?branch=main)](https://github.com/arohatgi29/LocalSignalAttributes.jl/actions/workflows/Documenter.yml?query=branch%3Amain)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)


# LocalSignalAttributes.jl

Local attributes measure signal characteristics not instantaneously at each signal point and not globally across a data window but locally in the neighborhood of each point. We define local attributes with the help of regularized inversion and demonstrate their usefulness for measuring local frequencies of signals and local similarity between different datasets. We use shaping regularization for controlling the locality and smoothness of local attributes. We return to the definition of simple data attributes to learn how to turn them from global to localized measures using linear estimation tools and shaping regularization.


## Installation

```julia
julia> using Pkg

julia> Pkg.add("LocalSignalAttributes")

julia> using LocalSignalAttributes
```

## Documentation

https://arohatgi29.github.io/LocalSignalAttributes.jl/dev/

More information is available through the Julia package ecosystem:
https://juliahub.com/ui/Packages/LocalSignalAttributes

## Contribution

Contributions, bug reports, and suggestions are welcome.
If you would like to contribute, please feel free to open an issue or submit a pull request on GitHub.

For questions, collaboration inquiries, or feedback, please contact:
Akshika Rohatgi, akshikarohatgi@utexas.edu or Sergey Fomel, sergey.fomel@beg.utexas.edu
