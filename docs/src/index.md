```@meta
CurrentModule = LocalSignalAttributes
```

# LocalSignalAttributes

Documentation for [LocalSignalAttributes](https://github.com/arohatgi29/LocalSignalAttributes.jl).

Local attributes measure signal characteristics not instantaneously at each signal point and not globally across a data window but locally in the neighborhood of each point. We define local attributes with the help of regularized inversion and demonstrate their usefulness for measuring local frequencies of signals and local similarity between different datasets. We use shaping regularization for controlling the locality and smoothness of local attributes. We return to the definition of simple data attributes to learn how to turn them from global to localized measures using linear estimation tools and shaping regularization.

## Installation

```julia-repl
julia> using Pkg

julia> Pkg.add("LocalSignalAttributes")
```

## API reference

```@autodocs
Modules = [LocalSignalAttributes]
```
