```@meta
CurrentModule = LocalSignalAttributes
```

# LocalSignalAttributes

Documentation for [LocalSignalAttributes](https://github.com/arohatgi29/LocalSignalAttributes.jl).

A Julia package for computing local attributes of signals, such as local frequency and local similarity. Local attributes measure signal characteristics in the neighborhood of each point, rather than instantaneously or over a whole window. They are computed by regularized inversion, with shaping regularization controlling their smoothness.

- Fomel, S., 2007, Local seismic attributes: *Geophysics*, 72(3), A29–A33.

## Installation

```julia-repl
julia> using Pkg

julia> Pkg.add("LocalSignalAttributes")
```

## API reference

```@autodocs
Modules = [LocalSignalAttributes]
```
