# Mode occupations

Photon numbers per mode ([`ModeOccupation`](@ref)), lists of modes ([`ModeList`](@ref)) and threshold detection patterns ([`ThresholdModeOccupation`](@ref)).

```@autodocs
Modules = [BosonSampling]
Pages = ["types/mode_occupation.jl"]
Private = false
```

```@docs
Base.:+(::ModeOccupation, ::ModeOccupation)
Base.zeros(::ModeOccupation)
Base.cat(::ModeOccupation, ::ModeOccupation)
```
