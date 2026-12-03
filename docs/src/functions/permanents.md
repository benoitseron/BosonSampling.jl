# Permanents

Matrix permanents are computed by `permanent`, from
[MatrixPermanents.jl](https://github.com/randsley/MatrixPermanents.jl), which
BosonSampling re-exports. The permanents of 3-tensors used for partially
distinguishable photons, and the hafnians used for Gaussian boson sampling, are
provided here.

```@autodocs
Modules = [BosonSampling]
Pages = ["permanents/tensor_permanent.jl", "permanents/hafnian.jl"]
Private = false
```
