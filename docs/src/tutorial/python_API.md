# Using BosonSampling.jl from Python

The simplest way to call Julia packages from Python is
[JuliaCall](https://juliapy.github.io/PythonCall.jl/stable/juliacall/), from the
PythonCall.jl project. It installs Julia and the Julia packages it needs by itself.

## Installation

    $ python -m pip install juliacall

Then, in Python, declare the Julia packages your project needs once; they are installed
on first use:

    >>> import juliapkg
    >>> juliapkg.add("BosonSampling", "4f11539d-f4e6-47f3-a15e-0809978c3ed1")

## Example

    >>> from juliacall import Main as jl
    >>> jl.seval("using BosonSampling")
    >>> bs = jl.BosonSampling

    >>> r = bs.first_modes(4, 4)
    >>> print(r)
    state = [1, 1, 1, 1]

Types with parameters, such as `Input{Bosonic}`, are written with braces, which are not
valid Python. Evaluate them as Julia code with `jl.seval`:

    >>> i = jl.seval("Input{Bosonic}")(r)

and then run a boson sampling simulation with [`cliffords_sampler`](@ref):

    >>> U = bs.RandHaar(4)
    >>> bs.cliffords_sampler(input=i, interf=U)

Keyword arguments are passed as Python keyword arguments, and NumPy arrays can be passed
where Julia expects arrays.

!!! note "PyJulia"
    Earlier versions of this page used [PyJulia](https://github.com/JuliaPy/pyjulia)
    with PyCall.jl. PyJulia is no longer actively developed, and JuliaCall is the
    recommended replacement.
