# ------------------------------------------------------------------
# Licensed under the MIT License. See LICENSE in the project root.
# ------------------------------------------------------------------

module GeoStatsFunctions

using Meshes
using GeoTables

using Optim
using Tables
using Bessels: gamma, besselk
using OhMyThreads: tmapreduce
using DataScienceTraits
using TableTransforms
using CategoricalArrays
using StaticArrays
using LinearAlgebra
using Statistics
using Setfield
using Unitful
using Random

import Base: merge, +, *
import LinearAlgebra: issymmetric

# temporary fix for ⋅ with missing values
# https://github.com/JuliaLang/julia/issues/40743
import LinearAlgebra: ⋅
⋅(::Missing, ::Missing) = missing
⋅(::Missing, ::Any) = missing
⋅(::Any, ::Missing) = missing

# utilities
include("utils.jl")

# empirical functions
include("empirical.jl")

# theoretical functions
include("theoretical.jl")

# fitting routines
include("fitting.jl")

# plot recipes
include("plotting.jl")

# precompile workloads
include("precompile.jl")

# deprecation warnings
include("depwarns.jl")

function __init__()
  # register error hint for visualization functions
  # since this is a recurring issue for new users
  Base.Experimental.register_error_hint(MethodError) do io, exc, argtypes, kwargs
    if exc.f == funplot || exc.f == funplot! || exc.f == surfplot || exc.f == surfplot! || exc.f == hscatter
      if isnothing(Base.get_extension(GeoStatsFunctions, :GeoStatsFunctionsMakieExt))
        print(
          io,
          """

          Did you import a Makie.jl backend (e.g., GLMakie.jl, CairoMakie.jl) for visualization?

          """
        )
        printstyled(
          io,
          """
          julia> using GeoStatsFunctions
          julia> import GLMakie # or CairoMakie, WGLMakie, etc.
          """,
          color=:cyan,
          bold=true
        )
      end
    end
  end
end

export
  # empirical functions
  EmpiricalGeoStatsFunction,
  EmpiricalVariogram,
  EmpiricalTransiogram,
  issymmetric,
  nvariables,
  variables,

  # empirical surfaces
  EmpiricalGeoStatsSurface,
  EmpiricalVariogramSurface,
  EmpiricalTransiogramSurface,
  issymmetric,
  nvariables,
  variables,

  # public api
  variogram,
  transiogram,
  variogramsurface,
  transiogramsurface,

  # theoretical functions
  GeoStatsFunction,
  isstationary,
  isisotropic,
  issymmetric,
  isbanded,
  metricball,
  nvariables,
  variables,
  structures,
  meanlengths,
  proportions,
  sill,
  nugget,

  # theoretical variograms
  Variogram,
  GaussianVariogram,
  SphericalVariogram,
  ExponentialVariogram,
  MaternVariogram,
  CubicVariogram,
  PentaSphericalVariogram,
  SineHoleVariogram,
  CircularVariogram,
  PowerVariogram,
  NuggetEffect,

  # theoretical covariances
  Covariance,
  GaussianCovariance,
  SphericalCovariance,
  ExponentialCovariance,
  MaternCovariance,
  CubicCovariance,
  PentaSphericalCovariance,
  SineHoleCovariance,
  CircularCovariance,

  # theoretical composite functions
  CompositeFunction,

  # theoretical transiograms
  Transiogram,
  LinearTransiogram,
  GaussianTransiogram,
  SphericalTransiogram,
  ExponentialTransiogram,
  MatrixExponentialTransiogram,
  PiecewiseLinearTransiogram,
  CarleTransiogram,

  # plotting functions
  funplot,
  funplot!,
  surfplot,
  surfplot!,
  hscatter

end
