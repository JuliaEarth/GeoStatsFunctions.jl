# ------------------------------------------------------------------
# Licensed under the MIT License. See LICENSE in the project root.
# ------------------------------------------------------------------

"""
    FunctionEstimator

An estimator of geostatistical functions.
"""
abstract type FunctionEstimator end

# ---------------------
# VARIOGRAM ESTIMATORS
# ---------------------

"""
    VariogramEstimator

An estimator of variogram functions.
"""
abstract type VariogramEstimator <: FunctionEstimator end

function returntype(e::VariogramEstimator, z₁, z₂)
  # first two values that are not missing, if any
  firsttwo(z) = first(Iterators.flatten((skipmissing(z), z)), 2)
  typeof(accumterm(e, firsttwo(z₁)..., firsttwo(z₂)...))
end

include("estimators/matheron.jl")
include("estimators/cressie.jl")

# -----------------------
# TRANSIOGRAM ESTIMATORS
# -----------------------

"""
    TransiogramEstimator

An estimator of transiogram functions.
"""
abstract type TransiogramEstimator <: FunctionEstimator end

include("estimators/carle.jl")
