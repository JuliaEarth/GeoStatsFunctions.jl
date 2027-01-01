# ------------------------------------------------------------------
# Licensed under the MIT License. See LICENSE in the project root.
# ------------------------------------------------------------------

"""
    EmpiricalVariogram(counts, abscissas, ordinates, paircounts, distance, estimator, variables)

Type that stores all information about the empirical (a.k.a. experimental) variogram.
It is returned by the [`variogram`](@ref) function and is considered an internal type
(i.e., not intended for end-users).
"""
struct EmpiricalVariogram{ℒ<:Len,V,D,E} <: EmpiricalGeoStatsFunction
  counts::Vector{Int}
  abscissas::Vector{ℒ}
  ordinates::Matrix{V}
  paircounts::Matrix{Vector{Int}}
  distance::D
  estimator::E
  variables::Vector{Symbol}
end

issymmetric(::Type{<:EmpiricalVariogram}) = true

nvariables(g::EmpiricalVariogram) = length(g.variables)

variables(g::EmpiricalVariogram) = g.variables

function merge(gα::EmpiricalVariogram{ℒ,<:Any,D,E}, gβ::EmpiricalVariogram{ℒ,<:Any,D,E}) where {ℒ,D,E}
  nα = gα.counts
  nβ = gβ.counts
  xα = gα.abscissas
  xβ = gβ.abscissas
  Yα = gα.ordinates
  Yβ = gβ.ordinates
  Cα = gα.paircounts
  Cβ = gβ.paircounts
  vα = gα.variables
  vβ = gβ.variables

  # copy distance and estimator
  d = gα.distance
  e = gα.estimator

  # merge function for estimator
  function mergefun(yα, nα, yβ, nβ)
    iszero(nβ) && return coalesce(yα, yβ)
    iszero(nα) && return yβ
    mergerule(e, yα, nα, yβ, nβ)
  end

  # merge coordinates and bin counts
  n = nα + nβ
  x = @. (xα * nα + xβ * nβ) / n
  Y = map(Yα, Cα, Yβ, Cβ) do yα, cα, yβ, cβ
    mergefun.(yα, cα, yβ, cβ)
  end
  C = Cα + Cβ

  # adjust empty bins
  x[n .== 0] .= xα[n .== 0]

  EmpiricalVariogram(n, x, Y, C, d, e, vα)
end

Base.getindex(g::EmpiricalVariogram, inds::AbstractVector) =
  EmpiricalVariogram(
    g.counts,
    g.abscissas,
    g.ordinates[inds, inds],
    g.paircounts[inds, inds],
    g.distance,
    g.estimator,
    g.variables[inds]
  )

Base.getindex(g::EmpiricalVariogram, ind::Int) =
  EmpiricalVariogram(
    g.counts,
    g.abscissas,
    g.ordinates[[ind], [ind]],
    g.paircounts[[ind], [ind]],
    g.distance,
    g.estimator,
    g.variables[[ind]]
  )

# -------------------
# END-USER INTERFACE
# -------------------

"""
    variogram(geotable, [vars]; [options])

Computes the empirical (a.k.a. experimental) variogram for
variables `vars` stored in the `geotable`. The variables can
be specified by their names or indices, and all variables are
used by default.

    variogram(partition, [vars]; [options])

Alternatively, computes the empirical (cross-)variogram of
the geospatial `partition` as described in Hoffimann & Zadrozny 2019.

## Options

  * dir       - direction for directional variogram (default to `nothing`)
  * dirtol    - tolerance for directional variogram (default to `0.5u"m"`)
  * maxlag    - maximum lag in length units (default to 1/2 of minimum side of bounding box)
  * nlags     - number of lags (default to `20`)
  * distance  - custom distance function (default to `Euclidean` distance)
  * estimator - variogram estimator (default to `:matheron` estimator)
  * lagsearch - lag search method (default to `:ball`)

Available estimators:

  * `:matheron` - simple estimator based on squared differences
  * `:cressie`  - robust estimator based on 4th power of differences

Available lag search methods:

  * `:full` - loop over all pairs of points available
  * `:ball` - loop over all points within maximum lag

All implemented lag search methods produce the exact same result.
The `:ball` method is considerably faster when the maximum lag is
much smaller than the bounding box of the domain.

See also [`variogramsurface`](@ref).

## References

* Chilès, JP and Delfiner, P. 2012. [Geostatistics: Modeling Spatial
  Uncertainty](https://onlinelibrary.wiley.com/doi/book/10.1002/9781118136188)

* Webster, R and Oliver, MA. 2007. [Geostatistics for Environmental
  Scientists](https://onlinelibrary.wiley.com/doi/book/10.1002/9780470517277)

* Hoffimann, J and Zadrozny, B. 2019. [Efficient variography with
  partition variograms](https://www.sciencedirect.com/science/article/pii/S0098300419302936)
"""
function variogram(
  geotable::AbstractGeoTable,
  vars=1:(ncol(geotable) - 1);
  dir=nothing,
  dirtol=0.5u"m",
  maxlag=defaultmaxlag(geotable),
  nlags=20,
  distance=EuclideanDistance(),
  estimator=:matheron,
  lagsearch=:ball
)
  if isnothing(dir)
    _variogram(geotable, vars; maxlag, nlags, distance, estimator, lagsearch)
  else
    part = partition(Xoshiro(123), geotable, DirectionPartition(dir; tol=dirtol))
    variogram(part, vars; maxlag, nlags, distance, estimator, lagsearch)
  end
end

function variogram(
  part::Partition,
  vars=1:(ncol(parent(part)) - 1);
  maxlag=defaultmaxlag(parent(part)),
  nlags=20,
  distance=EuclideanDistance(),
  estimator=:matheron,
  lagsearch=:ball
)
  # retain geospatial data with at least two elements
  filtered = Iterators.filter(gtb -> nelements(domain(gtb)) > 1, part)
  @assert !isempty(filtered) "invalid partition of geospatial data, try increasing tolerance parameters"
  gamma(gtb) = _variogram(gtb, vars; maxlag, nlags, distance, estimator, lagsearch)
  tmapreduce(gamma, merge, collect(filtered))
end

# -----------------
# HELPER FUNCTIONS
# -----------------

function _variogram(geotable, vars; maxlag, nlags, distance, estimator, lagsearch)
  # selected variables
  gtb = geotable |> Select(vars)

  # define variogram estimator
  estim = if Symbol(estimator) == :matheron
    MatheronEstimator()
  elseif Symbol(estimator) == :cressie
    CressieEstimator()
  else
    throw(ArgumentError("invalid estimator"))
  end

  # define lag search method
  lsearch = lagsearchmethod(domain(gtb), nlags, maxlag, distance, Symbol(lagsearch))

  # perform estimation
  counts, abscissas, ordinates, paircounts = _variogramestimate(gtb, estim, lsearch)

  # extract variable names
  names = gtb |> values |> Tables.columns |> Tables.columnnames |> collect

  EmpiricalVariogram(counts, abscissas, ordinates, paircounts, distance, estim, names)
end

function _variogramestimate(geotable, estim::VariogramEstimator, lagsearch::LagSearchMethod)
  # lag search parameters
  nlags, maxlag, distance = params(lagsearch)

  # compute lag size
  δh = maxlag / nlags

  # table and domain
  dom = domain(geotable)
  tab = values(geotable)

  # estimators are defined on point sets
  pset = PointSet([centroid(dom, i) for i in 1:nelements(dom)])

  # table columns
  cols = Tables.columns(tab)

  # pairs of variable names
  vars = Tables.columnnames(cols)
  pairs = [(var₁, var₂) for var₁ in vars, var₂ in vars]

  # get column from variable name
  get(var) = Tables.getcolumn(cols, Symbol(var))

  # neighbors function
  neighbors = neighfun(lagsearch, pset)

  # skip condition
  skip = skipfun(lagsearch)

  # early exit condition
  exit = exitfun(lagsearch)

  # lag counts and abscissa sums
  ℒ = Meshes.lentype(pset)
  ns = zeros(Int, nlags)
  Σx = zeros(ℒ, nlags)

  # counts of valid values for each pair of variables
  C = map(_ -> zeros(Int, nlags), pairs)

  # ordinate sums
  Σy = map(pairs) do (var₁, var₂)
    V = returntype(estim, get(var₁), get(var₂))
    zeros(V, nlags)
  end

  # loop over pairs of points
  @inbounds for j in 1:nelements(pset)
    pⱼ = pset[j]
    for i in neighbors(j)
      # skip to avoid double counting
      skip(i, j) && continue

      pᵢ = pset[i]

      # evaluate geospatial lag
      h = distance(pᵢ, pⱼ)

      # early exit if out of range
      exit(h) && continue

      # bin (or lag) where to accumulate result
      lag = ceil(Int, h / δh)
      lag == 0 && @warn "duplicate coordinates found, consider using `UniqueCoords`"

      # accumulate if lag is valid
      if 0 < lag ≤ nlags
        valid = false
        for idx in CartesianIndices(pairs)
          # variogram is symmetric
          idx[1] < idx[2] && continue

          # retrieve variables
          var₁, var₂ = pairs[idx]
          z₁ = get(var₁)
          z₂ = get(var₂)

          # evaluate function estimator
          v = accumterm(estim, z₁[i], z₁[j], z₂[i], z₂[j])

          # accumulate if value is valid
          if !isinvalid(v)
            C[idx][lag] += 1
            Σy[idx][lag] += v
            valid = true
          end
        end
        if valid
          ns[lag] += 1
          Σx[lag] += h
        end
      end
    end
  end

  # copy symmetric values to upper triangle
  for idx in CartesianIndices(pairs)
    if idx[1] < idx[2]
      C[idx] .= C[idx[2], idx[1]]
      Σy[idx] .= Σy[idx[2], idx[1]]
    end
  end

  # bin (or lag) size
  lags = range(δh / 2, stop=maxlag - δh / 2, length=nlags)

  # abscissa
  xs = @. Σx / ns
  xs[ns .== 0] .= lags[ns .== 0]

  # ordinate function
  ordfun(Σ, n) = accumnorm(estim, Σ, n)

  # ordinate
  Y = map(CartesianIndices(pairs)) do idx
    ys = ordfun.(Σy[idx], C[idx])
    ys[C[idx] .== 0] .= zero(eltype(ys))
    ys
  end

  ns, xs, Y, C
end
