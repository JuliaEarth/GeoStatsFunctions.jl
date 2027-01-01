@testset "omnidirectional variogram" begin
  # homogeneous field has zero variogram
  gtb = georef((z=ones(3),), [(1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0)])
  g = variogram(gtb, "z", nlags=2, maxlag=2.0)
  @test g.abscissas ≈ [1 / 2, √2] * u"m"
  @test g.ordinates[1][2] == 0.0
  @test g.counts == [0, 3]

  # basic test on number of lags
  gtb = georef((z=[1.0, 0.0, 1.0],), [(25.0, 25.0), (50.0, 75.0), (75.0, 50.0)])
  g = variogram(gtb, "z", nlags=20, maxlag=1.0)
  @test length(g.abscissas) == 20
  @test length(g.ordinates) == 1
  @test length(g.ordinates[1]) == 20
  @test length(g.counts) == 20

  # empirical variogram on integer coordinates
  gtb = georef((z=ones(3),), [(1, 0, 0), (0, 1, 0), (0, 0, 1)])
  g = variogram(gtb, "z", nlags=2, maxlag=2)
  @test g.abscissas ≈ [1 / 2, √2] * u"m"
  @test g.ordinates[1][2] == 0.0
  @test g.counts == [0, 3]

  # empirical variogram with only missing data
  z = Union{Float64,Missing}[missing, missing, missing]
  gtb = georef((z=z,), [(0.0, 0.0), (0.1, 0.0), (0.5, 0.0)])
  g = variogram(gtb, "z", maxlag=1.0, nlags=5)
  @test g.abscissas == [0.1, 0.3, 0.5, 0.7, 0.9] * u"m"
  @test all(ismissing, g.ordinates[1])
  @test all(iszero, g.counts)

  # missing values are ignored
  p = [(Float64(i), 0.0) for i in 1:10]
  z = [missing, 2.0, 5.0, missing, 3.0, 8.0, 1.0, missing, 4.0, 6.0]
  w = [4.0, 1.0, missing, 7.0, 2.0, missing, 5.0, 3.0, 8.0, 1.0]
  inds = findall(!ismissing, z)
  for estimator in (:matheron, :cressie)
    g₁ = variogram(georef((; z), p), "z"; maxlag=5.0, nlags=5, estimator)
    g₂ = variogram(georef((; z=z[inds]), p[inds]), "z"; maxlag=5.0, nlags=5, estimator)
    @test g₁.abscissas ≈ g₂.abscissas
    @test g₁.ordinates[1] ≈ g₂.ordinates[1]
    @test g₁.counts == g₂.counts

    # NaN values are ignored too
    g₃ = variogram(georef((; z=coalesce.(z, NaN)), p), "z"; maxlag=5.0, nlags=5, estimator)
    @test g₃.ordinates[1] ≈ g₂.ordinates[1]
    @test g₃.counts == g₂.counts
  end

  # variables with different missing values
  inds₂ = findall(!ismissing, z .+ w)
  g = variogram(georef((; z, w), p), 1:2, maxlag=5.0, nlags=5)
  g₁ = variogram(georef((; z=z[inds]), p[inds]), 1, maxlag=5.0, nlags=5)
  g₂ = variogram(georef((; z=z[inds₂], w=w[inds₂]), p[inds₂]), 1:2, maxlag=5.0, nlags=5)
  @test g.ordinates[1, 1] ≈ g₁.ordinates[1]
  @test g.ordinates[1, 2] ≈ g₂.ordinates[1, 2]

  # lag search methods give the same result
  rng = StableRNG(123)
  gtb = georef((z=rand(rng, 1000),), rand(rng, Point, 1000))
  g₁ = variogram(gtb, "z", maxlag=0.01, lagsearch=:full)
  g₂ = variogram(gtb, "z", maxlag=0.01, lagsearch=:ball)
  @test isequal(g₁.abscissas, g₂.abscissas)
  @test isequal(g₁.ordinates, g₂.ordinates)
  @test isequal(g₁.counts, g₂.counts)

  # test variography with compositional data
  gtb = georef((z=rand(Composition{3}, 100),), rand(Point, 100))
  g = variogram(gtb, "z", maxlag=1.0)
  @test all(≥(0u"m"), g.abscissas)
  @test all(≥(0), g.ordinates[1])
  @test all(≥(0), g.counts)

  # test variography with unitful data
  gtb = georef((z=[1 * u"K" for i in 1:100],), rand(Point, 100))
  g = variogram(gtb, "z", nlags=20)
  @test all(≥(0u"m"), g.abscissas)
  @test g.ordinates[1] == fill(0.0 * u"K^2", 20)

  # Matheron's vs Cressie's estimator
  img = readdlm(joinpath(datadir, "Gaussian30x10.txt"))
  gtb = georef((; z=img))
  g₁ = variogram(gtb, "z", maxlag=50.0, estimator=:matheron)
  g₂ = variogram(gtb, "z", maxlag=50.0, estimator=:cressie)
  @test g₁.abscissas == g₂.abscissas
  @test all(isapprox.(g₁.ordinates[1], g₂.ordinates[1], atol=0.1))
  @test g₁.counts == g₂.counts

  # specify variables as strings
  img = readdlm(joinpath(datadir, "Gaussian30x10.txt"))
  gtb = georef((; z=img))
  g = variogram(gtb, "z", maxlag=50.0)
  @test all(≥(0u"m"), g.abscissas)
  @test all(>(0.8), g.ordinates[1][11:end])
  @test all(≥(0), g.counts)

  # multivariate variogram
  img = readdlm(joinpath(datadir, "Gaussian30x10.txt"))
  gtb = georef((; z1=img, z2=2img, z3=3img))
  g = variogram(gtb, 1:3, maxlag=50.0)

  # getindex interface
  @test nvariables(g[1]) == 1
  @test variables(g[1]) == variables(g)[1:1]
  @test nvariables(g[1:2]) == 2
  @test variables(g[1:2]) == variables(g)[1:2]
end

@testset "directional variogram" begin
  # merge operation does not produce NaN
  dir = (0.286788, -0.496732, -0.819152)
  gtb = georef(CSV.File(joinpath(datadir, "nanlags.csv")), ("X", "Y", "Z"))
  g = variogram(gtb, "Cu", dir=dir, dirtol=45, maxlag=150, nlags=20)
  @test !any(isnan.(g.abscissas))
  @test !any(isnan.(g.ordinates[1]))
  @test !any(isnan.(g.counts))

  # missing values are ignored
  p = vec([(Float64(i), 10.0j) for i in 1:10, j in 1:3])
  z = Union{Float64,Missing}[i^2 / j for i in 1:10 for j in 1:3]
  z[[1, 5, 12, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30]] .= missing
  inds = findall(!ismissing, z)
  for estimator in (:matheron, :cressie)
    g₁ = variogram(georef((; z), p), "z"; dir=(1.0, 0.0), maxlag=5.0, nlags=5, estimator)
    g₂ = variogram(georef((; z=z[inds]), p[inds]), "z"; dir=(1.0, 0.0), maxlag=5.0, nlags=5, estimator)
    @test g₁.ordinates[1] ≈ g₂.ordinates[1]
    @test g₁.counts == g₂.counts
  end

  # directional variogram and known anisotropy ratio
  img = readdlm(joinpath(datadir, "anisotropic.tsv"))
  gtb = georef((z=img,))
  gₕ = variogram(gtb, "z", dir=(1.0, 0.0), maxlag=50.0)
  gᵥ = variogram(gtb, "z", dir=(0.0, 1.0), maxlag=50.0)
  γₕ = GeoStatsFunctions.fit(GaussianVariogram, gₕ)
  γᵥ = GeoStatsFunctions.fit(GaussianVariogram, gᵥ)
  @test range(γₕ) / range(γᵥ) ≈ 3.0 atol = 0.1
end
