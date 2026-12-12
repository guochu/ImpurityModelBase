using LinearAlgebra

# utilities functions
function random_normalquadratichamiltonian(m::AbstractMatrix) 
	L = size(m, 1)
	ham = NormalQuadraticHamiltonian(eltype(m), L)
	for i in 1:L, j in 1:L
		t = adaga(i, j, coeff=m[i, j])
		push!(ham, t)
	end
	return ham
end

function random_genericquadratichamiltonian(m::AbstractMatrix, m2::AbstractMatrix) 
	L = size(m, 1)
	ham = GenericQuadraticHamiltonian(eltype(m), L)
	for i in 1:L, j in 1:L
		t = adaga(i, j, coeff=m[i, j])
		push!(ham, t)
		t = adagadag(i, j, coeff=m2[i, j])
		if m2[i, j] != 0
			push!(ham, t)
			push!(ham, t')	
		end
	end
	return ham
end

function random_dm(::Type{T}, L::Int) where {T<:Number}
	dm = randn(T, L, L)
	dm = dm * dm'

	dm ./= tr(dm)
	return dm
end

function random_hermitian(::Type{T}, L::Int) where {T<:Number}
	m = randn(T, L, L)
	return m + m'
end

# A Jordan-Wigner chain operator (a Kronecker product of factors with one nonzero per
# column) has one nonzero per column itself; `rows[c]` and `vals[c]` hold the position and
# value of that nonzero (rows = 1, vals = 0 for a vanishing column)
struct _Chain
	rows::Vector{Int}
	vals::Vector{Float64}
end

function _Chain(op::AbstractMatrix)
	d = size(op, 1)
	rows, vals = ones(Int, d), zeros(Float64, d)
	for c in 1:d, r in 1:d
		x = op[r, c]
		iszero(x) && continue
		iszero(vals[c]) || throw(ArgumentError("more than one nonzero in a column"))
		rows[c] = r
		vals[c] = x
	end
	return _Chain(rows, vals)
end

# tr(X Y dm)/tr(dm) for chains X, Y: column m of XY has its single nonzero at row
# X.rows[Y.rows[m]], with value X.vals[Y.rows[m]]·Y.vals[m]
function _trace_chain_product(X::_Chain, Y::_Chain, dm::AbstractMatrix)
	q = X.rows[Y.rows]
	return dot(X.vals[Y.rows] .* Y.vals, dm[CartesianIndex.(eachindex(q), q)]) / tr(dm)
end

function normal_quadratic_obs(dm::AbstractMatrix)
	L = round(Int, log2(size(dm, 1)))
	obs = zeros(eltype(dm), L, L)
	# adaga(i, j) as fermionoperator builds it, cᵢ†cⱼ; forming the products densely would
	# cost a d³ multiplication for every (i, j) pair
	ads = [_Chain(fermionadagoperator(L, i)) for i in 1:L]
	as = [_Chain(fermionaoperator(L, j)) for j in 1:L]
	for i in 1:L, j in 1:L
		obs[i, j] = _trace_chain_product(ads[i], as[j], dm)
	end
	return obs
end

function prod_boson_dm(L::Int; d::Int) 
	ns = [1 for i in 1:L]
	for i in 2:2:L
		ns[i] = 0
	end
	return bosonoccupationoperator(ns, d=d)
end

function boson_normal_quadratic_obs(dm::AbstractMatrix; d::Int)
	L = round(Int, log(d, size(dm, 1)))
	obs = zeros(eltype(dm), L, L)
	ads = [_Chain(bosonadagoperator(L, i, d=d)) for i in 1:L]
	as = [_Chain(bosonaoperator(L, j, d=d)) for j in 1:L]
	for i in 1:L, j in 1:L
		obs[i, j] = _trace_chain_product(ads[i], as[j], dm)
	end
	return obs
end

function generic_quadratic_obs(dm::AbstractMatrix)
	L = round(Int, log2(size(dm, 1)))
	obs = zeros(eltype(dm), L, L)
	obs2 = zeros(eltype(dm), L, L)
	obs3 = zeros(eltype(dm), L, L)
	ads = [_Chain(fermionadagoperator(L, i)) for i in 1:L]
	as = [_Chain(fermionaoperator(L, j)) for j in 1:L]
	for i in 1:L, j in 1:L
		obs[i, j] = _trace_chain_product(ads[i], as[j], dm)      # cᵢ†cⱼ
		obs2[i, j] = _trace_chain_product(ads[i], ads[j], dm)    # cᵢ†cⱼ†
		obs3[i, j] = _trace_chain_product(as[i], as[j], dm)      # cᵢcⱼ
	end
	(obs2 ≈ obs3') || throw(ArgumentError("something wrong"))
	return bcs_cdm(obs, obs2)	
end

# --- full-Hamiltonian reference helpers (merged from ed.jl) ---
# These "brute force" full-Hamiltonian Green's functions are the second
# (inefficient) method used to cross-check the efficient coefficient-matrix
# method; they are only practical for small systems and are used for debugging.

function spin_half_matrices()
	s_SP = Array{Float64, 2}([0 0; 1 0])
	s_SM = Array{Float64, 2}([0 1; 0 0])
	s_Z = Array{Float64, 2}([-1 0; 0 1])
	s_x = s_SP+s_SM
	s_y = -im*(s_SP-s_SM)
	n = Array{Float64, 2}([0 0; 0 1])
	return Dict("x"=>s_x, "y"=>s_y, "z"=>s_Z, "+"=>s_SP, "-"=>s_SM, "n"=>n)
end

function Aop(d::Int)
	(d <= 1) && error("d must be larger than 1.")
	a = zeros(Float64, d, d)
	for i = 1:(d - 1)
		a[i, i+1] = sqrt(i)
	end
	return a
end

ADAGop(d::Int) = Array(transpose(Aop(d)))

Nop(d::Int) = ADAGop(d) * Aop(d)


function boson(;d::Int=5)
	_N = Nop(d)
	_N2 = _N * _N
	return Dict("a"=>Aop(d),"adag"=>ADAGop(d), "n"=>_N, "n2"=>_N2)
end

# <e^τH A e^-τH B> in the thermal state at inverse temperature β, on 0:β/n:β
function gf_imag(H, A, B, β::Real, n::Int)
	δτ = β / n
	τs = 0:δτ:β
	cache = eigencache(H)
	U, λs = cache.U, cache.λs
	# tr(e^{τλ} U'AU e^{-τλ} U'BU ρ) / tr ρ = Σₖₗ M[k,l] e^{(λ_k−λ_l)τ} with a time-independent M
	M = (U' * A * U) .* transpose((U' * B * U) * Diagonal(exp.(-β .* λs) ./ sum(exp, -β .* λs)))
	g(τ) = (f = exp.(λs .* τ); sum(M .* (f ./ f')))
	return g.(τs)
end

# <e^iHt A e^-iHt B> and <B e^iHt A e^-iHt>, on 0:t/n:t, for the state ρ (default: the
# thermal state at inverse temperature β)
function gf_real(H, A, B, β::Real, t::Real, n::Int, ρ=nothing)
	δt = t / n
	ts = 0:δt:t
	cache = eigencache(H)
	U, λs = cache.U, cache.λs
	ρ === nothing && (ρ = U * Diagonal(exp.(-β .* λs)) * U')
	tr_ρ = tr(ρ)
	UA, UB, Uρ = U' * A * U, U' * B * U, U' * ρ * U
	# as in gf_imag, with e^{i(λ_k−λ_l)t} and the two operator orders
	M_gt = UA .* transpose(UB * Uρ)
	M_ls = UA .* transpose(Uρ * UB)
	gt(tj) = (e = exp.(im .* λs .* tj); -im * sum(M_gt .* (e * e')) / tr_ρ)
	ls(tj) = (e = exp.(im .* λs .* tj); im * sum(M_ls .* (e * e')) / tr_ρ)
	return gt.(ts), ls.(ts)
end