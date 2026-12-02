# BoundaryDriving: a system band structure coupled on the left/right to discrete
# baths; the two baths must be of the same family, either both normal or both BCS
# (paired). BEC type baths are not supported.
"""
	struct BoundaryDriving{B<:Union{AbstractDiscreteNormalBath, AbstractDiscreteBCSBath}, M<:AbstractMatrix}

Boundary-driven model: a system with Hamiltonian `hsys`, coupled on the left and right to
discrete baths `leftbath` and `rightbath`; used for non-equilibrium transport simulations.
The two baths must be of the same family, either both normal (`AbstractDiscreteNormalBath`)
or both BCS (`AbstractDiscreteBCSBath`); BCS baths must have `μ = 0`.

For BCS baths the fermion modes are doubled into particle/hole branches: the system
occupies sites `1:2L` (`L = num_bands`; the particle-branch bands followed by their
hole-branch copies), and each bath frequency occupies the two sites `(2k-1, 2k)`
(particle branch first). The system particle branch couples to the bath particle modes and
the hole branch to the hole modes, and the pairing `-Δ` acts on each bath site pair. The
BCS-state functions (`cmatrix`, `thermocdm`, `separablecdm`, ...) return the
Bogoliubov-de Gennes doubled form of size `2·num_sites(m)` (see `bcs_cmatrix`).
"""
struct BoundaryDriving{B<:Union{AbstractDiscreteNormalBath, AbstractDiscreteBCSBath}, M<:AbstractMatrix}
	hsys::M
	leftbath::B
	rightbath::B
	function BoundaryDriving(hsys::AbstractMatrix, leftbath::AbstractDiscreteNormalBath, rightbath::AbstractDiscreteNormalBath)
		return new{Union{typeof(leftbath), typeof(rightbath)}, typeof(hsys)}(hsys, leftbath, rightbath)
	end
	function BoundaryDriving(hsys::AbstractMatrix, leftbath::AbstractDiscreteBCSBath, rightbath::AbstractDiscreteBCSBath)
		(leftbath.μ == 0 && rightbath.μ == 0) || throw(ArgumentError("BCS baths should have μ=0"))
		return new{Union{typeof(leftbath), typeof(rightbath)}, typeof(hsys)}(hsys, leftbath, rightbath)
	end
end

const NormalBoundaryDriving{B, M} = BoundaryDriving{B, M} where {B<:AbstractDiscreteNormalBath}
const BCSBoundaryDriving{B, M} = BoundaryDriving{B, M} where {B<:AbstractDiscreteBCSBath}

num_bands(m::BoundaryDriving) = size(m.hsys, 1)
num_sites(m::NormalBoundaryDriving) = num_bands(m) + num_sites(m.leftbath) + num_sites(m.rightbath)
num_sites(m::BCSBoundaryDriving) = 2 * num_bands(m) + num_sites(m.leftbath) + num_sites(m.rightbath)
Base.eltype(::Type{BoundaryDriving{B, M}}) where {B, M} = promote_type(eltype(B), eltype(M))
# the instance methods read the types from the fields: the bath type parameter can be a
# Union when the left/right baths have different concrete types (e.g. a BCS bath and a
# BCS vacuum bath), and eltype/particletype do not dispatch on Union types
Base.eltype(x::BoundaryDriving) = promote_type(eltype(x.leftbath), eltype(x.rightbath), eltype(x.hsys))
particletype(::Type{BoundaryDriving{B, M}}) where {B, M} = particletype(B)
particletype(x::BoundaryDriving) = particletype(x.leftbath)

# hamiltonian and cmatrix
function freehamiltonian(h::NormalBoundaryDriving; include_chemical::Bool=false)
	T = eltype(h)
	data = AdagATerm{T}[]

	hsys, leftbath, rightbath = h.hsys, h.leftbath, h.rightbath
	L = size(hsys, 1)
	for i in 1:L, j in 1:L
		c = hsys[i, j]
		if c != zero(c)
			push!(data, adaga(i, j, coeff=c))
		end
	end

	pos = L
	for (band, bj) in ((1, leftbath), (L, rightbath))
		Lj = num_sites(bj)
		ws = frequencies(bj)
		for j in 1:Lj
			wj = include_chemical ? ws[j] - bj.μ : ws[j]
			push!(data, adaga(pos+j, pos+j, coeff=wj))
		end
		pos += Lj
	end
	return NormalQuadraticHamiltonian(num_sites(h), data)	
end
"""
	hamiltonian(m::BoundaryDriving; include_chemical=false)

Construct the full quadratic Hamiltonian (system + left/right baths + couplings) of the
boundary-driven model; `include_chemical=true` absorbs the chemical potential into the bath
energies (normal baths only, where the result is a `NormalQuadraticHamiltonian`). For BCS
baths `μ = 0` is enforced at construction and the result is a
`GenericQuadraticHamiltonian`.
"""
function hamiltonian(h::NormalBoundaryDriving; include_chemical::Bool=false)
	leftbath, rightbath = h.leftbath, h.rightbath
	L = num_bands(h)
	ham = freehamiltonian(h, include_chemical=include_chemical)

	pos = L
	for (band, bj) in ((1, leftbath), (L, rightbath))
		Lj = num_sites(bj)
		fs = spectrumcouplings(bj)
		for j in 1:Lj
			t = adaga(band, pos + j, coeff=fs[j])
			push!(ham, t)
			push!(ham, t')
		end
		pos += Lj
	end
	return ham
end
function freehamiltonian(h::BCSBoundaryDriving)
	T = eltype(h)
	L = num_bands(h)
	ham = GenericQuadraticHamiltonian(T, num_sites(h))

	for i in 1:L, j in 1:L
		c = h.hsys[i, j]
		if c != zero(c)
			push!(ham, adaga(i, j, coeff=c))
			push!(ham, adaga(L+i, L+j, coeff=c))
		end
	end

	pos = 2L
	for b in (h.leftbath, h.rightbath)
		ws, Δ = frequencies(b), b.Δ
		for k in 1:length(ws)
			push!(ham, adaga(pos+2k-1, pos+2k-1, coeff=ws[k]))
			push!(ham, adaga(pos+2k, pos+2k, coeff=ws[k]))
			t = adagadag(pos+2k-1, pos+2k, coeff=-Δ)
			push!(ham, t)
			push!(ham, t')
		end
		pos += num_sites(b)
	end
	return ham
end
function hamiltonian(h::BCSBoundaryDriving)
	ham = freehamiltonian(h)
	L = num_bands(h)

	pos = 2L
	for (band, bj) in ((1, h.leftbath), (L, h.rightbath))
		fs = spectrumcouplings(bj)
		for k in 1:length(fs)
			t = adaga(band, pos+2k-1, coeff=fs[k])
			push!(ham, t)
			push!(ham, t')
			t = adaga(L+band, pos+2k, coeff=fs[k])
			push!(ham, t)
			push!(ham, t')
		end
		pos += num_sites(bj)
	end
	return ham
end


"""
	cmatrix(m::BoundaryDriving)

Return the coefficient matrix of the boundary-driven model (system + left/right baths +
couplings). For normal baths this is the `num_sites(m) × num_sites(m)` single-particle
matrix; for BCS baths this is the `2·num_sites(m) × 2·num_sites(m)` Bogoliubov-de Gennes
form (see `bcs_cmatrix`).
"""
function cmatrix(m::NormalBoundaryDriving)
	hsys, leftbath, rightbath = m.hsys, m.leftbath, m.rightbath
	L = size(hsys, 1)
	N = num_sites(leftbath) + L + num_sites(rightbath)
	h = zeros(eltype(hsys), N, N)
	h[1:L, 1:L] = hsys

	pos = L
	for (band, bj) in ((1, leftbath), (L, rightbath))
		Lj = num_sites(bj)
		ws, fs = frequencies(bj), spectrumcouplings(bj)
		for j in 1:Lj
			h[pos + j, pos + j] = ws[j]
			h[band, pos + j] = fs[j]
			h[pos + j, band] = fs[j]
		end
		pos += Lj
	end
	return h
end
function cmatrix(m::BCSBoundaryDriving)
	L = num_bands(m)
	T = eltype(m)
	N = num_sites(m)
	h = zeros(T, N, N)
	g = zeros(T, N, N)
	h[1:L, 1:L] = m.hsys
	h[L+1:2L, L+1:2L] = m.hsys

	pos = 2L
	for b in (m.leftbath, m.rightbath)
		ws, fs, Δ = frequencies(b), spectrumcouplings(b), b.Δ
		for k in 1:length(ws)
			h[pos+2k-1, pos+2k-1] = ws[k]
			h[pos+2k, pos+2k] = ws[k]
			g[pos+2k-1, pos+2k] = -Δ
		end
		pos += num_sites(b)
	end

	pos = 2L
	for (band, bj) in ((1, m.leftbath), (L, m.rightbath))
		fs = spectrumcouplings(bj)
		for k in 1:length(fs)
			h[band, pos+2k-1] = fs[k]
			h[pos+2k-1, band] = fs[k]
			h[L+band, pos+2k] = fs[k]
			h[pos+2k, L+band] = fs[k]
		end
		pos += num_sites(bj)
	end
	return bcs_cmatrix(h, g)
end

# thermal state
"""
	thermocdm(m::BoundaryDriving)

Construct the thermal equilibrium coefficient density matrix (cdm) of the boundary-driven
model; the cdm is a single-particle correlation matrix of the quadratic Hamiltonian, from
which all quadratic observables can be evaluated (for BCS baths in the Bogoliubov-de
Gennes doubled form). The left and right baths must have the same `β` (and `μ`; for BCS
baths `μ = 0` is enforced at construction).
"""
function thermocdm(m::NormalBoundaryDriving)
	β, μ = m.leftbath.β, m.leftbath.μ
	((β==m.rightbath.β) && (μ==m.rightbath.μ)) || throw(ArgumentError("thermocdm requires all the baths to have the same β and μ"))
	h = cmatrix(m)
	return thermocdm(particletype(m), eigencache(h), β=β, μ=μ)
end
function thermocdm(m::BCSBoundaryDriving)
	β = m.leftbath.β
	(β==m.rightbath.β) || throw(ArgumentError("thermocdm requires all the baths to have the same β"))
	h = cmatrix(m)
	cache = eigencache(h)
	return fermionicthermocdm(cache, β=β)
end

"""
	fermionicthermodm(m::BoundaryDriving)

Construct the thermal equilibrium (true) density matrix (dm) ρ = exp(-β(Ĥ-μN̂))/Z of the
boundary-driven model in the many-body Fock space. Note that this is the genuine density
matrix, not the coefficient density matrix (cdm, see `thermocdm`). The left and right
baths must have the same `β` (and `μ`; for BCS baths `μ = 0` is enforced at construction).
"""
function fermionicthermodm(m::NormalBoundaryDriving)
	(particletype(m) == Fermion) || throw(ArgumentError("Fermion particletype assumed"))
	β, μ = m.leftbath.β, m.leftbath.μ
	((β==m.rightbath.β) && (μ==m.rightbath.μ)) || throw(ArgumentError("thermodm requires all the baths to have the same β and μ"))
	h = hamiltonian(m, include_chemical=true)
	return fermionicthermodm(h, β=β)
end
function fermionicthermodm(m::BCSBoundaryDriving)
	(particletype(m) == Fermion) || throw(ArgumentError("Fermion particletype assumed"))
	β = m.leftbath.β
	(β==m.rightbath.β) || throw(ArgumentError("thermodm requires all the baths to have the same β"))
	h = hamiltonian(m)
	return fermionicthermodm(h, β=β)
end

# separable state
"""
	separablecdm(m::BoundaryDriving, ρ_sys)

Construct a separable coefficient density matrix (cdm) with the system initialized in
`ρ_sys` and the left/right baths in their own thermal equilibrium (for BCS baths in the
Bogoliubov-de Gennes doubled form of size `2·num_sites(m)`).
"""
function separablecdm(m::NormalBoundaryDriving, ρ_sys::AbstractMatrix)
	(size(ρ_sys) == size(m.hsys)) || throw(DimensionMismatch("Hamiltonian size mismatch with density matrix size"))
	leftbath, rightbath = m.leftbath, m.rightbath
	L = num_bands(m)
	N = num_sites(m)
	ρ = zeros(eltype(ρ_sys), N, N)
	ρ[1:L, 1:L] = ρ_sys

	pos = L
	for (band, bj) in ((1, leftbath), (L, rightbath))
		Lj = num_sites(bj)
		ρ[pos+1:pos+Lj, pos+1:pos+Lj] = thermocdm(bj)
		pos += Lj
	end
	return ρ
end
function separablecdm(m::BCSBoundaryDriving, ρ_sys::AbstractMatrix)
	(size(ρ_sys) == size(m.hsys)) || throw(DimensionMismatch("Hamiltonian size mismatch with density matrix size"))
	L = num_bands(m)
	Nl, Nr = div(num_sites(m.leftbath), 2), div(num_sites(m.rightbath), 2)
	ρ₀l, ρ₀r = thermocdm(m.leftbath), thermocdm(m.rightbath)
	T = promote_type(eltype(ρ_sys), eltype(ρ₀l))
	S = L + Nl + Nr
	ρ = zeros(T, 4S, 4S)

	# particle-branch block (top-left quadrant, model sites 1:2S)
	ρ[1:L, 1:L] = ρ_sys
	ρ[L+1:2L, L+1:2L] = ρ_sys
	ρ[2L+1:2L+2Nl, 2L+1:2L+2Nl] = ρ₀l[1:2Nl, 1:2Nl]
	ρ[2L+2Nl+1:2S, 2L+2Nl+1:2S] = ρ₀r[1:2Nr, 1:2Nr]

	# anomalous blocks (F and F')
	ρ[2L+1:2L+2Nl, 2S+2L+1:2S+2L+2Nl] = ρ₀l[1:2Nl, 2Nl+1:4Nl]
	ρ[2L+2Nl+1:2S, 2S+2L+2Nl+1:4S] = ρ₀r[1:2Nr, 2Nr+1:4Nr]
	ρ[2S+2L+1:2S+2L+2Nl, 2L+1:2L+2Nl] = ρ₀l[2Nl+1:4Nl, 1:2Nl]
	ρ[2S+2L+2Nl+1:4S, 2L+2Nl+1:2S] = ρ₀r[2Nr+1:4Nr, 1:2Nr]

	# hole (Nambu-partner) blocks
	id = Matrix(one(T) * I, L, L)
	ρ[2S+1:2S+L, 2S+1:2S+L] = id - transpose(ρ_sys)
	ρ[2S+L+1:2S+2L, 2S+L+1:2S+2L] = id - transpose(ρ_sys)
	ρ[2S+2L+1:2S+2L+2Nl, 2S+2L+1:2S+2L+2Nl] = ρ₀l[2Nl+1:4Nl, 2Nl+1:4Nl]
	ρ[2S+2L+2Nl+1:4S, 2S+2L+2Nl+1:4S] = ρ₀r[2Nr+1:4Nr, 2Nr+1:4Nr]
	return ρ
end

"""
	fermionicseparabledm(m::BoundaryDriving, sysdm)

Construct the separable (true) fermionic density matrix (dm) with the system initialized
in `sysdm` and the left/right baths in their own thermal equilibrium. Note that this is
the genuine density matrix in the many-body Fock space, not the coefficient density
matrix (cdm, see `separablecdm`). For BCS baths the system appears twice in the model
(particle branch and hole-branch copy) and both copies are initialized in `sysdm`;
`sysdm` should be number conserving (vanishing one-point functions), since the cdm
formalism cannot encode cross-copy one-point correlations and only then do `sysdm` and
`separablecdm` describe the same quadratic observables.
"""
function fermionicseparabledm(m::NormalBoundaryDriving, sysdm::AbstractMatrix)
	(particletype(m) == Fermion) || throw(ArgumentError("Fermion particletype assumed"))
	(size(sysdm, 1) == 2^(size(m.hsys, 1))) || throw(DimensionMismatch("Hamiltonian size mismatch with density operator size"))
	leftbath, rightbath = m.leftbath, m.rightbath
	ρ_l = fermionicthermodm(hamiltonian(leftbath, include_chemical=true), β=leftbath.β)
	ρ_r = fermionicthermodm(hamiltonian(rightbath, include_chemical=true), β=rightbath.β)
	return kron(sysdm, ρ_l, ρ_r)
end
function fermionicseparabledm(m::BCSBoundaryDriving, sysdm::AbstractMatrix)
	(particletype(m) == Fermion) || throw(ArgumentError("Fermion particletype assumed"))
	(size(sysdm, 1) == 2^(num_bands(m))) || throw(DimensionMismatch("Hamiltonian size mismatch with density operator size"))
	ρ_l = fermionicthermodm(hamiltonian(m.leftbath), β=m.leftbath.β)
	ρ_r = fermionicthermodm(hamiltonian(m.rightbath), β=m.rightbath.β)
	# the system appears twice in the doubled model (particle branch and its
	# hole-branch copy), both copies carry the same physical state
	return kron(sysdm, sysdm, ρ_l, ρ_r)
end

# currents
"""
	leftparticlecurrent_cmatrix(m::BoundaryDriving)
	rightparticlecurrent_cmatrix(m::BoundaryDriving)

Return the coefficient-matrix representation of the particle current operators at the
left/right contacts (used for averages with reduced density matrices). For BCS baths both
branch contacts contribute (the particle-branch band and its hole-branch copy); the
operator matrix is over the model sites `1:num_sites(m)`, to be contracted with the
particle-branch block of the Bogoliubov-de Gennes cdm.
"""
function leftparticlecurrent_cmatrix(m::NormalBoundaryDriving)
	N = num_sites(m)
	return _particlecurrent_util!(zeros(ComplexF64, N, N), m.leftbath, leftbathsites(m), 1)
end 
function rightparticlecurrent_cmatrix(m::NormalBoundaryDriving)
	N = num_sites(m)
	return _particlecurrent_util!(zeros(ComplexF64, N, N), m.rightbath, rightbathsites(m), num_bands(m))
end
function leftparticlecurrent_cmatrix(m::BCSBoundaryDriving)
	N = num_sites(m)
	L = num_bands(m)
	h = zeros(ComplexF64, N, N)
	fs = spectrumcouplings(m.leftbath)
	pos = 2L
	for k in 1:length(fs)
		h[pos+2k-1, 1] = -2im*fs[k]
		h[pos+2k, L+1] = -2im*fs[k]
	end
	return h
end
function rightparticlecurrent_cmatrix(m::BCSBoundaryDriving)
	N = num_sites(m)
	L = num_bands(m)
	h = zeros(ComplexF64, N, N)
	fs = spectrumcouplings(m.rightbath)
	pos = 2L + num_sites(m.leftbath)
	for k in 1:length(fs)
		h[pos+2k-1, L] = -2im*fs[k]
		h[pos+2k, 2L] = -2im*fs[k]
	end
	return h
end
"""
	leftheatcurrent_cmatrix(m::BoundaryDriving)
	rightheatcurrent_cmatrix(m::BoundaryDriving)

Return the coefficient-matrix representation of the heat current operators at the left/right
contacts (used for averages with reduced density matrices); see
`leftparticlecurrent_cmatrix` for the BCS conventions.
"""
function leftheatcurrent_cmatrix(m::NormalBoundaryDriving)
	N = num_sites(m)
	return _heatcurrent_util!(zeros(ComplexF64, N, N), m.leftbath, leftbathsites(m), 1)
end 
function rightheatcurrent_cmatrix(m::NormalBoundaryDriving)
	N = num_sites(m)
	return _heatcurrent_util!(zeros(ComplexF64, N, N), m.rightbath, rightbathsites(m), num_bands(m))
end
function leftheatcurrent_cmatrix(m::BCSBoundaryDriving)
	N = num_sites(m)
	L = num_bands(m)
	h = zeros(ComplexF64, N, N)
	ws, fs = frequencies(m.leftbath), spectrumcouplings(m.leftbath)
	pos = 2L
	for k in 1:length(fs)
		h[pos+2k-1, 1] = -2im*ws[k]*fs[k]
		h[pos+2k, L+1] = -2im*ws[k]*fs[k]
	end
	return h
end
function rightheatcurrent_cmatrix(m::BCSBoundaryDriving)
	N = num_sites(m)
	L = num_bands(m)
	h = zeros(ComplexF64, N, N)
	ws, fs = frequencies(m.rightbath), spectrumcouplings(m.rightbath)
	pos = 2L + num_sites(m.leftbath)
	for k in 1:length(fs)
		h[pos+2k-1, L] = -2im*ws[k]*fs[k]
		h[pos+2k, 2L] = -2im*ws[k]*fs[k]
	end
	return h
end

function leftbathsites(m::NormalBoundaryDriving) 
	L = num_bands(m)
	return L+1:L+num_sites(m.leftbath)
end
function rightbathsites(m::NormalBoundaryDriving)
	L = num_bands(m) + num_sites(m.leftbath)
	return L+1:L+num_sites(m.rightbath)
end
function leftbathsites(m::BCSBoundaryDriving) 
	L = 2 * num_bands(m)
	return L+1:L+num_sites(m.leftbath)
end
function rightbathsites(m::BCSBoundaryDriving)
	L = 2 * num_bands(m) + num_sites(m.leftbath)
	return L+1:L+num_sites(m.rightbath)
end


"""
	leftparticlecurrent_hamiltonian(m::BoundaryDriving)
	rightparticlecurrent_hamiltonian(m::BoundaryDriving)

Return the Hamiltonian representation of the particle current operators at the left/right
contacts (used for averages with full Fock-space density matrices); see
`leftparticlecurrent_cmatrix` for the BCS conventions.
"""
function leftparticlecurrent_hamiltonian(m::NormalBoundaryDriving)
	h = NormalQuadraticHamiltonian(ComplexF64, num_sites(m))
	return _particlecurrent_hamiltonian_util!(h, m.leftbath, leftbathsites(m), 1)
end 
function rightparticlecurrent_hamiltonian(m::NormalBoundaryDriving)
	h = NormalQuadraticHamiltonian(ComplexF64, num_sites(m))
	return _particlecurrent_hamiltonian_util!(h, m.rightbath, rightbathsites(m), num_bands(m))
end
function leftparticlecurrent_hamiltonian(m::BCSBoundaryDriving)
	h = NormalQuadraticHamiltonian(ComplexF64, num_sites(m))
	L = num_bands(m)
	fs = spectrumcouplings(m.leftbath)
	pos = 2L
	for k in 1:length(fs)
		push!(h, adaga(pos+2k-1, 1, coeff=-2im*fs[k]))
		push!(h, adaga(pos+2k, L+1, coeff=-2im*fs[k]))
	end
	return h
end
function rightparticlecurrent_hamiltonian(m::BCSBoundaryDriving)
	h = NormalQuadraticHamiltonian(ComplexF64, num_sites(m))
	L = num_bands(m)
	fs = spectrumcouplings(m.rightbath)
	pos = 2L + num_sites(m.leftbath)
	for k in 1:length(fs)
		push!(h, adaga(pos+2k-1, L, coeff=-2im*fs[k]))
		push!(h, adaga(pos+2k, 2L, coeff=-2im*fs[k]))
	end
	return h
end
"""
	leftheatcurrent_hamiltonian(m::BoundaryDriving)
	rightheatcurrent_hamiltonian(m::BoundaryDriving)

Return the Hamiltonian representation of the heat current operators at the left/right
contacts (used for averages with full Fock-space density matrices); see
`leftparticlecurrent_cmatrix` for the BCS conventions.
"""
function leftheatcurrent_hamiltonian(m::NormalBoundaryDriving)
	h = NormalQuadraticHamiltonian(ComplexF64, num_sites(m))
	return _heatcurrent_hamiltonian_util!(h, m.leftbath, leftbathsites(m), 1)
end 
function rightheatcurrent_hamiltonian(m::NormalBoundaryDriving)
	h = NormalQuadraticHamiltonian(ComplexF64, num_sites(m))
	return _heatcurrent_hamiltonian_util!(h, m.rightbath, rightbathsites(m), num_bands(m))
end
function leftheatcurrent_hamiltonian(m::BCSBoundaryDriving)
	h = NormalQuadraticHamiltonian(ComplexF64, num_sites(m))
	L = num_bands(m)
	ws, fs = frequencies(m.leftbath), spectrumcouplings(m.leftbath)
	pos = 2L
	for k in 1:length(fs)
		push!(h, adaga(pos+2k-1, 1, coeff=-2im*ws[k]*fs[k]))
		push!(h, adaga(pos+2k, L+1, coeff=-2im*ws[k]*fs[k]))
	end
	return h
end
function rightheatcurrent_hamiltonian(m::BCSBoundaryDriving)
	h = NormalQuadraticHamiltonian(ComplexF64, num_sites(m))
	L = num_bands(m)
	ws, fs = frequencies(m.rightbath), spectrumcouplings(m.rightbath)
	pos = 2L + num_sites(m.leftbath)
	for k in 1:length(fs)
		push!(h, adaga(pos+2k-1, L, coeff=-2im*ws[k]*fs[k]))
		push!(h, adaga(pos+2k, 2L, coeff=-2im*ws[k]*fs[k]))
	end
	return h
end

# the shared current-operator utilities `_particlecurrent_util!`,
# `_heatcurrent_util!`, `_particlecurrent_hamiltonian_util!` and
# `_heatcurrent_hamiltonian_util!` are defined in toulouse.jl
