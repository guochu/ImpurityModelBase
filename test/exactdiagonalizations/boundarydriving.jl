println("------------------------------------")
println("|        ED Boundary Driving       |")
println("------------------------------------")


@testset "BoundaryDriving Green's functions and currents" begin

	atol=1.0e-8

	βl = 10
	βr = 1
	μl = 0.5
	μr = -0.5

	δt = 0.6
	t = 1.8
	ts = collect(0:δt:t)

	# μ = 0
	dw = 1


	leftbath = discretebath(fermionicbath(semicircular(t=1), β=βl, μ=μl), δw=dw)
	rightbath = discretebath(fermionicbath(semicircular(t=1), β=βr, μ=μr), δw=dw)

	L = 2
	for T in (Float64, ComplexF64)

		hsys = random_hermitian(T, L)

		model = BoundaryDriving(hsys, leftbath, rightbath)
		@test num_sites(model) == 6

		ham = hamiltonian(model)
		h2 = cmatrix(ham)
		@test h2 ≈ cmatrix(model) atol=atol


		i = 1

		h1 = fermionoperator(ham)
		cache1 = eigencache(h1)
		a = fermionaoperator(num_sites(model), i)
		adag = a'


		# nonequilibrium greater and lesser

		rho_sys = random_dm(T, 2^L)
		dm = fermionicseparabledm(model, rho_sys)
		cdm = separablecdm(model, normal_quadratic_obs(rho_sys))
		@test normal_quadratic_obs(dm) ≈ cdm atol=atol

		g1 = -im .* correlation_2op_1t(h1, a, adag, dm, ts, cache1, reverse = false)
		l1 = im .* correlation_2op_1t(h1, adag, a, dm, ts, cache1, reverse = true)
		
		g2, l2 = freefermions_greater_lesser(h2, cdm, ts, i, i)

		@test g1 ≈ g2 atol=atol
		@test l1 ≈ l2 atol=atol


		# currents
		cache2 = eigencache(transpose(h2))

		rho1 = timeevo(dm, h1, -im*t, cache1)
		rho2_cdm = timeevo(cdm, cache2.m, im*t, cache2)
		rho1_cdm = normal_quadratic_obs(rho1)

		@test rho1_cdm ≈ rho2_cdm atol=atol


		ob_ham = leftparticlecurrent_hamiltonian(model)
		ob_cdm = leftparticlecurrent_cmatrix(model)
		@test cmatrix(ob_ham) ≈ ob_cdm atol=atol
		ob_m = fermionoperator(ob_ham)

		x = tr(ob_m * rho1)
		y = sum(ob_cdm .* rho2_cdm)
		@test x ≈ y atol=atol

		ob_ham = rightparticlecurrent_hamiltonian(model)
		ob_cdm = rightparticlecurrent_cmatrix(model)
		@test cmatrix(ob_ham) ≈ ob_cdm atol=atol
		ob_m = fermionoperator(ob_ham)

		x = tr(ob_m * rho1)
		y = sum(ob_cdm .* rho2_cdm)
		@test x ≈ y atol=atol

		ob_ham = leftheatcurrent_hamiltonian(model)
		ob_cdm = leftheatcurrent_cmatrix(model)
		@test cmatrix(ob_ham) ≈ ob_cdm atol=atol
		ob_m = fermionoperator(ob_ham)

		x = tr(ob_m * rho1)
		y = sum(ob_cdm .* rho2_cdm)
		@test x ≈ y atol=atol

		ob_ham = rightheatcurrent_hamiltonian(model)
		ob_cdm = rightheatcurrent_cmatrix(model)
		@test cmatrix(ob_ham) ≈ ob_cdm atol=atol
		ob_m = fermionoperator(ob_ham)

		x = tr(ob_m * rho1)
		y = sum(ob_cdm .* rho2_cdm)
		@test x ≈ y atol=atol
	end


end


@testset "BoundaryDriving: bath family guards" begin
	# the left and right baths must be of the same family (both normal or both BCS);
	# BCS baths must have μ = 0
	β = 10
	Δ = 0.4

	nb = discretebath(fermionicbath(semicircular(t=1), β=β), δw=1)
	bb = discretebath(bcsbath(fermionicbath(semicircular(t=1), β=β), Δ=Δ), δw=1)
	bbμ = discretebath(bcsbath(fermionicbath(semicircular(t=1), β=β, μ=0.3), Δ=Δ), δw=1)

	hsys = [0.2 0.1; 0.1 -0.3]

	m = BoundaryDriving(hsys, nb, nb)
	@test particletype(m) == Fermion
	@test eltype(m) == Float64

	m = BoundaryDriving(hsys, bb, bb)
	@test num_sites(m) == 2 * 2 + num_sites(bb) + num_sites(bb)

	@test_throws ArgumentError BoundaryDriving(hsys, bbμ, bbμ)
	@test_throws ArgumentError BoundaryDriving(hsys, bbμ, bb)
	@test_throws ArgumentError BoundaryDriving(hsys, bb, bbμ)
	@test_throws MethodError BoundaryDriving(hsys, nb, bb)
	@test_throws MethodError BoundaryDriving(hsys, bb, nb)
end


@testset "BoundaryDriving Green's functions and currents, BCS bath" begin
	atol = 1.0e-8

	β = 10
	δt = 0.6
	t = 1.8
	ts = collect(0:δt:t)

	# The full-Fock-space reference costs (2^N)³ per evolution step, and the BCS doubling
	# makes the site count grow fast: with L = 1, two two-mode baths give N = 10 sites
	# (1024-dimensional Fock space). The left bath keeps two modes and the right bath takes
	# one, so N = 8 (256 dimensions); baths of different sizes are covered as well.
	for (L, wsl, fsl, wsr, fsr) in ((1, [-0.7, 0.4], [0.5, 0.6], [0.3], [0.5]), (2, [0.3], [0.5], [0.3], [0.5]))
		for T in (Float64, ComplexF64)
			for Δ in (0.4, 0.2 + 0.3im)
				lb = discretebcsbath(wsl, fsl; β=β, Δ=Δ)
				rb = discretebcsbath(wsr, fsr; β=β, Δ=Δ)

				hsys = random_hermitian(T, L)

				model = BoundaryDriving(hsys, lb, rb)
				N = num_sites(model)
				@test N == 2L + num_sites(lb) + num_sites(rb)

				ham = hamiltonian(model)
				@test size(cmatrix(model)) == (2N, 2N)
				@test cmatrix(ham) ≈ cmatrix(model) atol=atol

				h1 = fermionoperator(ham)
				cache1 = eigencache(h1)
				a = fermionaoperator(N, 1)
				adag = a'

				# thermal state (dm, cdm)
				dm = fermionicthermodm(model)
				@test dm ≈ fermionicthermodm(ham, β=β) atol=atol
				cdm = thermocdm(model)
				@test cdm ≈ fermionicthermocdm(eigencache(cmatrix(ham)), β=β) atol=atol
				@test generic_quadratic_obs(dm) ≈ cdm atol=atol

				# equilibrium greater and lesser (normal and anomalous)
				g1 = -im .* correlation_2op_1t(h1, a, adag, dm, ts, cache1, reverse = false)
				l1 = im .* correlation_2op_1t(h1, adag, a, dm, ts, cache1, reverse = true)
				g2, l2 = freefermions_greater_lesser(cmatrix(ham), cdm, ts, 1, 1)
				@test g1 ≈ g2 atol=atol
				@test l1 ≈ l2 atol=atol

				# anomalous (pair) correlation: the hole-branch copy of band 1 sits at site L+1
				adag1 = fermionadagoperator(N, 1)
				adag2 = fermionadagoperator(N, L+1)
				g3 = -im .* correlation_2op_1t(h1, adag1, adag2, dm, ts, cache1, reverse = false)
				l3 = im .* correlation_2op_1t(h1, adag2, adag1, dm, ts, cache1, reverse = true)
				g4, l4 = freefermions_greater_lesser(cmatrix(ham), cdm, ts, N+1, L+1)
				@test g3 ≈ g4 atol=atol
				@test l3 ≈ l4 atol=atol

				# separable state (nonequilibrium); the system dm must be number
				# conserving so that the cdm and the dm describe the same quadratic
				# observables (the doubled model has two system copies and the cdm
				# cannot encode cross-copy one-point correlations)
				hsys_sys = random_hermitian(T, L)
				sysdm = fermionicthermodm(random_normalquadratichamiltonian(hsys_sys), β=1.0)
				dm0 = fermionicseparabledm(model, sysdm)
				cdm0 = separablecdm(model, normal_quadratic_obs(sysdm))
				@test generic_quadratic_obs(dm0) ≈ cdm0 atol=atol

				g1 = -im .* correlation_2op_1t(h1, a, adag, dm0, ts, cache1, reverse = false)
				l1 = im .* correlation_2op_1t(h1, adag, a, dm0, ts, cache1, reverse = true)
				g2, l2 = freefermions_greater_lesser(cmatrix(ham), cdm0, ts, 1, 1)
				@test g1 ≈ g2 atol=atol
				@test l1 ≈ l2 atol=atol

				# time evolution
				cache2 = eigencache(transpose(cmatrix(model)))
				rho1 = timeevo(dm0, h1, -im*t, cache1)
				rho2_cdm = timeevo(cdm0, cache2.m, im*t, cache2)
				rho1_cdm = generic_quadratic_obs(rho1)
				@test rho1_cdm ≈ rho2_cdm atol=atol

				# currents: both branch contacts contribute; the operator matrix is over
				# the model sites and contracts with the particle-branch block of the cdm
				for (fh, fc) in ((leftparticlecurrent_hamiltonian, leftparticlecurrent_cmatrix),
								(rightparticlecurrent_hamiltonian, rightparticlecurrent_cmatrix),
								(leftheatcurrent_hamiltonian, leftheatcurrent_cmatrix),
								(rightheatcurrent_hamiltonian, rightheatcurrent_cmatrix))
					ob_ham = fh(model)
					ob_cdm = fc(model)
					@test cmatrix(ob_ham) ≈ ob_cdm atol=atol
					ob_m = fermionoperator(ob_ham)

					x = tr(ob_m * rho1)
					y = sum(ob_cdm .* rho2_cdm[1:N, 1:N])
					@test x ≈ y atol=atol
				end
			end
		end
	end
end


@testset "BoundaryDriving, BCS bath: Δ=0 reduces to normal" begin
	atol = 1.0e-8

	β = 10
	L = 2
	ws = [-0.7, 0.4, 0.5]
	fs = [0.5, 0.6, 0.4]
	hsys = random_hermitian(Float64, L)
	ρ_sys = [0.3 0.1; 0.1 0.6]

	nlb = discretefermionicbath(ws, fs; β=β)
	nrb = discretefermionicbath(ws, fs; β=β)
	blb = discretebcsbath(ws, fs; β=β, Δ=0)
	brb = discretebcsbath(ws, fs; β=β, Δ=0)

	nm = BoundaryDriving(hsys, nlb, nrb)
	bm = BoundaryDriving(hsys, blb, brb)

	# site map normal → BCS particle branch: bands 1:L, then the particle site of each
	# left/right bath frequency pair
	Nl = length(ws)
	perm = vcat(1:L,
				[2L + 2k - 1 for k in 1:Nl],
				[2L + 2Nl + 2k - 1 for k in 1:Nl])

	@test cmatrix(bm)[perm, perm] ≈ cmatrix(nm) atol=atol
	@test thermocdm(bm)[perm, perm] ≈ thermocdm(nm) atol=atol
	@test separablecdm(bm, ρ_sys)[perm, perm] ≈ separablecdm(nm, ρ_sys) atol=atol
end


@testset "BoundaryDriving, BCS vacuum bath" begin
	# one finite-temperature BCS bath and one zero-temperature BCS vacuum bath: same
	# family, different concrete types (the bath type parameter is a Union)
	β = 5
	Δ = 0.4

	lb = discretebath(bcsbath(fermionicbath(semicircular(t=1), β=β), Δ=Δ), δw=1)
	rb = discretebcsvacuum([-1.0, 0.0, 1.0], [0.4, 0.5, 0.4], Δ=Δ)

	hsys = [0.2 0.1; 0.1 -0.3]
	model = BoundaryDriving(hsys, lb, rb)
	@test num_sites(model) == 2 * 2 + num_sites(lb) + num_sites(rb)
	@test cmatrix(hamiltonian(model)) ≈ cmatrix(model) atol=1.0e-8
	@test size(cmatrix(model)) == (2 * num_sites(model), 2 * num_sites(model))

	# equilibrium states require equal β: the vacuum bath has β = Inf
	@test_throws ArgumentError thermocdm(model)
	@test_throws ArgumentError fermionicthermodm(model)
end