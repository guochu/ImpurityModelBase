println("------------------------------------")
println("|         ED Toulouse Model        |")
println("------------------------------------")



@testset "Toulouse Green's functions, normal bath" begin
	# normal
	atol=1.0e-8

	β = 10
	δτ = 1
	τs = collect(0:δτ:β)
	δt = 0.7
	t = 3.5
	ts = collect(0:δt:t)

	# μ = 0
	dw = 0.5

	ϵ_d = -0.5

	for μ in (0.5, 0, -0.5)
		b = discretebath(fermionicbath(semicircular(t=1), β=β, μ=μ), δw=dw)
		model = Toulouse(b, ϵ_d = ϵ_d)
		@test num_sites(model) == 5

		ham = hamiltonian(model)
		@test cmatrix(ham) ≈ cmatrix(model) atol=atol

		h = fermionoperator(ham)
		cache = eigencache(h)
		chemical = zero(h)
		for i in 2:num_sites(model)
			chemical .+= fermiondensityoperator(num_sites(model), i)
		end

		a = fermionaoperator(num_sites(model), 1)
		adag = a'

		h1 = h - μ * chemical
		cache1 = eigencache(h1)
			
		# Matsubara Green's function
		g1 = correlation_2op_1τ(h1, a, adag, τs, cache1, β=β)
		g2 = toulouse_Gτ(model, τs)

		@test g1 ≈ g2 atol=atol

		g3 = [toulouse_Gτ(b, τ, ϵ_d=ϵ_d) for τ in τs]

		@test norm(g1 - g3) / norm(g1) < 1.0e-3

		# equilibrium greater and lesser
		hh = hamiltonian(model, include_chemical=true)
		dm = fermionicthermodm(hh, β=β)
		@test dm ≈ thermodm(model) atol=atol
		g1 = -im .* correlation_2op_1t(h, a, adag, dm, ts, cache, reverse = false)
		l1 = im .* correlation_2op_1t(h, adag, a, dm, ts, cache, reverse = true)

		cdm = fermionicthermocdm(eigencache(cmatrix(hh)), β=β)
		@test cdm ≈ thermocdm(model) atol=atol
		@test normal_quadratic_obs(dm) ≈ cdm atol=atol
		g2, l2 = freefermions_greater_lesser(cmatrix(ham), cdm, ts, 1, 1)

		@test g1 ≈ g2 atol=atol
		@test l1 ≈ l2 atol=atol

		g3, l3 = toulouse_greater_lesser(model, ts)

		@test g1 ≈ g3 atol=atol
		@test l1 ≈ l3 atol=atol

		# gt = [toulouse_Gt(b, t, ϵ_d=ϵ_d) for t in ts]

		# gt0 = g3 - l3
		# @test norm(gt - gt0) / norm(gt0) < 1.0e-3

		# nonequilibrium greater and lesser
		dm = separabledm(model)
		cdm = separablecdm(model)
		@test normal_quadratic_obs(dm) ≈ cdm atol=atol

		g1 = -im .* correlation_2op_1t(h, a, adag, dm, ts, cache, reverse = false)
		l1 = im .* correlation_2op_1t(h, adag, a, dm, ts, cache, reverse = true)
		
		g2, l2 = toulouse_neq_greater_lesser(model, ts)	

		@test g1 ≈ g2 atol=atol
		@test l1 ≈ l2 atol=atol
	end
end


@testset "Toulouse model: currents" begin
	# normal
	atol=1.0e-8

	β = 10
	t = 3.5

	# μ = 0
	dw = 0.5

	ϵ_d = -0.5

	for μ in (0.5, 0, -0.5)
		b = discretebath(fermionicbath(semicircular(t=1), β=β, μ=μ), δw=dw)
		model = Toulouse(b, ϵ_d = ϵ_d)

		ham = hamiltonian(model)
		h1 = fermionoperator(ham)
		h2 = cmatrix(model)

		dm = separabledm(model)
		cdm = separablecdm(model)

		cache1 = eigencache(h1)
		cache2 = eigencache(transpose(h2))


		rho1 = timeevo(dm, h1, -im*t, cache1)
		rho2_cdm = timeevo(cdm, cache2.m, im*t, cache2)
		rho1_cdm = normal_quadratic_obs(rho1)

		@test rho1_cdm ≈ rho2_cdm atol=atol

		ob_ham = particlecurrent_hamiltonian(model)
		ob_cdm = particlecurrent_cmatrix(model)
		@test cmatrix(ob_ham) ≈ ob_cdm atol=atol
		ob_m = fermionoperator(ob_ham)

		x = tr(ob_m * rho1)
		y = sum(ob_cdm .* rho2_cdm)
		@test x ≈ y atol=atol

		ob_ham = heatcurrent_hamiltonian(model)
		ob_cdm = heatcurrent_cmatrix(model)
		@test cmatrix(ob_ham) ≈ ob_cdm atol=atol
		ob_m = fermionoperator(ob_ham)

		x = tr(ob_m * rho1)
		y = sum(ob_cdm .* rho2_cdm)
		@test x ≈ y atol=atol
	end
end


@testset "Toulouse model: currents, BCS bath" begin
	# both branch contacts contribute (impurity particle-branch site 1 and its
	# hole-branch copy site 2); the N×N operator matrix contracts with the
	# particle-branch block of the BdG cdm (same conventions as the
	# BoundaryDriving BCS currents)
	atol = 1.0e-8

	β = 10
	t = 3.5

	# μ = 0
	dw = 1

	ϵ_d = -0.5

	for Δ in (0.4, 0.2 + 0.3*im)
		b = discretebath(bcsbath(fermionicbath(semicircular(t=1), β=β), Δ=Δ), δw=dw)
		model = Toulouse(b, ϵ_d=ϵ_d)
		@test num_sites(model) == 6

		ham = hamiltonian(model)
		@test cmatrix(ham) ≈ cmatrix(model) atol=atol
		h1 = fermionoperator(ham)
		h2 = cmatrix(model)

		dm = separabledm(model)
		cdm = separablecdm(model)
		@test generic_quadratic_obs(dm) ≈ cdm atol=atol

		cache1 = eigencache(h1)
		cache2 = eigencache(transpose(h2))

		rho1 = timeevo(dm, h1, -im*t, cache1)
		rho2_cdm = timeevo(cdm, cache2.m, im*t, cache2)

		N = num_sites(model)
		fs, ws = spectrumcouplings(b), frequencies(b)

		# independent anchor: the current operator is i[H_T, X] with X the impurity
		# number (particle) / diagonal bath energy (heat); build it from the model's
		# own coupling terms, bypassing the −2i entry convention under test
		ht = NormalQuadraticHamiltonian(ComplexF64, N)
		for k in 1:length(fs)
			tt = adaga(1, 2k+1, coeff=fs[k])
			push!(ht, tt)
			push!(ht, tt')
			tt = adaga(2, 2k+2, coeff=fs[k])
			push!(ht, tt)
			push!(ht, tt')
		end
		htm = fermionoperator(ht)
		ndot = fermiondensityoperator(N, 1) + fermiondensityoperator(N, 2)
		hb0 = zero(ndot)
		for k in 1:length(ws)
			hb0 += ws[k] * (fermiondensityoperator(N, 2k+1) + fermiondensityoperator(N, 2k+2))
		end

		# equilibrium net current vanishes (μ = 0); only the real part is the
		# physical current — the operator matrix is not Hermitian and its
		# expectation carries an O(1) imaginary part
		dmeq = thermodm(model)

		for (fh, fc, xop, sgn) in ((particlecurrent_hamiltonian, particlecurrent_cmatrix, ndot, -1),
								(heatcurrent_hamiltonian, heatcurrent_cmatrix, hb0, +1))
			ob_ham = fh(model)
			ob_cdm = fc(model)
			@test cmatrix(ob_ham) ≈ ob_cdm atol=atol
			ob_m = fermionoperator(ob_ham)

			x = tr(ob_m * rho1)
			y = sum(ob_cdm .* rho2_cdm[1:N, 1:N])      # particle-branch block of the BdG cdm
			@test x ≈ y atol=atol

			# ⟨i[H_T, X]⟩ is Hermitian-real; the particle current differs from it by
			# the dot-side sign (Re J = −d⟨n₁+n₂⟩/dt), while the heat current has no
			# d/dt reading (the pairing term does not conserve the diagonal bath
			# energy) and equals ⟨i[H_T, H_bath⁰]⟩ directly
			xcomm = tr(im * (htm * xop - xop * htm) * rho1)
			@test real(x) ≈ sgn * real(xcomm) atol=atol
			@test abs(real(x)) > 1e-3                  # driven (ϵ_d ≠ 0 level vs μ = 0 bath)

			# equilibrium net current vanishes
			@test abs(real(tr(ob_m * dmeq))) < 1e-8
		end
	end
end


@testset "Toulouse Green's functions, bosonic normal bath" begin
	atol = 1.0e-8
	rtol = 1.0e-2

	β = 10
	δτ = 1
	τs = collect(0:δτ:β)
	δt = 0.7
	t = 3.5
	ts = collect(0:δt:t)

	# the bosonic Fock space has d^num_sites dimensions: with δw = 1 the bath has two
	# modes (64 dimensions), against the four modes (1024 dimensions) of δw = 0.5
	dw = 1.0
	d = 4

	ϵ_d = 1.0

	for μ in (-2.0, -3.0)
		b = discretebath(bosonicbath(semicircular(t=1), β=β, μ=μ), δw=dw)
		model = Toulouse(b, ϵ_d = ϵ_d)
		@test num_sites(model) == 3

		ham = hamiltonian(model)
		@test cmatrix(ham) ≈ cmatrix(model) atol=atol

		h = bosonoperator(ham, d=d)
		cache = eigencache(h)

		a = bosonaoperator(num_sites(model), 1, d=d)
		adag = a'

		# chemical-potential-shifted Hamiltonian (μ subtracted only on bath sites),
		# mirroring the fermionic reference: toulouse_Gτ/toulouse_greater_lesser
		# apply the same shift internally
		chemical = zero(h)
		for i in 2:num_sites(model)
			chemical .+= bosondensityoperator(num_sites(model), i, d=d)
		end
		h1 = h - μ * chemical
		cache1 = eigencache(h1)

		hh = hamiltonian(model, include_chemical=true)

		# thermal state (cdm and full dm)
		cdm = bosonicthermocdm(eigencache(cmatrix(hh)), β=β)
		@test cdm ≈ thermocdm(model) atol=atol

		dm = bosonicthermodm(hh, β=β, d=d)
		@test dm ≈ thermodm(model, d=d) atol=atol

		cdm2 = boson_normal_quadratic_obs(dm, d=d)
		@test norm(cdm2 - cdm) / norm(cdm) < rtol

		# Matsubara Green's function
		g1 = correlation_2op_1τ(h1, a, adag, τs, cache1, β=β)
		g2 = toulouse_Gτ(model, τs)
		@test norm(g1 - g2) / norm(g2) < rtol

		# equilibrium greater and lesser
		g1 = -im .* correlation_2op_1t(h, a, adag, dm, ts, cache, reverse = false)
		l1 = im .* correlation_2op_1t(h, adag, a, dm, ts, cache, reverse = true)

		g3, l3 = toulouse_greater_lesser(model, ts)
		@test norm(g1 - g3) / norm(g3) < rtol
		@test norm(l1 - l3) / norm(l3) < rtol

		# nonequilibrium greater and lesser
		dm = separabledm(model, d=d)
		cdm = separablecdm(model)
		@test norm(boson_normal_quadratic_obs(dm, d=d) - cdm) / norm(cdm) < rtol

		g1 = -im .* correlation_2op_1t(h, a, adag, dm, ts, cache, reverse = false)
		l1 = im .* correlation_2op_1t(h, adag, a, dm, ts, cache, reverse = true)

		g2, l2 = toulouse_neq_greater_lesser(model, ts)
		@test norm(g1 - g2) / norm(g2) < rtol
		@test norm(l1 - l2) / norm(l2) < rtol
	end
end


@testset "Toulouse Green's functions, BCS bath" begin
	atol=1.0e-8

	β = 10
	δτ = 1
	τs = collect(0:δτ:β)
	δt = 0.7
	t = 3.5
	ts = collect(0:δt:t)

	dw = 1

	ϵ_d = -0.5

	for Δ in (0.4, 0.2+0.3*im)
		b = discretebath(bcsbath(fermionicbath(semicircular(t=1), β=β), Δ=Δ), δw=dw)
		model = Toulouse(b, ϵ_d = ϵ_d)
		@test num_sites(model) == 6

		ham = hamiltonian(model)
		@test cmatrix(ham) ≈ cmatrix(model) atol=atol

		h = fermionoperator(ham)

		a = fermionaoperator(num_sites(ham), 1)
		adag = a'

		cache = eigencache(h)
			
		# Matsubara Green's function
		g1 = correlation_2op_1τ(h, a, adag, τs, cache, β=β)
		g2 = toulouse_Gτ(model, τs)

		@test g1 ≈ g2 atol=atol

		# equilibrium greater and lesser

		dm = fermionicthermodm(ham, β=β)
		@test dm ≈ thermodm(model) atol=atol
		g1 = -im .* correlation_2op_1t(h, a, adag, dm, ts, cache, reverse = false)
		l1 = im .* correlation_2op_1t(h, adag, a, dm, ts, cache, reverse = true)

		cdm = fermionicthermocdm(eigencache(cmatrix(ham)), β=β)
		@test cdm ≈ thermocdm(model) atol=atol
		@test generic_quadratic_obs(dm) ≈ cdm atol=atol
		g2, l2 = freefermions_greater_lesser(cmatrix(ham), cdm, ts, 1, 1)

		@test g1 ≈ g2 atol=atol
		@test l1 ≈ l2 atol=atol

		g3, l3 = toulouse_greater_lesser(model, ts)

		@test g1 ≈ g3 atol=atol
		@test l1 ≈ l3 atol=atol

		adag1 = fermionadagoperator(num_sites(ham), 1)
		adag2 = fermionadagoperator(num_sites(ham), 2)

		g4 = -im .* correlation_2op_1t(h, adag1, adag2, dm, ts, cache, reverse = false)
		l4 = im .* correlation_2op_1t(h, adag2, adag1, dm, ts, cache, reverse = true)

		g5, l5 = freefermions_greater_lesser(cmatrix(ham), cdm, ts, num_sites(ham)+1, 2)

		@test g4 ≈ g5 atol=atol
		@test l4 ≈ l5 atol=atol

		# nonequilibrium greater and lesser
		dm = separabledm(model)
		cdm = separablecdm(model)
		@test generic_quadratic_obs(dm) ≈ cdm atol=atol

		g1 = -im .* correlation_2op_1t(h, a, adag, dm, ts, cache, reverse = false)
		l1 = im .* correlation_2op_1t(h, adag, a, dm, ts, cache, reverse = true)
		
		g2, l2 = toulouse_neq_greater_lesser(model, ts)	

		@test g1 ≈ g2 atol=atol
		@test l1 ≈ l2 atol=atol
	end
end

@testset "Toulouse Green's functions, normal bath: long-time check" begin
	# merged from ed_toulouse.jl (full-Hamiltonian method at longer time)
	atol=1.0e-8

	β = 10
	δτ = 1
	τs = collect(0:δτ:β)
	δt = 0.7
	t = 7
	ts = collect(0:δt:t)

	# μ = 0
	dw = 0.5

	ϵ_d = -0.5

	for μ in (0.5, 0, -0.5)
		b = discretebath(fermionicbath(semicircular(t=1), β=β, μ=μ), δw=dw)
		model = Toulouse(b, ϵ_d = ϵ_d)

		ham = hamiltonian(model)
		# @test cmatrix(ham) ≈ cmatrix(model) atol=atol

		h = fermionoperator(ham)
		chemical = zero(h)
		for i in 2:num_sites(model)
			chemical .+= fermiondensityoperator(num_sites(model), i)
		end

		a = fermionaoperator(num_sites(model), 1)
		adag = a'

		h1 = h - μ * chemical
		cache1 = eigencache(h1)
		cache = eigencache(h)
			
		# Matsubara Green's function
		g1 = correlation_2op_1τ(h1, a, adag, τs, cache1, β=β)
		g2 = toulouse_Gτ(model, τs)

		@test g1 ≈ g2 atol=atol

		# equilibrium greater and lesser
		hh = hamiltonian(model, include_chemical=true)
		dm = fermionicthermodm(hh, β=β)
		@test dm ≈ thermodm(model) atol=atol
		g1 = -im .* correlation_2op_1t(h, a, adag, dm, ts, cache, reverse = false)
		l1 = im .* correlation_2op_1t(h, adag, a, dm, ts, cache, reverse = true)

		cdm = fermionicthermocdm(eigencache(cmatrix(hh)), β=β)
		g2, l2 = freefermions_greater_lesser(cmatrix(ham), cdm, ts, 1, 1)

		@test g1 ≈ g2 atol=atol
		@test l1 ≈ l2 atol=atol

		g3, l3 = toulouse_greater_lesser(model, ts)

		@test g1 ≈ g3 atol=atol
		@test l1 ≈ l3 atol=atol

		# nonequilibrium greater and lesser
		dm = separabledm(model)
		
	end

	
	


end
