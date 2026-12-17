# Tests of the arithmetic that computes minimal polynomials directly,
# checked against the general composed-polynomial-and-factor path.

using Test
using Random
using AlgebraicNumbers
import AlgebraicNumbers: composed_sum, composed_product, composed_power, inflate,
	irreducible_factors, integer_poly, canonical_poly, shift_roots, scale_roots,
	square_roots, inflation_irreducible, square
const Nemo = AlgebraicNumbers.Nemo

# Random irreducible integer polynomials of small degree.
function random_irreducibles(rng, n)
	fs = Vector{BigInt}[]
	while length(fs) < n
		d = rand(rng, 1:5)
		c = canonical_poly(vcat(BigInt.(rand(rng, -6:6, d)), BigInt(rand(rng, 1:3))))
		(length(c) < 2 || iszero(c[1])) && continue
		g = irreducible_factors(c)
		length(g) == 1 && degree(g[1]) >= 2 && push!(fs, g[1])
	end
	return fs
end
degree(c) = length(c) - 1

# An AlgebraicNumber for each root of f, via the general constructor.
function all_roots(f)
	R = Nemo.roots(Nemo.AcbField(128), AlgebraicNumbers.to_nemo(f))
	return [AlgebraicNumber(f, Complex{BigFloat}(BigFloat(Nemo.real(r)), BigFloat(Nemo.imag(r)))) for r in R]
end
# The approximate value, for cross-checking root selection.
c64(x) = Complex{Float64}(x)

# Composed polynomials as resultants: Res_y(f(y), g(t - y)), Res_y(f(y),
# y^e g(t / y)) and Res_y(f(y), t - y^k), up to normalization.
function resultant_poly(f, G)
	R, t = Nemo.polynomial_ring(Nemo.ZZ, :t)
	S, y = Nemo.polynomial_ring(R, :y)
	F = sum(f[i+1] * y^i for i in 0:degree(f))
	r = Nemo.resultant(F, G(t, y))
	return canonical_poly(BigInt[BigInt(Nemo.coeff(r, i)) for i in 0:Nemo.degree(r)])
end

@testset "composed polynomials" begin
	rng = MersenneTwister(6)
	for _ in 1:60
		f = canonical_poly(vcat(BigInt.(rand(rng, -9:9, rand(rng, 1:5))), BigInt(rand(rng, 1:4))))
		g = canonical_poly(vcat(BigInt.(rand(rng, -9:9, rand(rng, 1:4))), BigInt(rand(rng, 1:4))))
		(degree(f) < 1 || degree(g) < 1 || iszero(f[1]) || iszero(g[1])) && continue
		e = degree(g)
		@test composed_sum(f, g) == resultant_poly(f, (t, y) -> sum(g[i+1] * (t - y)^i for i in 0:e))
		@test composed_product(f, g) == resultant_poly(f, (t, y) -> sum(g[i+1] * t^i * y^(e - i) for i in 0:e))
		for k in (2, 3, 5)
			@test composed_power(f, k) == resultant_poly(f, (t, y) -> t - y^k)
		end
	end
end

@testset "root transformations" begin
	rng = MersenneTwister(1)
	for f in random_irreducibles(rng, 40)
		for q in (big(3) // 1, big(-2) // 5, big(7) // 4)
			@test shift_roots(f, q) == composed_sum(f, integer_poly([-q, one(q)]))
			@test scale_roots(f, q) == composed_product(f, integer_poly([-q, one(q)]))
		end
		# Squares: equal to the composed power when f is not even, and to its
		# squarefree part (the only irreducible factor) in general.
		@test [square_roots(f)] == irreducible_factors(composed_power(f, 2))
		# Capelli certificates never claim a reducible polynomial irreducible.
		for x in all_roots(f), n in (2, 3, 4, 6)
			inflation_irreducible(x, n) && @test length(irreducible_factors(inflate(f, n))) == 1
		end
	end
end

@testset "rational operands" begin
	rng = MersenneTwister(2)
	for f in random_irreducibles(rng, 10), x in all_roots(f)
		for q in (2, -3, 1 // 4, -5 // 3, big(10)^20 // 7)
			@test minpoly(x + q) == shift_roots(f, Rational{BigInt}(q))
			@test c64(x + q) ≈ c64(x) + q
			@test c64(q - x) ≈ q - c64(x)
			@test (x + q) - q == x
			@test c64(q * x) ≈ q * c64(x)
			@test c64(x / q) ≈ c64(x) / q
			@test (x * q) / q == x
			# Dyadic q transform the isolating box exactly.
			@test check_isolated(x + q) && check_isolated(q * x)
			@test c64(q / x) ≈ q / c64(x)
		end
		@test x * 0 == 0 && 0 * x == 0
		@test x + 0 === x && 1 * x === x
	end
	@test_throws DivideError sqrt(AlgebraicNumber(2)) / 0
	@test sqrt(AlgebraicNumber(2)) * true == sqrt(AlgebraicNumber(2))
	@test 2 == AlgebraicNumber(2) && AlgebraicNumber(1 // 2) == 1 // 2
	@test sqrt(AlgebraicNumber(2)) != 2
end

@testset "pure quadratic radicals" begin
	rads = [sqrt(AlgebraicNumber(q)) for q in (2, 3, 8, 1 // 2, 18, 12, -1, -2, -8, -3, 6, -6)]
	rads = vcat(rads, -1 .* rads)
	for a in rads, b in rads
		@test c64(a * b) ≈ c64(a) * c64(b)
		@test c64(a + b) ≈ c64(a) + c64(b) atol = 1e-12
		@test c64(a - b) ≈ c64(a) - c64(b) atol = 1e-12
		@test c64(a / b) ≈ c64(a) / c64(b)
		# Against the general path.
		@test [minpoly(a * b)] == filter(g -> g == minpoly(a * b),
			irreducible_factors(composed_product(minpoly(a), minpoly(b))))
	end
	s2, s8 = sqrt(AlgebraicNumber(2)), sqrt(AlgebraicNumber(8))
	@test s2 * s8 == 4
	@test (-s2) * s8 == -4
	@test (-s2) * (-s8) == 4
	i2, i8 = sqrt(AlgebraicNumber(-2)), sqrt(AlgebraicNumber(-8))
	@test i2 * i8 == -4
	@test i2 * (-i8) == 4
	@test sqrt(AlgebraicNumber(1 // 2)) * sqrt(AlgebraicNumber(1 // 8)) == 1 // 4
	@test s2 * sqrt(AlgebraicNumber(3)) == sqrt(AlgebraicNumber(6))
	@test s2 * sqrt(AlgebraicNumber(-3)) == sqrt(AlgebraicNumber(-6))
	@test s2 + s8 == 3 * s2
	@test s2 - s8 == -s2
	@test iszero(s2 - s2)
	@test minpoly(s2 * sqrt(AlgebraicNumber(3))) == BigInt[-6, 0, 1]
	@test s2^5 == 4 * s2 && s2^6 == 8 && s2^-3 == s2 / 4
end

@testset "squares and powers" begin
	rng = MersenneTwister(3)
	for f in random_irreducibles(rng, 15), x in all_roots(f)
		@test c64(square(x)) ≈ c64(x)^2
		@test x^2 == x * x
		@test c64(x^4) ≈ c64(x)^4
		@test c64(x^6) ≈ c64(x)^6
	end
	@test minpoly(cbrt(AlgebraicNumber(2))^2) == BigInt[-4, 0, 0, 1]
	@test minpoly((sqrt(AlgebraicNumber(2)) + sqrt(AlgebraicNumber(3)))^2) == BigInt[1, -10, 1]
end

@testset "roots" begin
	rng = MersenneTwister(4)
	for f in random_irreducibles(rng, 10), x in all_roots(f), n in (2, 3, 4)
		r = root(x, n)
		@test r^n == x
		@test c64(r) ≈ c64(x)^(1 / n)
	end
	@test minpoly(sqrt(sqrt(AlgebraicNumber(2)) + sqrt(AlgebraicNumber(3)))) ==
		BigInt[1, 0, 0, 0, -10, 0, 0, 0, 1]
	# Reducible inflations are still factored.
	@test root(AlgebraicNumber(-4), 4)^4 == -4
	@test minpoly(root(AlgebraicNumber(-4), 4)) == BigInt[2, -2, 1]
	@test cbrt(AlgebraicNumber(-8)) == 1 + sqrt(AlgebraicNumber(-3))
	@test sqrt(3 + 2 * sqrt(AlgebraicNumber(2))) == 1 + sqrt(AlgebraicNumber(2))
end

@testset "pure radicals" begin
	rads = [root(AlgebraicNumber(q), n) for n in (2, 3, 4, 6) for q in (2, 3, 4, 12, -2, -4, 1 // 9)]
	for a in rads, b in rads
		a == b && continue
		p = a * b
		@test c64(p) ≈ c64(a) * c64(b)
		# The minimal polynomial is the factor of the composed product that p
		# satisfies.
		@test minpoly(p) in irreducible_factors(composed_product(minpoly(a), minpoly(b)))
	end
	for a in rads, n in 1:13
		@test c64(a^n) ≈ c64(a)^n
	end
	c2, c3 = cbrt(AlgebraicNumber(2)), cbrt(AlgebraicNumber(3))
	@test c2^3 == 2 && c2^7 == 4 * c2 && c2^5 == 2 * c2^2
	@test minpoly(c2 * c3) == BigInt[-6, 0, 0, 1]
	@test c2 * cbrt(AlgebraicNumber(4)) == 2
	@test root(AlgebraicNumber(2), 4) * root(AlgebraicNumber(8), 4) == 2
	@test root(AlgebraicNumber(-1), 4) * root(AlgebraicNumber(-1), 4) == sqrt(AlgebraicNumber(-1))
end

@testset "sums of coprime degrees" begin
	rng = MersenneTwister(7)
	fs = random_irreducibles(rng, 12)
	for f in fs, g in fs
		gcd(degree(f), degree(g)) == 1 || continue
		@test length(irreducible_factors(composed_sum(f, g))) == 1
		x, y = all_roots(f)[1], all_roots(g)[end]
		@test c64(x + y) ≈ c64(x) + c64(y)
		@test (x + y) - y == x
	end
end

@testset "equality from isolating boxes" begin
	x = sqrt(AlgebraicNumber(2)) + sqrt(AlgebraicNumber(3))
	y = sqrt(AlgebraicNumber(3)) + sqrt(AlgebraicNumber(2))
	@test x == y && x != -y && x != sqrt(AlgebraicNumber(3)) - sqrt(AlgebraicNumber(2))
	# Same polynomial, nearby distinct roots.
	f = BigInt[1, -200, 0, 1]
	rs = all_roots(f)
	@test count(r -> r == rs[1], rs) == 1
end

@testset "quadratic fields" begin
	x, y = sqrt(AlgebraicNumber(2)), sqrt(AlgebraicNumber(-3))
	for a in (x, 1 + x, (1 - y)/3), b in (2 - x, (y + 1)/2, 3 + 2x, y)
		for (op, compose) in ((+, composed_sum), (*, composed_product))
			z = op(a, b)
			@test minpoly(z) in irreducible_factors(compose(minpoly(a), minpoly(b)))
			@test c64(z) ≈ op(c64(a), c64(b)) atol = 1e-14
		end
	end
end

@testset "single orbit and modular certificates" begin
	A = AlgebraicNumbers
	@test exp_alg(2//9)^big(3) == exp_alg(2//3)
	@test (exp_alg(2//3)/3)^3 == 1//27
	rng = MersenneTwister(42)
	fs = random_irreducibles(rng, 16)
	certified = 0
	for f in fs
		@test !A.linearly_disjoint(f, f)
		@test !A.linearly_disjoint(f, shift_roots(f, big(1)//3))
		for k in (3, 5)
			@test [A.orbit_poly(A.composed_power_sums(f, k))] == irreducible_factors(composed_power(f, k))
		end
		for g in fs
			A.linearly_disjoint(f, g) || continue
			gcd(degree(f), degree(g)) > 1 && (certified += 1)
			for sums in (A.composed_sum_sums, A.composed_product_sums)
				s = sums(f, g)
				@test [A.orbit_poly(s)] == irreducible_factors(A.from_sums(s))
			end
		end
	end
	@test certified > 0
end

@testset "distinct conjugates and common fields" begin
	A = AlgebraicNumbers
	f = BigInt[-3, -3, 0, 0, 2]
	@test irreducible_factors(f) == [f]
	for (op, compose, diag) in ((+, composed_sum, scale_roots(f, big(2)//1)), (*, composed_product, square_roots(f)))
		h = A.distinct_pairs(f, op)
		@test degree(h) == 6
		@test canonical_poly(A.polymul(diag, A.polymul(h, h))) == compose(f, f)
	end
	for q in (0, 1, 1//2, -3//7, 11//6, 2//9)
		@test cos_alg(q) == real(exp_alg(q))
		@test sin_alg(q) == imag(exp_alg(q))
	end
	a, b = cos_alg(2//101), cos_alg(14//101)
	@test degree(minpoly(a)) == 50
	for op in (+, *)
		h = A.field_result(a, b, op)
		@test h !== nothing
		h === nothing && continue
		z = op(a, b)
		@test minpoly(z) == h
		@test op(b, a) == z
		@test c64(z) ≈ op(cospi(2/101), cospi(14/101))
		@test check_isolated(z)
	end
end


@testset "common field embeddings" begin
	x = cbrt(AlgebraicNumber(2))
	for a in (x, exp_alg(2//5), x/3)
		b = a^2 + 1//3
		for (op, compose) in ((+, composed_sum), (*, composed_product))
			z = op(a, b)
			@test minpoly(z) in irreducible_factors(compose(minpoly(a), minpoly(b)))
			@test c64(z) ≈ op(c64(a), c64(b))
			@test op(a, a + 1//3) == op(a + 1//3, a)
		end
	end
	u, v, w = all_roots(BigInt[-2, 0, 0, 1])
	@test u + v == -w
	@test u * v == 2 / w
end
