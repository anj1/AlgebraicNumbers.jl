# Property tests for the dyadic interval arithmetic: every operation must
# return an enclosure of the exact result at every sampled point.

using Test
using Random
import AlgebraicNumbers
import AlgebraicNumbers: DyadicInterval, ComplexBox, lower, upper, mul, sqr, hull,
	round_outward, width_le, evalpoly_interval, sign_at, bisect, intersect_box,
	isdisjoint_box, isinterior, midpoint, contains_zero

const Q = Rational{BigInt}

rand_dyadic(rng) = DyadicInterval(sort([big(rand(rng, -1000:1000)) for _ in 1:2])..., rand(rng, -3:12))

# Points of the interval: endpoints and a few interior points.
function samples(rng, x::DyadicInterval)
	l, u = lower(x), upper(x)
	return [l, u, (l + u) / 2, l + (u - l) * Q(rand(rng, 0:7), 7)]
end
samples(rng, z::ComplexBox) = [complex(a, b) for a in samples(rng, z.re) for b in samples(rng, z.im)]

@testset "DyadicInterval" begin
	rng = MersenneTwister(1)
	for _ in 1:300
		a, b = rand_dyadic(rng), rand_dyadic(rng)
		prec = rand(rng, -2:20)
		for x in samples(rng, a), y in samples(rng, b)
			@test x + y in a + b
			@test x - y in a - b
			@test -x in -a
			@test x * y in a * b
			@test x * y in mul(a, b, prec)
			@test x^2 in sqr(a, prec)
			contains_zero(b) || @test 1 / y in inv(b, prec)
		end
		@test issubset(a, round_outward(a, prec))
		@test issubset(a, hull(a, b)) && issubset(b, hull(a, b))
		l, r = bisect(a)
		@test lower(hull(l, r)) == lower(a) && upper(hull(l, r)) == upper(a)
		@test issubset(l, a) && issubset(r, a)
	end

	# Rationals: exact when dyadic, otherwise tight outward rounding.
	@test DyadicInterval(Q(3, 8), 2) |> x -> (lower(x), upper(x)) == (Q(1, 4), Q(1, 2))
	@test DyadicInterval(Q(3, 8), 3) |> x -> lower(x) == upper(x) == Q(3, 8)
	x = DyadicInterval(Q(1, 3), 20)
	@test Q(1, 3) in x && width_le(x, 20) && !width_le(x, 21)
	@test lower(DyadicInterval(big(2.5))) == Q(5, 2)
	# exact regardless of the global BigFloat precision
	v = setprecision(() -> BigFloat(1) / 3, BigFloat, 300)
	@test setprecision(() -> lower(DyadicInterval(v)), BigFloat, 53) == lower(DyadicInterval(v))
	@test setprecision(() -> lower(DyadicInterval(v)), BigFloat, 53) != Q(1, 3)
	@test abs(lower(DyadicInterval(v)) - Q(1, 3)) < Q(1, big(2)^299)
end

@testset "ComplexBox" begin
	rng = MersenneTwister(2)
	for _ in 1:200
		a = ComplexBox(rand_dyadic(rng), rand_dyadic(rng))
		b = ComplexBox(rand_dyadic(rng), rand(rng, Bool) ? DyadicInterval(0) : rand_dyadic(rng))
		prec = rand(rng, 0:20)
		for z in samples(rng, a), w in samples(rng, b)
			@test z + w in a + b
			@test z * w in mul(a, b, prec)
			@test conj(z) in conj(a)
			contains_zero(b) || @test 1 / w in inv(b, prec)
		end
		@test isdisjoint_box(a, b) == (intersect_box(a, b) === nothing)
		@test issubset(midpoint(a), a)
		@test !isinterior(a, a)
	end
end

@testset "polynomial evaluation" begin
	rng = MersenneTwister(3)
	for _ in 1:100
		c = BigInt[rand(rng, -20:20) for _ in 1:rand(rng, 1:6)]
		iszero(c[end]) && (c[end] = 1)
		p(z) = sum(c[i] * z^(i - 1) for i in eachindex(c))
		a = rand_dyadic(rng)
		z = ComplexBox(a, rand_dyadic(rng))
		prec = rand(rng, 4:30)
		for x in samples(rng, a)
			@test p(x) in evalpoly_interval(c, a, prec)
		end
		for w in samples(rng, z)
			@test p(w) in evalpoly_interval(c, z, prec)
		end
		# exact sign at dyadic points
		m, e = big(rand(rng, -100:100)), rand(rng, -4:8)
		@test sign_at(c, m, e) == sign(p(e >= 0 ? m // big(2)^e : m * big(2)^-e // 1))
	end
end

@testset "bisecting an isolating rectangle" begin
	# The side with the larger integer span is shorter after scaling.
	long = DyadicInterval(big(-1), big(2), 0)
	short = DyadicInterval(big(-8), big(8), 5)
	for (box, vertical) in ((ComplexBox(long, short), true), (ComplexBox(short, long), false))
		a, b = bisect(box)
		seam = intersect_box(a, b)
		@test seam !== nothing
		cut = vertical ? seam.re : seam.im
		@test lower(cut) == upper(cut) == 1//2
		@test a ⊆ box && b ⊆ box && box ⊆ hull(a, b)
		@test !isinterior(a, box)
		for x in (lower(box.re), upper(box.re)), y in (lower(box.im), upper(box.im))
			@test complex(x, y) in a || complex(x, y) in b
		end
	end
end

@testset "principal square root across the branch cut" begin
	# (e ± i)^2 lies immediately above or below the cut. Its exact
	# square root gives an oracle even when the displacement is tiny.
	e = 1 // big(2)^120
	for w in (complex(e, 1), complex(e, -1))
		z = ComplexBox(w^2, 260)
		b = AlgebraicNumbers.principal_root_box(z, 2, 250)
		@test w in b
		@test width_le(b, 249)
	end
	above = ComplexBox(complex(e, 1)^2, 260)
	across = hull(above, conj(above))
	@test isnothing(AlgebraicNumbers.principal_root_box(across, 2, 250))
	@test isnothing(AlgebraicNumbers.principal_root_box(hull(across, -across), 2, 250))
end

@testset "quarter turns after many complete revolutions" begin
	turns = big(2)^200
	for (offset, expected) in ((0//1, 1), (1//2, im), (1//1, -1), (3//2, -im))
		phase = 2turns + offset
		b = AlgebraicNumbers.exp_ipi_box(phase, 80)
		@test AlgebraicNumbers.ispoint(b) && expected in b
		@test AlgebraicNumbers.exp_alg(phase) == AlgebraicNumbers.AlgebraicNumber(expected)
	end
end
