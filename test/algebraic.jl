# Tests of the certified representation.

using Test
using AlgebraicNumbers
import AlgebraicNumbers: evalpoly_interval, derivative, contains_zero, isreal_exact

const ii = sqrt(AlgebraicNumber(-1))
const s2 = sqrt(AlgebraicNumber(2))

# The invariant: the box contains exactly one root of the minimal polynomial
# (0 ∈ f(box) and 0 ∉ f'(box)), and is exactly real or off the real axis.
function check_isolated(x)
	f = minpoly(x)
	length(f) == 2 && return isreal_exact(x.box)
	B = x.box
	return contains_zero(evalpoly_interval(f, B, 200)) &&
		!contains_zero(evalpoly_interval(derivative(f), B, 200)) &&
		(isreal_exact(B) || !contains_zero(B.im))
end

@testset "isolation invariant" begin
	for x in (s2, s2 + sqrt(AlgebraicNumber(3)), root(AlgebraicNumber(-1), 5),
			cbrt(AlgebraicNumber(-2)), exp_alg(3//7), cos_alg(1//9), (1 + ii)^4 / 3)
		@test check_isolated(x)
	end
end

@testset "exact equality" begin
	# Close but distinct values.
	approx2 = AlgebraicNumber(big"14142135623730950488016887242096980785696718753769" // big(10)^49)
	@test s2 != approx2
	@test s2 + 1 // big(10)^40 != s2
	z = 1 + ii / big(10)^30
	@test z != conj(z)
	@test z == conj(conj(z))
	@test !isreal(z) && isreal(z * conj(z))

	# Huge and tiny magnitudes.
	H = AlgebraicNumber(big(2)^300)
	@test H + s2 - H == s2
	@test sqrt(AlgebraicNumber(1 // big(10)^60)) == AlgebraicNumber(1 // big(10)^30)
	@test s2 / big(10)^50 != s2 / (big(10)^50 + 1)

	# Different constructions of the same number.
	@test 2 / s2 == s2
	@test sqrt(AlgebraicNumber(8)) / 2 == s2
	@test (s2 + sqrt(AlgebraicNumber(3)))^2 == 5 + 2 * sqrt(AlgebraicNumber(6))

	# Conjugates share a minimal polynomial but are different numbers.
	@test s2 != -s2
	@test exp_alg(1//3) != exp_alg(-1//3)
	@test conj(exp_alg(1//3)) == exp_alg(-1//3)
end

@testset "hashing" begin
	@test length(Set([s2, sqrt(AlgebraicNumber(8)) / 2, 2 / s2, -s2])) == 2
	d = Dict(s2 => 1)
	@test d[2 / s2] == 1
	@test hash(s2 * s2) == hash(2)
	@test hash(AlgebraicNumber(3//4)) == hash(3//4)
end

@testset "branch cuts and roots" begin
	@test sqrt(AlgebraicNumber(-4)) == 2ii
	@test cbrt(AlgebraicNumber(-8)) == 1 + sqrt(AlgebraicNumber(3)) * ii   # principal
	w = (1 + ii)^4                       # -4, from a non-real computation
	@test isreal(w) && w == -4
	@test sqrt(w) == 2ii
	@test sqrt(exp_alg(1//3)^3) == ii   # (-1) computed via roots of unity
	@test root(AlgebraicNumber(16), 4) == 2
	@test root(AlgebraicNumber(16), -4) == 1//2
	@test sqrt(AlgebraicNumber(0)) == 0
	@test sqrt(s2 - s2) == 0
end

@testset "zero and division" begin
	@test iszero(s2 * s2 - 2)
	@test !iszero(s2 * s2 - 2 + 1 // big(10)^60)
	@test_throws DivideError inv(s2 * s2 - 2)
	@test_throws DivideError 1 / (s2 * s2 - 2)
	@test isone(s2 / s2)
end

@testset "construction" begin
	@test AlgebraicNumber(0.1) == 3602879701896397 // 36028797018963968
	@test AlgebraicNumber(1.5 + 2.0im) == 3//2 + 2ii
	@test AlgebraicNumber(BigInt[-2, 0, 1], 1.4) == s2
	@test AlgebraicNumber(BigInt[-2, 0, 1], -1.4) == -s2
	@test AlgebraicNumber([1, 0, 1], 0.1 - 1.0im) == -ii
	@test AlgebraicNumber([-6, 1, 1], 2.1) == 2          # reducible: (x - 2)(x + 3)
	@test_throws ArgumentError AlgebraicNumber(BigInt[-2, 0, 1], 0.0)   # ambiguous
	# BigFloats convert exactly, whatever the global precision
	v = setprecision(() -> BigFloat(1) / 3, BigFloat, 300)
	@test setprecision(() -> AlgebraicNumber(v), BigFloat, 53) == AlgebraicNumber(v)
	@test setprecision(() -> log_alg(exp_alg(1//9)), BigFloat, 40) == 1//9
	@test convert(Int, s2^2) === 2
	@test_throws InexactError convert(Int, s2)
	@test convert(Rational{BigInt}, AlgebraicNumber(3//4)) == 3//4
end

@testset "real, imag, abs" begin
	z = exp_alg(1//6)
	@test real(z) == sqrt(AlgebraicNumber(3)) / 2
	@test imag(z) == 1//2
	@test abs(z) == 1
	@test abs(AlgebraicNumber(3 + 4im)) == 5
	@test abs(-s2) == s2
	@test isreal(real(z)) && isreal(imag(z))
end

@testset "chains" begin
	s3 = sqrt(AlgebraicNumber(3))
	s = AlgebraicNumber(0)
	for k in 1:30
		s += s2 / k
	end
	H = sum(1 // big(k) for k in 1:30)
	@test s == H * s2
	@test s != H * s3
	z = (s2 + s3)^2 - 2 * sqrt(AlgebraicNumber(6)) - 5
	@test iszero(z)
	@test_throws DivideError inv(z)
end

@testset "refining a wide Newton enclosure" begin
	# The derivative at the left endpoint is only 1/32. Check both sides
	# of the refined bracket against the exact equation.
	f = BigInt[-2, 0, 1]
	start = ComplexBox(DyadicInterval(big(1), big(128), 6))
	x = AlgebraicNumbers.isolating_box(f, start, 32)
	b = AlgebraicNumbers.refine!(x, 180)
	@test b ⊆ start && isreal_exact(b) && width_le(b, 180)
	@test 0 < lower(b.re)^2 < 2 < upper(b.re)^2
end

@testset "importing padded polynomial coefficients" begin
	# A fixed-width coefficient buffer holding -6(3x-2).
	coeffs = [12, -18, 0, 0]
	x = AlgebraicNumber(coeffs, 0.67)
	@test minpoly(x) == [-2, 3]
	@test convert(Rational{Int}, x) == 2//3
	@test coeffs == [12, -18, 0, 0]
	@test_throws ArgumentError AlgebraicNumber(zero.(coeffs), 0)
end

@testset "sign after catastrophic cancellation" begin
	# Rationalization gives an independent positive expression for the
	# distance from sqrt(1 + d) to 1, well below Float64 resolution.
	d = 1 // big(2)^240
	r = sqrt(AlgebraicNumber(1 + d))
	@test abs(1 - r) == d / (1 + r)
end

@testset "certifying a real root from a complex approximation" begin
	x = AlgebraicNumber([-2, 0, 1], 1.414 + 0.001im)
	@test isreal(x) && x == s2
end

@testset "orthogonality of Fourier modes of order five" begin
	ω = exp_alg(2//5)
	for k in 0:4
		# Inner product of the constant mode with mode k.
		@test sum(ω^(k*j) for j in 0:4) == (k == 0 ? 5 : 0)
	end
	@test ω^(-2) == conj(ω^2)
end

@testset "a vanishing Krawczyk preconditioner cannot certify existence" begin
	# f(x) = h(x-1)^2 + 1 is strictly positive on the real axis.
	h = big(2)^1000
	f = [h+1, -2h, h]
	b = ComplexBox(DyadicInterval(big(2), big(3), 0))
	@test !AlgebraicNumbers.krawczyk(f, b, 64)
	@test_throws ArgumentError AlgebraicNumber(f, 9//8)
end

@testset "integer indices and degree reduction in powers" begin
	for n in (big(4), UInt(4))
		@test s2^n == 4
		@test root(AlgebraicNumber(16), n) == 2
	end
	@test s2^1_000_000 == big(1) << 500_000
	@test ii^typemin(Int) == 1
	@test (1 + ii)^big(17) == 256 * (1 + ii)
end

@testset "componentwise relative precision" begin
	tiny = 1 // big(2)^200
	for z in (tiny, complex(1, tiny), complex(-tiny, 1))
		@test Complex{Float64}(AlgebraicNumber(z)) == Complex{Float64}(z)
	end
	setprecision(BigFloat, 16) do
		@test real(Complex{Float64}(s2)) ≈ sqrt(2.0) rtol=eps(Float64)
	end
end

@testset "boolean masks and low-precision phase recovery" begin
	@test promote(true, s2) == (AlgebraicNumber(1), s2)
	@test false + s2 == s2
	z = exp_alg(11//15)
	@test setprecision(() -> log_alg(z), BigFloat, 3) == 11//15
end
