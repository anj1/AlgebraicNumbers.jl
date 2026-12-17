# Exact representation of algebraic numbers
# (Numbers that are roots of polynomials with integer coefficients)
# And also arithmetic on algebraic numbers,
# including +, -, *, /, and radicals.
#
# Representation
# --------------
# An AlgebraicNumber is its minimal polynomial `coeff` (canonical: integer
# coefficients, constant term first, primitive, positive leading
# coefficient) together with a certified isolating box `box`: a ComplexBox
# with dyadic endpoints that contains exactly one root of `coeff`, namely
# the number. Invariants:
#
#   - `box` contains exactly one root of `coeff`; for degree ≥ 2 this is
#     certified by 0 ∉ coeff'(box), which makes `coeff` injective on the
#     convex box;
#   - if the number is real, box.im is exactly the point 0, and otherwise
#     box.im does not contain 0.
#
# The box can be refined to any precision from `coeff` alone (interval
# Newton iteration; exact rounding for rationals).
#
# Arithmetic is eager. Where the minimal polynomial of the result is known
# algebraically it is computed directly, with no factorization: translation
# and scaling by rationals, integer powers, inversion, quadratic arithmetic,
# sums and products in certified disjoint or recognized common fields,
# and n-th roots whose inflated polynomial
# f(tⁿ) can be certified irreducible cheaply.
#
# In general, for c = a ∘ b, a polynomial vanishing at c is built
# from the minimal polynomials of a and b (composed sums and products, see
# newton.jl) and factored. An *enclosure* of c (not yet isolating) is
# obtained by interval arithmetic on the isolating boxes of a and b; it is
# refined, by refining a and b, until it excludes every factor but one,
# and until it isolates a root of that factor. The enclosure is transient:
# only the minimal polynomial and the resulting isolating box are stored.

import Base: +, -, *, /, ^, ==, inv, zero, one, abs, abs2, conj, real, imag, hash,
	isreal, iszero, isone, sqrt, cbrt, show

mutable struct AlgebraicNumber <: Number
	coeff::Vector{BigInt}
	box::ComplexBox
	# Inner constructor: does not check the invariants. Use `certify`.
	global unsafe_algebraic(coeff::Vector{BigInt}, box::ComplexBox) = new(coeff, box)
end

# Precision (bits) of the first enclosure tried for a new number.
const START_PREC = 32

# Refinement giving up beyond this many bits indicates a bug, not a hard input.
const MAX_PREC = 1 << 22

next_prec(p::Int) = p <= MAX_PREC ? p + max(32, p >> 1) :
	error("AlgebraicNumbers: enclosure refinement did not converge")

# log2 of (an upper bound on) the larger side of a box.
function width_log2(z::ComplexBox)
	w(x) = x.hi == x.lo ? typemin(Int) >> 2 : nbits(x.hi - x.lo) - x.exp
	return max(w(z.re), w(z.im))
end

# Precision (bits) at which to continue refining a box.
current_prec(z::ComplexBox) = clamp(-width_log2(z), 16, MAX_PREC >> 2)

# ---------------------------------------------------------------------------
# Certified construction

"""
	certify(factors, enclose)

The algebraic number that is a root of one of the polynomials `factors`
(pairwise coprime, e.g. the distinct irreducible factors of a polynomial)
and lies in every enclosure `enclose(prec)`. `enclose(prec)` must return a
ComplexBox containing the number with width about 2^-prec, or `nothing`
if it cannot yet produce one.

Factors with 0 ∉ f(B) are discarded; the remaining one is the minimal
polynomial once the enclosure B is small enough. B is then isolating once
0 ∉ f'(B). If B meets the real axis, the root in B is real iff f changes
sign at the dyadic endpoints of B.re (f is squarefree and has no dyadic
root when deg f ≥ 2), in which case B.re × {0} is an isolating box.
"""
function certify(factors::Vector{Vector{BigInt}}, enclose)
	fs = factors
	prec = START_PREC
	while true
		B = enclose(prec)
		if B !== nothing
			if length(fs) > 1
				fs = [f for f in fs if contains_zero(evalpoly_interval(f, B, prec + 16))]
				isempty(fs) && error("AlgebraicNumbers: no factor vanishes on the enclosure (bug)")
			end
			if length(fs) == 1
				x = isolating_box(fs[1], B, prec)
				x === nothing || return x
			end
		end
		prec = next_prec(prec)
	end
end

# An AlgebraicNumber if B is an isolating box for the root of the
# irreducible f that it contains; otherwise nothing.
function isolating_box(f::Vector{BigInt}, B::ComplexBox, prec::Int)
	if degree(f) == 1
		q = -f[1] // f[2]
		return unsafe_algebraic(f, ComplexBox(q, max(prec, START_PREC)))
	end
	contains_zero(evalpoly_interval(derivative(f), B, prec + 16)) && return nothing
	if isreal_exact(B) || !contains_zero(B.im)
		return unsafe_algebraic(f, B)
	elseif sign_at(f, B.re.lo, B.re.exp) * sign_at(f, B.re.hi, B.re.exp) < 0
		return unsafe_algebraic(f, ComplexBox(B.re))       # the root is real
	end
	return nothing          # non-real root: refine until B.im excludes 0
end

"""
	refine!(x, prec)

Refine the isolating box of `x` until its real and imaginary widths are at
most `2^-prec`, and return it.
"""
function refine!(x::AlgebraicNumber, prec::Int)
	width_le(x.box, prec) && return x.box
	f = x.coeff
	if degree(f) == 1
		x.box = ComplexBox(-f[1] // f[2], prec + 1)
		return x.box
	end
	# Interval Newton iteration with bisection fallback.
	# N(B) = m - f(m)/f'(B) contains the root whenever B does and 0 ∉ f'(B):
	# f(m) = f(m) - f(α) = (m - α) A with A an average of f' over [α, m] ⊆ B.
	df = derivative(f)
	B = x.box
	wp = prec + 16
	while !width_le(B, prec)
		w = width_log2(B)
		dfB = evalpoly_interval(df, B, wp)
		if !contains_zero(dfB)
			m = midpoint(B)
			N = m - mul(evalpoly_interval(f, m, wp), inv(dfB, wp), wp)
			NB = intersect_box(B, N)
			NB === nothing && error("AlgebraicNumbers: Newton step lost the root (bug)")
			B = NB
			width_log2(B) < w && continue
		end
		# No progress: bisect, keeping the halves that may contain the root.
		h1, h2 = bisect(B)
		k1 = contains_zero(evalpoly_interval(f, h1, wp))
		k2 = contains_zero(evalpoly_interval(f, h2, wp))
		B = k1 && k2 ? B : k1 ? h1 : h2
		k1 && k2 && (wp = next_prec(wp))
	end
	x.box = B
	return B
end

# ---------------------------------------------------------------------------
# Constructors

function AlgebraicNumber(q::Complex{Rational{BigInt}})
	a, b = real(q), imag(q)
	iszero(b) && return unsafe_algebraic(canonical_poly([-numerator(a), denominator(a)]),
		ComplexBox(q, START_PREC))
	# (x - a)^2 + b^2, irreducible over ℚ for b ≠ 0
	return certify([integer_poly([a^2 + b^2, -2a, one(a)])], p -> ComplexBox(q, p))
end

AlgebraicNumber(x::AlgebraicNumber) = x
AlgebraicNumber(x::Integer) = AlgebraicNumber(Complex{Rational{BigInt}}(x))
AlgebraicNumber(x::Rational) = AlgebraicNumber(Complex{Rational{BigInt}}(x))
AlgebraicNumber(x::Complex{<:Union{Integer,Rational}}) = AlgebraicNumber(Complex{Rational{BigInt}}(x))

# Binary floating-point numbers are dyadic rationals: converted exactly.
AlgebraicNumber(x::AbstractFloat) = AlgebraicNumber(exact_rational(x))
AlgebraicNumber(x::Complex{<:AbstractFloat}) =
	AlgebraicNumber(complex(exact_rational(real(x)), exact_rational(imag(x))))

"""
	AlgebraicNumber(coeffs::Vector{<:Integer}, approx::Number)

The root of the polynomial with coefficients `coeffs` (constant term first)
that lies near `approx`. The root is certified: an error is thrown unless a
box around `approx` provably contains exactly one root of the polynomial.
"""
function AlgebraicNumber(coeffs::AbstractVector{<:Integer}, approx::Number)
	fs = irreducible_factors(canonical_poly(coeffs))
	m = ComplexBox(Complex{BigFloat}(approx))
	real_first = iszero(imag(approx))
	# Try boxes of radius 2^-k around approx, from tight to loose.
	kmax = precision(BigFloat) - 8 - max(0, mag(m))
	kmin = -max(8, mag(m) + 8)
	k = kmax
	while k >= kmin
		for realbox in (real_first ? (true, false) : (false,))
			r = DyadicInterval(big(-1), big(1), k)
			B = realbox ? ComplexBox(m.re + r) : ComplexBox(m.re + r, m.im + r)
			cands = [f for f in fs if contains_zero(evalpoly_interval(f, B, k + 16))]
			length(cands) == 1 || continue
			f = cands[1]
			if degree(f) == 1
				q = -f[1] // f[2]
				q in B && return AlgebraicNumber(q)
			elseif krawczyk(f, B, k + 32)
				# B contains exactly one root; tighten it to establish the
				# realness invariant.
				x = unsafe_algebraic(f, B)
				return certify([f], p -> refine!(x, p))
			end
		end
		k -= max(1, abs(k) >> 2)
	end
	throw(ArgumentError("could not certify a root of $(coeffs) near $(approx)"))
end

"""
	krawczyk(f, B, prec)

Certify that the box `B` contains exactly one root of `f`: existence by the
Krawczyk test K(B) ⊆ B (Brouwer's fixed point theorem applied to
z ↦ z - C f(z)), uniqueness by 0 ∉ f'(B) (f is then injective on the
convex set B).
"""
function krawczyk(f::Vector{BigInt}, B::ComplexBox, prec::Int)
	df = derivative(f)
	dfB = evalpoly_interval(df, B, prec)
	contains_zero(dfB) && return false
	m = midpoint(B)
	dfm = evalpoly_interval(df, m, prec)
	contains_zero(dfm) && return false
	C = midpoint(inv(dfm, prec))                        # any nonzero C works
	K = m - mul(C, evalpoly_interval(f, m, prec), prec) +
		mul(ComplexBox(1) - mul(C, dfB, prec), B - m, prec)
	return issubset(K, B)
end

# ---------------------------------------------------------------------------
# Predicates, equality and hashing

isrational(x::AlgebraicNumber) = degree(x.coeff) == 1
iszero(x::AlgebraicNumber) = x.coeff == POLY_X
isone(x::AlgebraicNumber) = x.coeff == BigInt[-1, 1]
isreal(x::AlgebraicNumber) = isreal_exact(x.box)

rational_value(x::AlgebraicNumber) = -x.coeff[1] // x.coeff[2]

function ==(a::AlgebraicNumber, b::AlgebraicNumber)
	a === b && return true
	a.coeff == b.coeff || return false
	isrational(a) && return true
	# Same irreducible f, each box isolating a root of it. Disjoint boxes
	# hold different roots; if one box contains the other, the root in the
	# smaller box is the unique root in the larger one. Otherwise, if f'
	# does not vanish on the hull of the boxes, f has at most one root there.
	r = same_root(a.box, b.box)
	r === nothing || return r
	df = derivative(a.coeff)
	prec = max(current_prec(a.box), current_prec(b.box))
	while true
		A, B = refine!(a, prec), refine!(b, prec)
		r = same_root(A, B)
		r === nothing || return r
		contains_zero(evalpoly_interval(df, hull(A, B), prec + 16)) || return true
		prec = next_prec(prec)
	end
end

# For isolating boxes of roots of the same polynomial: whether they isolate
# the same root, or `nothing` if that cannot be read off the boxes alone.
function same_root(A::ComplexBox, B::ComplexBox)
	isdisjoint_box(A, B) && return false
	(issubset(A, B) || issubset(B, A)) && return true
	return nothing
end

==(a::AlgebraicNumber, q::Union{Integer,Rational}) = isrational(a) && rational_value(a) == q
==(q::Union{Integer,Rational}, a::AlgebraicNumber) = a == q

# Must agree with `==`, which compares canonical minimal polynomials first.
# Rational values hash like the corresponding `Rational`, so that hashing is
# also consistent with `isequal(AlgebraicNumber(1), 1) == true`.
function hash(x::AlgebraicNumber, h::UInt)
	isrational(x) && return hash(rational_value(x), h)
	return hash(x.coeff, hash(:AlgebraicNumber, h))
end

# ---------------------------------------------------------------------------
# Arithmetic

zero(::Type{AlgebraicNumber}) = AlgebraicNumber(0)
one(::Type{AlgebraicNumber}) = AlgebraicNumber(1)
zero(::AlgebraicNumber) = zero(AlgebraicNumber)
one(::AlgebraicNumber) = one(AlgebraicNumber)

const RationalLike = Union{Integer,Rational}

# Boxes of rationals: exact (a point) for dyadic rationals.
isdyadic(q::Rational{BigInt}) = ispow2(denominator(q))
rational_box(q::Rational{BigInt}, prec::Int) = ComplexBox(q, isdyadic(q) ? EXACT : prec)

# For a pure radical α, i.e. one with minimal polynomial a tᵈ + c (d ≥ 2),
# the pair (d, αᵈ) with αᵈ = -c/a rational; otherwise `nothing`.
function pure_radical(a::AlgebraicNumber)
	c = a.coeff
	d = degree(c)
	return d >= 2 && all(iszero, @view c[2:d]) ? (d, -c[1] // c[end]) : nothing
end

# The rational square of a pure quadratic radical, or `nothing`.
function radical_square(a::AlgebraicNumber)
	r = pure_radical(a)
	return r !== nothing && r[1] == 2 ? r[2] : nothing
end

"""
	binomial_factors(q, n)

The distinct irreducible factors of tⁿ - q for rational q ≠ 0. By Capelli's
theorem tⁿ - q is irreducible over ℚ iff q is not a p-th power for any
prime p | n, and q ∉ -4ℚ⁴ when 4 | n; only otherwise is it factored.
"""
function binomial_factors(q::Rational{BigInt}, n::Int)
	g = integer_poly(vcat([-q], zeros(Rational{BigInt}, n - 1), [one(q)]))
	irreducible = all(p -> !is_rational_power(q, p), prime_divisors(n)) &&
		!(n % 4 == 0 && is_rational_power(-q / 4, 4))
	return irreducible ? [g] : irreducible_factors(g)
end

# Enclosures of a + b and a b from enclosures of the operands.
sum_enclosure(a::AlgebraicNumber, b::AlgebraicNumber) = p -> refine!(a, p + 2) + refine!(b, p + 2)

function product_enclosure(a::AlgebraicNumber, b::AlgebraicNumber)
	return function (p)
		A = refine!(a, p + max(mag(b.box), 0) + 2)
		B = refine!(b, p + max(mag(A), 0) + 2)
		return mul(A, B, p + 2)
	end
end

# --- Rational operands: translation and scaling preserve irreducibility.

"a + q for rational q."
function add_rational(a::AlgebraicNumber, q::Rational{BigInt})
	iszero(q) && return a
	isrational(a) && return AlgebraicNumber(rational_value(a) + q)
	g = shift_roots(a.coeff, q)
	# Translating by a dyadic q maps the isolating box exactly onto an
	# isolating box of a + q (and preserves the realness invariant).
	isdyadic(q) && return unsafe_algebraic(g, a.box + rational_box(q, EXACT))
	return certify([g], p -> refine!(a, p + 2) + rational_box(q, p + 2))
end

"q a for rational q."
function scale_rational(a::AlgebraicNumber, q::Rational{BigInt})
	iszero(q) && return zero(AlgebraicNumber)
	isone(q) && return a
	isrational(a) && return AlgebraicNumber(rational_value(a) * q)
	g = scale_roots(a.coeff, q)
	# Likewise, scaling by a dyadic q ≠ 0 maps isolating boxes exactly.
	isdyadic(q) && return unsafe_algebraic(g, mul(a.box, rational_box(q, EXACT).re, EXACT))
	return certify([g], function (p)
		Q = rational_box(q, p + max(mag(a.box), 0) + 2)
		return mul(refine!(a, p + max(mag(Q), 0) + 2), Q.re, p + 2)
	end)
end

+(a::AlgebraicNumber, q::RationalLike) = add_rational(a, Rational{BigInt}(q))
+(q::RationalLike, a::AlgebraicNumber) = add_rational(a, Rational{BigInt}(q))
-(a::AlgebraicNumber, q::RationalLike) = add_rational(a, -Rational{BigInt}(q))
-(q::RationalLike, a::AlgebraicNumber) = add_rational(-a, Rational{BigInt}(q))
*(a::AlgebraicNumber, q::RationalLike) = scale_rational(a, Rational{BigInt}(q))
*(q::RationalLike, a::AlgebraicNumber) = scale_rational(a, Rational{BigInt}(q))
function /(a::AlgebraicNumber, q::RationalLike)
	iszero(q) && throw(DivideError())
	return scale_rational(a, inv(Rational{BigInt}(q)))
end
/(q::RationalLike, a::AlgebraicNumber) = scale_rational(inv(a), Rational{BigInt}(q))

# --- General arithmetic

# Write each quadratic as its centre plus a signed square root.
function quadratic_parts(f)
	u = -f[2] // (2 * f[3])
	return u, u^2 - f[1] // f[3]
end

function quadratic_result(a, b, op, enclose)
	u, A = quadratic_parts(a.coeff)
	v, B = quadratic_parts(b.coeff)
	k = rational_root(B / A, 2)
	if k !== nothing
		# b - v = ±k(a - u). Determine the sign by exact root comparison.
		x = a - u
		b - v == k * x || (k = -k)
		return op === (+) ? (u + v) + (1 + k) * x :
			(u * v + k * A) + (v + k * u) * x
	end
	# Distinct quadratic fields. Both sums and products have four
	# conjugates (the product of two centred radicals was handled earlier).
	if op === (+)
		f = integer_poly([(A - B)^2, zero(A), -2(A + B), zero(A), one(A)])
		f = shift_roots(f, u + v)
	else
		M, N = u^2 - A, v^2 - B
		f = integer_poly([(M * N)^2, -4u * v * M * N, 4M * v^2 + 4N * u^2 - 2M * N, -4u * v, one(A)])
	end
	return certify([f], enclose)
end

# Try a short relation b = P(a)/q. Limit the lattice dimension even for
# high-degree inputs. LLL only proposes a candidate, never certifies one.
function field_result(a, b, op)
	d = min(degree(a.coeff), 9)
	bits = 192
	A, B = refine!(a, bits + 48), refine!(b, bits + 48)
	L = Nemo.zero_matrix(Nemo.ZZ, d + 1, d + 3)
	Z = ComplexBox(1)
	for i in 1:d+1
		i == d + 1 && (Z = B)
		L[i, i] = 1
		L[i, d+2] = Z.re.lo << (bits - Z.re.exp)
		L[i, d+3] = Z.im.lo << (bits - Z.im.exp)
		Z = mul(Z, A, bits + 48)
	end
	R = Nemo.lll(L)
	c = BigInt[BigInt(R[1, i]) for i in 1:d+1]
	q = -pop!(c)
	(iszero(q) || any(x -> nbits(abs(x)) > 16, c)) && return nothing

	# Prove the chosen embedding: P(a)/q and b lie in a box on which
	# b's polynomial is injective, and both satisfy it exactly.
	Y = mul(evalpoly_interval(c, A, bits), rational_box(1 // q, bits).re, bits)
	isdisjoint_box(Y, B) && return nothing
	contains_zero(evalpoly_interval(derivative(b.coeff), hull(Y, B), bits)) && return nothing
	Qx, _ = Nemo.polynomial_ring(Nemo.QQ, :x)
	_, x = Nemo.number_field(Qx(a.coeff), :a; cached = false, check = false)
	y = Qx(c)(x) / q
	iszero(Qx(b.coeff)(y)) || return nothing
	h = Nemo.minpoly(op(x, y))
	return integer_poly([Rational{BigInt}(Nemo.coeff(h, i)) for i in 0:Nemo.degree(h)])
end

function binary_result(a, b, op, enclose)
	f, g = a.coeff, b.coeff
	m, n = degree(f), degree(g)
	m == n == 2 && return quadratic_result(a, b, op, enclose)
	if m == n
		# For b = a + q the normalized traces determine q. Check the
		# embedding before completing the square for a(a + q).
		q = (f[m] // f[end] - g[n] // g[end]) / m
		if !isdisjoint_box(a.box + rational_box(q, START_PREC), b.box) && a + q == b
			return op === (+) ? 2a + q : square(a + q/2) - (q/2)^2
		end
	end
	if linearly_disjoint(f, g)
		# All pairs are conjugate. Coprime-degree sums have no repeats.
		s = op === (+) ? composed_sum_sums(f, g) : composed_product_sums(f, g)
		h = op === (+) && gcd(m, n) == 1 ? from_sums(s) : orbit_poly(s)
		return certify([h], enclose)
	end
	f == g && m == 3 && return certify(pair_factors(f, op), enclose)
	if max(m, n) % min(m, n) == 0
		h = m >= n ? field_result(a, b, op) : field_result(b, a, op)
		# A short relation in one direction can have a high-degree inverse.
		h === nothing && m == n && (h = field_result(b, a, op))
		h === nothing || return certify([h], enclose)
	end
	f == g && return certify(pair_factors(f, op), enclose)
	h = op === (+) ? composed_sum(f, g) : composed_product(f, g)
	return certify(irreducible_factors(h), enclose)
end

function +(a::AlgebraicNumber, b::AlgebraicNumber)
	isrational(b) && return add_rational(a, rational_value(b))
	isrational(a) && return add_rational(b, rational_value(a))
	A, B = radical_square(a), radical_square(b)
	A === nothing || B === nothing || return add_radicals(a, A, b, B)
	return binary_result(a, b, +, sum_enclosure(a, b))
end

# α + β for irrational α, β with α² = A, β² = B rational. If AB is not a
# rational square, ℚ(α, β) has degree 4 and α + β is a primitive element, so
# t⁴ - 2(A+B)t² + (A-B)² is its minimal polynomial. Otherwise β = ±kα with
# k = √(B/A) = √(AB)/A rational, and α + β = (1 ± k)α.
function add_radicals(a::AlgebraicNumber, A::Rational{BigInt}, b::AlgebraicNumber, B::Rational{BigInt})
	r = rational_root(A * B, 2)
	if r === nothing
		f = integer_poly([(A - B)^2, zero(A), -2(A + B), zero(A), one(A)])
		return certify([f], sum_enclosure(a, b))
	end
	k = r / A
	c = b == scale_rational(a, k) ? 1 + k : 1 - k
	return scale_rational(a, c)
end

function -(a::AlgebraicNumber)
	# Negation maps the roots of f exactly onto those of f(-x).
	return unsafe_algebraic(negate_roots(a.coeff), -a.box)
end

-(a::AlgebraicNumber, b::AlgebraicNumber) = a == b ? zero(a) : a + (-b)

function multiply_quadratic_radicals(a::AlgebraicNumber, b::AlgebraicNumber, P::Rational{BigInt})
	r = rational_root(P, 2)
	if r === nothing
		# P is reduced, so clearing the denominator gives the minimal polynomial.
		f = BigInt[-numerator(P), 0, denominator(P)]
		return certify([f], product_enclosure(a, b))
	end
	# P > 0, so both roots are real or both are imaginary (i² = -1).
	# The derivative 2ct excludes zero on each box, so the signs are certified.
	negative = isreal(a) ? isnegative(a.box.re) != isnegative(b.box.re) :
		isnegative(a.box.im) == isnegative(b.box.im)
	return AlgebraicNumber(negative ? -r : r)
end

function *(a::AlgebraicNumber, b::AlgebraicNumber)
	isrational(b) && return scale_rational(a, rational_value(b))
	isrational(a) && return scale_rational(b, rational_value(a))
	a === b && return square(a)
	ra, rb = pure_radical(a), pure_radical(b)
	if ra !== nothing && rb !== nothing && ra[1] == rb[1]
		# Pure radicals of the same degree d: (αβ)ᵈ = αᵈ βᵈ is rational.
		P = ra[2] * rb[2]
		ra[1] == 2 && return multiply_quadratic_radicals(a, b, P)
		fs = binomial_factors(P, ra[1])
		return certify(fs, product_enclosure(a, b))
	end
	return binary_result(a, b, *, product_enclosure(a, b))
end

# log2 of a lower bound for |z|, for a box not containing 0.
function lower_log2(z::ComplexBox)
	d = hull(dist_from_zero(z.re), dist_from_zero(z.im))
	return nbits(d.hi) - 1 - d.exp
end

function inv(a::AlgebraicNumber)
	iszero(a) && throw(DivideError())
	isrational(a) && return AlgebraicNumber(inv(rational_value(a)))
	# The reversed polynomial of an irreducible f ≠ x is irreducible.
	return certify([invert_roots(a.coeff)], function (p)
		# a ≠ 0, so its box excludes 0 once small enough.
		A = refine!(a, p + 4)
		contains_zero(A) && return nothing
		A = refine!(a, p + 4 + 2 * max(-lower_log2(A), 0))
		return inv(A, p + 2)
	end)
end

/(a::AlgebraicNumber, b::AlgebraicNumber) = isrational(b) ? a / rational_value(b) : a * inv(b)

"a², whose minimal polynomial is computed directly (see `square_roots`)."
function square(a::AlgebraicNumber)
	isrational(a) && return AlgebraicNumber(rational_value(a)^2)
	A = radical_square(a)
	A === nothing || return AlgebraicNumber(A)
	return certify([square_roots(a.coeff)], p -> pow_box(refine!(a, p + max(mag(a.box), 0) + 2), 2, p + 2))
end

function ^(a::AlgebraicNumber, n::Integer)
	n < 0 && return inv(a)^(-n)
	n == 0 && return one(AlgebraicNumber)
	n == 1 && return a
	isrational(a) && return AlgebraicNumber(rational_value(a)^n)
	# Pure radical with aᵈ = A: aⁿ = A^(n÷d) a^(n mod d).
	r = pure_radical(a)
	if r !== nothing && n >= r[1]
		q, m = divrem(n, r[1])
		return iszero(m) ? AlgebraicNumber(r[2]^q) : scale_rational(a^m, r[2]^q)
	end
	# Repeated squaring needs no factorization.
	iseven(n) && return square(a)^(n ÷ 2)
	e = Int(n)
	f = orbit_poly(composed_power_sums(a.coeff, e))
	k = ndigits(e; base = 2)
	return certify([f], p -> pow_box(refine!(a, p + (e - 1) * max(mag(a.box), 0) + k + 2), e, p + k + 2))
end

function pow_box(z::ComplexBox, n::Int, prec::Int)
	r = ComplexBox(1)
	while true
		isodd(n) && (r = mul(r, z, prec))
		n >>= 1
		n == 0 && return r
		z = mul(z, z, prec)
	end
end

pow2(a::AlgebraicNumber) = square(a)

"""
	inflation_irreducible(a, n)

A sufficient condition for f(tⁿ) to be irreducible, where f is the minimal
polynomial of `a`. By Capelli's theorem f(tⁿ) is irreducible iff tⁿ - a is
irreducible over K = ℚ(a), iff a ∉ K^p for every prime p | n and, when
4 | n, a ∉ -4K⁴. Norms give cheap certificates: N(γ^p) = N(γ)^p, so a is
not a p-th power if N(a) is not a rational p-th power (similarly for -4K⁴).
For p = 2, a is also not a square if it has a negative real conjugate σ(a):
σ maps K into ℝ, where squares are nonnegative.
"""
function inflation_irreducible(a::AlgebraicNumber, n::Int)
	f = a.coeff
	d = degree(f)
	N = poly_norm(f)
	for p in prime_divisors(n)
		is_rational_power(N, p) || continue
		p == 2 && has_negative_real_conjugate(a) && continue
		return false
	end
	if n % 4 == 0
		is_rational_power(N / (-4 // big(1))^d, 4) && return false
	end
	return true
end

function has_negative_real_conjugate(a::AlgebraicNumber)
	f = a.coeff
	sign_change_negative(f) && return true
	isreal(a) || return false
	# For even f, -a is a conjugate of the real a ≠ 0.
	iseven_poly(f) && return true
	return isnegative(a.box.re)
end

"""
	root(x::AlgebraicNumber, n::Integer)

The principal `n`-th root of `x`, i.e. the root with argument in (-π/n, π/n].
"""
function root(a::AlgebraicNumber, n::Integer)
	n == 0 && throw(ArgumentError("n must be nonzero"))
	n < 0 && return root(inv(a), -n)
	n == 1 && return a
	iszero(a) && return zero(AlgebraicNumber)
	if isrational(a) && rational_value(a) > 0
		r = rational_root(rational_value(a), Int(n))
		r === nothing || return AlgebraicNumber(r)
	end
	# By the invariant, a's box is either exactly real or off the real axis,
	# so it only needs refining away from 0 to avoid the branch cut.
	g = inflate(a.coeff, Int(n))
	fs = inflation_irreducible(a, Int(n)) ? [g] : irreducible_factors(g)
	return certify(fs, function (p)
		A = refine!(a, p + 4)
		contains_zero(A) && return nothing
		A = refine!(a, p + 4 + max(-lower_log2(A), 0))
		return principal_root_box(A, Int(n), p)
	end)
end

sqrt(a::AlgebraicNumber) = root(a, 2)
cbrt(a::AlgebraicNumber) = root(a, 3)

# the complex conjugate of an algebraic number has the same minimal polynomial
conj(a::AlgebraicNumber) = isreal(a) ? a : unsafe_algebraic(a.coeff, conj(a.box))

function real(a::AlgebraicNumber)
	isreal(a) && return a
	# (a + conj a) / 2
	fs = [scale_roots_down(f, 2) for f in pair_factors(a.coeff, +)]
	return certify(fs, p -> ComplexBox(refine!(a, p).re))
end

function imag(a::AlgebraicNumber)
	isreal(a) && return zero(AlgebraicNumber)
	# (a - conj a) · (-i/2)
	s = composed_sum(a.coeff, negate_roots(a.coeff))
	fs = irreducible_factors(composed_product(s, BigInt[1, 0, 4]))
	return certify(fs, p -> ComplexBox(refine!(a, p).im))
end

function abs2(a::AlgebraicNumber)
	isreal(a) && return square(a)
	# a · conj a
	fs = pair_factors(a.coeff, *)
	return certify(fs, p -> ComplexBox(abs2_interval(refine!(a, p + max(mag(a.box), 0) + 3), p + 2)))
end

function abs(a::AlgebraicNumber)
	if isreal(a)
		# A nonzero real's box excludes 0 once small enough.
		while contains_zero(a.box.re) && !iszero(a)
			refine!(a, next_prec(current_prec(a.box)))
		end
		return a.box.re.lo >= 0 ? a : -a
	end
	return sqrt(abs2(a))
end

# ---------------------------------------------------------------------------
# Display and approximation

"Approximate `x` by a `Complex{T}` (correct up to about one ulp)."
function approx(::Type{T}, x::AlgebraicNumber) where {T<:AbstractFloat}
	p = precision(T) + 8
	B = refine!(x, p)
	B = refine!(x, p - min(mag(B), 0))     # small numbers need more absolute bits
	m = midpoint(B)
	return Complex{T}(T(to_bigfloat(m.re.lo, m.re.exp)), T(to_bigfloat(m.im.lo, m.im.exp)))
end

Base.Complex{T}(x::AlgebraicNumber) where {T<:AbstractFloat} = approx(T, x)

function show(io::IO, x::AlgebraicNumber)
	z = approx(Float64, x)
	exact = x == AlgebraicNumber(complex(exact_rational(real(z)), exact_rational(imag(z))))
	exact || print(io, "≈")
	print(io, z)
end

"""
	minpoly(x::AlgebraicNumber)

The minimal polynomial of `x` as a vector of integer coefficients, constant
term first, primitive and with positive leading coefficient.
"""
minpoly(x::AlgebraicNumber) = copy(x.coeff)
