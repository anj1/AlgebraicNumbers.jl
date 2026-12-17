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
# Arithmetic is eager. For c = a ∘ b, a polynomial vanishing at c is built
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
	contains_zero(C) && return false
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
	# Same irreducible f, each box isolating a root of it. If f' does not
	# vanish on the hull of the boxes, f has at most one root there.
	df = derivative(a.coeff)
	prec = max(current_prec(a.box), current_prec(b.box))
	while true
		A, B = refine!(a, prec), refine!(b, prec)
		isdisjoint_box(A, B) && return false
		contains_zero(evalpoly_interval(df, hull(A, B), prec + 16)) || return true
		prec = next_prec(prec)
	end
end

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

function +(a::AlgebraicNumber, b::AlgebraicNumber)
	isrational(a) && isrational(b) && return AlgebraicNumber(rational_value(a) + rational_value(b))
	fs = irreducible_factors(composed_sum(a.coeff, b.coeff))
	return certify(fs, p -> refine!(a, p + 2) + refine!(b, p + 2))
end

function -(a::AlgebraicNumber)
	# Negation maps the roots of f exactly onto those of f(-x).
	return unsafe_algebraic(negate_roots(a.coeff), -a.box)
end

-(a::AlgebraicNumber, b::AlgebraicNumber) = a + (-b)

function *(a::AlgebraicNumber, b::AlgebraicNumber)
	(iszero(a) || iszero(b)) && return zero(AlgebraicNumber)
	isrational(a) && isrational(b) && return AlgebraicNumber(rational_value(a) * rational_value(b))
	a === b && return a^2       # composed_power is cheaper than composed_product
	fs = irreducible_factors(composed_product(a.coeff, b.coeff))
	return certify(fs, function (p)
		A = refine!(a, p + max(mag(b.box), 0) + 2)
		B = refine!(b, p + max(mag(A), 0) + 2)
		return mul(A, B, p + 2)
	end)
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

/(a::AlgebraicNumber, b::AlgebraicNumber) = a * inv(b)

function ^(a::AlgebraicNumber, n::Integer)
	n < 0 && return inv(a)^(-big(n))
	n == 0 && return one(AlgebraicNumber)
	n == 1 && return a
	isrational(a) && return AlgebraicNumber(rational_value(a)^n)
	# Bound the number of Newton sums per conjugate. Squaring can also
	# reduce the degree before the remaining power is evaluated.
	if n > 8
		h = (a^2)^(n >> 1)
		return isodd(n) ? h * a : h
	end
	n = Int(n)
	fs = irreducible_factors(composed_power(a.coeff, n))
	k = ndigits(n; base = 2)
	return certify(fs, p -> pow_box(refine!(a, p + (n - 1) * max(mag(a.box), 0) + k + 2), n, p + k + 2))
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

pow2(a::AlgebraicNumber) = a^2

"""
	root(x::AlgebraicNumber, n::Integer)

The principal `n`-th root of `x`, i.e. the root with argument in (-π/n, π/n].
"""
function root(a::AlgebraicNumber, n::Integer)
	n == 0 && throw(ArgumentError("n must be nonzero"))
	n < 0 && return root(inv(a), -big(n))
	n == 1 && return a
	iszero(a) && return zero(AlgebraicNumber)
	n = Int(n)
	if isrational(a) && rational_value(a) > 0
		q = rational_value(a)
		rn = BigInt(Nemo.iroot(Nemo.ZZ(numerator(q)), n))
		rd = BigInt(Nemo.iroot(Nemo.ZZ(denominator(q)), n))
		if rn^n == numerator(q) && rd^n == denominator(q)
			return AlgebraicNumber(rn // rd)
		end
	end
	# By the invariant, a's box is either exactly real or off the real axis,
	# so it only needs refining away from 0 to avoid the branch cut.
	fs = irreducible_factors(inflate(a.coeff, n))
	return certify(fs, function (p)
		A = refine!(a, p + 4)
		contains_zero(A) && return nothing
		A = refine!(a, p + 4 + max(-lower_log2(A), 0))
		return principal_root_box(A, n, p)
	end)
end

sqrt(a::AlgebraicNumber) = root(a, 2)
cbrt(a::AlgebraicNumber) = root(a, 3)

# the complex conjugate of an algebraic number has the same minimal polynomial
conj(a::AlgebraicNumber) = isreal(a) ? a : unsafe_algebraic(a.coeff, conj(a.box))

function real(a::AlgebraicNumber)
	isreal(a) && return a
	# (a + conj a) / 2
	fs = irreducible_factors(scale_roots_down(composed_sum(a.coeff, a.coeff), 2))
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
	isrational(a) && return AlgebraicNumber(abs2(rational_value(a)))
	# a · conj a
	fs = irreducible_factors(composed_product(a.coeff, a.coeff))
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
	bits = precision(T)
	function component(part, project)
		p = bits + 8
		I = part(refine!(x, p))
		if contains_zero(I)
			# An identically zero component will never refine away from zero.
			(iszero_point(I) || iszero(project(x))) && return zero(T)
			while contains_zero(I)
				p = next_prec(p)
				I = part(refine!(x, p))
			end
		end
		# mag(d)-1 is a lower bound on log2 of the component's magnitude.
		d = dist_from_zero(I)
		p = bits + 8 - min(0, mag(d) - 1)
		m = midpoint(part(refine!(x, p)))
		return setprecision(BigFloat, bits) do
			T(to_bigfloat(m.lo, m.exp))
		end
	end
	return Complex{T}(component(b -> b.re, real), component(b -> b.im, imag))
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
