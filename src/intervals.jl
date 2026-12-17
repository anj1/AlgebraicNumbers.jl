# Certified interval arithmetic with dyadic rational endpoints.
#
# A `DyadicInterval` is a closed real interval whose endpoints are integers
# divided by a common power of two; a `ComplexBox` is a product of two such
# intervals. Every operation returns an interval that contains the exact
# result of the operation applied to every point of the inputs ("outward
# rounding"), so enclosures computed with these types are certified.
#
# Dyadic endpoints keep this cheap compared with general rational intervals:
# no gcd normalisation is ever needed, denominators are aligned by bit
# shifts, and rounding to a given number of bits is a shift with floor or
# ceiling. Operations that would otherwise grow the exponent (products,
# reciprocals) take a `prec` argument: the result is rounded outward to
# exponent at most `prec`, i.e. to an absolute resolution of 2^-prec.

"""
	DyadicInterval(lo::BigInt, hi::BigInt, exp::Int)

The closed interval `[lo / 2^exp, hi / 2^exp]`. Requires `lo ≤ hi`.
"""
struct DyadicInterval
	lo::BigInt
	hi::BigInt
	exp::Int
	function DyadicInterval(lo::BigInt, hi::BigInt, exp::Int)
		lo <= hi || throw(ArgumentError("empty interval: lo > hi"))
		return new(lo, hi, exp)
	end
end

"""
	ComplexBox(re::DyadicInterval, im::DyadicInterval)

The closed rectangle `re × im` in the complex plane.
"""
struct ComplexBox
	re::DyadicInterval
	im::DyadicInterval
end

# ---------------------------------------------------------------------------
# Integer helpers

# x * 2^k for k of either sign, rounding towards -∞ (resp. +∞) when k < 0.
shift_floor(x::BigInt, k::Int) = k >= 0 ? x << k : x >> -k
shift_ceil(x::BigInt, k::Int)  = k >= 0 ? x << k : -((-x) >> -k)

# floor / ceil of num * 2^k / den, for den ≠ 0.
div_floor_pow2(num::BigInt, k::Int, den::BigInt) = k >= 0 ? fld(num << k, den) : fld(num, den << -k)
div_ceil_pow2(num::BigInt, k::Int, den::BigInt)  = k >= 0 ? cld(num << k, den) : cld(num, den << -k)

nbits(x::BigInt) = iszero(x) ? 0 : ndigits(x; base = 2)

# ---------------------------------------------------------------------------
# Construction and conversion

DyadicInterval(x::Integer) = (b = BigInt(x); DyadicInterval(b, b, 0))
dyadic_point(m::BigInt, exp::Int) = DyadicInterval(m, m, exp)

const DYADIC_ZERO = DyadicInterval(0)

# A precision large enough that `round_outward` never rounds.
const EXACT = typemax(Int) >> 2

"""
	DyadicInterval(q::Rational, prec)

Smallest interval with exponent `prec` containing `q`. Exact (a point)
whenever the denominator of `q` is a power of two not exceeding `2^prec`.
"""
function DyadicInterval(q::Rational, prec::Int)
	n, d = BigInt(numerator(q)), BigInt(denominator(q))
	if ispow2(d)
		k = trailing_zeros(d)
		k <= max(prec, 0) && return DyadicInterval(n, n, k)
	end
	return DyadicInterval(div_floor_pow2(n, prec, d), div_ceil_pow2(n, prec, d), prec)
end

# Binary floats are dyadic rationals and convert exactly. Note that
# Rational{BigInt}(::BigFloat) computes at the *global* BigFloat precision,
# and silently rounds a BigFloat with more bits than that.
exact_rational(x::BigFloat) = setprecision(() -> Rational{BigInt}(x), BigFloat, precision(x))
exact_rational(x::AbstractFloat) = Rational{BigInt}(x)

DyadicInterval(x::AbstractFloat) = DyadicInterval(exact_rational(x), EXACT)

DyadicInterval(x::Integer, ::Int) = DyadicInterval(x)

dyadic_to_rational(m::BigInt, exp::Int) = exp >= 0 ? m // (big(1) << exp) : (m << -exp) // big(1)

lower(x::DyadicInterval) = dyadic_to_rational(x.lo, x.exp)
upper(x::DyadicInterval) = dyadic_to_rational(x.hi, x.exp)

to_bigfloat(m::BigInt, exp::Int) = ldexp(BigFloat(m), -exp)

ispoint(x::DyadicInterval) = x.lo == x.hi
iszero_point(x::DyadicInterval) = iszero(x.lo) && iszero(x.hi)
contains_zero(x::DyadicInterval) = x.lo <= 0 <= x.hi
ispositive(x::DyadicInterval) = x.lo > 0
isnegative(x::DyadicInterval) = x.hi < 0

Base.in(q::Union{Integer,Rational}, x::DyadicInterval) = lower(x) <= q <= upper(x)

# An upper bound on log2 of the largest absolute value in x: |x| < 2^mag(x).
mag(x::DyadicInterval) = max(nbits(x.lo), nbits(x.hi)) - x.exp

# Is the width of x at most 2^-prec?
function width_le(x::DyadicInterval, prec::Int)
	w = x.hi - x.lo
	k = x.exp - prec
	return k >= 0 ? w <= (big(1) << k) : (w << -k) <= 1
end

# Some point of x (the midpoint rounded down to the exponent of x).
midpoint(x::DyadicInterval) = dyadic_point((x.lo + x.hi) >> 1, x.exp)

"""
	round_outward(x::DyadicInterval, prec)

Enclose `x` in an interval with exponent at most `prec`.
"""
function round_outward(x::DyadicInterval, prec::Int)
	x.exp <= prec && return x
	s = prec - x.exp
	return DyadicInterval(shift_floor(x.lo, s), shift_ceil(x.hi, s), prec)
end

# Bring two intervals to a common exponent (exactly).
function align(a::DyadicInterval, b::DyadicInterval)
	e = max(a.exp, b.exp)
	da, db = e - a.exp, e - b.exp
	return (a.lo << da, a.hi << da, b.lo << db, b.hi << db, e)
end

function Base.show(io::IO, x::DyadicInterval)
	if ispoint(x)
		print(io, "[", Float64(to_bigfloat(x.lo, x.exp)), "]")
	else
		print(io, "[", Float64(to_bigfloat(x.lo, x.exp), RoundDown), ", ",
			Float64(to_bigfloat(x.hi, x.exp), RoundUp), "]")
	end
end

# ---------------------------------------------------------------------------
# Real interval arithmetic

Base.:-(a::DyadicInterval) = DyadicInterval(-a.hi, -a.lo, a.exp)

function Base.:+(a::DyadicInterval, b::DyadicInterval)
	alo, ahi, blo, bhi, e = align(a, b)
	return DyadicInterval(alo + blo, ahi + bhi, e)
end

function Base.:-(a::DyadicInterval, b::DyadicInterval)
	alo, ahi, blo, bhi, e = align(a, b)
	return DyadicInterval(alo - bhi, ahi - blo, e)
end

Base.:+(a::DyadicInterval, n::Integer) = a + DyadicInterval(n)

# Exact product.
function Base.:*(a::DyadicInterval, b::DyadicInterval)
	e = a.exp + b.exp
	if ispoint(a) && ispoint(b)
		p = a.lo * b.lo
		return DyadicInterval(p, p, e)
	elseif a.lo >= 0 && b.lo >= 0
		return DyadicInterval(a.lo * b.lo, a.hi * b.hi, e)
	end
	p1, p2, p3, p4 = a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi
	return DyadicInterval(min(p1, p2, p3, p4), max(p1, p2, p3, p4), e)
end

"Product rounded outward to exponent `prec`."
mul(a::DyadicInterval, b::DyadicInterval, prec::Int) = round_outward(a * b, prec)

"Enclosure of `{x^2 : x ∈ a}`, rounded outward to exponent `prec`."
function sqr(a::DyadicInterval, prec::Int)
	l2, h2 = a.lo * a.lo, a.hi * a.hi
	r = contains_zero(a) ? DyadicInterval(big(0), max(l2, h2), 2a.exp) :
		DyadicInterval(min(l2, h2), max(l2, h2), 2a.exp)
	return round_outward(r, prec)
end

"Enclosure of `{1/x : x ∈ a}` with exponent `prec`. Requires `0 ∉ a`."
function Base.inv(a::DyadicInterval, prec::Int)
	contains_zero(a) && throw(DomainError(a, "interval contains zero"))
	# 1/x = 2^exp / m is decreasing on intervals of constant sign.
	return DyadicInterval(div_floor_pow2(big(1), a.exp + prec, a.hi),
		div_ceil_pow2(big(1), a.exp + prec, a.lo), prec)
end

hull(a::DyadicInterval, b::DyadicInterval) =
	((alo, ahi, blo, bhi, e) = align(a, b); DyadicInterval(min(alo, blo), max(ahi, bhi), e))

isdisjoint_interval(a::DyadicInterval, b::DyadicInterval) =
	((alo, ahi, blo, bhi, _) = align(a, b); ahi < blo || bhi < alo)

"Intersection of two intervals, or `nothing` if they are disjoint."
function intersect_interval(a::DyadicInterval, b::DyadicInterval)
	alo, ahi, blo, bhi, e = align(a, b)
	lo, hi = max(alo, blo), min(ahi, bhi)
	return lo <= hi ? DyadicInterval(lo, hi, e) : nothing
end

"Is `a` contained in the interior of `b`?"
isinterior(a::DyadicInterval, b::DyadicInterval) =
	((alo, ahi, blo, bhi, _) = align(a, b); blo < alo && ahi < bhi)

Base.issubset(a::DyadicInterval, b::DyadicInterval) =
	((alo, ahi, blo, bhi, _) = align(a, b); blo <= alo && ahi <= bhi)

# Split at the midpoint into two closed halves.
function bisect(a::DyadicInterval)
	lo, hi, e = a.lo << 1, a.hi << 1, a.exp + 1
	m = (lo + hi) >> 1
	return DyadicInterval(lo, m, e), DyadicInterval(m, hi, e)
end

# ---------------------------------------------------------------------------
# Complex boxes

ComplexBox(re::DyadicInterval) = ComplexBox(re, DYADIC_ZERO)
ComplexBox(x::Integer) = ComplexBox(DyadicInterval(x))
ComplexBox(z::Complex{<:Union{Integer,Rational}}, prec::Int) =
	ComplexBox(DyadicInterval(Rational{BigInt}(real(z)), prec), DyadicInterval(Rational{BigInt}(imag(z)), prec))
ComplexBox(q::Union{Integer,Rational}, prec::Int) = ComplexBox(DyadicInterval(Rational{BigInt}(q), prec))
ComplexBox(z::Complex{<:AbstractFloat}) = ComplexBox(DyadicInterval(real(z)), DyadicInterval(imag(z)))

"Is the imaginary part known to be exactly zero?"
isreal_exact(z::ComplexBox) = iszero_point(z.im)
contains_zero(z::ComplexBox) = contains_zero(z.re) && contains_zero(z.im)
ispoint(z::ComplexBox) = ispoint(z.re) && ispoint(z.im)
width_le(z::ComplexBox, prec::Int) = width_le(z.re, prec) && width_le(z.im, prec)
mag(z::ComplexBox) = max(mag(z.re), mag(z.im)) + 1
midpoint(z::ComplexBox) = ComplexBox(midpoint(z.re), midpoint(z.im))
round_outward(z::ComplexBox, prec::Int) = ComplexBox(round_outward(z.re, prec), round_outward(z.im, prec))

Base.in(z::Number, b::ComplexBox) = real(z) in b.re && imag(z) in b.im

Base.show(io::IO, z::ComplexBox) = print(io, z.re, " + ", z.im, "im")

Base.:-(a::ComplexBox) = ComplexBox(-a.re, -a.im)
Base.conj(a::ComplexBox) = ComplexBox(a.re, -a.im)
Base.:+(a::ComplexBox, b::ComplexBox) = ComplexBox(a.re + b.re, a.im + b.im)
Base.:-(a::ComplexBox, b::ComplexBox) = ComplexBox(a.re - b.re, a.im - b.im)
Base.:+(a::ComplexBox, n::Integer) = ComplexBox(a.re + n, a.im)

function mul(a::ComplexBox, b::ComplexBox, prec::Int)
	if isreal_exact(a) && isreal_exact(b)
		return ComplexBox(mul(a.re, b.re, prec))
	end
	re = round_outward(a.re * b.re - a.im * b.im, prec)
	im = round_outward(a.re * b.im + a.im * b.re, prec)
	return ComplexBox(re, im)
end

mul(a::ComplexBox, b::DyadicInterval, prec::Int) = ComplexBox(mul(a.re, b, prec), mul(a.im, b, prec))

"Enclosure of `{|z|^2 : z ∈ a}` as a real interval."
abs2_interval(a::ComplexBox, prec::Int) =
	isreal_exact(a) ? sqr(a.re, prec) : sqr(a.re, prec) + sqr(a.im, prec)

"Enclosure of `{1/z : z ∈ a}`. Requires `0 ∉ a`."
function Base.inv(a::ComplexBox, prec::Int)
	isreal_exact(a) && return ComplexBox(inv(a.re, prec))
	contains_zero(a) && throw(DomainError(a, "box contains zero"))
	# 1/z = conj(z) / |z|^2. Each factor is enclosed separately, which is
	# valid (if not optimal) since all points of `a` are covered.
	# |z|^2 is computed exactly so that its lower bound stays positive.
	n = inv(abs2_interval(a, EXACT), prec + 4 + 2 * max(mag(a), 0))
	return ComplexBox(mul(a.re, n, prec), mul(-a.im, n, prec))
end

hull(a::ComplexBox, b::ComplexBox) = ComplexBox(hull(a.re, b.re), hull(a.im, b.im))
isdisjoint_box(a::ComplexBox, b::ComplexBox) =
	isdisjoint_interval(a.re, b.re) || isdisjoint_interval(a.im, b.im)
isinterior(a::ComplexBox, b::ComplexBox) = isinterior(a.re, b.re) && isinterior(a.im, b.im)
Base.issubset(a::ComplexBox, b::ComplexBox) = issubset(a.re, b.re) && issubset(a.im, b.im)

function intersect_box(a::ComplexBox, b::ComplexBox)
	re = intersect_interval(a.re, b.re)
	im = intersect_interval(a.im, b.im)
	return (re === nothing || im === nothing) ? nothing : ComplexBox(re, im)
end

# Split across the longer side.
function bisect(z::ComplexBox)
	wre = (z.re.hi - z.re.lo) << max(z.im.exp - z.re.exp, 0)
	wim = (z.im.hi - z.im.lo) << max(z.re.exp - z.im.exp, 0)
	if wre >= wim
		a, b = bisect(z.re)
		return ComplexBox(a, z.im), ComplexBox(b, z.im)
	else
		a, b = bisect(z.im)
		return ComplexBox(z.re, a), ComplexBox(z.re, b)
	end
end

# ---------------------------------------------------------------------------
# Polynomial evaluation (Horner's scheme). Coefficients in ascending order.

"""
	evalpoly_interval(c, x, prec)

Enclosure of `{p(x) : x ∈ x}` for the integer polynomial with coefficients
`c` (constant term first), rounding every product outward to exponent `prec`.
"""
function evalpoly_interval(c::AbstractVector{BigInt}, x::DyadicInterval, prec::Int)
	acc = DyadicInterval(c[end])
	for i in length(c)-1:-1:1
		acc = mul(acc, x, prec) + c[i]
	end
	return acc
end

function evalpoly_interval(c::AbstractVector{BigInt}, z::ComplexBox, prec::Int)
	isreal_exact(z) && return ComplexBox(evalpoly_interval(c, z.re, prec))
	acc = ComplexBox(c[end])
	for i in length(c)-1:-1:1
		acc = mul(acc, z, prec) + c[i]
	end
	return acc
end

"""
	sign_at(c, m, exp)

The exact sign of the integer polynomial `c` at the dyadic point `m / 2^exp`,
computed in integer arithmetic as the sign of `2^(d·exp) p(m / 2^exp)`.
"""
function sign_at(c::AbstractVector{BigInt}, m::BigInt, exp::Int)
	d = length(c) - 1
	if exp <= 0
		acc = big(0)
		x = m << -exp
		for i in d+1:-1:1
			acc = acc * x + c[i]
		end
		return sign(acc)
	end
	# Σ c_i m^i 2^{exp (d - i)} via Horner in (m, 2^exp).
	acc = c[end]
	for i in d:-1:1
		acc = acc * m + (c[i] << (exp * (d - i + 1)))
	end
	return sign(acc)
end
