# Integer polynomials, stored as coefficient vectors in ascending order
# (constant term first), and the transformations of their roots used by
# the arithmetic.

const ZZX = Ref{Nemo.ZZPolyRing}()
zzx() = isassigned(ZZX) ? ZZX[] : (ZZX[] = Nemo.polynomial_ring(Nemo.ZZ, :x; cached = false)[1])

to_nemo(c::Vector{BigInt}) = zzx()(Nemo.ZZRingElem[Nemo.ZZ(a) for a in c])
from_nemo(p::Nemo.ZZPolyRingElem) = BigInt[BigInt(Nemo.coeff(p, i)) for i in 0:Nemo.degree(p)]

"""
	canonical_poly(c)

Canonical form of an integer polynomial: trailing zero coefficients removed,
content divided out and leading coefficient positive. Two canonical
minimal polynomials are equal iff their coefficient vectors are.
"""
function canonical_poly(coeff::AbstractVector{<:Integer})
	c = BigInt.(coeff)
	while !isempty(c) && iszero(c[end])
		pop!(c)
	end
	isempty(c) && throw(ArgumentError("the zero polynomial has no roots to represent"))
	g = gcd(c)
	if c[end] < 0
		g = -g
	end
	isone(g) || (c .= c .÷ g)
	return c
end

# Canonical primitive integer polynomial proportional to a rational one.
function integer_poly(c::AbstractVector{<:Rational})
	l = lcm(map(denominator, c))
	return canonical_poly([numerator(a) * (l ÷ denominator(a)) for a in c])
end

degree(c::Vector{BigInt}) = length(c) - 1

"Distinct irreducible factors of `c`, in canonical form."
function irreducible_factors(c::Vector{BigInt})
	length(c) <= 2 && return [canonical_poly(c)]
	fs = Vector{BigInt}[]
	for (f, _) in Nemo.factor(to_nemo(c))
		Nemo.degree(f) >= 1 && push!(fs, canonical_poly(from_nemo(f)))
	end
	return fs
end

derivative(c::Vector{BigInt}) = length(c) == 1 ? BigInt[0] : BigInt[c[i] * (i - 1) for i in 2:length(c)]

# Polynomial whose roots are the negatives of the roots of c: c(-x).
negate_roots(c::Vector{BigInt}) = canonical_poly([isodd(i) ? c[i] : -c[i] for i in eachindex(c)])

# Polynomial whose roots are the reciprocals of the (nonzero) roots of c.
invert_roots(c::Vector{BigInt}) = canonical_poly(reverse(c))

# c(x^n): its roots are all n-th roots of the roots of c.
function inflate(c::Vector{BigInt}, n::Int)
	r = zeros(BigInt, (length(c) - 1) * n + 1)
	for i in eachindex(c)
		r[(i-1)*n+1] = c[i]
	end
	return r
end

const POLY_X = BigInt[0, 1]   # minimal polynomial of 0

# ---------------------------------------------------------------------------
# Root transformations that preserve irreducibility
#
# Each of these maps the minimal polynomial of α directly to the minimal
# polynomial of a rational function of α, so no factorization is needed.

# Naive product of two integer polynomials.
function polymul(a::Vector{BigInt}, b::Vector{BigInt})
	r = zeros(BigInt, length(a) + length(b) - 1)
	for i in eachindex(a), j in eachindex(b)
		r[i+j-1] += a[i] * b[j]
	end
	return r
end

"""
	shift_roots(c, q)

Canonical polynomial whose roots are those of `c` translated by the
rational `q`: `s^d c(t - p/s)` for `q = p/s`.
"""
function shift_roots(c::Vector{BigInt}, q::Rational{BigInt})
	p, s = numerator(q), denominator(q)
	d = degree(c)
	# h(u) = s^d c((u - p)/s) = Σ c_i (u - p)^i s^(d-i), by Horner in (u - p);
	# then the result is h(s t).
	h = BigInt[c[end]]
	spow = big(1)
	for i in d:-1:1
		spow *= s
		# h ← h·(u - p) + c_{i-1} s^(d-i+1)
		push!(h, zero(BigInt))
		for j in length(h):-1:2
			h[j] = h[j-1] - p * h[j]
		end
		h[1] = -p * h[1] + c[i] * spow
	end
	spow = big(1)
	for j in eachindex(h)
		h[j] *= spow
		spow *= s
	end
	return canonical_poly(h)
end

"""
	scale_roots(c, q)

Canonical polynomial whose roots are those of `c` multiplied by the nonzero
rational `q = p/s`: `p^d c(s t / p)`, with coefficients `c_i s^i p^(d-i)`.
"""
function scale_roots(c::Vector{BigInt}, q::Rational{BigInt})
	iszero(q) && throw(ArgumentError("scale factor must be nonzero"))
	p, s = numerator(q), denominator(q)
	d = degree(c)
	return canonical_poly([c[i+1] * s^i * p^(d - i) for i in 0:d])
end

# c(k x): its roots are the roots of c divided by the integer k.
scale_roots_down(c::Vector{BigInt}, k::Integer) = scale_roots(c, 1 // big(k))

iseven_poly(c::Vector{BigInt}) = all(iszero, @view c[2:2:end])

"""
	square_roots(c)

The minimal polynomial of α² for a nonzero root α of the irreducible `c`.
Write c(t) = E(t²) + t O(t²). If `c` is even, α² is a root of `E`, which
has degree d/2 and is therefore its minimal polynomial ([ℚ(α):ℚ(α²)] ≤ 2).
Otherwise E(t)² - t O(t)² (whose roots are the squares of the roots of `c`)
is irreducible: two conjugates with equal squares are negatives of each
other, which for an irreducible `c` with c(0) ≠ 0 forces `c` to be even, so
the roots α_i² are distinct, and they form a single Galois orbit.
"""
function square_roots(c::Vector{BigInt})
	E = c[1:2:end]
	iseven_poly(c) && return canonical_poly(E)
	O = c[2:2:end]
	g = zeros(BigInt, length(c))
	for (i, a) in pairs(polymul(E, E))
		g[i] += a
	end
	for (i, a) in pairs(polymul(O, O))
		g[i+1] -= a
	end
	return canonical_poly(g)
end

# ---------------------------------------------------------------------------
# Rational powers

"The `k`-th root of the rational `q` if it is a rational `k`-th power, else `nothing`."
function rational_root(q::Rational{BigInt}, k::Int)
	n, d = numerator(q), denominator(q)
	if n < 0
		iseven(k) && return nothing
		r = rational_root(-q, k)
		return r === nothing ? nothing : -r
	end
	rn = BigInt(Nemo.iroot(Nemo.ZZ(n), k))
	rn^k == n || return nothing
	rd = BigInt(Nemo.iroot(Nemo.ZZ(d), k))
	rd^k == d || return nothing
	return rn // rd
end

is_rational_power(q::Rational{BigInt}, k::Int) = rational_root(q, k) !== nothing

"Distinct prime factors of the positive integer `n` (trial division: `n` is a root index)."
function prime_divisors(n::Int)
	ps = Int[]
	p = 2
	while p * p <= n
		if n % p == 0
			push!(ps, p)
			while n % p == 0
				n ÷= p
			end
		end
		p += 1
	end
	n > 1 && push!(ps, n)
	return ps
end

# Norm of a root α of c over ℚ: the product of its conjugates.
poly_norm(c::Vector{BigInt}) = (isodd(degree(c)) ? -c[1] : c[1]) // c[end]

# Does c have a negative real root? Sufficient test: c(0) and c(-∞) differ
# in sign (the leading coefficient of a canonical polynomial is positive).
sign_change_negative(c::Vector{BigInt}) = (isodd(degree(c)) ? -sign(c[1]) : sign(c[1])) < 0
