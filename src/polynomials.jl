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

# c(k x): its roots are the roots of c divided by the integer k.
scale_roots_down(c::Vector{BigInt}, k::Integer) = canonical_poly([c[i] * big(k)^(i - 1) for i in eachindex(c)])

const POLY_X = BigInt[0, 1]   # minimal polynomial of 0
