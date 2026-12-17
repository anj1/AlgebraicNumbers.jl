# _Fast_ composed sums and composed products of polynomials,
# using the algorithm described in:
# "Fast computation of special resultants"
# by Bostan, Flajolet, Salvy, and Schost
#
# A polynomial of degree d is represented by its Newton series: the power
# sums s_i = Σ α^i of its roots. Power sums of {α_j β_k} are products of
# power sums, power sums of {α_j + β_k} are an exponential (binomial)
# convolution of them, and power sums of {α_j^m} are s_{m i}. The resulting
# polynomials are recovered with Newton's identities.

function polyinv(coeffs::Vector, n)
	R, x = Nemo.power_series_ring(Nemo.QQ, n, "x")
	a = R(map(Nemo.QQ, coeffs), length(coeffs), n, 0)
	ai = inv(a)
	return Nemo.QQFieldElem[Nemo.coeff(ai, i) for i in 0:n-1]
end

# compute newton power series of polynomial given with coefficients coeff,
# in base field R,x, to at least n terms.
# See fig.1 in reference
function to_newton(coeffs::Vector{BigInt}, n, R, x)
	# first, make monic.
	coeffs = coeffs // coeffs[end]

	d = length(coeffs) - 1
	a_cfs = reverse(coeffs[2:end] .* (1:d))
	b_cfs = reverse(coeffs)

	# initialize power series polynomials
	a = R(map(Nemo.QQ, a_cfs))
	b = R(map(Nemo.QQ, b_cfs))
	b0 = R(polyinv(b_cfs, n))

	c = Nemo.truncate(a * b0, d)

	r = R()
	x_power = R(1)
	x_d = x^d

	l = fld(n, d)
	for j in 0:l
		r += c * x_power
		x_power *= x_d
		c = -Nemo.mullow(Nemo.shift_right(b * c, d), b0, d)
	end
	return r
end

# First n coefficients of p (zero-padded).
to_array(p, n) = Rational{BigInt}[Rational{BigInt}(Nemo.coeff(p, i)) for i in 0:n-1]

# tr: traces i.e. newton series, tr[i+1] = s_i, of a polynomial of degree
# length(tr) - 1. Returns the monic polynomial (Newton's identities).
function from_newton(tr::Vector{T}) where {T<:Number}
	n = length(tr)
	c = Vector{T}(undef, n)
	c[end] = one(T)
	for k in 1:n-1
		c[end-k] = -sum(tr[2:(k+1)] .* c[end-k+1:end]) / k
	end
	return c
end

# Hadamard (element-wise) product of two polynomials
function hadm(p, q, R)
	n = min(Nemo.degree(p), Nemo.degree(q))
	return R([Nemo.coeff(p, i) * Nemo.coeff(q, i) for i in 0:n])
end

qq_ring() = Nemo.polynomial_ring(Nemo.QQ, :x; cached = true)

"""
	composed_product(p, q)

Polynomial whose roots are all products `α β` of roots of `p` and `q`
(with multiplicity), in canonical integer form.
"""
function composed_product(p::Vector{BigInt}, q::Vector{BigInt})
	n = (length(p) - 1) * (length(q) - 1) + 1
	R, x = qq_ring()
	a = to_newton(p, n, R, x)
	b = to_newton(q, n, R, x)
	return integer_poly(from_newton(to_array(hadm(a, b, R), n)))
end

"""
	composed_sum(p, q)

Polynomial whose roots are all sums `α + β` of roots of `p` and `q`
(with multiplicity), in canonical integer form.
"""
function composed_sum(p::Vector{BigInt}, q::Vector{BigInt})
	n = (length(p) - 1) * (length(q) - 1) + 1
	R, x = qq_ring()
	a = to_newton(p, n, R, x)
	b = to_newton(q, n, R, x)

	# exp series
	ee = R([Nemo.QQ(1 // factorial(BigInt(i))) for i in 0:n])
	eei = R([Nemo.QQ(factorial(BigInt(i))) for i in 0:n])

	# multiply newton series and invert
	m = Nemo.mullow(hadm(a, ee, R), hadm(b, ee, R), n + 1)
	return integer_poly(from_newton(to_array(hadm(m, eei, R), n)))
end

"""
	composed_power(p, k)

Polynomial whose roots are the `k`-th powers `α^k` of the roots of `p`
(with multiplicity), in canonical integer form.
"""
function composed_power(p::Vector{BigInt}, k::Int)
	d = length(p) - 1
	R, x = qq_ring()
	s = to_newton(p, d * k + 1, R, x)
	tr = Rational{BigInt}[Rational{BigInt}(Nemo.coeff(s, i * k)) for i in 0:d]
	return integer_poly(from_newton(tr))
end
