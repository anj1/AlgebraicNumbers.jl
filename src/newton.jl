# Composed sums, composed products and composed powers of polynomials,
# via Newton's identities (cf. Bostan, Flajolet, Salvy and Schost, "Fast
# computation of special resultants").
#
# A polynomial of degree d is represented by the power sums s_i = Σ α^i of
# its roots. Power sums of {α_j β_k} are products of power sums, power sums
# of {α_j + β_k} are a binomial convolution of them, and power sums of
# {α_j^m} are s_{m i}. The resulting polynomials are recovered with
# Newton's identities.
#
# If c is a multiple of the leading coefficient of f, the numbers c α (α a
# root of f) are algebraic integers, so their power sums and elementary
# symmetric functions are integers. Working with scaled roots keeps every
# step in exact BigInt arithmetic (the divisions in Newton's identities are
# exact), with no rationals. Power sums cost O(n d) and the conversions
# back O(N²) operations; for the degrees that arise here this is faster
# than power series arithmetic over ℚ (which was benchmarked up to N = 256).

# The monic integer polynomial whose roots are c α for the roots α of f;
# requires lc(f) | c.
function monic_scaled(f::Vector{BigInt}, c::BigInt)
	d = degree(f)
	isone(f[end]) && isone(c) && return f
	r = Vector{BigInt}(undef, d + 1)
	cp = big(1)
	for i in d:-1:1
		r[i] = divexact(f[i] * cp * c, f[end])
		cp *= c
	end
	r[end] = 1
	return r
end
divexact(a::BigInt, b::BigInt) = isone(b) ? a : div(a, b)

# Power sums p_0, …, p_{n-1} of the roots of the monic integer polynomial h.
function power_sums(h::Vector{BigInt}, n::Int)
	d = degree(h)
	p = Vector{BigInt}(undef, n)
	n >= 1 && (p[1] = d)
	for k in 1:n-1
		s = k <= d ? k * h[d-k+1] : big(0)
		for i in 1:min(k - 1, d)
			s += h[d-i+1] * p[k-i+1]
		end
		p[k+1] = -s
	end
	return p
end

# The monic polynomial of degree N = length(p) - 1 with power sums p
# (p[k+1] = p_k), by Newton's identities. The divisions are exact when the
# roots are algebraic integers.
function from_power_sums(p::Vector{BigInt})
	N = length(p) - 1
	e = Vector{BigInt}(undef, N + 1)       # elementary symmetric functions
	e[1] = 1
	for k in 1:N
		s = big(0)
		for i in 1:k
			t = e[k-i+1] * p[i+1]
			isodd(i) ? (s += t) : (s -= t)
		end
		e[k+1] = div(s, k)
	end
	# coefficient of t^(N-k) is (-1)^k e_k
	return BigInt[isodd(k) ? -e[k+1] : e[k+1] for k in N:-1:0]
end

# Polynomial with roots γ from a polynomial h with roots c γ: h(c t).
unscale(h::Vector{BigInt}, c::BigInt) = isone(c) ? canonical_poly(h) : scale_roots(h, 1 // c)

"""
	composed_product(p, q)

Polynomial whose roots are all products `α β` of roots of `p` and `q`
(with multiplicity), in canonical integer form.
"""
function composed_product(f::Vector{BigInt}, g::Vector{BigInt})
	N = degree(f) * degree(g)
	a, b = f[end], g[end]
	pf = power_sums(monic_scaled(f, a), N + 1)
	pg = power_sums(monic_scaled(g, b), N + 1)
	return unscale(from_power_sums(pf .* pg), a * b)
end

"""
	composed_sum(p, q)

Polynomial whose roots are all sums `α + β` of roots of `p` and `q`
(with multiplicity), in canonical integer form.
"""
function composed_sum(f::Vector{BigInt}, g::Vector{BigInt})
	N = degree(f) * degree(g)
	c = f[end] * g[end]
	pf = power_sums(monic_scaled(f, c), N + 1)
	pg = power_sums(monic_scaled(g, c), N + 1)
	# Power sums of α + β: Σ_j C(k, j) p_j(f) p_{k-j}(g).
	s = Vector{BigInt}(undef, N + 1)
	for k in 0:N
		acc = big(0)
		binom = big(1)
		for j in 0:k
			acc += binom * pf[j+1] * pg[k-j+1]
			binom = div(binom * (k - j), j + 1)
		end
		s[k+1] = acc
	end
	return unscale(from_power_sums(s), c)
end

"""
	composed_power(p, k)

Polynomial whose roots are the `k`-th powers `α^k` of the roots of `p`
(with multiplicity), in canonical integer form.
"""
function composed_power(f::Vector{BigInt}, k::Int)
	d = degree(f)
	a = f[end]
	p = power_sums(monic_scaled(f, a), d * k + 1)
	return unscale(from_power_sums(p[1:k:end]), a^k)
end
