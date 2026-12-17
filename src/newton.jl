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

# Each composed polynomial below is computed as the power sums s of
# scaled roots c γ (algebraic integers, so s is an integer vector), from
# which `from_sums` recovers the full polynomial and `orbit_poly` the
# minimal polynomial when all its roots are conjugate.

from_sums((s, c)::Tuple{Vector{BigInt},BigInt}) = unscale(from_power_sums(s), c)
orbit_poly((s, c)::Tuple{Vector{BigInt},BigInt}) = unscale(single_orbit_poly(s), c)

"""
	single_orbit_poly(s)

The monic polynomial p with H = p^k, where H is the monic polynomial with
power sums `s` (s[i+1] = p_i, s[1] = deg H) and k is as large as possible.

When the roots of H form a single Galois orbit (with multiplicity) — e.g.
the k-th powers of the conjugates of α, or the products α_i β_j of the
conjugates of α and β when ℚ(α) and ℚ(β) are linearly disjoint (the Galois
group then acts transitively on the pairs (α_i, β_j)) — every root occurs
equally often, so H is a power of the minimal polynomial p of its roots.
That is found here without factoring or gcds: p^k has power sums k·s(p),
so k divides every s_i; for each such k, from the largest, p is recovered
from the first deg H / k sums s_i / k and accepted if its power sums agree
with s / k up to deg H (they then determine H = p^k exactly).
"""
function single_orbit_poly(s::Vector{BigInt})
	N = length(s) - 1
	G = big(N)
	for i in 2:N+1
		isone(G) && break
		G = gcd(G, s[i])
	end
	isone(G) && return from_power_sums(s)
	for k in sort!(divisors(Int(G)); rev = true)
		k == 1 && break
		d = N ÷ k
		t = s .÷ k
		p = from_power_sums(t[1:d+1])
		power_sums(p, N + 1) == t && return p
	end
	return from_power_sums(s)
end

divisors(n::Int) = [d for d in 1:n if n % d == 0]

"""
	composed_product(p, q)

Polynomial whose roots are all products `α β` of roots of `p` and `q`
(with multiplicity), in canonical integer form.
"""
composed_product(f::Vector{BigInt}, g::Vector{BigInt}) = from_sums(composed_product_sums(f, g))

function composed_product_sums(f::Vector{BigInt}, g::Vector{BigInt})
	N = degree(f) * degree(g)
	a, b = f[end], g[end]
	pf = power_sums(monic_scaled(f, a), N + 1)
	pg = power_sums(monic_scaled(g, b), N + 1)
	return pf .* pg, a * b
end

"""
	composed_sum(p, q)

Polynomial whose roots are all sums `α + β` of roots of `p` and `q`
(with multiplicity), in canonical integer form.
"""
composed_sum(f::Vector{BigInt}, g::Vector{BigInt}) = from_sums(composed_sum_sums(f, g))

function composed_sum_sums(f::Vector{BigInt}, g::Vector{BigInt}, N = degree(f) * degree(g))
	c = f[end] * g[end]
	pf = power_sums(monic_scaled(f, c), N + 1)
	pg = f === g ? pf : power_sums(monic_scaled(g, c), N + 1)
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
	return s, c
end

"""
	composed_power(p, k)

Polynomial whose roots are the `k`-th powers `α^k` of the roots of `p`
(with multiplicity), in canonical integer form.
"""
composed_power(f::Vector{BigInt}, k::Int) = from_sums(composed_power_sums(f, k))

function composed_power_sums(f::Vector{BigInt}, k::Int)
	d = degree(f)
	a = f[end]
	p = power_sums(monic_scaled(f, a), d * k + 1)
	return p[1:k:end], a^k
end


# Unordered pairs of distinct conjugates. Subtract the diagonal terms
# (2α_i)^k or α_i^(2k) and halve the remaining ordered-pair sums.
function distinct_pairs(f::Vector{BigInt}, op)
	d = degree(f)
	N = d * (d - 1) ÷ 2
	a = f[end]
	if op === (+)
		s, c = composed_sum_sums(f, f, N)
		p = power_sums(monic_scaled(f, c), N + 1)
		for k in 0:N
			s[k+1] = (s[k+1] - (p[k+1] << k)) >> 1
		end
	else
		c = a^2
		p = power_sums(monic_scaled(f, a), 2N + 1)
		s = [(p[k+1]^2 - p[2k+1]) >> 1 for k in 0:N]
	end
	return from_sums((s, c))
end

# For a cubic each pair is determined by the omitted root. Its sum is
# the trace minus that root, and its product is the norm divided by it.
function pair_factors(f, op)
	h = distinct_pairs(f, op)
	return degree(f) <= 3 ? [h] : irreducible_factors(h)
end
