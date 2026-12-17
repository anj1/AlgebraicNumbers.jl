# Certified enclosures of the few transcendental operations the arithmetic
# needs: real and principal complex n-th roots, and e^{iπq}.
#
# Where floating point is used, it is MPFR, which rounds every elementary
# operation correctly (relative error at most 2^-P at precision P); the
# result is then widened by an explicit bound on the accumulated error.

"""
	real_root_interval(x, n, prec)

Enclosure of `{t^(1/n) : t ∈ x}` for an interval with `x.lo ≥ 0`,
computed exactly in integer arithmetic with exponent `prec`.
"""
function real_root_interval(x::DyadicInterval, n::Int, prec::Int)
	x.lo >= 0 || throw(DomainError(x, "interval must be nonnegative"))
	n == 1 && return round_outward(x, prec)
	# floor((m / 2^e)^(1/n) 2^prec) = floor((m 2^(n prec - e))^(1/n)), and the
	# n-th root of floor(y) has the same integer part as that of y.
	s = n * prec - x.exp
	lo = BigInt(Nemo.iroot(Nemo.ZZ(shift_floor(x.lo, s)), n))
	c = shift_ceil(x.hi, s)
	r = BigInt(Nemo.iroot(Nemo.ZZ(c), n))
	hi = r^n == c ? r : r + 1
	return DyadicInterval(lo, hi, prec)
end

# Enclosure [v - 2^-k, v + 2^-k] of a BigFloat v (dyadic, hence exact).
function widen(v::BigFloat, k::Int)
	c = DyadicInterval(v)
	r = DyadicInterval(big(-1), big(1), k)
	return c + r
end

"""
	exp_ipi_box(q, prec)

Enclosure of `e^{iπq}` with width at most `2^-prec`; exact for the four
values ±1, ±i.
"""
function exp_ipi_box(q::Rational{BigInt}, prec::Int)
	q = mod(q, 2)                     # now in [0, 2)
	q > 1 && (q -= 2)                 # now in (-1, 1]
	iszero(q) && return ComplexBox(1)
	q == 1 && return ComplexBox(-1)
	q == 1 // 2 && return ComplexBox(DYADIC_ZERO, DyadicInterval(1))
	q == -1 // 2 && return ComplexBox(DYADIC_ZERO, DyadicInterval(-1))
	# θ = π q with |θ| ≤ π: three correctly rounded operations give
	# |Δθ| ≤ 4 π 2^-P < 2^(4-P); cos and sin are 1-Lipschitz and correctly
	# rounded, so each result is within 2^(5-P) < 2^-(prec+2) of the truth.
	P = prec + 8
	c, s = setprecision(BigFloat, P) do
		θ = BigFloat(π) * numerator(q) / denominator(q)
		cos(θ), sin(θ)
	end
	return round_outward(ComplexBox(widen(c, prec + 2), widen(s, prec + 2)), prec + 1)
end

function mpfr_rootn(x::BigFloat, n::Int)
	z = BigFloat(; precision = precision(x))
	ccall((:mpfr_rootn_ui, Base.MPFR.libmpfr), Int32,
		(Ref{BigFloat}, Ref{BigFloat}, Culong, Base.MPFR.MPFRRoundingMode),
		z, x, n, Base.MPFR.MPFRRoundNearest)
	return z
end

# Lower bound for the distance of an interval from 0, as a dyadic point.
function dist_from_zero(x::DyadicInterval)
	x.lo > 0 && return dyadic_point(x.lo, x.exp)
	x.hi < 0 && return dyadic_point(-x.hi, x.exp)
	return DYADIC_ZERO
end

width(x::DyadicInterval) = dyadic_point(x.hi - x.lo, x.exp)

"""
	principal_root_box(z, n, prec)

Enclosure of the principal n-th roots `{w^(1/n) : w ∈ z}` (the branch with
argument in (-π/n, π/n]), or `nothing` when it cannot be computed from `z`
alone: when `z` contains 0, or meets the branch cut (-∞, 0] without being
known to be exactly real.
"""
function principal_root_box(z::ComplexBox, n::Int, prec::Int)
	if isreal_exact(z)
		if z.re.lo >= 0
			return ComplexBox(real_root_interval(z.re, n, prec + 1))
		elseif z.re.hi < 0
			# Negative reals: |z|^(1/n) e^{iπ/n}.
			r = real_root_interval(-z.re, n, prec + 4)
			ω = exp_ipi_box(1 // big(n), prec + 4 + max(mag(r), 0))
			return mul(ω, r, prec + 2)
		end
		return nothing
	end
	contains_zero(z) && return nothing
	contains_zero(z.im) && z.re.lo <= 0 && return nothing

	# The box is convex and avoids the branch cut, so f(w) = w^(1/n) is
	# analytic on it, and for every w ∈ z, with m the midpoint,
	#   |f(w) - f(m)| ≤ |w - m| sup|f'| ≤ (wre + wim) · max(1, 1/d),
	# since |f'(w)| = |w|^(1/n - 1) / n ≤ max(1, 1/|w|) and |w| ≥ d.
	m = midpoint(z)
	d = hull(dist_from_zero(z.re), dist_from_zero(z.im))   # [d_re, d_im]: max is a lower bound
	dmax = dyadic_point(d.hi, d.exp)
	invd = inv(dmax, prec + 8)
	L = upper(invd) >= 1 ? dyadic_point(invd.hi, invd.exp) : DyadicInterval(1)
	E1 = (width(z.re) + width(z.im)) * L

	# f(m) by MPFR: with each operation correctly rounded at precision P
	# the error is below 2^(4-P) |f(m)|, which the bound E2 covers.
	P = prec + 16 + max(0, cld(-mag(z), n))
	wre, wim = setprecision(BigFloat, P) do
		a, b = to_bigfloat(m.re.lo, m.re.exp), to_bigfloat(m.im.lo, m.im.exp)
		θ = atan(b, a) / n
		r = mpfr_rootn(a * a + b * b, 2n)
		r * cos(θ), r * sin(θ)
	end
	E2 = dyadic_point(big(1), P - 8 - max(0, cld(mag(z) + 1, n)))
	R = E1 + E2
	rad = DyadicInterval(-R.hi, R.hi, R.exp)
	return round_outward(ComplexBox(DyadicInterval(wre) + rad, DyadicInterval(wim) + rad), prec + 2)
end
