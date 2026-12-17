# compute exp(pi*i*q),
# which is algebraic if q is rational.
function exp_alg(q::Rational)
	q = Rational{BigInt}(q)
	# ±1 and ±i are Gaussian rationals.
	r = mod(q, 2)
	r == 0 && return AlgebraicNumber(1)
	r == 1 && return AlgebraicNumber(-1)
	r == 1 // 2 && return AlgebraicNumber(im)
	r == 3 // 2 && return AlgebraicNumber(-im)
	# Otherwise a primitive root of unity of order m = denominator(q/2): a root
	# of the (irreducible) m-th cyclotomic polynomial, selected by a
	# certified enclosure of exp(iπq).
	m = Int(denominator(q / 2))
	f = from_nemo(Nemo.cyclotomic(m, Nemo.gen(zzx())))
	return certify([f], p -> exp_ipi_box(q, p))
end
exp_alg(q::Integer) = exp_alg(q // 1)

function cos_alg(q::Union{Rational,Integer})
	r = mod(Rational{BigInt}(q), 2)
	m = Int(denominator(r / 2))
	# Twice the real part of a primitive m-th root of unity.
	f = from_nemo(Nemo.cos_minpoly(m, Nemo.gen(zzx())))
	return certify([scale_roots_down(f, 2)], p -> ComplexBox(exp_ipi_box(r, p).re))
end

sin_alg(q::Union{Rational,Integer}) = cos_alg(1 // 2 - Rational{BigInt}(q))

# checks if a polynomial is equal to any of the
# cyclotomic polynomials n in a list of candidates
function is_cyclotomic(poly, candidates, x)
	for n in candidates
		if poly == Nemo.cyclotomic(n, x)
			return (true, n)
		end
	end
	return (false, 0)
end

# compute log(a)/(pi*i),
# which is rational if a is a root of unity.
# If a is not a root of unity, returns nothing
function log_alg(a::AlgebraicNumber)
	f = a.coeff
	R = zzx()
	(is_cycl, denom) = is_cyclotomic(to_nemo(f), inv_totient(degree(f)), Nemo.gen(R))
	is_cycl || return nothing

	# a = exp(2πi k / denom). An enclosure of width 2^-prec determines
	# the argument of a to within about 2^-prec, so k / denom (spaced
	# 1/denom apart) is determined by rounding once 2^-prec ≪ 1/denom.
	prec = 32 + ndigits(denom; base = 2)
	z = setprecision(BigFloat, prec + 32) do
		Complex{BigFloat}(approx(BigFloat, a))
	end
	r = round(BigInt, denom * imag(log(z)) / BigFloat(π)) // denom
	r = r <= -1 ? r + 2 : r
	# Certify the candidate exactly.
	exp_alg(r) == a || error("AlgebraicNumbers: log_alg failed to certify $r (bug)")
	return r
end

function acos_alg(x::AlgebraicNumber)
	# TODO: check if the number can be made a root of unity.

	# First, make the number a root of unity.
	y = sqrt(1 - x^2)
	z = x + sqrt(AlgebraicNumber(-1)) * y

	# Now take log
	log_alg(z)
end

function asin_alg(x::AlgebraicNumber)
	# TODO: check if the number can be made a root of unity.

	# First, make the number a root of unity.
	y = sqrt(1 - x^2)
	z = y + sqrt(AlgebraicNumber(-1)) * x

	# Now take log
	log_alg(z)
end
