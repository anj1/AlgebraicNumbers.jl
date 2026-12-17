# Microbenchmarks comparing AlgebraicNumbers.jl with Nemo's QQBar
# (Calcium's exact algebraic closure of ℚ).
#
# Usage, from the repository root:
#
#     julia --project=. benchmark/microbench.jl
#
# Deliberately dependency-free (no BenchmarkTools): each case is run once
# to compile, then timed over several batches; the minimum batch mean is
# reported together with the allocated bytes per call.

using AlgebraicNumbers
import Nemo

function measure(f; batches = 7, iters = 100)
	f()                                   # compile / warm up
	best = Inf
	for _ in 1:batches
		t = @elapsed for _ in 1:iters
			f()
		end
		best = min(best, t / iters)
	end
	bytes = @allocated f()
	return best * 1e6, bytes              # μs per call, bytes per call
end

fmt_us(t) = t < 1 ? string(round(t; digits = 3)) : string(round(t; digits = 2))
fmt_bytes(b) = b < 1024 ? "$(b) B" : b < 1024^2 ? "$(round(b / 1024; digits = 1)) KiB" :
	"$(round(b / 1024^2; digits = 2)) MiB"

function report(cases)
	println(rpad("operation", 34), lpad("AlgebraicNumbers", 18), lpad("alloc", 12),
		lpad("Nemo QQBar", 14), lpad("ratio", 10))
	println("-"^88)
	for (name, ours, theirs) in cases
		t1, b1 = measure(ours)
		line = rpad(name, 34) * lpad(fmt_us(t1) * " μs", 18) * lpad(fmt_bytes(b1), 12)
		if theirs === nothing
			line *= lpad("—", 14) * lpad("—", 10)
		else
			t2, _ = measure(theirs)
			line *= lpad(fmt_us(t2) * " μs", 14) * lpad(string(round(t1 / t2; sigdigits = 2), "×"), 10)
		end
		println(line)
	end
end

const x = sqrt(AlgebraicNumber(2))
const y = sqrt(AlgebraicNumber(3))

const K = Nemo.algebraic_closure(Nemo.QQ)
const qx = sqrt(K(2))
const qy = sqrt(K(3))

const s6, qs6 = sqrt(AlgebraicNumber(6)), sqrt(K(6))
const s8, qs8 = sqrt(AlgebraicNumber(8)), sqrt(K(8))
const i2, qi2 = sqrt(AlgebraicNumber(-2)), sqrt(K(-2))
const i8, qi8 = sqrt(AlgebraicNumber(-8)), sqrt(K(-8))
const c2, qc2 = cbrt(AlgebraicNumber(2)), Nemo.root(K(2), 3)
const c3, qc3 = cbrt(AlgebraicNumber(3)), Nemo.root(K(3), 3)

const a101, b101 = cos_alg(2//101), cos_alg(14//101)
const quartic = AlgebraicNumber([-1, -1, 0, 0, 1], 1.2207440846057596)
const other_quartic = AlgebraicNumber([-2, -2, 0, 0, 1], 1.494530180479274)
const shifted = quartic + 1

# Cases are (name, AlgebraicNumbers thunk, QQBar thunk or nothing).
const CASES = Any[
	("x == x", () -> x == x, () -> qx == qx),
	("x + y", () -> x + y, () -> qx + qy),
	("x * x", () -> x * x, () -> qx * qx),
	("pow2(x)", () -> pow2(x), nothing),
	("x * y", () -> x * y, () -> qx * qy),
	("√2 * √8", () -> x * s8, () -> qx * qs8),
	("√(-2) * √(-8)", () -> i2 * i8, () -> qi2 * qi8),
	("x + y == y + x", () -> x + y == y + x, () -> qx + qy == qy + qx),
	("(x + y)^2 == 5 + 2√6", () -> (x + y)^2 == 5 + 2s6, () -> (qx + qy)^2 == 5 + 2qs6),
	("sqrt(x + y)", () -> sqrt(x + y), () -> sqrt(qx + qy)),
	# rational operands
	("2 * √6", () -> 2 * s6, () -> 2 * qs6),
	("5 + √6", () -> 5 + s6, () -> 5 + qs6),
	("√6 / 3", () -> s6 / 3, () -> qs6 / 3),
	# general composed polynomials (c2 = ∛2, c3 = ∛3)
	("c2 + y", () -> c2 + y, () -> qc2 + qy),
	("c2 * c3", () -> c2 * c3, () -> qc2 * qc3),
	("c2^2", () -> c2^2, () -> qc2^2),
	("c2^3", () -> c2^3, () -> qc2^3),
	("quartic * quartic", () -> quartic * other_quartic, nothing),
	("quartic * (quartic + 1)", () -> quartic * shifted, nothing),
	("quartic^5", () -> quartic^5, nothing),
	("cos_alg(2//101)", () -> cos_alg(2//101), nothing),
	("cos(2π/101) + cos(14π/101)", () -> a101 + b101, nothing),
	("sqrt(1 + c2)", () -> sqrt(1 + c2), () -> sqrt(1 + qc2)),
]

if abspath(PROGRAM_FILE) == @__FILE__
	println("x = √2, y = √3, c2 = ∛2, c3 = ∛3\n")
	report(CASES)
end
