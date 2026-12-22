module AlgebraicNumbers

using MPFR_jll: libmpfr
import Nemo

export AlgebraicNumber
export *,+,-,/,^,root,==,inv
export sqrt,cbrt
export exp_alg,cos_alg,sin_alg
export log_alg,acos_alg,asin_alg
export pow2
export minpoly

include("intervals.jl")
include("polynomials.jl")
include("newton.jl")
include("elementary.jl")
include("algebraic.jl")
include("trig.jl")
include("promote.jl")
include("inv_totient.jl")

end
