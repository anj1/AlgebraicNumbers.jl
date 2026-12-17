# conversions and promotions from integer and rational types to algebraic number types
import Base.convert
import Base.promote_rule

convert(::Type{AlgebraicNumber}, x::Number) = AlgebraicNumber(x)

# promotions
promote_rule(::Type{Bool}, ::Type{AlgebraicNumber}) = AlgebraicNumber
promote_rule(::Type{<:Integer}, ::Type{AlgebraicNumber}) = AlgebraicNumber
promote_rule(::Type{<:Rational}, ::Type{AlgebraicNumber}) = AlgebraicNumber

# conversions back
function convert(::Type{T}, x::AlgebraicNumber) where {T<:Union{Integer,Rational}}
	c = x.coeff
	if length(c) == 2 && (T <: Rational || isone(c[2]))
		return convert(T, -c[1] // c[2])
	end
	throw(InexactError(:convert, T, x))
end
