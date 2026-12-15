"""
$(TYPEDEF)

"""
struct StochasticCoefficientConstant{T} <: AbstractStochasticCoefficient{T}
    constants::Vector{T}
end

maxm(SC::StochasticCoefficientConstant) = length(SC.constants)
meanvalue(SC::StochasticCoefficientConstant) = SC.constants[1]


"""
$(TYPEDSIGNATURES)

constructor for StochasticCoefficientConstant of type `T` (default = Float64)

"""
function StochasticCoefficientConstant(; constants = [1.0, 0.2])
    return StochasticCoefficientConstant{eltype(constants)}(constants)
end


function get_am!(result, x, m, SC::StochasticCoefficientConstant)
    result[1] = m < length(SC.constants) ? SC.constants[m + 1] : 0
    return nothing
end

function get_gradam!(result, x, m, SC::StochasticCoefficientConstant)
    fill!(result, 0)
    return nothing
end

function Base.show(io::IO, SC::StochasticCoefficientConstant)
    println(io, "COEFFICIENT DATA")
    return println(io, "constants = $(SC.constants)")
end
