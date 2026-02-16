module RetrospectiveMotionCorrectionMRI

using LinearAlgebra, SparseArrays, Reexport

include("AbstractLinearOperators/src/AbstractLinearOperators.jl")
include("UtilitiesForMRI/src/UtilitiesForMRI.jl")
include("AbstractProximableFunctions/src/AbstractProximableFunctions.jl")
include("FastSolversForWeightedTV/src/FastSolversForWeightedTV.jl")


@reexport using .UtilitiesForMRI
@reexport using .AbstractLinearOperators
@reexport using .AbstractProximableFunctions
@reexport using .FastSolversForWeightedTV

const RealOrComplex{T<:Real} = Union{T,Complex{T}}

abstract type AbstractImageReconstructionOptions end
abstract type AbstractParameterEstimationOptions end
abstract type AbstractMotionCorrectionOptions end

include("./parameter_estimation.jl")
include("./rigid_registration.jl")
include("./image_reconstruction.jl")
include("./motion_corrected_reconstruction.jl")

end