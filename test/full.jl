using TensorCategories
using Oscar, Test

# This file is the authoritative full test suite. Only files reached by an
# active include below contribute coverage; commented-out includes and other
# scripts under test/ remain dormant even if they contain @testsets.

@testset "Test Examples" begin
    include("VectorSpacesTest/VSTest.jl")
    # Re-enabled after verification with Oscar 1.8.1. This was disabled for
    # Oscar 1.8.0 because of GAP MeatAxe issue #6463.
    include("GroupRepresentationTests/GroupRepresentationTests.jl")
    include("SkeletalCategoryTests/Examples.jl")
    include("UqSl2.jl")
end

@testset "Test Center/Centralizer" begin
    include("CenterTests/InductionTest.jl")
    include("CenterTests/RepCenterTest.jl")
    include("CenterTests/GradedVectorSpaces.jl")
    include("CenterTests/CentralProjection.jl")
    include("CenterTests/HomEquations.jl")
    include("CenterTests/Certificate.jl")
    include("CenterTests/Skeletonization.jl")
    include("CentralizerTests/CentralizerVec.jl")
end

@testset "Test generic structures" begin
    include("SkeletalCategoryTests/RingCatTests.jl")
    include("NaturalityTests.jl")
    include("KrullSchmidtTests.jl")
end

include("InterfaceTests.jl")
include("TensorPowerTests.jl")
include("BraidGroupRepresentationsTests.jl")
include("BraidGroupRepresentationsFullTests.jl")
include("MatrixActionsTests.jl")
include("SerializationTests/OscarSerializationTests.jl")
include("SerializationTests/SkeletalSerializationTests.jl")
include("LiteratureTests.jl")
include("VerlindeTests/PositiveCharacteristic.jl")

@testset "Test Module Categories" begin
    include("ModuleCategoryTests/ModulesTest.jl")
    include("ModuleCategoryTests/AlgebraTests.jl")
    include("ModuleCategoryTests/Non-semisimpleModules.jl")
end

include("GroupActionsTests/TensorActionTests.jl")
include("GroupActionsTests/EquivariantizationTests.jl")

include("Anyonwiki/QuickTest.jl")
include("Anyonwiki/AnyonwikiTest.jl")

include("CoherentSheaves/CategoryPropertyTests.jl")
#include("CoherentSheaves/ConvolutionCategoryTests.jl")

include("SkeletalCategoryTests/SymbolConventions.jl")
include("SkeletalCategoryTests/Certificates.jl")
