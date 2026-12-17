module TensorCategories

import Base: *, +, -, ==, ^, getindex, getproperty, in, issubset, iterate, length, show,div, rand, split

import Oscar
import Oscar.AbstractAlgebra.Generic: Poly
import Oscar.AbstractAlgebra: Group
import Oscar.Hecke: RelSimpleNumField, regular_module, meataxe, NumFieldEmb
import Oscar: +, @alias, @attributes, AbstractSet, AcbField, StructureConstantAlgebra, AssociativeAlgebraElem, ngens,
    cyclotomic_field, Fac, Field, FieldElem, FinField, GF, GAP,QQ,AbsSimpleNumFieldEmbedding,
    GAPGroupHomomorphism, GL, GSet, GroupElem, Hecke.AbstractAssociativeAlgebra,
    Hecke.AbstractAssociativeAlgebraElem, Ideal, MPolyRingElem, MPolyIdeal, Map, MatElem, MatrixElem, conductor,
    matrix_space, ModuleIsomorphism, number_field, PcGroup, PolyRingElem, FqMPolyRingElem, FqPolyRingElem,
    polynomial_ring, QQ, QQBarField, QQField, QQFieldElem, QQMPolyRingElem, Ring, RingElem, ZZ, QQBarFieldElem,
    ZZRingElem, abelian_closure, abelian_group, absolute_simple_field, action, base_field, defining_polynomial,
    base_ring, basis, central_primitive_idempotents, change_base_ring, 
     characteristic, NumField, rational_solutions, twist, twists, 
    charpoly, codomain, coeff, coefficients, cokernel, complex_embeddings, compose, centralizer, embedding, complex_embedding,
    cyclotomic_field, decompose, degree, det, diagonal_matrix, dim, direct_sum, divisors, set_name!, coordinates,
    domain, dual, eigenspace, eigenspaces, eigenvalues, elem_type, elements, exponent, lift, prime_field, absolute_coordinates,
    exponents, factor, QQFieldElem, QQPolyRingElem, ZZRingElem, gcd, gen, gens, get_attribute, get_attribute!,
    gmodule, groebner_basis, group_algebra, gset, guess, has_attribute, height_bits, hnf,
    hom, id, ideal, identity_matrix, image, index, inv, involution, irreducible_modules,
    is_abelian, is_central, is_finite, is_invertible, is_isomorphic, is_modular,
    is_rational, is_semisimple, is_simple, is_indecomposable, is_square, is_subfield, is_subgroup,
    is_independent, is_invertible, is_separable, iso_oscar_gap, norm, is_exact, add_error!,
    jordan_normal_form, kernel, kronecker_product, lcm, leading_coefficient, accuracy_bits,
    leading_monomial, left_transversal, lex, load, matrix, matrix_algebra, minpoly, quo,
    monomials, multiplication_table, multiplicity, nullspace, nvars, one, orbit, group,
    orbits, order, parent, permutation_matrix, preimage, primary_decomposition, product, rank, real_solutions, resultant, root_of_unity, roots, rref, save,
    set_attribute!, size, solve, sparse_matrix, splitting_field, is_normal,
    stabilizer, sub, subst, symbols, symmetric_group, tensor_power, tensor_product, tr, absolute_degree,
    trivial_subgroup, unit, zero, zero_matrix, ∘, ⊕, ⊗, AbsSimpleNumField,
    number_of_rows, number_of_columns, is_squarefree, is_commutative, pullback,
    gens, center, graph_from_adjacency_matrix, connected_components, weakly_connected_components, Directed, Undirected, morphism, algebra,
    radical, is_zero, minimal_submodules, representation_matrix, QQBarField,
    is_irreducible, polynomial, is_univariate, action, is_equivalent, extension_of_scalars, free_module, perm, fraction_field, simplify, CalciumField, CalciumFieldElem, FracFieldElem, PadicField, PadicFieldElem, root, AcbMatrix, FqField,
    QadicField, QadicFieldElem, FlintLocalField, FlintLocalFieldElem, associative_algebra,
    MultTableGroup, is_isomorphic_with_map, subgroup_classes, representative,
    pc_group, permutation_group, @req, is_constant, automorphism_group, ComplexField,
    permuted, change_base_ring, schur_index_over_center, issimple, cyclotomic_extension, ArbField, next_prime, AcbFieldElem,
    rationals_as_number_field, inner_product, orthogonal_basis, overlaps, BigComplex,ArbFieldElem, lindep

import Oscar.Serialization: @register_serialization_type,
    save_data_dict,
    save_data_array,
    save_object,
    save_typed_object,
    load_object,
    load_typed_object,
    SerializerState,
    DeserializerState,
    load_array_node

import ProgressMeter
using InteractiveUtils
using SparseArrays
using Base.Threads
using Artifacts, LazyArtifacts
using StyledStrings

import Images: HSV


export - 
export * 
export ^ 
export ∐ 
export + 
export × 
export == 
export ∘ 
export ⊕ 
export ⊗ 
export ⊠ 
export ⋆
export ⋊
export AbstractHomSpace 
export action
export action_matrix
export action_by_inner_autoequivalences
export add_to_local_database
export algebra
export algebra_extensions
export algebras
export algebra_structures
export AlgebraObject
export AlgebraMorphism
export anyonwiki
export anyonwiki_center
export anyonwiki_center_meta
export anyonwiki_finite
export anyonwiki_keys
export ArrowCategory
export ArrowObject
export ArrowMorphism
export associative_algebra
export autoequivalences
export automorphisms
export associator 
export base_ring 
export base_group
export basis 
export bimodule
export BiModule
export BiModuleCategory
export BiModuleObject
export braiding 
export braid_generators
export braid_group_representation
export branching
export BraidGroupRepresentation
export number_of_strands
export adjoint_matrices
export intertwiner_equations
export intertwiner_basis
export commutant_basis
export cat_fr_8122 
export cat_fr_9143 
export Category 
export category
export category_of_right_modules
export category_of_left_modules
export category_of_bimodules
export commutative_algebra_structures
export commutative_algebras
export complex_lindep
export HomSet 
export HomSpace 
export hom_space
export Morphism 
export Object 
export center 
export center_embedding
export center_simples 
export CenterCategory 
export CenterCategory 
export CenterCertificate
export SkeletalCertificate
export SkeletonCertificate
export CenterMorphism 
export CenterMorphism 
export CenterObject 
export CenterObject 
export certify
export central_objects 
export central_primitive_idempotents
export centralizer
export change_base_ring
export Cocycle 
export codomain 
export coefficients
export coequilizer
export coev 
export coherent_sheaves 
export cokernel 
export complex_embedding
export complex_embeddings
export complex_matrix_to_hsv
export compose 
export composition_power
export composition_factors
export convolution_category 
export coproduct 
export cyclic_group_3cocycle 
export dagger
export decompose 
export decomposition_isomorphism
export direct_sum_decomposition
export DeligneProdMorphism 
export DeligneProdObject 
export DeligneProduct 
export dim 
export direct_sum 
export direct_sum 
export distribute_left 
export distribute_right 
export domain 
export double_dual_monoidal_structure
export drinfeld_morphism 
export dual 
export dual_basis 
export E6subfactor 
export eigenspace 
export eigenvalues 
export End 
export end_of_free_bimodule
export end_of_free_left_module
export end_of_free_right_module
export end_of_induction
export endomorphism_ring 
export equilizer
export equivariant_induction
export EquivariantInduction
export Equivariantization
export equivariantization
export etale_algebra_structures
export etale_algebras
export ev 
export ev_coev 
export exponent
export express_in_basis 
export extension_of_scalars
export F_symbols
export factor 
export free_adjunction
export free_bimodule
export free_left_module
export free_module
export free_right_module
export fibonacci_category 
export Forgetful 
export fpdim 
export Functor 
export functor
export FusionCategory 
export fusion_coefficient
export fusion_ring_name
export fusion_subcategory
export gcrossed_product
export generic_algebra
export getindex 
export graded_vector_spaces
export GradedVectorSpaces 
export GRHomSpace 
export GRepInduction 
export GRepRestriction 
export split_grothendieck_ring 
export GrothendieckRing
export group
export group_algebra
export GroupRepresentationCategory
export GroupRepresentation 
export GroupRepresentationCategory 
export GroupRepresentationCategory 
export GroupRepresentationMorphism 
export gtensor_action
export GTensorAction
export GVSHomSpace 
export GVSMorphism 
export GVSObject 
export haagerup_H1
export haagerup_H2
export haagerup_H3 
export haagerup_H3_center
export half_braiding 
export hexagon_axiom
export hom 
export Hom 
export HomFunctor 
export horizontal_direct_sum
export I2 
export I2subcategory 
export id 
export identity_as_monoidal_functor
export image 
export indecomposable_subobjects
export indecomposables
export induction 
export Induction 
export induction_adjunction
export induction_monad
export induction_restriction
export induction_right_adjunction
export InductionMonad
export inner_autoequivalence
export inner_autoequivalences
export inner_product
export int_dim 
export internal_hom
export internal_hom_adjunction
export inv 
export inv_associator 
export inverse_induction_adjunction
export inverse_internal_hom_adjunction
export invertibles
export involution
export is_abelian 
export is_abelian 
export is_additive 
export is_algebra
export is_bimodule
export is_braided
export is_central
export is_certified
export is_epimorphism
export is_equivalent
export is_equivariant
export is_finite
export is_finite_representation_type
export is_fusion 
export is_half_braiding
export is_irreducible
export is_left_module 
export is_linear 
export is_locally_finite
export is_modular 
export is_monoidal 
export is_monomorphism
export is_morita_equivalent
export is_multifusion 
export is_multifusion 
export is_multiring 
export is_multitensor 
export is_negligible
export is_pivotal
export is_relative_braiding
export is_right_module
export is_ring 
export is_ring 
export is_semisimple 
export is_separable
export is_simple 
export is_spherical 
export is_split_semisimple
export is_subobject 
export is_tensor 
export is_tensor_action
export is_unitary
export is_unitary_numeric
export is_weak_fusion
export is_weak_multifusion
export is_zero
export isequivariant 
export isgraded 
export ising_category 
export is_invertible
export is_indecomposable
export is_krull_schmidt
export karoubian_envelope 
export kernel 
export left_action
export left_dim
export left_dual 
export left_inverse 
export LeftModule
export LeftModuleCategory
export LeftModuleObject
export LeftTensorProductFunctor
export left_module
export left_module_category
export left_trace 
export load 
export load_fusion_category
export load_numeric_fusion_category
export matrices 
export matrix 
export meataxe
export minimal_subquotients
export minimal_subquotients_with_multiplicity
export multiplicity_spaces
export ModuleCategory
export ModuleMorphism
export ModuleObject
export Monad
export MonadModule
export MonadModuleMorphism
export MonadModules
export monoidal_natural_transformations
export monoidal_structure
export monoidal_structure_candidates, autoequivalence_candidates
export monoidal_structures  
export monoidal_functor
export monoidal_functor_axiom
export MonoidalFunctor
export Morphism, morphism 
export morphism_to_image
export multiplication
export multiplication_table 
export multiplicity
export NaturalTransformation
export Nat
export norm
export normalized_basis
export normalized_smatrix 
export numeric
export numeric_F_symbols
export numeric_R_symbols
export numeric_P_symbols
export numeric_smatrix
export numeric_symbols_to_csv 
export numeric_symbols_from_csv
export numeric_twists
export numeric_unitary_center_H3
export object 
export object_type 
export one 
export op 
export opposite_category
export opposite_morphism
export opposite_object
export orbit_index 
export orbit_stabilizers 
export orthogonal_basis
export orthonormal_basis
export orthonormalization
export P_symbols
export pairing 
export parent 
export pentagon_axiom 
export pentagon_equations
export pentagon_solutions
export pivotal
export pivotal_structures
export preimage
export print_module_action
export print_multiplication_table 
export multiplication_table_with_progress
export product 
export product_category 
export product_morphism
export product_object
export pullback
export Pullback 
export PullbackFunctor 
export Pushforward 
export PushforwardFunctor 
export pushout
export pushout_product
export QuantumZZRing
export QuantumZZRingElem
export QZZ
export quotient_hom_dimension
export R_symbols
export radical
export rand
export randomized_pentagon_axiom
export rational_lift 
export regular_representation
export rep
export Representation 
export RepresentationCategory 
export representation_category
export restriction 
export Restriction 
export reverse_braiding
export right_action
export right_dim
export right_ev, right_coev
export right_dual 
export right_inverse
export right_module 
export RightModule
export RightModuleCategory
export RightModuleObject
export RightTensorProductFunctor
export right_trace 
export RingCatMorphism 
export RingSubcategory 
export FusionSubcategory
export roots 
export save 
export save_fusion_category
export Semisimplification
export SemisimplifiedObject
export SemisimplifiedMorphism
export semisimplification
export semisimplify
export skeletal_category
export six_j_category
export SixJCategory
export SixJObject
export SkeletalCategory 
export SkeletalObject 
export separable_algebra_extensions
export separable_algebra_structures
export set_associator! 
export set_braiding! 
export set_canonical_spherical! 
export set_name!
export set_one! 
export set_pivotal! 
export set_simples_names!
export set_spherical!
export set_tensor_product! 
export set_trivial_spherical!
export SetHomSet 
export SetMorphism 
export SetObject 
export Sets 
export ShortExactSequence
export ShortExactSequences
export ShortExactSequenceMorphism
export simple_fusion_subcategories
export simple_fusion_subrings
export simple_subobjects 
export simples 
export simples_names 
export six_j_symbols 
export skeletal_associator
export skeletonize
export smatrix 
export solve_groebner 
export sort_simples_by_dimension! 
export spherical 
export split
export splitting_field
export split_cyclotomic
export stalk 
export stalks
export SubcategoryObject 
export SubcategoryMorphism 
export tambara_yamagami
export tensor_product 
export tensor_power
export tensor_power_category
export TensorPowerCategory
export TensorPowerMorphism
export TensorPowerObject
export semisimplified_piece
export tmatrix 
export trace_pairing
export tr 
export trivial_3_cocylce 
export trivial_fusion_category
export twist
export twist_scalar
export twists
export twisted_graded_vector_spaces
export twisted_graded_vector_spaces 
export twisted_group_algebra
export unit
export unitary_cocycle
export unitary_haagerup_H2
export sl2_representations
export VectorSpaceMorphism 
export VectorSpaceObject 
export vector_spaces
export VectorSpaces 
export verlinde_category
export symmetric_verlinde_category
export vertical_direct_sum
export VSHomSpace 
export VSObject 
export witness_set
export zero 
export zero_morphism 
export ZPlusRing, ℕRing, ℤ₊Ring
export ZPlusRingElem, ℕRingElem, ℤ₊RingElem

const Anyon = artifact"AnyonWiki"

# UT: Want to add Git commit id
function _git_short_hash()
    root = normpath(joinpath(@__DIR__, ".."))

    # Require Git metadata directly in the package root.
    # This works for normal clones and worktrees:
    #   normal clone: .git is a directory
    #   worktree:     .git is a file
    #
    # It also avoids accidentally picking up some unrelated parent repository.
    ispath(joinpath(root, ".git")) || return nothing

    git = Sys.which("git")
    git === nothing && return nothing

    try
        hash = readchomp(pipeline(
            `$git -C $root rev-parse --short=7 HEAD`;
            stderr=devnull,
        ))
        return isempty(hash) ? nothing : hash
    catch
        return nothing
    end
end

function _version_number()
    return Base.pkgversion(@__MODULE__)
end

function _version_string()
    v = _version_number()
    s = v === nothing ? "unknown" : string(v)

    if (hash = _git_short_hash()) !== nothing
        s *= " ($hash)"
    end

    return s
end

function __init__() 
    # Registration mutates Oscar's runtime registry, so the top-level macro's
    # side effect is not restored when this package is loaded from a cache.
    for (T,name) in ((SkeletalCategory,"SixJCategory"),
                     (SkeletalObject,"SixJObject"),
                     (SkeletalMorphism,"SixJMorphism"))
        if !haskey(Oscar.Serialization.reverse_type_map,name)
            Oscar.Serialization.register_serialization_type(T,name,false)
        end
    end
    if displaysize(stdout)[2] >= 96
        println(styled"""
      {bright_yellow:X} {bright_yellow:X}        
    {bright_yellow:X}     {bright_yellow:X}     
  {bright_yellow:X}    {green:_}    {bright_yellow:X}     TensorCategories.jl
{bright_yellow:X}    {red:_}{green:(_)}{magenta:_}    {bright_yellow:X}   -------------------        
 {bright_yellow:X}  {red:(_)} {magenta:(_)}  {bright_yellow:X}    A computational framework 
  {bright_yellow:X}         {bright_yellow:X}     Version $(_version_string())
   {bright_yellow:X}       {bright_yellow:X}       
    {bright_yellow:X} {bright_yellow:X} {bright_yellow:X} {bright_yellow:X}""")
#         println(styled"""
# {yellow:A ⊗ (B ⊗ C) ----------------------------> (B ⊗ C) ⊗ A -----------------------------> B ⊗ (C ⊗ A)}
#      {yellow:|}  _____                          ____      _                        {blue:_}               {yellow:|}
#      {yellow:|} |_   _|__ _ __  ___  ___  _ __ / ___|__ _| |_ ___  __ _  ___  _ __{blue:(_)} ___  ___     {yellow:|}
#      {yellow:|}   | |/ _ \\ '_ \\/ __|/ _ \\| '__| |   / _` | __/ _ \\/ _` |/ _ \\| '__| |/ _ \\/ __|    {yellow:|}
#      {yellow:|}   | |  __/ | | \\__ \\ (_) | |  | |__| (_| | ||  __/ (_| | (_) | |  | |  __/\\__ \\    {yellow:|}
#      {yellow:|}   |_|\\___|_| |_|___/\\___/|_|   \\____\\__,_|\\__\\___|\\__, |\\___/|_|  |_|\\___||___/    {yellow:|}
#      {yellow:|}                                                   |___/                            {yellow:|}
#      {yellow:v}       {yellow:A Computational Framework}                             v$(string(VERSION_NUMBER))                 {yellow:v}
# {yellow:(B ⊗ A) ⊗ C ----------------------------> (A ⊗ C) ⊗ B -----------------------------> (B ⊗ A) ⊗ C}
# """) 
    end
end

#const VERSION_NUMBER = Base.pkgversion(@__MODULE__)

include("CategoryFramework/AbstractTypes.jl")
include("CategoryFramework/AbstractMethods.jl")
include("CategoryFramework/FiniteFieldDecomposition.jl")
include("CategoryFramework/DecompositionInAbelianCategories.jl")
include("CategoryFramework/FrameworkChecks.jl")
include("CategoryFramework/ProductCategory.jl")
include("CategoryFramework/Fallbacks.jl")
include("CategoryFramework/LimitsAndDiagrams/Limits.jl")
include("CategoryFramework/OppositeCategory.jl")
include("CategoryFramework/Semisimplification.jl")
include("CategoryFramework/ArrowCategory.jl")
include("CategoryFramework/ChainComplexes/ChainComplexes.jl")
include("CategoryFramework/ChainComplexes/ShortExactSequences.jl")


include("Utility/QQBar_Polynomials.jl")
#include("Utility/QQBar_mats.jl")
include("Utility/SolveGroebner.jl")
include("Utility/QuantumIntegers.jl")
include("Utility/Technicallities.jl")
include("Utility/QQBarToNumberfield.jl")
include("Utility/AcbMat.jl")
include("Utility/Visualization.jl")


include("Examples/GradedVectorSpaces/VectorSpaces.jl")
include("Examples/GradedVectorSpaces/Cocycles.jl")
include("Examples/GradedVectorSpaces/GradedVectorSpaces.jl")
include("Examples/GradedVectorSpaces/Unitary-3-cocycle.jl")
include("Examples/Sets/Sets.jl")
include("Examples/GroupRepresentations/Representations.jl")
include("Examples/GroupRepresentations/GroupRepresentations.jl")
include("Examples/ConvolutionCategory/CoherentSheaves.jl")
include("Examples/ConvolutionCategory/ConvolutionCategory.jl")
include("CategoryFramework/NaturalTransformations.jl")


include("TensorCategoryFramework/AbstractTensorMethods.jl")
include("TensorCategoryFramework/SkeletalCategory/FusionCategory.jl")
include("TensorCategoryFramework/SkeletalCategory/PivotalStructures.jl")
#include("structures/MultiFusionCategories/FusionCategoryExperimental.jl")
include("TensorCategoryFramework/6j-Solver.jl")
include("TensorCategoryFramework/Skeletonization.jl")
include("TensorCategoryFramework/TensorAxioms/PentagonAxiom.jl")
include("TensorCategoryFramework/TensorAxioms/HexagonAxion.jl")
include("TensorCategoryFramework/RingSubcategories.jl")
include("TensorCategoryFramework/TensorPowerCategory.jl")
include("TensorCategoryFramework/BraidGroupRepresentations.jl")
include("TensorCategoryFramework/MatrixActions.jl")
include("TensorCategoryFramework/TensorFunctors.jl")
include("TensorCategoryFramework/MonoidalFunctors/MonoidalFunctors.jl")
include("TensorCategoryFramework/Center/Center.jl")
include("TensorCategoryFramework/Center/FiniteFieldCenter.jl")
include("TensorCategoryFramework/Center/center_via_ideals.jl")
include("TensorCategoryFramework/Center/Induction.jl")
include("TensorCategoryFramework/Center/InductionMonad.jl")
include("TensorCategoryFramework/Center/Centralizer.jl")
include("TensorCategoryFramework/Center/CentralizerInduction.jl")
include("TensorCategoryFramework/Center/CenterChecks.jl")
include("TensorCategoryFramework/Center/CenterCertificate.jl")
include("TensorCategoryFramework/SkeletalCategory/SkeletalCertificate.jl")
include("CategoryFramework/FiniteFieldSplitting.jl")
include("TensorCategoryFramework/GTensorAction.jl")
include("TensorCategoryFramework/SkeletalCategory/GCrossedFusion.jl")
include("TensorCategoryFramework/Equivariantization/Equivariantization.jl")
include("TensorCategoryFramework/Equivariantization/EquivariantInduction.jl")
include("TensorCategoryFramework/Equivariantization/EquivariantCheck.jl")
include("TensorCategoryFramework/SkeletalCategory/SkeletalFunctors.jl")

include("CategoryFramework/DeligneTensorProduct.jl")


include("TensorCategoryFramework/InternalModules/InternalAlgebras.jl")
include("TensorCategoryFramework/InternalModules/CanonicalAlgebra.jl")
include("TensorCategoryFramework/InternalModules/ModuleCategories.jl")
include("TensorCategoryFramework/InternalModules/ComputationOfAlgebras.jl")
include("TensorCategoryFramework/InternalModules/MeatAxe.jl")
include("TensorCategoryFramework/ModuleCategories/MonadModules.jl")

include("DecategorifiedFramework/multiplication_table.jl")
include("DecategorifiedFramework/ZPlusRings.jl")
include("DecategorifiedFramework/GrothendieckRing.jl")


include("Examples/Verlinde/I2-fusion.jl")
include("Examples/Verlinde/Verlinde.jl")
include("Examples/Verlinde/SymmetricVerlinde.jl")
include("Examples/UqSL2Representations/RepresentationsSL2.jl")
include("Examples/TambaraYamagami/TambaraYamagami.jl")
include("Examples/Fibonacci/FibonacciCategory.jl")
include("Examples/VercleyenSingerland/FR_8211/fr_8211.jl")
include("Examples/VercleyenSingerland/FR_9143/fr_9143.jl")
include("Examples/E6Subfactor/E6subfactor.jl")
include("Examples/Haagerup/HaagerupH3.jl")
include("Examples/Haagerup/ExtendedHaagerup.jl")
include("Examples/SU(k)/SU(3)_3.jl")



include("Serialization/SkeletalSerialization.jl")
include("Serialization/symbols_to_csv.jl")
include("AnyonWiki/AnyonWiki.jl")


@register_serialization_type SkeletalCategory "SixJCategory" uses_id
@register_serialization_type SkeletalObject "SixJObject"
@register_serialization_type SkeletalMorphism "SixJMorphism"
# @register_serialization_type CenterCategory


#include("Utility/Serialization.jl")


end
