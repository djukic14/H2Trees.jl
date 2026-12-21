"""
    AbstractPlanFamily

Marker supertype for the plan family stored in a [`PlanSet`](@ref).
"""
abstract type AbstractPlanFamily end

"""
    GalerkinPlanFamily <: AbstractPlanFamily

Plan-family marker for single-tree Galerkin plans.
"""
struct GalerkinPlanFamily <: AbstractPlanFamily end

"""
    PetrovPlanFamily <: AbstractPlanFamily

Plan-family marker for two-tree Petrov-Galerkin plans.
"""
struct PetrovPlanFamily <: AbstractPlanFamily end

"""
    PlanBuilder(; aggregationmode=AggregateMode(), isnear=H2Trees.isnear(),
        aggregatenode=nothing,
        checkadmissibility=false)

Construction settings for [`buildplans`](@ref).

`isnear` defines the near/well-separated partition stored in the returned [`PlanSet`](@ref).
With `aggregatenode=nothing`, stored nodes are selected from that partition. Pass
an aggregation predicate to override this node selection.
"""
struct PlanBuilder{A,I,AN,C}
    aggregationmode::A
    isnear::I
    aggregatenode::AN
    checkadmissibility::C
end

function PlanBuilder(;
    aggregationmode=AggregateMode(),
    isnear=isnear(),
    aggregatenode=nothing,
    checkadmissibility=false,
)
    return PlanBuilder(aggregationmode, isnear, aggregatenode, checkadmissibility)
end

"""
    PlanSet(; trialaggregationplan, testdisaggregationplan, testaggregationplan,
        trialdisaggregationplan, relevantlevels, tree, mintranslationlevel=nothing,
        family, blockinteractions)

Concrete container returned by [`buildplans`](@ref).

`blockinteractions` stores the near and well-separated node pairs used to construct
the translation and traversal plans.

`PlanSet` behaves like the named tuple used by the older API: it supports
iteration, `keys`, `values`, `pairs`, symbol indexing, `NamedTuple(plans)`, and
`merge`. Prefer the accessor functions when writing new code.
"""
struct PlanSet{TrA,TeD,TeA,TrD,L,T,F}
    trialaggregationplan::TrA
    testdisaggregationplan::TeD
    testaggregationplan::TeA
    trialdisaggregationplan::TrD
    relevantlevels::L
    tree::T
    mintranslationlevel::Union{Int,Nothing}
    family::F
    blockinteractions::BlockInteractions
end

function PlanSet(;
    trialaggregationplan,
    testdisaggregationplan,
    testaggregationplan,
    trialdisaggregationplan,
    relevantlevels,
    tree,
    mintranslationlevel=nothing,
    family,
    blockinteractions,
)
    return PlanSet(
        trialaggregationplan,
        testdisaggregationplan,
        testaggregationplan,
        trialdisaggregationplan,
        relevantlevels,
        tree,
        mintranslationlevel,
        family,
        blockinteractions,
    )
end

"""
    blockinteractions(plans::PlanSet)

Return the stored near and well-separated node pairs without traversing the tree.
"""
blockinteractions(plans::PlanSet) = plans.blockinteractions

"""
    trialaggregationplan(plans)
    testdisaggregationplan(plans)
    testaggregationplan(plans)
    trialdisaggregationplan(plans)

Return the four concrete plans in a [`PlanSet`](@ref).
"""
trialaggregationplan(plans::PlanSet) = plans.trialaggregationplan
testdisaggregationplan(plans::PlanSet) = plans.testdisaggregationplan
testaggregationplan(plans::PlanSet) = plans.testaggregationplan
trialdisaggregationplan(plans::PlanSet) = plans.trialdisaggregationplan

"""
    relevantlevels(plans)

Return the levels where all plans in `plans` are relevant to the traversal.
"""
relevantlevels(plans::PlanSet) = plans.relevantlevels

"""
    tree(plans)

Return the tree or block tree that `plans` were built from.
"""
tree(plans::PlanSet) = plans.tree

"""
    mintranslationlevel(plans)

Return the first level at which translations are relevant.

Galerkin plans do not store this separately, so the first relevant level is used.
"""
function mintranslationlevel(plans::PlanSet)
    return something(plans.mintranslationlevel, minimum(plans.relevantlevels))
end

"""
    planfamily(plans)

Return the family marker stored in `plans`.
"""
planfamily(plans::PlanSet) = plans.family

"""
    testtree(plans)
    trialtree(plans)

Return the test or trial tree associated with `plans`.

For Galerkin plans, both accessors resolve to the same underlying tree.
"""
testtree(plans::PlanSet) = testtree(plans.tree)
trialtree(plans::PlanSet) = trialtree(plans.tree)

"""
    isgalerkin(plans_or_family)
    ispetrov(plans_or_family)

Return whether a [`PlanSet`](@ref) or plan-family marker represents Galerkin or
Petrov-Galerkin plans.
"""
isgalerkin(plans::PlanSet) = isgalerkin(planfamily(plans))
ispetrov(plans::PlanSet) = ispetrov(planfamily(plans))
isgalerkin(::GalerkinPlanFamily) = true
isgalerkin(::PetrovPlanFamily) = false
ispetrov(::GalerkinPlanFamily) = false
ispetrov(::PetrovPlanFamily) = true

"""
    ownedtree(plan)

Return the tree owned by one concrete plan.
"""
ownedtree(plan::AbstractPlan) = tree(plan)

function _ownedandothertree(contexttree, plan::AbstractPlan)
    return _ownedandothertree(contexttree, plan, treetrait(contexttree))
end

function _ownedandothertree(contexttree, plan::AbstractPlan, ::AbstractTreeTrait)
    return (ownedtree(plan), contexttree)
end

function _ownedandothertree(contexttree, plan::AbstractPlan, ::isBlockTree)
    test = testtree(contexttree)
    trial = trialtree(contexttree)
    owned = ownedtree(plan)
    owned === test && return (test, trial)
    owned === trial && return (trial, test)
    return error(
        "Cannot resolve which side of the BlockTree this plan belongs to: the plan's tree is " *
        "identical to neither `testtree(tree)` nor `trialtree(tree)`. Pass the same BlockTree " *
        "the plans were built from.",
    )
end

"""
    receivingtree(contexttree, plan)
    translatingtree(contexttree, plan)

Resolve the receiving and translating trees for a translating plan.

For single-tree plans both trees are the same. For block-tree plans, `contexttree`
must be the block tree used to build the plans so the owned side can be matched
by object identity.
"""
function receivingtree(contexttree, plan::DisaggregateTranslatePlan)
    owned, _ = _ownedandothertree(contexttree, plan)
    return owned
end

function translatingtree(contexttree, plan::DisaggregateTranslatePlan)
    _, other = _ownedandothertree(contexttree, plan)
    return other
end

function receivingtree(contexttree, plan::AggregateTranslatePlan)
    _, other = _ownedandothertree(contexttree, plan)
    return other
end

function translatingtree(contexttree, plan::AggregateTranslatePlan)
    owned, _ = _ownedandothertree(contexttree, plan)
    return owned
end

function receivingtree(plans::PlanSet, plan::DisaggregateTranslatePlan)
    return receivingtree(tree(plans), plan)
end

function translatingtree(plans::PlanSet, plan::DisaggregateTranslatePlan)
    return translatingtree(tree(plans), plan)
end

function receivingtree(plans::PlanSet, plan::AggregateTranslatePlan)
    return receivingtree(tree(plans), plan)
end

function translatingtree(plans::PlanSet, plan::AggregateTranslatePlan)
    return translatingtree(tree(plans), plan)
end

function Base.propertynames(plans::PlanSet, private::Bool=false)
    names = (
        :trialaggregationplan,
        :testdisaggregationplan,
        :testaggregationplan,
        :trialdisaggregationplan,
        :relevantlevels,
        :tree,
        :family,
        :blockinteractions,
    )
    if ispetrov(plans)
        names = (names..., :mintranslationlevel)
    end
    private && return (names..., fieldnames(typeof(plans))...)
    return names
end

function _astuple(plans::PlanSet)
    if ispetrov(plans)
        return (
            testaggregationplan=plans.testaggregationplan,
            trialaggregationplan=plans.trialaggregationplan,
            testdisaggregationplan=plans.testdisaggregationplan,
            trialdisaggregationplan=plans.trialdisaggregationplan,
            relevantlevels=plans.relevantlevels,
            mintranslationlevel=plans.mintranslationlevel,
        )
    end

    return (
        trialaggregationplan=plans.trialaggregationplan,
        testdisaggregationplan=plans.testdisaggregationplan,
        testaggregationplan=plans.testaggregationplan,
        trialdisaggregationplan=plans.trialdisaggregationplan,
        relevantlevels=plans.relevantlevels,
    )
end

Base.keys(plans::PlanSet) = Base.keys(_astuple(plans))
Base.values(plans::PlanSet) = Base.values(_astuple(plans))
Base.pairs(plans::PlanSet) = Base.pairs(_astuple(plans))
Base.iterate(plans::PlanSet, state...) = iterate(_astuple(plans), state...)
Base.length(plans::PlanSet) = length(_astuple(plans))
Base.getindex(plans::PlanSet, key::Symbol) = getindex(_astuple(plans), key)
Base.NamedTuple(plans::PlanSet) = _astuple(plans)
Base.merge(nt::NamedTuple, plans::PlanSet) = merge(nt, _astuple(plans))
Base.merge(plans::PlanSet, nt::NamedTuple) = merge(_astuple(plans), nt)

function _storenodepredicate(contexttree, ::AbstractTreeTrait, tree, other, aggregatenode)
    return aggregatenode(contexttree)
end

function _storenodepredicate(contexttree, ::isBlockTree, tree, other, aggregatenode)
    return PetrovAggregationFunctor(aggregatenode, contexttree, other, tree)
end

"""
    _blockstorenodes(contexttree, tree, other, aggregatenode, flags)

Return the stored-node flags of `tree`: the nodes marked in `flags` if `aggregatenode`
is `nothing`, otherwise the nodes selected by `aggregatenode`.
"""
function _blockstorenodes(contexttree, tree, other, aggregatenode, flags)
    isnothing(aggregatenode) && return flags
    predicate = _storenodepredicate(
        contexttree, treetrait(contexttree), tree, other, aggregatenode
    )
    selected = zeros(Bool, length(flags))
    offset = root(tree) - 1
    for node in treeindex(tree).depthfirstnodes
        selected[node - offset] = predicate(node)
    end
    return selected
end

function _blockplans(contexttree, interactions, aggregatenode, mode)
    return _blockplans(
        contexttree, treetrait(contexttree), interactions, aggregatenode, mode
    )
end

function _blockplans(contexttree, ::AbstractTreeTrait, interactions, aggregatenode, mode)
    return _blockplans(
        contexttree, contexttree, contexttree, interactions, aggregatenode, mode
    )
end

function _blockplans(contexttree, ::isBlockTree, interactions, aggregatenode, mode)
    return _blockplans(
        contexttree,
        testtree(contexttree),
        trialtree(contexttree),
        interactions,
        aggregatenode,
        mode,
    )
end

"""
    _blockplans(contexttree, test, trial, interactions, aggregatenode, ::AggregateMode)

Build the forward plan pair for aggregate-then-translate mode.

The upward side is an [`AggregatePlan`](@ref); far-field translations are stored
on the downward [`DisaggregateTranslatePlan`](@ref).
"""
function _blockplans(contexttree, test, trial, interactions, aggregatenode, ::AggregateMode)
    dicts, translatingflags, receivingflags = _blocktranslationdata(
        test, trial, interactions, test
    )
    stored = _blockstorenodes(contexttree, trial, test, aggregatenode, translatingflags)
    return _buildstorednodeplan(AggregateStoredNodeBuild(), trial, stored),
    _buildtranslateplan(DisaggregateTranslateBuild(), test, dicts, receivingflags)
end

"""
    _blockplans(contexttree, test, trial, interactions, aggregatenode, ::AggregateTranslateMode)

Build the forward plan pair for aggregate-translate mode.

The upward side is an [`AggregateTranslatePlan`](@ref); the matching downward
side is a non-translating [`DisaggregatePlan`](@ref).
"""
function _blockplans(
    contexttree, test, trial, interactions, aggregatenode, ::AggregateTranslateMode
)
    dicts, translatingflags, receivingflags = _blocktranslationdata(
        test, trial, interactions, trial
    )
    stored = _blockstorenodes(contexttree, test, trial, aggregatenode, receivingflags)
    return _buildtranslateplan(AggregateTranslateBuild(), trial, dicts, translatingflags),
    _buildstorednodeplan(DisaggregateStoredNodeBuild(), test, stored)
end
"""
    buildplans(tree; builder=PlanBuilder())

Build Galerkin plans for a single tree or Petrov plans for a block tree.

The near/well-separated partition is built first using `builder.isnear` and
stored in `plans.blockinteractions`. Translation and traversal plans are built from
the stored well-separated pairs.

`builder` controls the aggregation mode, near/well-separated predicate,
stored-node predicate, and optional admissibility check. When
`builder.checkadmissibility` is true, the generated plan set is validated with
[`checkadmissibility`](@ref) before it is returned.
"""
function buildplans(tree; builder::PlanBuilder=PlanBuilder())
    interactions = blockinteractions(tree; isnear=builder.isnear)
    forwardplans = _blockplans(
        tree, interactions, builder.aggregatenode, builder.aggregationmode
    )
    plans = if treetrait(tree) isa isBlockTree
        _buildpetrovplans(tree, forwardplans, interactions)
    else
        _buildgalerkinplans(tree, forwardplans, interactions)
    end

    if builder.checkadmissibility
        report = checkadmissibility(tree, plans; isnear=builder.isnear)
        report.ok || error("built plans failed admissibility check: $report")
    end

    return plans
end
