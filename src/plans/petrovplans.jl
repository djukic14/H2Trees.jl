"""
    PetrovAggregationFunctor(aggregatenode, blocktree, notnodetree, nodetree)

Adapt a block-tree aggregation predicate to the one-tree `AggregatePlan` API.

`nodetree` is the tree being aggregated; `notnodetree` is the opposite side of
the Petrov block tree and is passed through so the predicate can evaluate
test/trial geometry together.
"""
struct PetrovAggregationFunctor{F,T,TNN,TN}
    aggregatenode::F
    blocktree::T
    notnodetree::TNN
    nodetree::TN
end

function (p::PetrovAggregationFunctor)(node::Int)
    return p.aggregatenode(p.blocktree)(p.notnodetree, p.nodetree, node)
end

"""
    _buildpetrovplans(tree, forwardplans, interactions)

Construct the four Petrov-Galerkin plans for a block tree `tree`:
`testaggregationplan`, `trialaggregationplan`, `testdisaggregationplan`, and
`trialdisaggregationplan`.

The returned [`PlanSet`](@ref) also contains:

  - `relevantlevels`: levels where all generated plans are simultaneously relevant.
  - `mintranslationlevel`: first level where translations appear in both test and
    trial disaggregation plans.

Use `NamedTuple(plans)` when raw named-tuple interoperability is required.

Internal: reached only through [`buildplans`](@ref).
"""
function _buildpetrovplans(tree, forwardplans::Tuple, interactions::BlockInteractions)
    trialtree_ = trialtree(tree)
    testtree_ = testtree(tree)
    trialaggregationplan, testdisaggregationplan = forwardplans
    testaggregationplan, trialdisaggregationplan = adjointplans(
        trialaggregationplan, testdisaggregationplan
    )

    mintranslationlevel = min(
        mindisaggregationlevel(trialdisaggregationplan),
        mindisaggregationlevel(testdisaggregationplan),
    )

    minrelevantlevel = max(
        1,
        min(
            mintranslationlevel,
            minaggregationlevel(trialaggregationplan),
            minaggregationlevel(testaggregationplan),
        ),
    )

    lowerleaflevel = max(H2Trees.levels(trialtree_)[end], H2Trees.levels(testtree_)[end])
    relevantlevels = minrelevantlevel:lowerleaflevel

    return PlanSet(;
        testaggregationplan=testaggregationplan,
        trialaggregationplan=trialaggregationplan,
        testdisaggregationplan=testdisaggregationplan,
        trialdisaggregationplan=trialdisaggregationplan,
        relevantlevels=relevantlevels,
        mintranslationlevel=mintranslationlevel,
        tree=tree,
        family=PetrovPlanFamily(),
        blockinteractions=interactions,
    )
end
