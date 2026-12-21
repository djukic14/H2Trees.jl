"""
    _buildgalerkinplans(tree, forwardplans, interactions)

Construct the four Galerkin plans for `tree`:
`trialaggregationplan`, `testdisaggregationplan`, `testaggregationplan`, and
`trialdisaggregationplan`.

The returned [`PlanSet`](@ref) also contains `relevantlevels`, defined from the
minimum level at which aggregation and disaggregation are both meaningful up to
the deepest level of `tree`. Use `NamedTuple(plans)` when raw named-tuple
interoperability is required.

Internal: reached only through [`buildplans`](@ref).

Assumptions:

  - Aggregation and disaggregation are built on the same `tree` (`tree` is not a `BlockTree`).
"""
function _buildgalerkinplans(tree, forwardplans::Tuple, interactions::BlockInteractions)
    trialaggregationplan, testdisaggregationplan = forwardplans
    testaggregationplan, trialdisaggregationplan = adjointplans(
        trialaggregationplan, testdisaggregationplan
    )

    minrelevantlevel = max(
        1,
        min(
            minaggregationlevel(trialaggregationplan),
            mindisaggregationlevel(testdisaggregationplan),
        ),
    )

    relevantlevels = minrelevantlevel:H2Trees.levels(tree)[end]

    return PlanSet(;
        trialaggregationplan=trialaggregationplan,
        testdisaggregationplan=testdisaggregationplan,
        testaggregationplan=testaggregationplan,
        trialdisaggregationplan=trialdisaggregationplan,
        relevantlevels=relevantlevels,
        tree=tree,
        family=GalerkinPlanFamily(),
        blockinteractions=interactions,
    )
end
