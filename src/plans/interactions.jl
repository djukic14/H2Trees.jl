"""
    BlockInteractions

Near and well-separated node pairs returned by [`blockinteractions`](@ref).

`near` and `wellseparated` store `(testnode, trialnode)` pairs. Iteration returns
`(testnode, trialnode, iswellseparated)`, with near blocks before well-separated blocks.
`galerkinsymmetric` marks a partition storing only one of each mirrored pair. The plan
constructors and `nearinteractions` expand the mirrored pairs, so they produce the same
result as for the full partition. Treat the stored pairs as read-only.
"""
struct BlockInteractions <: AbstractVector{Tuple{Int,Int,Bool}}
    near::Vector{NTuple{2,Int}}
    wellseparated::Vector{NTuple{2,Int}}
    galerkinsymmetric::Bool
end

Base.IndexStyle(::Type{BlockInteractions}) = IndexLinear()
function Base.size(interactions::BlockInteractions)
    return (length(interactions.near) + length(interactions.wellseparated),)
end

Base.@propagate_inbounds function Base.getindex(interactions::BlockInteractions, k::Int)
    @boundscheck checkbounds(interactions, k)
    nnear = length(interactions.near)
    @inbounds testnode, trialnode =
        k <= nnear ? interactions.near[k] : interactions.wellseparated[k - nnear]
    return (testnode, trialnode, k > nnear)
end

# Open work: Galerkin-symmetric partitions are not yet part of the plan workflow. `buildplans`
# always builds the full partition (`PlanBuilder` has no `galerkinsymmetric` option), and plans
# built from a symmetric partition expand the mirrored pairs here, so they are as large as the
# full plans. Storing and applying only half the translations, each one also transposed, needs
# support in the H2 matrix code first.
"""
    _foreachpair(f, pairs, galerkinsymmetric)

Call `f(testnode, trialnode)` for every stored pair. For a Galerkin-symmetric partition,
also call it for the mirror `(trialnode, testnode)` of every off-diagonal pair, so consumers
see the same pairs as for the full partition.
"""
function _foreachpair(f, pairs, galerkinsymmetric::Bool)
    for (testnode, trialnode) in pairs
        f(testnode, trialnode)
        galerkinsymmetric && testnode != trialnode && f(trialnode, testnode)
    end
    return nothing
end

# Append into bounded chunks, then copy once into exactly-sized result vectors.
# This avoids repeatedly copying a growing pair vector and retaining excess capacity.
mutable struct _BlockPairBuffer
    completed::Vector{Vector{NTuple{2,Int}}}
    current::Vector{NTuple{2,Int}}
    used::Int
end

_BlockPairBuffer() = _BlockPairBuffer(Vector{NTuple{2,Int}}[], NTuple{2,Int}[], 0)

function _growblockpairs!(buffer::_BlockPairBuffer)
    oldsize = length(buffer.current)
    oldsize > 0 && push!(buffer.completed, buffer.current)
    # Start small; cap each pair chunk at 1 MiB on 64-bit machines.
    buffer.current = Vector{NTuple{2,Int}}(undef, clamp(4 * oldsize, 256, 65536))
    buffer.used = 0
    return nothing
end

@inline function _pushblockpair!(buffer::_BlockPairBuffer, testnode, trialnode)
    buffer.used == length(buffer.current) && _growblockpairs!(buffer)
    k = buffer.used + 1
    @inbounds buffer.current[k] = (testnode, trialnode)
    buffer.used = k
    return nothing
end

function _finishblockpairs(buffer::_BlockPairBuffer)
    n = sum(length, buffer.completed; init=buffer.used)
    pairs = Vector{NTuple{2,Int}}(undef, n)
    offset = 1
    for chunk in buffer.completed
        copyto!(pairs, offset, chunk, 1, length(chunk))
        offset += length(chunk)
    end
    copyto!(pairs, offset, buffer.current, 1, buffer.used)
    return pairs
end

"""
    blockinteractions(tree; startpairs=(root(testtree(tree)), root(trialtree(tree))),
        isnear=isnear(), galerkinsymmetric=false)

Compute a near/well-separated partition for a [`BlockTree`](@ref) or a single tree against itself.

Returns [`BlockInteractions`](@ref) with separate near and well-separated node pairs.
Well-separated pairs are accepted only at matching levels. Unequal levels are aligned
by splitting the coarser nonleaf node. Remaining pairs split each nonleaf side and
are stored as near blocks when both nodes are leaves, including leaves at different levels.
Each node's bounds must enclose its own values; child bounds may extend beyond
their parent's bounds.

`isnear(tree)` returns the node-pair predicate and is called once before traversal.
For a single tree, `startpairs` defaults to `(root(tree), root(tree))`.
Pass one `(testnode, trialnode)` pair or an iterable of disjoint pairs to partition
selected regions.

Set `galerkinsymmetric=true` to store each diagonal block once and one of each
mirrored pair. This requires the same tree on both sides and an `isnear` predicate
symmetric under exchange of test and trial nodes. Starting regions must also be
disjoint under mirroring. Plans built from the result are identical to plans built
from the full partition.
"""
function blockinteractions(tree; kwargs...)
    return blockinteractions(tree, treetrait(tree); kwargs...)
end

function blockinteractions(
    tree,
    ::isBlockTree;
    startpairs=(root(testtree(tree)), root(trialtree(tree))),
    isnear=isnear(),
    galerkinsymmetric::Bool=false,
)
    testtree_, trialtree_ = testtree(tree), trialtree(tree)
    if galerkinsymmetric && testtree_ !== trialtree_
        throw(
            ArgumentError(
                "Galerkin-symmetric traversal requires the same tree on both sides"
            ),
        )
    end
    return _blockinteractions(
        testtree_,
        trialtree_,
        _blockstartpairs(startpairs),
        isnear(tree),
        Val(galerkinsymmetric),
    )
end

function blockinteractions(
    tree,
    ::AbstractTreeTrait;
    startpairs=(root(tree), root(tree)),
    isnear=isnear(),
    galerkinsymmetric::Bool=false,
)
    predicate = isnear(tree)
    isnearpredicate = (testtree, trialtree, testnode, trialnode) ->
        predicate(testtree, testnode, trialnode)
    return _blockinteractions(
        tree, tree, _blockstartpairs(startpairs), isnearpredicate, Val(galerkinsymmetric)
    )
end

_blockstartpairs(pair::Tuple{<:Integer,<:Integer}) = (pair,)
_blockstartpairs(pairs) = pairs

"""
    _blockinteractions(testtree, trialtree, startpairs, isnear, ::Val{galerkinsymmetric})

Traverse the node pairs below `startpairs` and split them into near and
well-separated pairs. See [`blockinteractions`](@ref).
"""
function _blockinteractions(
    testtree, trialtree, startpairs, isnear::F, ::Val{galerkinsymmetric}
) where {F,galerkinsymmetric}
    near, wellseparated = _BlockPairBuffer(), _BlockPairBuffer()
    stack = NTuple{2,Int}[]
    sizehint!(stack, 128)
    for (teststart, trialstart) in startpairs
        push!(stack, (Int(teststart), Int(trialstart)))
        while !isempty(stack)
            testnode, trialnode = pop!(stack)
            testlevel, triallevel = level(testtree, testnode), level(trialtree, trialnode)
            if testlevel == triallevel && !isnear(testtree, trialtree, testnode, trialnode)
                _pushblockpair!(wellseparated, testnode, trialnode)
                continue
            end
            splittest = !isleaf(testtree, testnode)
            splittrial = !isleaf(trialtree, trialnode)
            if testlevel < triallevel && splittest
                splittrial = false
            elseif triallevel < testlevel && splittrial
                splittest = false
            end
            if !splittest && !splittrial
                _pushblockpair!(near, testnode, trialnode)
            elseif splittest && splittrial
                for testchild in children(testtree, testnode),
                    trialchild in children(trialtree, trialnode)

                    # Select one mirrored branch locally, without global DoF ordering.
                    galerkinsymmetric &&
                        testnode == trialnode &&
                        testchild > trialchild &&
                        continue
                    push!(stack, (testchild, trialchild))
                end
            elseif splittest
                for testchild in children(testtree, testnode)
                    push!(stack, (testchild, trialnode))
                end
            else
                for trialchild in children(trialtree, trialnode)
                    push!(stack, (testnode, trialchild))
                end
            end
        end
    end
    return BlockInteractions(
        _finishblockpairs(near), _finishblockpairs(wellseparated), galerkinsymmetric
    )
end
