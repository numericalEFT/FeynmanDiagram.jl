# A marked return edge closes a self-energy to a two-in/two-out directed
# multigraph. An Euler tour starting just after that edge visits every vertex
# twice. Assign labels by first occurrence. Keep only the least such word.
#
# Parallel edges are distinct in the traversal below. Each traversal giving
# exactly the same word is an automorphism fixing the marked edge.
function _tour_symmetry!(word, dest, degree, label, v, i, nextlabel, smaller)
    i > length(word) && return (smaller ? -1 : 1)
    count = 0
    for j in 1:degree[v]
        u = dest[j, v]
        fresh = iszero(label[u])
        fresh && (label[u] = nextlabel)
        if smaller || label[u] <= word[i]
            last = degree[v]
            dest[j, v], dest[last, v] = dest[last, v], u
            degree[v] -= 1
            a = _tour_symmetry!(word, dest, degree, label, u, i + 1,
                nextlabel + fresh, smaller || label[u] < word[i])
            degree[v] += 1
            dest[j, v], dest[last, v] = u, dest[j, v]
            a < 0 && return -1
            count += a
        end
        fresh && (label[u] = 0)
    end
    return count
end

# Callback borrows the word for one call. No catalogue is retained.
function _each_topology(emit, n)
    1 <= n < 8 * sizeof(Int) - 1 || throw(ArgumentError("invalid interaction order $n"))
    word = zeros(Int, 2n)
    dest = zeros(Int, 2, n)
    degree = zeros(Int, n)
    label = zeros(Int, n)
    function visit(i, seen, open)
        if i > 2n
            fill!(degree, 0)
            for e in 1:2n-1
                v = word[e]
                degree[v] += 1
                dest[degree[v], v] = word[e+1]
            end
            fill!(label, 0)
            label[1] = 1
            a = _tour_symmetry!(word, dest, degree, label, 1, 2, 2, false)
            a > 0 && emit(word, a)
            return
        end
        # A proper prefix consisting of complete pairs leaves a one-line bridge.
        i > 1 && iszero(open) && return
        if seen < n
            word[i] = seen + 1
            visit(i + 1, seen + 1, open | (1 << seen))
        end
        remaining = open
        while !iszero(remaining)
            bit = trailing_zeros(remaining)
            word[i] = bit + 1
            visit(i + 1, seen, open ⊻ (1 << bit))
            remaining &= remaining - 1
        end
    end
    visit(1, 0, 0)
    return nothing
end

# Cut edge h to expose the right outgoing/incoming pair. h == 0 means
# self-energy. Examine just the sides of cuts excluding the left input.
function _cut_channel(word, h, skeleton)
    n = length(word) ÷ 2
    channel = Alli
    for mask in 1:((1 << (n-1)) - 1)
        inside(v) = v > 1 && !iszero(mask & (1 << (v-2)))
        boundary = 0
        for j in 1:length(word)-1
            if j != h && inside(word[j]) != inside(word[j+1])
                boundary += 1
                boundary > 2 && break
            end
        end
        boundary < 2 && return nothing
        boundary > 2 && continue
        # A two-line cut isolating no external legs is a self-energy insertion.
        if h == 0 || !(inside(word[end]) || inside(word[h]) || inside(word[h+1]))
            skeleton && return nothing
        elseif !inside(word[end])
            channel = PHr
        elseif !inside(word[h+1])
            channel = PPr
        else
            channel = PHEr
        end
    end
    return channel
end

# Route in a formal basis before substituting external momenta. A transfer
# which vanishes only in the forward limit is not a Hartree insertion.
function _route(word, h)
    n = length(word) ÷ 2
    first = [findfirst(==(v), word) for v in 1:n]
    last = [findlast(==(v), word) for v in 1:n]
    dim = h == 0 ? n + 1 : n + 2
    unit(j) = getK(dim, j)
    transfer = Vector{Vector{Float64}}(undef, n)
    if h == 0
        # Each first outgoing fermion momentum is an independent loop.
        p = unit(1)
        for (j, v) in enumerate(word)
            first[v] == j && (transfer[v] = unit(v + 1) - p)
            p = first[v] == j ? p + transfer[v] : p - transfer[v]
        end
    else
        # Right outgoing momentum = left in + right in - left out.
        # Eliminate one transfer crossing the cut (unit Jacobian).
        crossing(v) = first[v] <= h < last[v]
        pivot = findfirst(crossing, 1:n)
        transfer[pivot] = unit(3) - unit(2)
        idx = 3
        for v in 1:n
            v == pivot && continue
            idx += 1
            transfer[v] = unit(idx)
            crossing(v) && (transfer[pivot] .-= transfer[v])
        end
    end
    before = Vector{Vector{Float64}}(undef, 2n)
    after = similar(before)
    p = unit(1)
    for (j, v) in enumerate(word)
        before[j] = p
        after[j] = first[v] == j ? p + transfer[v] : p - transfer[v]
        p = j == h ? unit(3) : after[j]
    end
    exchange = [after[last[v]] - before[first[v]] for v in 1:n]
    return after, transfer, exchange
end

# Fix the external left spin to up. One bit suffices per vertex: the spin on
# its first outgoing edge. The second is fixed by spin conservation. A same-
# spin vertex contributes V(direct)-V(exchange) before any products are made.
function _spin_sum(word, h, rightspin, direct, exchange)
    n = length(direct)
    terms = Graph{Ftype,Wtype}[]
    signs = Ftype[]
    first = [findfirst(==(v), word) for v in 1:n]
    last = [findlast(==(v), word) for v in 1:n]
    spin = zeros(Int, 2n + 1)
    differences = map(direct, exchange) do d, x
        isnothing(d) || isnothing(x) ? nothing : Graph([d, x]; subgraph_factors=[1, -1])
    end
    for mask in 0:((1 << n) - 1)
        good = true
        for (j, v) in enumerate(word)
            i = first[v]
            spin[j+1] = i == j ? (mask >> (v-1)) & 1 : spin[j] + spin[i] - spin[i+1]
            if !(0 <= spin[j+1] <= 1) || (j == h && spin[j+1] != rightspin)
                good = false
                break
            end
        end
        good || continue
        factors = Graph{Ftype,Wtype}[]
        sign = 1
        for v in 1:n
            i = first[v]
            same = spin[i] == spin[last[v]]
            if same && !isnothing(differences[v])
                push!(factors, differences[v])
            elseif (same || spin[i] == spin[i+1]) && !isnothing(direct[v])
                push!(factors, direct[v])
            elseif (same || spin[i] != spin[i+1]) && !isnothing(exchange[v])
                push!(factors, exchange[v])
                sign = -sign
            else
                break
            end
        end
        length(factors) == n || continue
        push!(terms, Graph(factors; operator=Prod()))
        push!(signs, sign)
    end
    isempty(terms) && return nothing
    return Graph(terms; subgraph_factors=signs)
end

function _check_hugenholtz(para)
    para.isFermi && para.spin == 2 && para.hasTau &&
        para.interaction == [Interaction(ChargeCharge, Instant)] ||
        throw(ArgumentError("Hugenholtz generation requires spin-2 fermions, times and an instantaneous density interaction"))
    NoHartree in para.filter && all(f -> f in (NoHartree, NoFock, Girreducible, Proper), para.filter) ||
        throw(ArgumentError("use NoHartree with optional NoFock, Girreducible or Proper"))
    para.type == SigmaDiag && Proper in para.filter &&
        throw(ArgumentError("Proper requires a vertex transfer"))
    para.innerLoopNum >= 0 && para.firstLoopIdx >= 1 &&
        para.firstLoopIdx + para.innerLoopNum - 1 <= para.totalLoopNum ||
        throw(ArgumentError("invalid internal loop block"))
end

# Build one factored product per marked topology and spin, sharing leaves
# across the whole call. Each possible marked edge contributes 1/|Aut| of
# its uncut mother, including equivalent edges related by a symmetry.
function _hugenholtz!(rows, para, legs, channels, batch=(1, 1))
    _check_hugenholtz(para)
    vertex = para.type == Ver4Diag
    n = para.innerLoopNum + vertex
    n > 0 || return rows
    para.firstTauIdx + n - 1 <= para.totalTauNum || throw(ArgumentError("insufficient time slots"))
    loops = [getK(para.totalLoopNum, para.firstLoopIdx + j - 1) for j in 1:para.innerLoopNum]
    basis = hcat(legs[1:(vertex ? 3 : 1)]..., loops...)
    leaves = Dict{Tuple{Bool,Int,Int,Tuple},Graph{Ftype,Wtype}}()
    function leaf(fermion, k, i, j)
        q = basis * k
        if !fermion
            # Use the formal transfer for Hartree, the actual one for Proper.
            iszero(k) && return nothing
            if Proper in para.filter && (notProper(para, q) || notProper(para, -q))
                return nothing
            end
        end
        t = (i + para.firstTauIdx - 1, j + para.firstTauIdx - 1)
        get!(leaves, (fermion, t..., Tuple(q))) do
            id = fermion ? BareGreenId(k=q, t=t) : BareInteractionId(ChargeCharge, k=q, t=t)
            Graph([]; properties=id)
        end
    end
    skeleton = Girreducible in para.filter
    index = Ref(0)
    _each_topology(n) do word, aut
        index[] += 1
        mod1(index[], batch[2]) == batch[1] || return
        for h in (vertex ? (1:2n-1) : (0:0))
            if NoFock in para.filter && n > 1 &&
                    any(i -> i != h && word[i] == word[i+1], 1:2n-1)
                continue
            end
            chan = vertex || skeleton ? _cut_channel(word, h, skeleton) : Alli
            isnothing(chan) && continue
            vertex && n > 1 && chan ∉ channels && continue
            after, dx, dy = _route(word, h)
            gs = Graph{Ftype,Wtype}[leaf(true, after[j], word[j], word[j+1]) for j in 1:2n-1 if j != h]
            d = [leaf(false, dx[v], v, v) for v in 1:n]
            x = [leaf(false, dy[v], v, v) for v in 1:n]
            factor = (-1)^(n + vertex) / aut
            for rightspin in 0:Int(vertex)
                interaction = _spin_sum(word, h, rightspin, d, x)
                isnothing(interaction) && continue
                if vertex
                    extT = (1, word[end], word[h+1], word[h]) .+ (para.firstTauIdx - 1)
                    response = rightspin == 0 ? UpUp : UpDown
                    type = n == 1 ? Instant : Dynamic
                    id = Ver4Id(para, response, type, k=legs, t=extT, chan=chan)
                    diagram = Graph([gs; interaction]; operator=Prod(), properties=id, factor=factor)
                    push!(rows, (response, type, extT, diagram))
                else
                    extT = (1, word[end]) .+ (para.firstTauIdx - 1)
                    type = word[end] == 1 ? Instant : Dynamic
                    id = SigmaId(para, type, k=legs[1], t=extT)
                    diagram = Graph([gs; interaction]; operator=Prod(), properties=id, factor=factor)
                    push!(rows, (type, extT, diagram))
                end
            end
        end
    end
    return rows
end

function _hugenholtz(para, extK, channels, batch)
    dim = para.totalLoopNum
    if para.type == SigmaDiag
        k = isnothing(extK) ? getK(dim, 1) : extK[1:dim]
        rows = DataFrame(type=AnalyticProperty[], extT=Tuple{Int,Int}[], diagram=Graph{Ftype,Wtype}[])
        _hugenholtz!(rows, para, [k], channels, batch)
        isempty(rows) && return rows
        return mergeby(rows, [:type, :extT], name=:Σ,
            getid=g -> SigmaId(para, g[1, :type], k=k, t=g[1, :extT]))
    elseif para.type == Ver4Diag
        legs = isnothing(extK) ? [getK(dim, i) for i in 1:3] : [k[1:dim] for k in extK[1:3]]
        push!(legs, legs[1] + legs[3] - legs[2])
        rows = DataFrame(response=Response[], type=AnalyticProperty[], extT=NTuple{4,Int}[],
            diagram=Graph{Ftype,Wtype}[])
        _hugenholtz!(rows, para, legs, channels, batch)
        return merge_vertex4(para, rows, :Γ4, legs)
    end
    throw(ArgumentError("Hugenholtz generation supports SigmaDiag and Ver4Diag"))
end
