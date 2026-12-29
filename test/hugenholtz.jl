@testset "Hugenholtz backend" begin
    P = Parquet
    # Independent small-order topology counts with labelled external legs.
    for (n, expected) in enumerate((1, 2, 7, 36, 223, 1629))
        words = Set{Tuple}()
        P._each_topology(n) do word, aut
            @test aut >= 1
            push!(words, Tuple(word))
        end
        @test length(words) == expected
        if n == 5
            @test (1, 2, 3, 1, 4, 2, 5, 3, 4, 5) in words
            @test (1, 2, 3, 1, 4, 2, 5, 4, 3, 5) in words
        end
    end

    # Sum over Z/3Z exactly, so a unimodular change of integration variables
    # leaves the result invariant. Both leaf functions are even in momentum.
    function evaluate(g, momenta, absolute=false)
        if isleaf(g)
            isnothing(momenta) && return 1.0
            p = g.properties
            q = sum(p.extK .* momenta)
            return p isa FrontEnds.BareGreenId ? (q % 3 == 0 ? 1.0 : 2.0) :
                                                (q % 3 == 0 ? 5.0 : 3.0)
        end
        add = g.operator == P.Sum
        y = add ? 0.0 : 1.0
        for (a, sub) in zip(g.subgraph_factors, g.subgraphs)
            value = (absolute ? abs(a) : a) * evaluate(sub, momenta, absolute)
            y = add ? y + value : y * value
        end
        return y
    end

    function lattice(roots, external, loops)
        total = 0.0
        for internal in Iterators.product(ntuple(i -> 0:2, loops)...)
            momenta = [external; collect(internal)]
            for g in roots
                total += evaluate(g, momenta)
            end
        end
        return total
    end

    for n in 1:4
        para = P.DiagPara(type=P.SigmaDiag, innerLoopNum=n)
        direct = P.build(para; backend=:hugenholtz)
        recursive = P.build(para)
        @test lattice(direct.diagram, [1], n) == lattice(recursive.diagram, [1], n)
    end
    for n in 0:3
        para = P.DiagPara(type=P.Ver4Diag, innerLoopNum=n)
        direct = P.build(para; backend=:hugenholtz)
        recursive = P.build(para)
        for spin in (P.UpUp, P.UpDown)
            a = direct.diagram[direct.response .== spin]
            b = recursive.diagram[recursive.response .== spin]
            @test lattice(a, [0, 1, 2], n) == lattice(b, [0, 1, 2], n)
        end
    end

    # Three and four loops have independent GV reference tables. Five loops
    # exercise the first previously absent fully irreducible channel.
    for (loops, signed, magnitude) in ((3, 2, 42), (4, -26, 1698), (5, 226, 53034))
        para = P.DiagPara(type=P.Ver4Diag, innerLoopNum=loops)
        for backend in (:parquet, :hugenholtz)
            d = P.build(para; channels=[P.Alli], backend=backend)
            @test !isempty(d)
            for spin in (P.UpUp, P.UpDown)
                roots = d.diagram[d.response .== spin]
                @test sum(evaluate(g, nothing) for g in roots) == (spin == P.UpUp ? 0 : signed)
                @test sum(evaluate(g, nothing, true) for g in roots) == (spin == P.UpUp ? 2magnitude : magnitude)
            end
        end
    end

    # One batch contains all spin routings and markings of a mother topology.
    for type in (P.SigmaDiag, P.Ver4Diag)
        para = P.DiagPara(type=type, innerLoopNum=3)
        allroots = P.build(para; backend=:hugenholtz).diagram
        parts = [P.build(para; backend=:hugenholtz, batch=(i, 3)).diagram for i in 1:3]
        k = collect(1:para.totalLoopNum)
        @test sum(evaluate(g, k) for g in allroots) ==
              sum(evaluate(g, k) for roots in parts for g in roots)
    end

    # In the forward limit a zero transfer on an external leg is not a
    # Hartree insertion. Proper removes the direct term only when requested.
    legs = [[1., 0.], [1., 0.], [0., 1.]]
    bare = P.DiagPara(type=P.Ver4Diag, innerLoopNum=0, firstLoopIdx=3)
    proper = P.DiagPara(type=P.Ver4Diag, innerLoopNum=0, firstLoopIdx=3,
        filter=[P.NoHartree, P.Proper], transferLoop=zeros(2))
    @test length(P.build(bare, legs; backend=:hugenholtz).diagram) == 2
    @test P.build(proper, legs; backend=:hugenholtz).response == [P.UpUp]

    for filter in ([P.NoHartree, P.NoFock], [P.NoHartree, P.Girreducible])
        para = P.DiagPara(type=P.Ver4Diag, innerLoopNum=2, filter=filter)
        for channel in (P.PHr, P.PHEr, P.PPr)
            direct = P.build(para; channels=[channel], backend=:hugenholtz)
            recursive = P.build(para; channels=[channel])
            for spin in (P.UpUp, P.UpDown)
                a = direct.diagram[direct.response .== spin]
                b = recursive.diagram[recursive.response .== spin]
                @test lattice(a, [1, 2, 1], 2) == lattice(b, [1, 2, 1], 2)
            end
        end
    end

    # Three interactions, five internal G lines. Scaling every leaf gives
    # (1+x)^5 (1+y)^3 times the original graph for each spin contraction.
    sigma3 = P.DiagPara(type=P.SigmaDiag, innerLoopNum=3)
    roots = P.build(sigma3; backend=:hugenholtz).diagram
    jets = taylorAD(roots, [1, 1], Function[
        p -> p isa FrontEnds.BareGreenId, p -> p isa FrontEnds.BareInteractionId])
    for i in 0:1, j in 0:1
        @test sum(evaluate(g, nothing) for g in jets[[i, j]]) == 4 * 5^i * 3^j
    end

    sigma = P.DiagPara(type=P.SigmaDiag, innerLoopNum=1)
    @test_throws ArgumentError P.build(sigma; backend=:hugenholtz, batch=(0, 2))
    @test_throws ArgumentError P.build(sigma; batch=(1, 2))
    @test_throws ArgumentError P.build(sigma; backend=:other)
    dynamic = P.DiagPara(type=P.Ver4Diag, innerLoopNum=5,
        interaction=[P.Interaction(P.ChargeCharge, P.Dynamic)])
    @test_throws ArgumentError P.build(dynamic; channels=[P.Alli])
end
