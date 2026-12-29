@testset "Embedding fully irreducible vertices" begin
    # The first three coefficients of a GV template label external momenta.
    # They need not be linearly independent in the parent diagram.
    for loops in (3, 4)
        source = Parquet.get_ver4I()[loops]
        for offset in (2, 3, 5)
            dim = offset + loops + 1   # reserve one trailing loop for a sibling
            unit(i) = Float64.((1:dim) .== i)
            legs = offset == 2 ? [unit(1), unit(1), unit(2)] :
                   offset == 3 ? [unit(1), unit(2), unit(3)] :
                   [unit(2) + unit(4), unit(4), unit(1) - unit(2)]
            para = Parquet.DiagPara(type=Parquet.Ver4Diag, innerLoopNum=loops,
                firstLoopIdx=offset + 1, totalLoopNum=dim, firstTauIdx=3)
            full = [legs; [legs[1] + legs[3] - legs[2]]]
            embedded = Parquet.update_extKT(source, para, full, offset)
            basis = hcat(legs..., (unit(offset + j) for j in 1:loops)...)
            for (src, dst) in zip(source, embedded)
                @test src.properties.extT[1] == 1
                @test dst.properties.extT == src.properties.extT .+ 2
                @test dst.properties.extK == full
                @test all(zip(Leaves(src), Leaves(dst))) do pair
                    a, b = pair[1].properties, pair[2].properties
                    expected = basis * a.extK
                    b.extT == a.extT .+ 2 && (b.extK == expected || b.extK == -expected)
                end
            end
            result = Parquet.vertex4(para, legs; channels=[FrontEnds.Alli], resetuid=true)
            @test !isempty(result)
            @test all(g -> g.properties.extK == full && g.properties.extT[1] == 3, result.diagram)
        end
    end
end
