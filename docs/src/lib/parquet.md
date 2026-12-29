# Parquet Algorithm to Build Diagrams

## API

```@autodocs
Modules = [FeynmanDiagram.Parquet]
```

## Usage

```@repl
using FeynmanDiagram
para = DiagPara(type = Ver4Diag, innerLoopNum = 1, hasTau = true);
Parquet.vertex4(para)

para = DiagPara(type = Ver3Diag, innerLoopNum = 1, hasTau = true);
Parquet.vertex3(para)

para = DiagPara(type = SigmaDiag, innerLoopNum = 1, hasTau = true);
Parquet.sigma(para)

para = DiagPara(type = PolarDiag, innerLoopNum = 1, hasTau = true);
Parquet.polarization(para)
```

## High orders with instantaneous interactions

`Parquet.build` accepts `backend=:hugenholtz` for a static, two-spin-state
fermion system with density interactions. It produces the usual DataFrame
of graph roots. The self-energy order counts interactions. A four-point
vertex with the same number of interactions has one fewer loop.

```julia
using FeynmanDiagram
P = Parquet
sigma = P.DiagPara(type=P.SigmaDiag, innerLoopNum=5)
roots = P.build(sigma; backend=:hugenholtz).diagram

vertex = P.DiagPara(type=P.Ver4Diag, innerLoopNum=4)
irreducible = P.build(vertex; channels=[P.Alli], backend=:hugenholtz)
```

The default remains `:parquet`. When recursion needs an `Alli` vertex
beyond the available tables, it uses the direct generator. Unsupported
models then raise an error. To request the reducible channels explicitly,
specify the channels and the subvertex blocks at the appropriate recursion
levels. The direct backend accepts the default `NoHartree` filter, optional
`NoFock` and `Girreducible`, and `Proper` with a transfer for four-point
vertices. Time labels must be enabled.

Each instantaneous interaction has two incoming and two outgoing
fermion lines. Closing the external line of a self-energy gives a rooted
Euler tour. Generation retains one canonical traversal per topology and
divides by the number of automorphisms fixing the root edge. Cutting
an internal fermion line produces a labelled four-point graph. One-
and two-line cuts determine irreducibility and channel membership.
Spin conservation fixes the second outgoing spin at each interaction.
The generator combines direct and exchange terms locally for equal
spins and shares propagator leaves across roots.

### Sampling batches

Choose a positive batch count and materialize only the required subset.

```julia
subset = P.build(sigma; backend=:hugenholtz, batch=(2, 9))
```

Batch indices start at one. The partition is round-robin in the order of
canonical self-energy topologies. All spin assignments and all cut
positions of a topology remain in one batch. Each call still traverses
the topology list. Only the chosen subset is routed and converted to
graphs. Cache the resulting plans outside the Monte Carlo loop.
A batch can be empty. If drawing one of nine batches uniformly, multiply
its value by nine. For a deterministic sum over all nine, use their
unscaled values. Compare the variance times wall time before choosing
the batch count, as smaller batches can lose cancellations.
