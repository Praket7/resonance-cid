# Equal budget comparison

The first nonlinear experiment left many queries unresolved. Two things changed before the next experiment. The response enclosure became tighter, and the search was allowed to visit more nodes. To understand how much of the improvement came from the mathematics, the comparison below holds the search budget and witness procedure fixed.

All 72 structural queries from the prospective experiment are included. Each of three variants receives 15 nodes per query and a maximum depth of four. The linear variant uses the same energy and componentwise remainder machinery as the quadratic variants. One quadratic variant bounds the remainder row by row, while the other evaluates it directly in a proposed measurement direction.

| Enclosure | Separation | Collision | Unknown | Visited nodes |
| --- | ---: | ---: | ---: | ---: |
| Linear with directional bound | 42 | 16 | 14 | 352 |
| Quadratic with rowwise bound | 56 | 16 | 0 | 74 |
| Quadratic with directional bound | 56 | 16 | 0 | 74 |

The linear expansion was unable to certify 14 cases that both quadratic variants resolved. The change in expansion order accounts for a meaningful improvement under the same node allowance. The directional bound did not improve the number of resolved cases or visited nodes beyond the rowwise quadratic bound in this particular comparison.

The independent implementation checked all 216 records. The cases were already exposed, so this is an ablation rather than new prospective qualification. Equal node limits do not imply equal execution time. The comparison does not reproduce the original B6 search algorithm or establish superiority over other published nonlinear enclosure methods.

The [comparison protocol](../research/stage44c1/PROTOCOL.md), [program](../research/stage44c1/ablation.py), [verifier](../research/stage44c1/verify.py) and [results](../research/stage44c1/summary.json) are included.
