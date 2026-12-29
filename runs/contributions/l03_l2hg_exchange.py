"""UPF-P40926-O94953. L-2-hydroxyglutarate crosses the inner membrane.

UniProt P40926 function (PMIDs 28263965 and 42162436): MDH2 reduces
2-oxoglutarate to L-2-hydroxyglutarate when the matrix NADH to NAD+
ratio is high, and the product inhibits the nuclear KDM4 histone
demethylases. The matrix product of l03_mdh2_side therefore has to
leave the matrix, and the cytosolic product of l06_mdh1_side and the
NaDC3 uptake of l08_nadc3 has to reach the matrix to be repaired by
L2HGDH (l03_l2hgdh). Before this the cytosolic pool had no sink and
the matrix pool no exit.

The carrier is not identified here. One effective, symmetric,
first-order exchange between the two pools absorbs it, on the equal
volume convention the other matrix carriers use. A dicarboxylate
exchanger such as the oxoglutarate carrier is a candidate, and its
counter-substrate is not debited. Unknown carrier identity and rate,
not zero.

Another component sees L-2-hydroxyglutarate in the pool that KDM4A
and KDM4B read (l07_kdm4b, l07_kdm4a_dual) rise with matrix NADH
through MDH2, and fall with L2HGDH and its ubiquinone acceptor. With
the 1e-7 specificity borrowed in l03_mdh2_side that source is a
trace, so a visible effect needs a 2-oxoglutarate or NADH scale
beyond the reference. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_l2hgdh import substrate
from runs.contributions.l08_nadc3 import l2hg


class HydroxyglutarateExchange(Component):
    source = (
        "Assumed 0.1/T in each direction, a 10 T equilibration, slower "
        "than the 1/T unit-pool repair by L2HGDH so most matrix product "
        "is repaired before it leaves. No measured human flux."
    )
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    permeability = parameter(0.1 / T, nonnegative=True)
    leave = flow(source=inside, target=outside, rate=permeability * inside, publish_total=True)
    enter = flow(source=outside, target=inside, rate=permeability * outside, publish_total=True)


parts: tuple[Component, ...] = (
    HydroxyglutarateExchange(inside=substrate, outside=l2hg).named("l03_l2hg_inner_membrane_exchange"),
)
# The matrix pool keeps its policy in l03_l2hgdh. This entry is the only
# draw on the cytosolic pool. Illustrative: raise matrix NADH or pulse
# cytosolic L-2-hydroxyglutarate and compare H3K9me3 removal by KDM4B.
start: dict[Stock, Quantity] = {}
