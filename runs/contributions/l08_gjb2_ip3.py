"""P29033 GJB2. Paired Cx26 junctions also pass Ins(1,4,5)P3 to the neighbor.

l01_gjb2 delivers and docks Cx26 hexamers and exchanges cAMP only.
PMID 15592461 (Beltramello 2005): wild-type Cx26 junctions pass
Ins(1,4,5)P3, the deafness mutant V84L keeps conductance and dye
transfer but loses IP3 permeability, and junctional IP3 spreads Ca
waves in cochlear supporting cells. PMID 17351620 (Hernandez 2007),
HeLa cells with human Cx26: unitary permeability 60e-3 +/- 12e-3
cubic micrometer per s for IP3 and 47e-3 +/- 15e-3 for cAMP.

The paired junction is the limiting site. No hexamer is consumed
by passage, so IP3 movement scales with the paired stock that
l01_gjb2 builds from surface and neighbor hexamers. Local IP3 from
l05_bdkrb2 that leaves is no longer available to IP3 receptors or
the IP3 kinases here. The neighbor pool is a finite adjacent
cytoplasm, as for neighbor cAMP, and can return IP3.

Compare store release and IP4 formation at equal PLC input with
and without paired Cx26. Local plus neighbor IP3 is conserved by
this step. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_gjb2 import paired
from runs.contributions.l05_bdkrb2 import ip3
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class JunctionalIp3(Component):
    source = (
        "PMID 15592461 and 17351620. Measured: the IP3 to cAMP unitary "
        "permeability ratio 60/47 = 1.28 for human Cx26 in HeLa cells. "
        "Apply it to the l01_gjb2 cAMP passage of 0.5/(U T), itself "
        "borrowed, giving 0.64/(U T). Assume equal effective volumes, "
        "all paired channels open, and no IP3 metabolism in the "
        "neighbor. The absolute rate is not a measurement."
    )
    junction: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    passage = parameter(0.64 / (U * T), nonnegative=True)
    send = flow(source=inside, target=outside, rate=passage * junction * inside, publish_total=True)
    receive = flow(source=outside, target=inside, rate=passage * junction * outside, publish_total=True)


neighbor_ip3 = cell.stock(cytosol, "neighbor_inositol_145_trisphosphate", U)
parts: tuple[Component, ...] = (
    JunctionalIp3(junction=paired, inside=ip3, outside=neighbor_ip3).named("l08_gjb2_ip3_passage"),
)
start: dict[Stock, Quantity] = {neighbor_ip3: 0 * U}
