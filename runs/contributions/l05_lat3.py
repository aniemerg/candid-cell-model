"""Passive leucine movement alongside LAT2 exchange and cargo translation.

O75387 GO:0015190. Human LAT3 expressed in Xenopus oocytes mediated
electroneutral facilitated diffusion with predominantly low-affinity
transport at plasma concentrations (Babu et al., PMID 12930836).
Use one effective low-occupancy permeability. Equal bath and cell volumes
as in l11_lat2 let U differences stand for concentration differences.
Measure net movement in each direction, with zero at equality even if
other demands are competing for leucine. No alanine or sodium cost.

MAR05140 Human-GEM 2.2.0. l06_iars1 already consumes one ATP, Ile
and empty tRNA per charged product, AMP and PPi. Feed this reaction
and the RPUSD1 branch from the same surface LAT3 pool. Both amino
acids are substrates (PMC3892292). Assume dilute independent passage
and equal permeabilities. No duplicate carrier or loss. Sum Ile in
bath, free, charged, ternary and cumulative peptide transfer.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import when
from runs.contributions.l06_iars1 import ile
from runs.contributions.l11_lat2 import leucine, outside_leu


class Lat3Transfer(Component):
    source = (
        "PMID 12930836. Assume an initial 0.25 U/T at a 1 U difference "
        "and 1 U carrier, half the illustrative LAT2 influx. Mirror the "
        "existing intracellular 2/T throughput cap on the outside pool."
    )
    carrier: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    permeability = parameter(0.25 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(outside, capacity=limit * outside, grant=proportional)
    inward = flow(
        source=outside, target=inside,
        rate=when(outside > inside, permeability * carrier * (outside - inside)),
        publish_total=True,
    )
    outward = flow(
        source=inside, target=outside,
        rate=when(inside > outside, permeability * carrier * (inside - outside)),
        publish_total=True,
    )


lat3 = cell.stock(cytosol, "surface_lat3", U)
transport = Lat3Transfer(carrier=lat3, inside=leucine, outside=outside_leu)
supply = synthesis(lat3, 0.1 * U / T, source="Assume arrival balanced at 1 U surface LAT3.")
loss = degradation(lat3, 0.1 / T, source="Assume 10 T lifetime, slow versus equilibration.")
outside_ile = cell.stock(cytosol, "outside_isoleucine", U)
ile_transport = Lat3Transfer(carrier=lat3, inside=ile, outside=outside_ile).named("lat3_ile")
parts: tuple[Component, ...] = (transport, supply, loss, ile_transport)
start: dict[Stock, Quantity] = {lat3: 1 * U, outside_ile: 0 * U}
