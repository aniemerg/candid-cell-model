"""R-HSA-444416. Can adenosine deamination feed RHAG efflux?

PMC535366 human erythrocyte ghosts supports facilitated NH3 transit.
Read the Reactome NH4+ event as one total ammonia equivalent,
with fast equilibration in fixed buffers on each side. Count one
nitrogen and no obligatory current. PMID 15856280 in HeLa also
supports a charged component, which remains unresolved. Do not
mix this cytosolic pool with matrix nitrogen or QPCT granules.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l06_loxl2 import ammonium as bath
from runs.contributions.l08_rhag import rhag
from runs.contributions.l12_upb1 import ammonium


class ErythroidAmmonia(Component):
    source = (
        "Assume matched pH, equal effective volumes and reversible "
        "passage through available RHAG. Use unit total midpoint and "
        "low-load methylamine permeability as a comparison scale. "
        "The 32.5 mM assay gradient does not measure a Km."
    )
    pore: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    _shared = turnover * pore / (half + inside + outside)
    exit_cell = flow(source=inside, target=outside, rate=_shared * inside, publish_total=True)
    enter = flow(source=outside, target=inside, rate=_shared * outside, publish_total=True)


parts: tuple[Component, ...] = (
    ErythroidAmmonia(pore=rhag, inside=ammonium, outside=bath),
)
# Compare bath nitrogen after ADA1 flux at two RHAG capacities.
# Inside + outside changes only by other sources and sinks. In an
# expressing nucleated cell, compare ammonia-dependent CTPS2 use.
# Do not assign that sink or RhBG to a mature erythrocyte.
start: dict[Stock, Quantity] = {}
