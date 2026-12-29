"""Return wild-type NRAS-GDP from the SPRED2 branch to SHOC2 competition.

A finite membrane SOS1 pulse supports reloading while free GTP lasts.
Count free GDP and GTP separately from the one nucleotide on each
NRAS, including SHOC2-bound NRAS. Follow RAF1 phosphosite clearance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_spred2 import gdp as inactive
from runs.contributions.l07_shoc2 import nras
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RasRenewal(Component):
    source = (
        "P01111 RHEA:19669 and UniProt Q07889 SOS1 exchange activity. "
        "Cancer Discovery 4:1418 (2014), wild-type NRAS reference "
        "GDP dissociation with SOS catalytic domain and intrinsic GTP "
        "hydrolysis. Assume net GTP loading under a GTP-rich pulse, "
        "one exchange/T at unit membrane GEF and donor as for RalGPS1. "
        "Assume spontaneous hydrolysis at 5% of the unit NF1 hazard. "
        "Water buffered. Only uncomplexed NRAS is accessible."
    )
    enzyme: Stock = reads_amount(U)
    off: Stock = reads_amount(U)
    on: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    intrinsic = parameter(0.05 / T, nonnegative=True)
    reload = cycle(rate=activity * enzyme * off * donor,
                   per_cycle=[move(1, off, on), move(1, donor, displaced)], publish_extent=True)
    reset = cycle(rate=intrinsic * on,
                  per_cycle=[move(1, on, off), form(1, pi)], publish_extent=True)


gef = cell.stock(cytosol, "membrane_active_sos1", U)
route = RasRenewal(enzyme=gef, off=inactive, on=nras, donor=gtp, displaced=gdp, pi=phosphate_c)
supply = synthesis(gef, 0 * U / T, source="Optional membrane-recruited SOS1 pulse.")
loss = degradation(gef, 0.1 / T, source="Assume 10 T mean active residence as for RalGPS1.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {gef: 0 * U}
