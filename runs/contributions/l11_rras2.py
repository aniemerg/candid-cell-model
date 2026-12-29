"""RRAS2 recruitment competes with receptor-driven class IA PI3K.

Count one RRAS2-GTP in each occupied complex. Compare IRS1 occupancy
and PIP3 synthesis with the same initial RRAS2 pulse and different
SPRED2-recruited NF1. Hydrolysis leaves GDP on RRAS2 and releases Pi.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_rras import RasReset
from runs.contributions.l01_spred2 import active as nf1
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l06_tek import pip3
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_pdgfra import EffectorBinding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RrasTwoEffector(RasReset):
    source = (
        "P62070 RHEA:19669 doi:10.1038/s41467-024-55766-x class I "
        "PI3K binding by RRAS2. Use the shared class IA pool in a "
        "responsive context with PDGFRA capture and TEK turnover. "
        "Borrow NRAS 0.05/T intrinsic reset and RRAS 2/T competition "
        "for free GTP-bound molecules. Water buffered."
    )


class Nf1Reset(Component):
    source = (
        "PMID 10777492 NF1 stimulates TC21 hydrolysis. Assume access "
        "to SPRED2-localized NF1 and the NRAS dilute rate, 1/T per "
        "unit active GAP. Effector-bound switch protected."
    )
    gap: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    reset = cycle(rate=activity * gap * loaded,
                  per_cycle=[move(1, loaded, inactive), form(1, pi)], publish_extent=True)


active, inactive, bound = (
    cell.stock(cytosol, name, U) for name in
    ("membrane_rras2_gtp", "membrane_rras2_gdp", "membrane_rras2_gtp_pi3k")
)
parts: tuple[Component, ...] = (
    EffectorBinding(site=active, free=free, bound=bound).named("rras2_pi3k"),
    RrasTwoEffector(active=active, inactive=inactive, engaged=bound, pi=phosphate_c,
                    atp=atp_c, adp=adp_c, lipid=pip2, product=pip3, hydrolysis=0.05 / T),
    Nf1Reset(gap=nf1, loaded=active, inactive=inactive, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {active: 0 * U, inactive: 0 * U, bound: 0 * U}
