"""CPX-6464, CHEBI:29105. Count two O43681 chains and one zinc per
functional GET3 dimer. PMID 32910895 and l05_get1 support the receptor
site with two WRB and two CAML. One such site engages the dimer during
VAMP2 docking. SEC61B and basal turnover compete for the same dimers.

Replace some preloaded l11_bag6.atpase with two monomers per missing
unit and supply corresponding exchangeable zinc. The existing delivery
and loss processes for intact dimers carry one structural zinc across
the modeled boundary. No metal release on ATP turnover or insertion.
Include recovering, occupied and docked dimers in the zinc balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l08_zinc import mobile
from runs.contributions.l11_bag6 import atpase
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ZincDimer(Component):
    source = (
        "Assume concerted stable assembly from a closed free-chain "
        "pulse. Set 1/T monomer depletion at unit zinc and chains "
        "using the GET receptor pairing scale. No fitted affinity."
    )
    chain: Stock = reads_amount(U)
    zinc: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    assembly = parameter(0.5 / (U * U * T), nonnegative=True)
    load = cycle(rate=assembly * chain * chain * zinc,
                 per_cycle=[spend(2, chain), spend(1, zinc), form(1, dimer)], publish_extent=True)


chain = cell.stock(cytosol, "apo_get3_monomer", U)
parts: tuple[Component, ...] = (ZincDimer(chain=chain, zinc=mobile, dimer=atpase),)
start: dict[Stock, Quantity] = {chain: 0 * U}
