"""Vary extracellular WNT8A at fixed LRP6 and compare DKK1 binding
and Axin retention. Count bound receptor plus all downstream LRP6 forms
in the receptor balance. Count priming extent as committed ligand and FZD8.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_dkk1 import receptor
from runs.contributions.l06_cdk14 import primed
from runs.contributions.l09_fbxo17 import client
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class WntEightSignal(Component):
    source = (
        "OmniPath Q9H1J5-O75581, PMID 24316074 human Wnt panel. "
        "PMC3924421 reports Wnt8A-LRP6 association and neuronal "
        "phosphorylation response. WNT8A is a ligand. Resolve FZD8 as the available "
        "Frizzled, GSK3B priming and subsequent CK1 action via l06_cdk14 "
        "as in l06_wnt1. Borrow 1 T capture at unit input, 2 T mean "
        "unbinding and 1/T priming at unit ATP and kinase. Ligand "
        "and FZD8 remain committed after priming. OPR-Q9H461-O75581, "
        "PMID 36893265. Borrow ternary geometry only from XWnt8, "
        "no human affinity or exclusive receptor preference inferred. "
        "Assume concerted capture with 1 U FZD8 reproducing the former "
        "initial rate. Fixed surface supply over this short pulse."
    )
    ligand: Stock = reads_amount(U)
    frizzled: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    capture = cycle(rate=binding * ligand * frizzled * receptor,
                    per_cycle=[spend(1, ligand), spend(1, frizzled), move(1, receptor, engaged)])
    unbind = cycle(rate=release * engaged,
                   per_cycle=[form(1, ligand), form(1, frizzled), move(1, engaged, receptor)])
    prime = cycle(rate=activity * kinase * engaged * atp,
                  per_cycle=[move(1, engaged, product), move(1, atp, adp)], publish_extent=True)


fzd8 = cell.stock(cytosol, "surface_fzd8", U)
outside = cell.stock(cytosol, "external_wnt8a", U)
bound = cell.stock(cytosol, "surface_wnt8a_fzd_lrp6", U)
route = WntEightSignal(frizzled=fzd8, ligand=outside, receptor=receptor, engaged=bound,
                       kinase=client, product=primed, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {fzd8: 1 * U, outside: 0 * U, bound: 0 * U}
