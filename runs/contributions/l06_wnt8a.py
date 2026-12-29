"""Vary extracellular WNT8A at fixed LRP6 and compare DKK1 binding
and Axin retention. Count bound receptor plus all downstream LRP6 forms
in the receptor balance. Count priming extent as committed ligand.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_dkk1 import receptor
from runs.contributions.l06_cdk14 import primed
from runs.contributions.l06_wnt1 import WntOnePriming
from runs.contributions.l09_fbxo17 import client
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class WntEightSignal(WntOnePriming):
    source = (
        "OmniPath Q9H1J5-O75581, PMID 24316074 human Wnt panel. "
        "PMC3924421 reports Wnt8A-LRP6 association and neuronal "
        "phosphorylation response. WNT8A is a ligand. Assume permissive "
        "Frizzled, GSK3B priming and subsequent CK1 action via l06_cdk14 "
        "as in l06_wnt1. Borrow 1 T capture at unit input, 2 T mean "
        "unbinding and 1/T priming at unit ATP and kinase. Ligand "
        "identity becomes implicit after commitment."
    )


outside = cell.stock(cytosol, "external_wnt8a", U)
bound = cell.stock(cytosol, "surface_wnt8a_fzd_lrp6", U)
route = WntEightSignal(ligand=outside, receptor=receptor, engaged=bound,
                       kinase=client, product=primed, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {outside: 0 * U, bound: 0 * U}
