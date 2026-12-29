"""OPR-O14905-O75581, PMID 20093360. At matched free LRP6 and
DKK1 inputs vary accessible WNT9B. Follow DKK1 occupancy and Axin
retention after priming. Count one ligand per occupied receptor or
cumulative priming event. Restrict this comparison to free receptors
and one signaling complex per LRP6, without claiming competition for
the distinct WNT3A binding site.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_wnt1 import WntOnePriming, receptor, client, primed, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class WntNineEngagement(WntOnePriming):
    source = (
        "PMC2838336 Table 1, Wnt9b binding isolated human LRP6 E1E2 "
        "Kd 7 nM. For an illustrative local scale of 10 nM/U and "
        "assumed on-rate 1/(U T), set escape 0.7/T. No inference "
        "of whole-surface affinity. Buffer compatible Frizzled and "
        "borrow WNT1 GSK3B priming at 1/T for unit ATP and kinase."
    )


outside = cell.stock(cytosol, "external_wnt9b", U)
bound = cell.stock(cytosol, "surface_wnt9b_fzd_lrp6", U)
route = WntNineEngagement(ligand=outside, receptor=receptor, engaged=bound, release=0.7 / T,
                          kinase=client, product=primed, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {outside: 0 * U, bound: 0 * U}
