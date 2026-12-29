"""Compare DKK1 occupancy and Axin recruitment at fixed free LRP6.
Count external and captured WNT1 plus cumulative priming for this pulse.
Pool the stable primed surface complexes after ligand-specific capture.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_dkk1 import receptor
from runs.contributions.l06_cdk14 import primed
from runs.contributions.l09_fbxo17 import client
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class WntOnePriming(Component):
    source = (
        "OmniPath P04628-O75581 PMID 29444668 WNT1 stimulus. "
        "doi:10.1038/nature04185 Wnt-induced GSK3 then CK1 phosphorylation "
        "promotes Axin binding. Assume sufficient cognate FZD and one "
        "productive ligand per receptor. Borrow l03_lgr6 basal capture "
        "1/(U T) and loss 0.5/T. Assume soluble untagged GSK3B competent "
        "with membrane access folded into effective 1/(U^2 T)."
    )
    ligand: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    capture = cycle(rate=binding * ligand * receptor,
                    per_cycle=[spend(1, ligand), move(1, receptor, engaged)])
    unbind = cycle(rate=release * engaged, per_cycle=[form(1, ligand), move(1, engaged, receptor)])
    prime = cycle(rate=activity * kinase * engaged * atp,
                  per_cycle=[move(1, engaged, product), move(1, atp, adp)], publish_extent=True)


outside = cell.stock(cytosol, "external_wnt1", U)
bound = cell.stock(cytosol, "surface_wnt1_fzd_lrp6", U)
parts: tuple[Component, ...] = (
    WntOnePriming(ligand=outside, receptor=receptor, engaged=bound, kinase=client,
                  product=primed, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {outside: 0 * U, bound: 0 * U}
