"""Compare DVL3 availability at equal WNT3A secretion and methylated
G3BP2. Include docked particles in LRP6 and ligand balances, and both
associated states in each scaffold total. TPBG competes for the same
occupied receptor. Primed LRP6 can enter the existing CK1 and Axin route.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_lgr6 import engaged
from runs.contributions.l06_cdk14 import primed
from runs.contributions.l09_fbxo17 import client
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class WntScaffold(Component):
    source = (
        "OmniPath Q92997-O75581, PMID 22357953: WNT3A-dependent LRP6 "
        "phosphorylation involves Dishevelled-associated G3BP2 and its "
        "arginine methylation. Use DVL3 as a scaffold, GSK3B as catalytic "
        "partner per DOI 10.1038/nature04185. Represent one effective "
        "complex of premodified G3BP2 and DVL3 per receptor, without "
        "inferring oligomer size or direct contacts. Closed pulse. Borrow "
        "1 T association at unit inputs, 2 T residence and 1/T priming "
        "at unit ATP and kinase from l06_wnt1."
    )
    scaffold: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    associate = cycle(rate=binding * partner * scaffold,
                      per_cycle=[move(1, scaffold, pair), spend(1, partner)])
    separate = cycle(rate=off * pair, per_cycle=[move(1, pair, scaffold), form(1, partner)])
    bind = cycle(rate=binding * pair * receptor,
                 per_cycle=[move(1, receptor, docked), spend(1, pair)])
    detach = cycle(rate=off * docked, per_cycle=[move(1, docked, receptor), form(1, pair)])
    prime = cycle(rate=transfer * kinase * docked * donor,
                  per_cycle=[move(1, docked, product), form(1, pair), move(1, donor, spent)],
                  publish_extent=True)


dvl3 = cell.stock(cytosol, "available_dvl3", U)
partner = cell.stock(cytosol, "methylated_g3bp2", U)
pair = cell.stock(cytosol, "dvl3_methylated_g3bp2", U)
bound = cell.stock(cytosol, "wnt3a_fzd_lrp6_dvl3_g3bp2", U)
signal = WntScaffold(scaffold=dvl3, partner=partner, pair=pair, receptor=engaged, docked=bound,
                     kinase=client, product=primed, donor=atp_c, spent=adp_c)
parts: tuple[Component, ...] = (signal,)
start: dict[Stock, Quantity] = {s: 0 * U for s in (dvl3, partner, pair, bound)}
