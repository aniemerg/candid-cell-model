"""Plasma membrane PANX2 supplies ectonucleotidases and P2X channels.

At equal cytosolic ATP compare P2X1 sodium entry and ENTPD2 ADP supply.
Each ATP released leaves the cytosol intact. Include bound ATP and
adenine-containing hydrolysis products in the extracellular balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_p2rx1 import atp
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PannexinRelease(Component):
    source = (
        "Q96RD6 RHEA:75687 PMID 36869038 human PANX2 cryo-EM heptamer "
        "and ATP release measurements. Restrict to a surface-competent "
        "cohort under sustained outward drive. Assume rate-limiting "
        "delivery of sets of seven chains over 1 T, 2/T free access. "
        "Borrow CALHM permeation scale per pore, folding constant open "
        "probability into permeability. Ignore other permeants."
    )
    chains: Stock = reads_amount(U)
    pores: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    delivery = parameter((1 / 7) / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    available = share(chains, capacity=limit * chains, grant=proportional)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    assemble = cycle(rate=delivery * chains, per_cycle=[spend(7, chains), form(1, pores)], publish_extent=True)
    release = flow(source=inside, target=outside, rate=permeability * pores * inside, publish_total=True)


chains = cell.stock(cytosol, "surface_destined_panx2", U)
pores = cell.stock(cytosol, "surface_panx2_heptamer", U)
parts: tuple[Component, ...] = (
    PannexinRelease(chains=chains, pores=pores, inside=atp_c, outside=atp),
    synthesis(chains, 0 * U / T, source="Optional surface-directed PANX2 pulse."),
    degradation(chains, 0.1 / T, source="Borrow CALHM 10 T lifetime for unassembled chains."),
    degradation(pores, 0.1 / T, source="Assume equal loss of pores with seven chains each."),
)
start: dict[Stock, Quantity] = {chains: 0 * U, pores: 0 * U}
