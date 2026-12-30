"""Supply and consume the two ER lipid-linked ALG12 intermediates.

R-HSA-446215 and R-HSA-446198, UniProt human Q9H6U8 and Q9BV10. ALG9 transfers the
seventh and ninth mannoses around ALG12's eighth. Both acceptors
compete for the same active ALG9 and dolichyl phosphate mannose.
Count one donor carrier returned per addition. Conserve the separate
glycan-bearing dolichols from Man6 through Man9 before glucosylation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_dolichol import dol_p
from runs.contributions.l08_alg12 import man7, man8
from runs.contributions.l12_pigb import donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Alg9Extension(Component):
    source = (
        "Use a common acceptor site with equal illustrative half scales "
        "of 1 U, donor linear as for ALG12. Match ALG12 transfer rate "
        "at 1 U single acceptor and 1 U donor. H+ buffered."
    )
    # PMID 11179430 mammalian Lec35. Assume the same saturable
    # availability as ALG3, with 1 U half-response and unity at
    # 1 U MPDU1. This scales the common donor, not acceptor affinity.
    regulator: Stock = reads_amount(U)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    enzyme: Stock = reads_amount(U)
    mannose: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    six: Stock = reads_amount(U)
    seven: Stock = reads_amount(U)
    eight: Stock = reads_amount(U)
    nine: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    activity = parameter(2 / (U * T), nonnegative=True)
    _availability = 2 * regulator / (midpoint + regulator)
    _scale = _availability * activity * enzyme * mannose / (half + six + eight)
    prime = cycle(rate=_scale * six,
                  per_cycle=[move(1, six, seven), move(1, mannose, carrier)],
                  publish_extent=True)
    finish = cycle(rate=_scale * eight,
                   per_cycle=[move(1, eight, nine), move(1, mannose, carrier)],
                   publish_extent=True)


mpdu1 = cell.stock(cytosol, "er_active_mpdu1", U)
active = cell.stock(cytosol, "er_active_alg9", U)
man6 = cell.stock(cytosol, "er_dol_pp_man6_glcnac2", U)
man9 = cell.stock(cytosol, "er_dol_pp_man9_glcnac2", U)
parts: tuple[Component, ...] = (
    Alg9Extension(regulator=mpdu1, enzyme=active, mannose=donor, carrier=dol_p,
                  six=man6, seven=man7, eight=man8, nine=man9),
    synthesis(mpdu1, 0.1 * U / T, source="Assume ER insertion balanced at 1 U MPDU1."),
    degradation(mpdu1, 0.1 / T, source="Assume 10 T lifetime. Hepatocyte hours lack T mapping."),
    synthesis(active, 0.1 * U / T, source="Match ALG12 active supply."),
    degradation(active, 0.1 / T, source="Borrow ALG12 mean lifetime 10 T."),
)
start: dict[Stock, Quantity] = {mpdu1: 1 * U, active: 1 * U, man6: 0 * U, man9: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_mpdu1 = measured_lifetime("MPDU1", mpdu1)
parts = life_mpdu1.renew(parts)
start.update(life_mpdu1.start)
