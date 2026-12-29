"""Supply and consume the two ER lipid-linked ALG12 intermediates.

R-HSA-446198, UniProt human Q9H6U8 and Q9BV10. ALG9 transfers the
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
    enzyme: Stock = reads_amount(U)
    mannose: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    six: Stock = reads_amount(U)
    seven: Stock = reads_amount(U)
    eight: Stock = reads_amount(U)
    nine: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    activity = parameter(2 / (U * T), nonnegative=True)
    _scale = activity * enzyme * mannose / (half + six + eight)
    prime = cycle(rate=_scale * six,
                  per_cycle=[move(1, six, seven), move(1, mannose, carrier)],
                  publish_extent=True)
    finish = cycle(rate=_scale * eight,
                   per_cycle=[move(1, eight, nine), move(1, mannose, carrier)],
                   publish_extent=True)


active = cell.stock(cytosol, "er_active_alg9", U)
man6 = cell.stock(cytosol, "er_dol_pp_man6_glcnac2", U)
man9 = cell.stock(cytosol, "er_dol_pp_man9_glcnac2", U)
parts: tuple[Component, ...] = (
    Alg9Extension(enzyme=active, mannose=donor, carrier=dol_p,
                  six=man6, seven=man7, eight=man8, nine=man9),
    synthesis(active, 0.1 * U / T, source="Match ALG12 active supply."),
    degradation(active, 0.1 / T, source="Borrow ALG12 mean lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, man6: 0 * U, man9: 0 * U}
