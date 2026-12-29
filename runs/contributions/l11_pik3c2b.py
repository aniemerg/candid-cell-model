"""Optional late-endosome kinase pulse in a growth-factor-limited state.

Compare INPP4B product and residual OCRL-derived PI4P with kinase absent.
Track the common phosphoinositide backbone through PI(3,4)P2 to PI3P.
One ATP supplies the 3-phosphate, then INPP4B releases the 4-phosphate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_inpp4b import pi34p2
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_pip4k2b import four
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class EndosomePiThreeKinase(Component):
    source = (
        "O00750 RHEA:18373. PMID 28572395 supports late-endosome "
        "PI(3,4)P2 production. PMID 9830063 human recombinant activity "
        "on PI4P with Mg. Select buffered Mg-ATP, borrowing 120 micromolar "
        "apparent ATP Km as a scale without assuming matching lipid "
        "conditions. At illustrative 1 millimolar ATP/U this gives "
        "0.12 U. Use 1/T maximal turnover at unit accessible PI4P, "
        "assuming low lipid occupancy and buffered protons."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    convert = cycle(rate=activity * enzyme * substrate * atp / (atp + 0.12 * U),
                    per_cycle=[move(1, substrate, product), move(1, atp, adp)], publish_extent=True)


enzyme = cell.stock(cytosol, "late_endosomal_active_pik3c2b", U)
route = EndosomePiThreeKinase(enzyme=enzyme, substrate=four, product=pi34p2, atp=atp_c, adp=adp_c)
supply = synthesis(enzyme, 0 * U / T, source="Conditional localized PI3KC2 beta pulse.")
loss = degradation(enzyme, 0.05 / T, source="Borrow 20 T endosomal lipid enzyme lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {enzyme: 0 * U}
