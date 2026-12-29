"""R-HSA-8955241. Select the unneddylated SCF-FBXL14 input to
CCC recruitment. PMID 23453757 demonstrates adaptor exchange with
a different F-box protein. Assume intact SKP1-FBXL14 displacement
and rapid mobile CAND1 exchange. Compare Pol I access and nuclear
CUL4A activation at fixed total CAND1. Count protected and joint
in both CAND1 and CUL1, joint also in SKP1-FBXL14. Maintain only
the original nuclear supply and loss. PMID 29449567 row 652 gives
no trafficking rate in T.
"""
from cellmodel import Component, Quantity, Stock, U, T, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_cand1 import factor
from runs.contributions.l09_cand1_cul4 import CulFourSwap, ExchangeContact
from runs.contributions.l09_cul1_assisted import scaffold, ccc, tethered
from runs.contributions.l09_spop import CoreExchange
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CandTransit(CoreExchange):
    source = "Assume free CAND1 samples both compartments with SCF-like symmetric 1 T transit."


class CulOneSwap(CulFourSwap):
    source = (
        "Assume tenfold faster escape of either partner from joint "
        "contact (5/T versus 0.5/T), unchanged 1/(U T) association. "
        "No transfer of quantitative FBXW7 affinity to FBXL14."
    )


class CulOneContact(ExchangeContact):
    source = "Assume binary contacts at 1/(U T) and 0.5/T as in nuclear CUL1 exchange."


class CytosolicDisplacement(Component):
    source = (
        "R-HSA-8955289. PMID 21778237 supports COMMD1 antagonism "
        "of CAND1. Use the existing CCC footprint and SCF-FBXL14 "
        "tether. Match binary recruitment 1/(U T) forward. Set "
        "reverse 0.1/(U T) so that forward/reverse equals the ratio "
        "of CCC and joint binding constants (2 versus 0.2 per U)."
    )
    support: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.1 / (U * T), nonnegative=True)
    displace = cycle(rate=on * occupied * support,
                     per_cycle=[move(1, occupied, product), spend(1, support), form(1, free)],
                     publish_extent=True)
    reverse = cycle(rate=off * product * free,
                    per_cycle=[move(1, product, occupied), spend(1, free), form(1, support)])


mobile, core, adaptor, protected, joint = states = tuple(cell.stock(cytosol, name, U) for name in (
    "available_cand1", "free_unmodified_cul1_rbx1", "skp1_fbxl14", "cand1_cul1_rbx1", "cand1_scf_fbxl14",
))
parts: tuple[Component, ...] = (
    # Product retains SKP1, FBXL14, RBX1 and CUL1. It can recruit
    # DCUN1D2-bound donor without a second CCC allocation.
    CytosolicDisplacement(support=ccc, occupied=joint, product=tethered, free=mobile),
    CandTransit(cyt=mobile, nuc=factor),
    CulOneContact(inhibitor=adaptor, partner=core, bound=scaffold).named("cyt_skp1_fbxl14"),
    CulOneContact(inhibitor=mobile, partner=core, bound=protected).named("cyt_cand1_cul1"),
    CulOneSwap(ligase=scaffold, factor=mobile, joint=joint, protected=protected, module=adaptor),
    *(Access(pool=s).named("cyt_cand1_" + label + "_access") for s, label in zip(
        (*states, scaffold), ("free", "core", "adaptor", "held", "joint", "scf"),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
