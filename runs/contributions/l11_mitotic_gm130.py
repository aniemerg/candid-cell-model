"""Compare proCTSC carrier docking at matched USO1 and Golgi
Rab1A-GTP across active cyclin B2-CDK1 pulses. Each contact and
product retain one GRASP65-GM130 matrix pair and one GTP-Rab1A.
Only contact holds USO1. Each product retains five phosphates.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_ccnb2 import active, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_proctsc_tether import matrix, tether
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MitoticRelease(Component):
    source = (
        "R-HSA-2172183 PMID 11238451 Golgi cyclin B2-CDK1, PMID "
        "11306556 Rab1 association. Select Rab1A, separate from the "
        "existing Rab1B carrier pulse. Follow event stoichiometry "
        "T216/S274/S373 GRASP65, S37 GOLGA2 and one Rab1 phosphate. "
        "Keep distinct from l01_ccnb2 exposed S25 tail cohort. "
        "Assume rapid unresolved intermediates, ATP-dependent flux "
        "one fifth of single-transfer scale and immediate p115 release "
        "without receptor or nucleotide loss. Borrow proCTSC capture "
        "and 2 T dissociation. Stop before phosphatase reset."
    )
    matrix: Stock = reads_amount(U)
    rab: Stock = reads_amount(U)
    tether: Stock = reads_amount(U)
    contact: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    activity = parameter(0.2 / (U * U * T), nonnegative=True)
    recruit = cycle(rate=binding * matrix * rab * tether,
                    per_cycle=[move(1, matrix, contact), spend(1, rab), spend(1, tether)])
    detach = cycle(rate=escape * contact,
                   per_cycle=[move(1, contact, matrix), form(1, rab), form(1, tether)])
    release = cycle(rate=activity * enzyme * contact * atp,
                    per_cycle=[move(1, contact, product), form(1, tether), move(5, atp, adp)],
                    publish_extent=True)


rab, contact, product = states = tuple(cell.stock(cytosol, name, U) for name in (
    "golgi_rab1a_gtp", "gorasp1_golga2_rab1a_gtp_uso1", "five_marks_gorasp1_golga2_rab1a_gtp",
))
parts: tuple[Component, ...] = (
    MitoticRelease(matrix=matrix, rab=rab, tether=tether, contact=contact, enzyme=active,
                   product=product, atp=atp_c, adp=adp_c),
    Access(pool=contact).named("rab1a_uso1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
