"""Compare proCTSC docking after an ENSA pulse during mitotic exit.
Count one GRASP65 and GM130 per blocked matrix and a single phosphate
per marked tail. Previously docked carriers can complete delivery.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_ccnb2 import active, bare, marked, atp_c, adp_c, GolgiTailMark
from runs.contributions.l04_phax import pp2a
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_proctsc_tether import matrix
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MatrixMark(GolgiTailMark):
    source = (
        "R-HSA-2314569 PMID 10769027 mitotic GM130 pS25 inhibits "
        "p115 contact. Assume unloaded GRASP65-bound GM130 exposes "
        "S25 to Golgi B2-CDK1 at l01_ccnb2 isolated tail rate. "
        "Hold matrix together while marked. This single-site route "
        "precedes USO1 contact, distinct from Rab1A multi-site release."
    )


class TailReset(Component):
    source = (
        "PMID 10769027 B-alpha PP2A dephosphorylates mitotic GM130. "
        "Use accessible B55 as alpha, assume rapid Golgi sampling "
        "and shared 1 U effective Km across both substrates with "
        "1/T limiting turnover. Water buffered."
    )
    enzyme: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activity = parameter(1 / T, nonnegative=True)
    _rate = activity * enzyme / (blocked + occupied + 1 * U)
    restore = cycle(rate=_rate * blocked, per_cycle=[move(1, blocked, available), form(1, phosphate)],
                    publish_extent=True)
    reset = cycle(rate=_rate * occupied, per_cycle=[move(1, occupied, exposed), form(1, phosphate)])


blocked = cell.stock(cytosol, "grasp65_gm130_ps25", U)
parts: tuple[Component, ...] = (
    MatrixMark(kinase=active, free=matrix, marked=blocked, atp=atp_c, adp=adp_c),
    TailReset(enzyme=pp2a, blocked=blocked, available=matrix, occupied=marked,
              exposed=bare, phosphate=phosphate_c),
)
start: dict[Stock, Quantity] = {blocked: 0 * U}
