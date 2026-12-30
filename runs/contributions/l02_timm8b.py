"""Q9Y5J9. Does a second small TIM cohort change S3 assembly?

PMC10398661 reports incomplete paralog complementation and altered
COX2/COX3 module levels in human cells. Test a distinct TIMM8B
role on the CuA-loaded COX2 side of the TIMM8A-assisted reaction.
Use two separate IMS complexes, each assumed 3:3 with TIMM13.
The contact, order and acceleration are hypotheses. Keep basal
and TIMM8A-only joining and do not substitute TIMM8B for TIMM8A
during carrier import. Matrix only indexes the IMS interface.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l02_timm13 import held, competent, free, second
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class TwoSidedJoining(Component):
    source = (
        "Match TIMM8A unit binding and 2 T dwell. Trial twice the "
        "singly assisted joining rate at equal occupied partners. "
        "Omit other subunit limitations as in l03_timm23_sort."
    )
    available: Stock = reads_amount(U)
    metalated: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    assembly = parameter(4 / (U * T), nonnegative=True)
    capture = cycle(rate=encounter * available * metalated,
                    per_cycle=[move(1, available, loaded), spend(1, metalated)])
    release = cycle(rate=escape * loaded,
                    per_cycle=[move(1, loaded, available), form(1, metalated)])
    pair = cycle(rate=assembly * loaded * first, per_cycle=[
        move(1, loaded, available), move(1, first, released), form(1, joined),
    ], publish_extent=True)


available = cell.stock(matrix, "ims_timm8b_timm13", U)
loaded = cell.stock(matrix, "ims_timm8b_timm13_co2_cua", U)
parts: tuple[Component, ...] = (
    Access(pool=loaded).named("timm8b_loaded_access"),
    TwoSidedJoining(available=available, metalated=competent, loaded=loaded,
                    first=held, released=free, joined=second),
)
# Compare citrin delivery and S3 across TIMM8B inputs. Using Niu
# PMID 35579278 EV2 Tab3 208000 total copies and l02_timm8a scaling,
# 208000/(3*8850000) U is a generous upper bound at 1 U citrin.
# Reserve three distinct TIMM13 per additional complex. Loaded counts
# one COX2 and two Cu. Free plus loaded TIMM8B complexes conserved.
start: dict[Stock, Quantity] = {available: 0 * U, loaded: 0 * U}

parts = (*parts, *shared_draws(available))
