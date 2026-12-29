"""At equal GAPVD1 and PP2A compare early patch arrival and GTP
draw with SGSM3 and Rabex5. Count primed in patch and Rab totals.
Unprimed retains membrane only. Do not release AP2 twice.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_rab5c import inactive, inactive_b, primed, primed_b, gtp, gdp, phosphate_c
from runs.contributions.l11_tbc1d3 import gef
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PatchReset(Component):
    source = (
        "Q96HU1 PMID 16086013 RabGAP-5 reduces endosomal EEA1 and "
        "impairs endocytic traffic. Test pre-fusion reset of RAB5B/C "
        "with equal assumed 1 U competition constants, 1/T per GAP. "
        "Hydrolysis leaves GDP on released Rab, water buffered. Assume "
        "Rabex5 can restore either isoform on the same bare patch at "
        "unit-input 1/T as for GAPVD1 exchange after AP2 removal."
    )
    gap: Stock = reads_amount(U)
    exchange: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    b: Stock = reads_amount(U)
    c: Stock = reads_amount(U)
    off_b: Stock = reads_amount(U)
    off_c: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    loading = parameter(1 / (U * U * U * T), nonnegative=True)
    _scale = turnover * gap / (1 * U + b + c)
    reset_b = cycle(rate=_scale * b, per_cycle=[move(1, b, bare), form(1, off_b), form(1, pi)],
                    publish_extent=True)
    reset_c = cycle(rate=_scale * c, per_cycle=[move(1, c, bare), form(1, off_c), form(1, pi)],
                    publish_extent=True)
    reload_b = cycle(rate=loading * exchange * bare * off_b * donor,
                     per_cycle=[move(1, bare, b), spend(1, off_b), move(1, donor, displaced)])
    reload_c = cycle(rate=loading * exchange * bare * off_c * donor,
                     per_cycle=[move(1, bare, c), spend(1, off_c), move(1, donor, displaced)])


gap = cell.stock(cytosol, "endosomal_sgsm3", U)
bare = cell.stock(cytosol, "uncoated_rab5_depleted_patch", U)
parts: tuple[Component, ...] = (
    PatchReset(gap=gap, exchange=gef, bare=bare, b=primed_b, c=primed, off_b=inactive_b,
               off_c=inactive, pi=phosphate_c, donor=gtp, displaced=gdp),
    *(Access(pool=s).named("sgsm3_access_" + name) for s, name in (
        (primed_b, "gtp_b"), (primed, "gtp_c"), (inactive_b, "gdp_b"),
        (inactive, "gdp_c"), (bare, "patch"))),
    synthesis(gap, 0 * U / T, source="Optional membrane-accessible SGSM3 pulse."),
    degradation(gap, 0.1 / T, source="Borrow Rabex5 10 T lifetime."),
)
start: dict[Stock, Quantity] = {gap: 0 * U, bare: 0 * U}
