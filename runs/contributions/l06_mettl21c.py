"""Muscle scenario with an additional soluble AARS1 pulse.
Compare transient loss of availability to alanine charging and SAM
use. Count input chains across available, bound and released forms.
After release pool both forms into the existing active AARS1 stock,
with no assumed catalytic advantage or second methylation opportunity.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l06_aars1 import active
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class MuscleAarsMark(Component):
    source = (
        "Q5VZV1 PMID 32611769 direct AARS1 Lys943 methylation in vitro "
        "without ATP or tRNA, and muscle observations. Resolve only "
        "the first transfer RHEA:51736. Assume fast nucleocytosolic "
        "SAM exchange, one accessible site per chain, 1 T unit-input "
        "capture, release into bulk charging in 1 T, 2 T escape and "
        "1 T transfer at unit donor. No obligatory modification."
    )
    enzyme: Stock = reads_amount(U)
    pulse: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    bulk: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    bind = parameter(1 / (U*T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U*T), nonnegative=True)
    mixing = parameter(1 / T, nonnegative=True)
    enter = flow(source=pulse, target=bulk, rate=mixing * pulse)
    dock = cycle(rate=bind * enzyme * pulse, per_cycle=[move(1, pulse, bound), spend(1, enzyme)])
    escape = cycle(rate=off * bound, per_cycle=[move(1, bound, pulse), form(1, enzyme)])
    mark = cycle(rate=transfer * bound * donor,
                 per_cycle=[move(1, bound, bulk), form(1, enzyme), move(1, donor, product)], publish_extent=True)


enzyme, pulse, bound = (cell.stock(cytosol, name, U) for name in
                        ("active_mettl21c", "muscle_aars1_input", "mettl21c_aars1"))
parts: tuple[Component, ...] = (
    Access(pool=enzyme).named("mettl21c_access"),
    Access(pool=pulse).named("muscle_aars1_access"),
    Access(pool=bound).named("mettl21c_aars1_access"),
    synthesis(enzyme, 0 * U/T, source="Optional muscle METTL21C supply."),
    degradation(enzyme, 0.05/T, source="Borrow AARS1 free lifetime of 20 T."),
    MuscleAarsMark(enzyme=enzyme, pulse=pulse, bound=bound, bulk=active, donor=sam, product=sah),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (enzyme, pulse, bound)}
