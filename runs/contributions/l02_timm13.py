"""Q9Y5L4 PMC10398661 human cell proteomics implicate Tim8a and
Tim13 in S3 formation. Model reversible auxiliary occupancy on a
COX1 module before COX2 addition. This order and specific intermediate
are assumptions, not a resolved direct binding interface. Use the
existing TIMM8A:TIMM13 cohort only. No Tim8b interchangeability assumed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_timm8a import free
from runs.contributions.l03_timm23_sort import first, competent, second
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class S3Assistance(Component):
    source = (
        "Use one IMS chaperone complex per module. Assume unit capture "
        "at unit partner, 2 T escape and twice the basal COX2 joining "
        "coefficient. Keep basal assembly for free modules. Allow two "
        "reference demands plus escape at 3/T."
    )
    helper: Stock = reads_amount(U)
    module: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    co2: Stock = reads_amount(U)
    s3: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    early_access = share(module, capacity=limit * module, grant=proportional)
    bound_access = share(held, capacity=limit * held, grant=proportional)
    partner_access = share(co2, capacity=limit * co2, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    join = parameter(2 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * module * helper,
                 per_cycle=[move(1, module, held), spend(1, helper)])
    detach = cycle(rate=off * held, per_cycle=[move(1, held, module), form(1, helper)])
    recruit = cycle(rate=join * held * co2,
                    per_cycle=[move(1, held, s3), spend(1, co2), form(1, helper)], publish_extent=True)


held = cell.stock(matrix, "ims_timm8a_timm13_co1_module", U)
parts: tuple[Component, ...] = (
    S3Assistance(helper=free, module=first, held=held, co2=competent, s3=second),
)
# Vary CuA loading and compare citrin import. Include held in COX1
# and COX4 totals and count three TIMM13 per occupied complex.
start: dict[Stock, Quantity] = {held: 0 * U}
