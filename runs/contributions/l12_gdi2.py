"""P50395. PMID 25860027, postmitotic ciliation. DZIP1 favours
Rab8-GDP and promotes release from GDI2 at the basal body. Assume
permissive GSK3B-dependent DZIP1 activation during a G0 pulse. Keep
the PLK1-marked form out of this cohort. Resolve transient retention
of GDI2 by DZIP1 without assigning an obligatory ternary complex.

Compare Rabin8 access and satellite BBSome recruitment at fixed
DZIP1 with varying GDI2. GDP accompanies Rab8A throughout delivery.
Count extracted in Rab and GDI2 totals, occupied in GDI2 and DZIP1.
Only the existing exchange route replaces GDP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_dzip1 import adaptor
from runs.contributions.l08_rabin8 import resting
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RabExtraction(Component):
    source = __doc__
    gdi: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    extracted: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    # Unit encounter as for satellite capture, 1 T scaffold reset.
    # Assume a slower 5 T spontaneous membrane return.
    limit = parameter(2 / T, nonnegative=True)
    access = share(scaffold, capacity=limit * scaffold, grant=proportional)
    choices = share(extracted, capacity=limit * extracted, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    basal = parameter(0.2 / T, nonnegative=True)
    extract = cycle(rate=capture * membrane * gdi,
                    per_cycle=[move(1, membrane, extracted), spend(1, gdi)])
    restore = cycle(rate=basal * extracted,
                    per_cycle=[move(1, extracted, membrane), form(1, gdi)])
    displace = cycle(rate=capture * scaffold * extracted, publish_extent=True,
                     per_cycle=[move(1, extracted, membrane), move(1, scaffold, occupied)])
    recycle = cycle(rate=release * occupied,
                    per_cycle=[move(1, occupied, scaffold), form(1, gdi)])


gdi = cell.stock(cytosol, "available_gdi2", U)
extracted = cell.stock(cytosol, "gdi2_rab8a_gdp", U)
occupied = cell.stock(cytosol, "dzip1_gdi2", U)
parts: tuple[Component, ...] = (
    RabExtraction(gdi=gdi, membrane=resting, extracted=extracted, scaffold=adaptor, occupied=occupied),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (gdi, extracted, occupied)}
