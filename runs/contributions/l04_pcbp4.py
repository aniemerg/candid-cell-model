"""P57723, PMID 20817677. Human cell data support PCBP4
association with the CDKN1A 3' UTR and shorter message lifetime.
Transfer the direction only to the supplied myogenic cohort when
cytosolic PCBP4 is present. Muscle-specific effect unknown.
Assume reversible occupancy and buffered decay machinery, with
unchanged CELF1 initiation until inactivation. Track only one
effective site. Count template, bound and inactive in the RNA
total and free plus bound PCBP4. Compare the duration of template
availability to CELF1 at matched initial total RNA.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_fxr1_dimer import p21, inactive
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Pcbp4Occupancy(Component):
    source = "Assume unit-factor capture in 1 T, 2 T residence and FXR1-scale 0.25/T bound loss."
    factor: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    retired: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(0.25 / T, nonnegative=True)
    bind = cycle(rate=binding * factor * rna,
                 per_cycle=[move(1, rna, held), spend(1, factor)])
    detach = cycle(rate=release * held,
                   per_cycle=[move(1, held, rna), form(1, factor)])
    retire = cycle(rate=turnover * held,
                   per_cycle=[move(1, held, retired), form(1, factor)], publish_extent=True)


free = cell.stock(cytosol, "available_pcbp4", U)
held = cell.stock(cytosol, "pcbp4_cdkn1a_rna", U)
busy = cell.stock(cytosol, "pcbp4_p21_ribosomes", U)
parts: tuple[Component, ...] = (
    Access(pool=p21.template).named("cdkn1a_template_access"),
    Access(pool=held).named("pcbp4_template_access"),
    Pcbp4Occupancy(factor=free, rna=p21.template, held=held, retired=inactive),
    p21.CelfInitiation(template=held, complexed=p21.regulator.bound, factor=p21.regulator.phospho,
                       used=p21.spent, ribosome=p21.tr.free, busy=busy,
                       product=p21.client).named("pcbp4_bound_initiation"),
)
start: dict[Stock, Quantity] = {busy: 0 * U, free: 0 * U, held: 0 * U}

