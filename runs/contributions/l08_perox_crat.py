"""Connect ACAA1 to acetylcarnitine export via peroxisomal CRAT.

Starting without a local carnitine seed compare continued ACAA1 cleavage
and CROT use at matched cytosolic carnitine. One acetyl group leaves
per net exchange. Count local CoA across free and acylated pools.
Both free and esterified carnitine count toward total carnitine.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l03_bbox1 import carnitine
from runs.contributions.l05_catalase import peroxisome
from runs.contributions.l07_crat import CarnitineBuffer
from runs.contributions.l08_acot4 import acetyl, coa
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_crot import carnitine as local
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PeroxisomalBuffer(CarnitineBuffer):
    source = (
        "P43155 peroxisomal form, PMC7829553. Borrow matrix CRAT "
        "symmetric dilute coefficients 1/(U² T) for acetyl transfer. "
        "Separate optional mature isoform with import implicit."
    )


class FreeCarnitinePassage(Component):
    source = (
        "Human-GEM MAR03026 reversible free carnitine passage. PMC7829553 "
        "leaves the molecular identity uncertain in human peroxisomes. "
        "Use effective symmetric permeability for equal volumes. Borrow "
        "l12_agxt alanine exchange 0.1/T with membrane area and all "
        "transport sites implicit. Do not relocate surface OCTN2."
    )
    cytosolic: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    permeability = parameter(0.1 / T, nonnegative=True)
    enter = flow(source=cytosolic, target=lumen, rate=permeability * cytosolic, publish_total=True)
    leave = flow(source=lumen, target=cytosolic, rate=permeability * lumen, publish_total=True)


class EsterReturn(Component):
    source = (
        "Human-GEM MAR03029 reversible 1:1 bookkeeping. PMC7829553 "
        "summarizes ATP-independent mammalian peroxisomal export. "
        "Assume paired trips, molecular carrier and obligatory coupling "
        "unknown. Fixed membrane area and permeability absorbed in "
        "symmetric 1/(U T) coefficients matching transfer at unit loads."
    )
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    free_in: Stock = reads_amount(U)
    free_out: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    export = cycle(rate=activity * inside * free_out,
                   per_cycle=[move(1, inside, outside), move(1, free_out, free_in)], publish_extent=True)
    reentry = cycle(rate=activity * outside * free_in,
                    per_cycle=[move(1, outside, inside), move(1, free_in, free_out)], publish_extent=True)


active = cell.stock(peroxisome, "active_crat", U)
ester = cell.stock(peroxisome, "acetylcarnitine", U)
cyt = cell.stock(cytosol, "acetylcarnitine", U)
parts: tuple[Component, ...] = (
    PeroxisomalBuffer(enzyme=active, donor=acetyl, carnitine=local, ester=ester, free=coa),
    FreeCarnitinePassage(cytosolic=carnitine, lumen=local),
    EsterReturn(inside=ester, outside=cyt, free_in=local, free_out=carnitine).named("perox_crat_esterreturn"),
    Access(pool=coa).named("peroxisomal_coa_access"),
    Access(pool=local).named("peroxisomal_carnitine_access"),
    Access(pool=ester).named("peroxisomal_acetylcarnitine_access"),
    synthesis(active, 0 * U / T, source="Optional peroxisomal CRAT pulse only."),
    degradation(active, 0.05 / T, source="Assume CROT mean lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, ester: 0 * U, cyt: 0 * U}
