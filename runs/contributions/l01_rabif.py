"""RABIF protection of a nucleotide-free RAB8A input.

PMID 16541104 reports a long-lived nucleotide-free Rab8:MSS4
complex and slow nucleotide rebinding. PMC5625932 reports decreased
Rab8a abundance without RABIF. Select holdase activity on supplied
apo equivalents. Assume prenylation and targeting permissive with
no new lipid synthesis, and GDP as the first nucleotide. Leave
productive activation to Rabin8. No GTP exchange activity assigned.

Compare GDI2 capture and PKD2 delivery across RABIF inputs at fixed
apo supply. Count free and held precursors, cumulative unprotected
loss and all downstream Rab forms. One GDP remains on delivered Rab.
Hepatocyte whole-protein lifetimes cannot set apo loss rates.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_rabin8 import resting, gdp
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Holdase(Component):
    source = (
        "Assume one RABIF per precursor, 1 T capture at unit partner "
        "and slower 4 T maturation at unit GDP. Holdase returns intact."
    )
    factor: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    maturation = parameter(0.25 / (U * T), nonnegative=True)
    protect = cycle(rate=capture * factor * apo, per_cycle=[move(1, apo, bound), spend(1, factor)])
    deliver = cycle(rate=maturation * nucleotide * bound,
                    per_cycle=[move(1, bound, ready), spend(1, nucleotide), form(1, factor)],
                    publish_extent=True)


factor = cell.stock(cytosol, "mobile_rabif", U)
apo = cell.stock(cytosol, "nucleotide_free_rab8a", U)
bound = cell.stock(cytosol, "rabif_apo_rab8a", U)
parts: tuple[Component, ...] = (
    Holdase(factor=factor, apo=apo, bound=bound, nucleotide=gdp, ready=resting),
    Access(pool=apo).named("apo_rab8a_access"),
    synthesis(apo, 0 * U / T, source="Optional new Rab8A input."),
    degradation(apo, 0.5 / T, source="Assume 2 T lifetime of the exposed apo chain."),
)
start: dict[Stock, Quantity] = {factor: 0 * U, apo: 0 * U, bound: 0 * U}
