"""P62081 and Q96P70, PMID 11823430. Permeabilized cell assays
support S7 import by importin 9. Resolve one carrier per chain,
using RPL18A encounter, abort and Ran-dependent delivery scales.
Lump nucleolar arrival into nuclear release. Start from a finite
cytosolic S7 pulse. Leave other S7 supply and tagging to l06_rps7.

At fixed S7 vary IPO9 and compare eS27 precursor production and
MDM2 occupancy. Count loaded in both S7 and IPO9, returning in
both IPO9 and Ran. Every completed receptor return releases one
phosphate. Only free IPO9 undergoes background turnover.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l05_xpot as x
from runs.contributions.l06_rpl18a import DirectRibosomalImport
from runs.contributions.l06_rps7 import free as delivered
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class S7Import(DirectRibosomalImport):
    source = __doc__


class Ipo9Return(Component):
    source = (
        "Borrow XPOT 0.05/T basal and 1/(U T) RanGAP assistance. "
        "Pool fast passage and cytosolic hydrolysis with buffered water."
    )
    returning: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    basal = parameter(0.05 / T, nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    release = cycle(rate=(basal + hydrolysis * gap) * returning,
                    per_cycle=[spend(1, returning), form(1, carrier), form(1, gdp), form(1, pi)],
                    publish_extent=True)


cargo = cell.stock(cytosol, "free_rps7", U)
carrier = cell.stock(cytosol, "free_ipo9", U)
loaded = cell.stock(cytosol, "ipo9_rps7", U)
returning = cell.stock(nucleus, "ipo9_ran_gtp", U)
parts: tuple[Component, ...] = (
    S7Import(cargo=cargo, carrier=carrier, bound=loaded, ran=x.ran_gtp,
             returning=returning, delivered=delivered),
    Ipo9Return(returning=returning, carrier=carrier, gap=x.gap, gdp=x.ran_gdp, pi=x.phosphate_c),
    Access(pool=carrier).named("ipo9_access"),
    synthesis(carrier, 0.025 * U / T, source="Maintain 0.25 U idle IPO9 by assumption."),
    degradation(carrier, 0.1 / T, source="Assume 10 T free carrier lifetime."),
)
start: dict[Stock, Quantity] = {cargo: 0 * U, loaded: 0 * U, carrier: 0.25 * U, returning: 0 * U}
