"""Compare monomer recovery and CapG access at fixed CapZ.

A CapZ cap already holds one polymer unit. Uncapping restores
that unit intact. Subsequent depolymerization at accessible ends
moves one existing polymer unit back to the common monomer pool.
No extra vacancy is created. Keep the ACTB nucleotide buffer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.destinations import filament
from runs.contributions.l01_capza1 import cap, dimer
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_capg import vacant
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TwinfilinPulse(Component):
    source = (
        "PMID 33571120 twinfilin:actin:CP structure and PMID 39071257 "
        "mouse and yeast single-molecule assays show brief encounters "
        "and one or two actins lost per depolymerizing event. Transfer "
        "lower count to human TWF1 on aged ends. Assume rapid reuse, "
        "0.25/(U T) extra uncapping to double basal escape at unit "
        "factor and 0.6/(U² T) loss matching CapG growth scale. No "
        "formin synergy or conversion of seconds or liver totals."
    )
    factor: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    capping: Stock = reads_amount(U)
    end: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    off = parameter(0.25 / (U * T), nonnegative=True)
    loss = parameter(0.6 / (U * U * T), nonnegative=True)
    uncap = cycle(rate=off * factor * capped,
                  per_cycle=[move(1, capped, end), form(1, capping), form(1, polymer)],
                  publish_extent=True)
    shorten = cycle(rate=loss * factor * end * polymer,
                    per_cycle=[move(1, polymer, monomer)], publish_extent=True)


factor = cell.stock(cytosol, "available_twf1", U)
parts: tuple[Component, ...] = (
    TwinfilinPulse(factor=factor, capped=cap, capping=dimer, end=vacant,
                   polymer=filament, monomer=actb_protein),
    Access(pool=cap).named("capz_terminal_access"),
    synthesis(factor, 0 * U / T, source="Optional active twinfilin cohort."),
    degradation(factor, 0.05 / T, source="Assume 20 T lifetime over multiple cap exchanges."),
)
start: dict[Stock, Quantity] = {factor: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_twf1 = measured_lifetime("TWF1", factor)
parts = life_twf1.renew(parts)
start.update(life_twf1.start)
