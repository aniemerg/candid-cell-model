"""PMID 21148482 distinguishes direct inhibition of FMNL1 severing
by SRGAP2 from Rac GAP activity. Select a short interval on long
filaments with a sparse finite cohort of accessible intersubunit
bonds. Supply fewer opportunities than polymer equivalents. The
bonds count topology only, with no additional ACTB mass.

At fixed recruited FMNL1 vary SRGAP2. Compare CapG and tropomodulin
capture with and without pre-end inhibition. One cut creates one
end of each polarity without changing polymer or nucleotide. Treat
both ends as immediately accessible with decoration permissive.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_srgap2 import RacGapDock, gap, fm
from runs.contributions.l01_tmod2 import opportunities
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SideInhibition(RacGapDock):
    source = (
        "Assume FH1 capture before end engagement with 1/(U T) "
        "association and 2 T residence. Inhibited holds one SRGAP2, "
        "one FMNL1 dimer and RAC1-GTP. Restrict hydrolysis to the "
        "existing cargo-loaded branch to isolate direct inhibition."
    )


class ForminCut(Component):
    source = (
        "Only unoccupied Rac-recruited formin cuts. Assume a quarter "
        "of unit end encounter speed and 1 U polymer half-access."
    )
    enzyme: Stock = reads_amount(U)
    bonds: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    barbed: Stock = reads_amount(U)
    pointed: Stock = reads_amount(U)
    severing = parameter(0.25 / (U * T), nonnegative=True)
    cut = cycle(rate=severing * enzyme * bonds * polymer / (1 * U + polymer),
                per_cycle=[spend(1, bonds), form(1, barbed), form(1, pointed)], publish_extent=True)


bonds = cell.stock(cytosol, "fmnl1_accessible_actb_bonds", U)
inhibited = cell.stock(cytosol, "srgap2_rac1_fmnl1_off_end", U)
parts: tuple[Component, ...] = (
    SideInhibition(receptor=gap, sites=fm.recruited, occupied=inhibited),
    ForminCut(enzyme=fm.recruited, bonds=bonds, polymer=fm.ends.filament,
              barbed=fm.ends.vacant, pointed=opportunities),
)
start: dict[Stock, Quantity] = {bonds: 0 * U, inhibited: 0 * U}
