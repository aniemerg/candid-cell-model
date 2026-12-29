"""Q9UNX9 RHEA:29463. Human retinal Kir2.4 in oocytes
(PMID 10942728) gave larger inwardly rectifying currents with
extracellular alkalinization. Model reversible inhibition by external
protons. These buffered equivalents cannot establish absolute pH.

At fixed total channel and K compare inward flux after bath K loading
as MCT1 removes external protons. Uptake competes with the Na/K pump.
One K moves per transfer and no protons cross via this channel.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_kir21 import Kir21, potassium_in, potassium_out, spermine, spermidine
from runs.contributions.l10_mct1 import h_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RetinalKir(Kir21):
    source = (
        "Borrow zero-voltage Kir2.1 permeability and polyamine block. "
        "Assume a 1 U proton midpoint with a 1 T inhibited dwell, "
        "negligible proton sequestration and stable surface tetramers."
    )
    protons: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    suppress = flow(source=Kir21.channels, target=inhibited, rate=binding * Kir21.channels * protons)
    recover = flow(source=inhibited, target=Kir21.channels, rate=release * inhibited)


active = cell.stock(cytosol, "retinal_kir24", U)
inhibited = cell.stock(cytosol, "retinal_kir24_inhibited", U)
route = RetinalKir(channels=active, inhibited=inhibited, inside=potassium_in, outside=potassium_out,
                   spm=spermine, spd=spermidine, protons=h_out)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {active: 0 * U, inhibited: 0 * U}
