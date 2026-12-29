"""Optional transportin branch during postmitotic pore reformation.

R-HSA-9615945, Lau et al. 2009, human recombinant proteins and Xenopus
extracts. Choose TNPO1 as the receptor and assume its recycled form
joins the mobile TNPO1 stock. No simultaneous ciliary cargo required.
At equal prebound pulses vary local Ran-GTP and track free Y complexes
and subsequent TNPO1 recovery. Keep cytosolic Ran-GTP distinct from
the nuclear XPOT supply while sharing cytosolic Ran-GDP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_ran_fusion import gap, ran
from runs.contributions.l08_tnpo1 import tnpo1
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RanDisplacement(Component):
    source = (
        "One receptor per Y complex. Borrow l08_tnpo1 association "
        "scale. doi:10.1016/S0014-5793(97)01467-1 supports RanBP1-assisted "
        "receptor disassembly. Assume excess RanBP1, buffered water and "
        "rapid access to the existing SUMO-RanGAP1 cohort near the "
        "envelope, with 1 T hydrolysis at unit active dimer."
    )
    masked: Stock = reads_amount(U)
    accessible: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    reset = parameter(1 / (U * T), nonnegative=True)
    unmask = cycle(
        rate=binding * masked * gtp,
        per_cycle=[move(1, masked, accessible), move(1, gtp, complexed)], publish_extent=True,
    )
    recycle = cycle(
        rate=reset * gap * complexed,
        per_cycle=[spend(1, complexed), form(1, receptor), form(1, gdp), form(1, pi)],
        publish_extent=True,
    )


masked = cell.stock(cytosol, "tnpo1_nup107_160", U)
accessible = cell.stock(cytosol, "free_nup107_160", U)
gtp = cell.stock(cytosol, "ran_gtp", U)
complexed = cell.stock(cytosol, "tnpo1_ran_gtp", U)
route = RanDisplacement(masked=masked, accessible=accessible, gtp=gtp, complexed=complexed,
                        receptor=tnpo1, gap=gap, gdp=ran, pi=phosphate_c)
parts: tuple[Component, ...] = (route,)
# Sum masked and accessible for Y, masked and complexed with free TNPO1
# for receptor, and complexed with free Ran states for Ran.
start: dict[Stock, Quantity] = {s: 0 * U for s in (masked, accessible, gtp, complexed)}
