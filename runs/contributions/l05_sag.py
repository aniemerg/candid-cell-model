"""P10523 SAG. Arrestin-1 is stored as dimers and returns after quench.

l06_grk1 already recruits rod arrestin to triply phosphorylated
metarhodopsin, which ends transducin activation by that pigment (the
complex is resolved in PMID 26200343). There the capture was final and
all free arrestin was binding-competent. Two supported steps are added.

Release: the complex ends when the pigment decays and retinal leaves.
Arrestin returns to the free pool and the pigment joins the inactive
triply marked pool of l06_grk1 with its phosphates. Bound arrestin
slows that decay (Sommer, Smith and Farrens 2005, J Biol Chem
280:6861, purified rhodopsin), taken here as half the l03_rho rate.

Storage: visual arrestin-1 self-associates and only the monomer binds
rhodopsin (Hanson et al. 2007, EMBO J 26:1726; Kim et al. 2011,
Biochemistry 50:2235 for the human protein, where dimers dominate and
tetramers are weak). Read rod_arrestin as free monomer and count two
per dimer. Tetramers are left out.

Recruited: phosphorylated metarhodopsin, by monomer only. Released:
arrestin and decayed pigment. Second step affected: the monomer left
for the next quench, and through it the transducin exchange that
marked pigment still drives in l06_grk1. Optional rod cohort, empty by
default. Compare transducin exchange at equal arrestin input with
pairing on and off. Illustrative, untested.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_rho import cilium
from runs.contributions.l06_grk1 import arrestin, held, retired
from runs.nuclear_inventory import cell


class ArrestinCycle(Component):
    source = (
        "P10523 GO:0001664. No constant is converted from the "
        "self-association measurements. Assumed: dimer Kd 0.1 U, so "
        "at 1 U total about one fifth is monomer, reflecting rod "
        "arrestin far above its dimer Kd. 5/(U T) pairing and 2 T "
        "dimer lifetime. Release at 0.5/T, half the 1/T pigment decay "
        "of l03_rho. Phosphates stay on the released pigment as in "
        "l06_grk1. Dephosphorylation and regeneration are outside."
    )
    monomer: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    complex_: Stock = reads_amount(U)
    decayed: Stock = reads_amount(U)
    pairing = parameter(5 / (U * T), nonnegative=True)
    splitting = parameter(0.5 / T, nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    # Extent counts dimers. Two monomers per dimer in both directions.
    store = cycle(rate=pairing * monomer * monomer,
                  per_cycle=[spend(2, monomer), form(1, dimer)])
    draw = cycle(rate=splitting * dimer,
                 per_cycle=[spend(1, dimer), form(2, monomer)])
    free = cycle(rate=release * complex_,
                 per_cycle=[move(1, complex_, decayed), form(1, monomer)], publish_extent=True)


dimer = cell.stock(cilium, "rod_arrestin_dimer", U)
route = ArrestinCycle(
    monomer=arrestin, dimer=dimer, complex_=held, decayed=retired[2],
).named("l05b_sag_arrestin_cycle")
parts: tuple[Component, ...] = (route,)
# Total arrestin is monomer plus held plus twice the dimer.
start: dict[Stock, Quantity] = {dimer: 0 * U}
