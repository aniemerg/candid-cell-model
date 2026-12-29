"""P51884 PMID 10892350 recombinant binding competition places
lumican and fibromodulin on a shared type I region, favoring FMOD.
PMC4825002 supports FMOD interaction with LOX and enhanced activity.
Apply to an optional corneal matrix cohort. Assume one accessible
region per collagen unit. Compare l02_aldol condensation at matched
LOX, oxygen and FMOD across lumican pulses. Count each occupied
site as one intact collagen until oxidation releases FMOD.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l02_loxl4 import collagen, oxygen, peroxide, ammonium, aldehyde
from runs.contributions.l09_bmp1 import oxidase
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class StromalContact(ProteoglycanRetention):
    source = (
        "Borrow biglycan 1/(U T) encounters. Assume 4 T FMOD and "
        "2 T lumican residence to represent affinity rank only."
    )


class DirectedOxidation(Component):
    source = (
        "Pool LOX docking and oxidation. Assume twofold basal LOX "
        "hazard at 1 U external oxygen. Use LOXL4 extracellular "
        "byproduct convention, buffered water and copper-loaded LOX."
    )
    enzyme: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    oxidant: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    turnover = parameter(2 / (U * U * T), nonnegative=True)
    oxidize = cycle(rate=turnover * enzyme * site * gas,
                    per_cycle=[move(1, site, product), form(1, cofactor),
                               move(1, gas, oxidant), form(1, nitrogen)], publish_extent=True)


lum, fmod, masked, directed = states = tuple(cell.stock(cytosol, name, U) for name in (
    "matrix_lumican", "matrix_fibromodulin", "lumican_collagen_i", "fibromodulin_collagen_i",
))
parts: tuple[Component, ...] = (
    StromalContact(core=lum, partner=collagen, bound=masked, off=0.5 / T).named("lumican_binding"),
    StromalContact(core=fmod, partner=collagen, bound=directed).named("fmod_binding"),
    Access(pool=directed).named("fmod_collagen_access"),
    DirectedOxidation(enzyme=oxidase, site=directed, cofactor=fmod, product=aldehyde,
                      gas=oxygen, oxidant=peroxide, nitrogen=ammonium),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
