"""P50281 PMID 8015608 and PMC2683068. Use a surface MMP14 dimer
as the adjacent active-site pair. One inhibited protomer presents
pro-MMP2 via TIMP2 to the other. Two inhibitors block activation.
Retain intermediate MMP2 on the pair after first peptide release.
Assume either occupied site excludes intact collagen from this dimer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_mmp14 import dimer
from runs.contributions.l02_mmp15 import precursor, first
from runs.contributions.l02_timp2 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SurfaceGelatinaseActivation(Component):
    source = (
        "Assume equivalent independent sites with 1/(U T) capture "
        "and 0.1/T escape per site before substrate docking. Assume "
        "committed cleavage at 1/T, with no third site available during "
        "processing. Use a 3/T ceiling for overlapping unit demands."
    )
    enzyme: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    free_access = share(inhibitor, capacity=limit * inhibitor, grant=proportional)
    single_access = share(one, capacity=limit * one, grant=proportional)
    cargo_access = share(substrate, capacity=limit * substrate, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    docking = parameter(1 / (U * T), nonnegative=True)
    cleavage = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=2 * capture * enzyme * inhibitor,
                 per_cycle=[move(1, enzyme, one), spend(1, inhibitor)])
    release = cycle(rate=off * one, per_cycle=[move(1, one, enzyme), form(1, inhibitor)])
    saturate = cycle(rate=capture * one * inhibitor,
                     per_cycle=[move(1, one, two), spend(1, inhibitor)])
    reopen = cycle(rate=2 * off * two, per_cycle=[move(1, two, one), form(1, inhibitor)])
    present = cycle(rate=docking * one * substrate,
                    per_cycle=[move(1, one, held), spend(1, substrate)])
    process = cycle(rate=cleavage * held,
                    per_cycle=[move(1, held, product), form(1, peptide)], publish_extent=True)


one, two, held, retained = states = tuple(
    cell.stock(cytosol, "surface_mmp14_pair_" + name, U)
    for name in ("one_timp2", "two_timp2", "timp2_pro_mmp2", "timp2_intermediate_mmp2")
)
parts: tuple[Component, ...] = (
    SurfaceGelatinaseActivation(enzyme=dimer, inhibitor=free, one=one, two=two, substrate=precursor,
                                held=held, product=retained, peptide=first),
)
# Compare MMP2 arrival and collagen cleavage over TIMP2 inputs.
# Count two MMP14 per state, one TIMP2 per one, held or retained and two
# per saturated dimer. Held and retained each carry one MMP2 chain.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
