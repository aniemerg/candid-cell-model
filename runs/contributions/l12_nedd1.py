"""R-HSA-380283. PMC2063671 supports NEDD1-dependent centrosome
recruitment of gamma-TuRC. PMC11580850 resolves tetrameric NEDD1
on human rings with and without CDK5RAP2. Select an additional,
basally competent population without CDK5RAP2 or NME7 for this
pulse. Competition reflects finite ring supply, not binding-site
exclusion. Assume centrosome targeting already achieved.

At matched gamma supply vary NEDD1 monomers and compare LRRK1-route
occupancy and soluble tubulin available to IFT74. Add four NEDD1
per tetramer and per occupied ring and fourteen gamma equivalents
per occupied ring. Only alpha-beta dimers enter the polymer.
"""
from cellmodel import Component, Flow, control, reads_flow, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_nme7 import RingActivation
from runs.contributions.l05_brsk1 import gamma
from runs.contributions.l06_ift74 import soluble, polymer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NeddAssembly(Component):
    source = (
        "Assume rapid local assembly with other partners permissive. "
        "Use 1 T effective monomer depletion into complete sets "
        "during a finite pulse. Continuous equivalents, no partials."
    )
    free: Stock = reads_amount(U)
    tetramer: Stock = reads_amount(U)
    packing = parameter(0.25 / T, nonnegative=True)
    organize = cycle(rate=packing * free, per_cycle=[spend(4, free), form(1, tetramer)])


class NeddRecruitment(RingActivation):
    source = (
        "Borrow 14 gamma per ring, 1/(U T) capture, 2 T dwell and "
        "unit relative growth from l12_lrrk1. No NEDD1 catalysis."
    )


free, tetramer, recruited = stocks = tuple(
    cell.stock(cytosol, name, U) for name in
    ("centrosomal_nedd1", "nedd1_tetramer", "nedd1_gamma_turc")
)


class CentrosomalRestraint(Component):
    source = (
        "PMID 32402286, CCDC57 depletion in human cells increased "
        "centrosomal microtubule regrowth without increasing local "
        "gamma-tubulin. Test suppression of effective nucleation on "
        "the basal NEDD1 cohort alone. Assume half output at 1 U local "
        "CCDC57 and no change in occupied ring number or direct binding."
    )
    local: Stock = reads_amount(U)
    growth: Flow = reads_flow(U / T)
    half = parameter(1 * U, within=(0.001, 1000))
    restrain = control(target=growth, replace=growth.baseline * half / (half + local))


# Compare soluble dimers available for IFT74 with equal recruited rings.
# Closed pulse of prepositioned scaffold before centrosome remodeling.
local = cell.stock(cytosol, "centrosomal_ccdc57", U)
route = NeddRecruitment(enzyme=tetramer, gamma=gamma, occupied=recruited,
                        dimers=soluble, lattice=polymer, gain=1)
parts: tuple[Component, ...] = (
    NeddAssembly(free=free, tetramer=tetramer),
    route,
    CentrosomalRestraint(local=local, growth=route.grow),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*stocks, local)}
