"""R-HSA-2002460. Transient type X chain handling by PDI.

PMID 9560306 distinguishes thiol-independent interaction with type
X collagen from disulfide exchange. Follow free P4HB here, separate
from beta subunits already allocated to P4H tetramers. Supply a
selected hydroxylated chain pulse before triple-helix completion.
Each set of three exposes one representative Hyl for the existing
type X glycan cohort. Retain spontaneous assembly alongside assisted
assembly without assuming an absolute chaperone requirement.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l02_col10_glycan import site
from runs.contributions.l02_ero1b import reduced, oxidized
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PdiChainEncounter(Component):
    source = (
        "One chain temporarily reserves one free PDI equivalent at "
        "either tracked redox state. Assume equal 1 T unit encounter "
        "and release times. No redox exchange or loss while occupied. "
        "Allow two unit demands including ERO1B cycle access."
    )
    enzyme: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(enzyme, capacity=limit * enzyme, grant=proportional)
    bind = cycle(rate=capture * enzyme * chain,
                 per_cycle=[move(1, chain, held), spend(1, enzyme)])
    assist = cycle(rate=release * held, per_cycle=[move(1, held, ready), form(1, enzyme)],
                   publish_extent=True)


class TypeXChainSet(Component):
    source = (
        "Allow spontaneous maturation in 2 T as for type I folding "
        "escape. Count trimer equivalents before terminal folding. "
        "Match type I chain set formation of 1 U/T at 3 U total input."
    )
    chain: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    cohort: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    spontaneous = parameter(0.5 / T, nonnegative=True)
    association = parameter((1 / 27) / (U * U * T), nonnegative=True)
    access = share(chain, capacity=limit * chain, grant=proportional)
    bypass = cycle(rate=spontaneous * chain, per_cycle=[move(1, chain, ready)])
    group = cycle(rate=association * ready * ready * ready,
                  per_cycle=[spend(3, ready), form(1, cohort)], publish_extent=True)


chain, red, ox, ready = states = tuple(
    cell.stock(cytosol, "er_col10a1_" + label, U)
    for label in ("chain", "reduced_pdi_bound", "oxidized_pdi_bound", "chain_ready")
)
parts: tuple[Component, ...] = (
    PdiChainEncounter(enzyme=reduced, chain=chain, held=red, ready=ready).named("col10_pdi_red"),
    PdiChainEncounter(enzyme=oxidized, chain=chain, held=ox, ready=ready).named("col10_pdi_ox"),
    TypeXChainSet(chain=chain, ready=ready, cohort=site),
)
# Vary type X chain load at positive ERO1B and compare ER peroxide
# production and occupied COLGALT1. Include red and ox in both PDI and
# chain counts. Each grouping transfers three chains to trimer units.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
