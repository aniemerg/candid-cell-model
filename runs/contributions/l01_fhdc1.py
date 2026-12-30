"""Q9C0D6 FHDC1 (INF1). A formin that holds a microtubule and builds
actin on it, so the limiting thing is the formin itself: each one ties
up one microtubule dimer equivalent and one profilin-actin at a time.
What changes for the rest of the cell is on both sides. Microtubule:
a dimer equivalent held here is out of the shared pool that IFT74
loading, the plus-tip routes and the katanin and spastin substrates
draw on (l06_ift74, with its microtubule_dimer_access allocation).
Actin: each addition spends one PFN2:ACTB from the pool that EVL and
DAAM1 also use and returns the profilin, so the two formins compete.

The lead's supported activity is stress fiber assembly by direct
assay (IDA, PMID 18815276) with microtubule binding inferred by
similarity (ISS). Demonstrated: that this formin drives actin
assembly in cells and associates with microtubules. Assumed: 1:1
occupancy on each side, and every rate, which are the l01_daam1
formin values unchanged, so FHDC1 and DAAM1 add actin at the same
per-encounter rate and the split follows their amounts.

Not modeled: the microtubule-stabilizing and -bundling side of the
same protein, which would need a protected lattice state its owner
does not keep, and the Golgi and ciliary localizations the entry
lists, which have no handle here. Both are unknowns and not zeros.
No new profilin or tubulin is made: everything this route consumes
comes from the shared pools and the actin it adds goes to the one
shared filament. Optional cohort, empty by default.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.destinations import filament
from runs.contributions.l01_daam1 import DaamGrowth
from runs.contributions.l01_pfn2 import bound as cargo, free as profilin
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LatticeAnchor(SkaPairing):
    source = (
        "ISS microtubule binding for this formin, no affinity. "
        "Assumed 1/(U T) encounter and 2 T residence, the l01_ska2 "
        "scale, on one dimer equivalent, as l12_ccdc120 does for its "
        "own end capture."
    )


class CargoDocking(SkaPairing):
    source = (
        "PMID 18815276 gives the actin assembly, no rate. The "
        "l01_daam1 docking values unchanged: one profilin-actin per "
        "lattice-bound formin at 1/(U T) capture and 2 T escape."
    )


class LatticeGrowth(DaamGrowth):
    source = (
        "The l01_daam1 transfer unchanged, 1/T at unit loaded formin, "
        "so one ACTB joins the shared filament per handoff and the "
        "profilin returns. The formin stays on its microtubule."
    )


# Owned here: cytosolic FHDC1, the lattice-bound form and the loaded
# form. Microtubule dimers keep their owner, l06_ift74, and its
# microtubule_dimer_access allocation. Free profilin and PFN2:ACTB keep
# their owner, l01_pfn2, and the shared filament keeps its destination
# owner. FHDC1 carries its own policy because lattice binding competes
# with its loss.
free, anchored, loaded = states = tuple(cell.stock(cytosol, name, U) for name in (
    "cytosolic_fhdc1", "fhdc1_microtubule", "fhdc1_microtubule_pfn2_actb",
))
parts: tuple[Component, ...] = (
    LatticeAnchor(first=free, second=polymer, pair=anchored).named("l01_fhdc1_lattice_anchor"),
    CargoDocking(first=anchored, second=cargo, pair=loaded).named("l01_fhdc1_cargo_docking"),
    LatticeGrowth(loaded=loaded, opened=anchored, profilin=profilin,
                  polymer=filament).named("l01_fhdc1_actin_growth"),
    Access(pool=free).named("l01_cytosolic_fhdc1_access"),
    Access(pool=anchored).named("l01_fhdc1_microtubule_access"),
    synthesis(free, 0 * U / T, source=(
        "Optional FHDC1 pulse, off by default. No Translation makes it yet. "
        "The amount is unknown and not zero."
    )),
    degradation(free, 0.05 / T, source=(
        "Assume a 20 T free lifetime. The only loss of FHDC1. A formin on a "
        "microtubule is protected."
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

parts = (*parts, *shared_draws(loaded))
