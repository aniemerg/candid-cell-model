"""O95859 TSPAN12. Surface TSPAN12 is shared between FZD4 and ADAM10.

The Norrin coreceptor role is already present: l11_fzd4 pairs TSPAN12
with FZD4, captures Norrin and hands it to the receptor pair. That
module owns the TSPAN12 stock.

Distinct step added here. Xu, Sharma and Hemler 2009 (FASEB J 23:3674,
an entry reference; human cell lines): TSPAN12 associates with ADAM10,
promotes its maturation and raises ADAM10-dependent non-amyloidogenic
cleavage of the amyloid precursor protein, while TSPAN12 depletion
lowers it.

Recruited partner: surface ADAM10 from the one l05_mir449 pool, as a
counted 1:1 pair. The pair cuts APP at the alpha site, leaving a C83
stub and one sAPP-alpha. Second step affected, twice. Each TSPAN12 on
ADAM10 is absent from the FZD4 contact that presents Norrin. Each APP
cut here is absent from BACE1 processing (l09_bace1), so less C99
reaches the gamma-secretase route. ADAM10 in the pair is also absent
from TSPAN15, TSPAN17, TSPAN5 and free-enzyme NOTCH1 processing.

Approximations. The maturation effect is folded into the pair: only
paired ADAM10 is given this APP activity, and unpaired ADAM10 none,
which absorbs an unknown basal alpha cleavage. The APP cohort of
l09_bace1 is indexed to an acidic compartment, while alpha cleavage
occurs earlier at the surface. One cohort is used for both fates, so
compartments are pooled. C83 is not followed further.

With no TSPAN12 supplied nothing moves. Compare C99 and sAPP-beta at
equal APP and BACE1 across TSPAN12, and Norrin handoff at equal FZD4
across ADAM10. Illustrative, untested.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_mir449 import adam10
from runs.contributions.l09_bace1 import app
from runs.contributions.l11_fzd4 import free as tspan12
from runs.contributions.l11_tspan15 import TspanAllocation
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlphaSiteAllocation(TspanAllocation):
    source = (
        "O95859, FASEB J 23:3674. No rate is measured there. Borrow "
        "the l11_tspan15 scheme and scales: 1/(U T) capture, 2 T "
        "residence, 1/(U T) cleavage at unit pair and substrate, "
        "paired protease protected from removal. Water buffered."
    )


held, ectodomain, stub = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "surface_tspan12_adam10", "shed_sapp_alpha", "app_c83_stub",
    )
)
parts: tuple[Component, ...] = (
    AlphaSiteAllocation(protease=adam10, partner=tspan12, bound=held, intact=app,
                        fragment=ectodomain, remnant=stub).named("l05b_tspan12_adam10_app"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
