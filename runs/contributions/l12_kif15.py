"""Q9NS87, PMID 24668168. Select full-length human tetramers
as in the reconstitution. TPX2 inhibits stepping on the lattice
but is dispensable for crosslink formation. Compare turnover and
TPX2 availability for TACC3 phosphorylation at matched KIF11 and
lattice amounts. Count four KIF15 chains in each motor state,
one lattice equivalent in single and two in bridge and paused.
Only paused retains one TPX2. No force or geometry calibration.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_kif11 import SpindleSlide, polymer, atp_c, adp_c, phosphate_c
from runs.contributions.l01_tacc3 import partner
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Kif15Bridge(SpindleSlide):
    source = (
        "Borrow KIF11 two sequential 1/(U T) captures and 2 T "
        "residences. Assume two ATP per paired advance with 1 U "
        "ATP midpoint, 2/T maximum. Ignore track switching."
    )


class TpxBrake(BAF45Binding):
    source = (
        "Assume one effective TPX2 per bridge, 1/(U T) encounter "
        "and 2 T residence as for augmin. Require release before "
        "stepping, uncoupling or use by other TPX2 consumers."
    )


free, single, bridge, paused = states = tuple(
    cell.stock(cytosol, "kif15_" + name, U) for name in
    ("tetramer", "single_track", "spindle_bridge", "bridge_tpx2")
)
parts: tuple[Component, ...] = (
    Kif15Bridge(motor=free, track=polymer, single=single, bridge=bridge,
                atp=atp_c, adp=adp_c, pi=phosphate_c),
    TpxBrake(scaffold=bridge, partner=partner, assembled=paused),
    *(Access(pool=s).named(f"kif15_access_{i}") for i, s in enumerate((free, single, bridge))),
    synthesis(free, 0 * U / T, source="Conditional assembled mitotic KIF15 input."),
    degradation(free, 0.05 / T, source="Borrow free KIF11 lifetime 20 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
