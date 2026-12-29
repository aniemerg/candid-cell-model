"""Q9Y4D7. In a conditional endothelial pulse vary extracellular
SEMA3E and follow shared RAC1-GTP access to CYFIP1. Distinguish
SH3BP1 release from ligand-dependent activation. Count one receptor
unit across vacant, tethered and occupied, one GAP per tethered
unit and one Pi per GTP hydrolysis. Ignore receptor trafficking.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_kalrn import inactive, rac, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PlexinRelease(Component):
    source = (
        "PMID 24841563 endothelial signaling and receptor association "
        "study. The reported 20 min dissociation observation is not "
        "a kinetic constant. Use preassembled receptor and ligand "
        "units, lump binding and GAP release. Assume 1/(U T) capture "
        "and 0.5/T escape as for SRGAP2. Approximate the additional "
        "unresolved SEMA3E signal by occupied receptor with 1 U "
        "midpoint. Borrow dilute GAP scale 1/(U T), water buffered."
    )
    vacant: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    tethered: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=binding * vacant * gap,
                    per_cycle=[move(1, vacant, tethered), spend(1, gap)])
    detach = cycle(rate=escape * tethered,
                   per_cycle=[move(1, tethered, vacant), form(1, gap)])
    engage = cycle(rate=binding * vacant * ligand,
                   per_cycle=[move(1, vacant, occupied), spend(1, ligand)])
    release = cycle(rate=binding * tethered * ligand,
                    per_cycle=[move(1, tethered, occupied), spend(1, ligand), form(1, gap)],
                    publish_extent=True)
    dissociate = cycle(rate=escape * occupied,
                       per_cycle=[move(1, occupied, vacant), form(1, ligand)])
    hydrolyze = cycle(rate=activity * gap * loaded * occupied / (1 * U + occupied),
                      per_cycle=[move(1, loaded, resting), form(1, pi)], publish_extent=True)


vacant, gap, tethered, ligand, occupied = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_plxnd1", "free_sh3bp1", "plxnd1_sh3bp1", "outside_sema3e", "sema3e_plxnd1",
))
parts: tuple[Component, ...] = (
    PlexinRelease(vacant=vacant, gap=gap, tethered=tethered, ligand=ligand,
                  occupied=occupied, loaded=rac, resting=inactive, pi=phosphate_c),
    *(Access(pool=s).named(name + "_access") for s, name in (
        (vacant, "surface_plxnd1"), (gap, "free_sh3bp1"),
        (tethered, "plxnd1_sh3bp1"), (ligand, "outside_sema3e"),
    )),
    synthesis(gap, 0 * U / T, source="Optional endothelial GAP cohort."),
    degradation(gap, 0.1 / T, source="Assume 10 T free lifetime and protection on receptor."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
