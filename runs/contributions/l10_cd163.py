"""MAR04763 supplied through macrophage uptake of ferric Hb-Hp.

Compare biliverdin and BLVRA output at fixed HMOX activity and Hb-Hp
with and without CD163. Each complex holds two hemes, two globins
and one Hp binding equivalent. Count receptor in free, occupied and
returning states. HRG1 delivers heme for the existing POR-dependent
oxygenases. No direct oxidation of intact hemoglobin or free FADH2 use.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_a1m import lumen
from runs.contributions.l11_haptoglobin import bound
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HemoglobinUptake(Component):
    source = (
        "PMID 11196644 Hb-Hp recognition, PMID 17008602 constitutive "
        "macrophage CD163 recycling. Count competent binding units. "
        "Assume capture at 1/(U T), uptake and return each 1/T as for "
        "LRP1. Buffer acidic release, proteolysis and iron redox change "
        "during HRG1 delivery as in l11_a1m. Assume 2 T lysosomal wait."
    )
    free: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    returning: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    heme: Stock = reads_amount(U)
    globin: Stock = reads_amount(U)
    retired: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    uptake = parameter(1 / T, nonnegative=True)
    recovery = parameter(1 / T, nonnegative=True)
    breakdown = parameter(0.5 / T, nonnegative=True)
    dock = cycle(rate=capture * free * cargo,
                 per_cycle=[move(1, free, occupied), spend(1, cargo)])
    empty = flow(source=free, target=returning, rate=uptake * free)
    deliver = cycle(rate=uptake * occupied,
                    per_cycle=[move(1, occupied, returning), form(1, internal)], publish_extent=True)
    recycle = flow(source=returning, target=free, rate=recovery * returning)
    digest = cycle(rate=breakdown * internal,
                   per_cycle=[move(1, internal, retired), form(2, globin), form(2, heme)],
                   publish_extent=True)


surface, occupied, returning = (
    cell.stock(cytosol, name, U) for name in ("surface_cd163", "cd163_hp_methb", "recycling_cd163")
)
internal, globin, retired = (
    cell.stock(lysosome, name, U) for name in ("hp_methb", "globin_chain_fragments", "spent_hp_sites")
)
parts: tuple[Component, ...] = (
    HemoglobinUptake(free=surface, cargo=bound, occupied=occupied, returning=returning,
                     internal=internal, heme=lumen, globin=globin, retired=retired),
    Access(pool=surface).named("surface_cd163_access"),
    synthesis(surface, 0 * U / T, source="Optional macrophage receptor cohort."),
    degradation(surface, 0.1 / T, source="Borrow LRP1 free surface lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (surface, occupied, returning, internal, globin, retired)}
