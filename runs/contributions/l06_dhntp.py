"""Human-GEM MAR04816 net hydrolysis in a low-PTS context.
PMC6071275 describes the dihydroneopterin branch of human monocyte
derived macrophages. At matched GCH1 supply vary PTS and compare
SPR input. Count three phosphorus atoms in either PTS triphosphate
or released orthophosphates. Keep reduced pterin distinct from
oxidized neopterin and omit export.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_pts import dhntp, cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PterinDephosphorylation(Component):
    source = (
        "MAR04816 stoichiometry with water and H+ buffered. Use "
        "cytosolic active phosphatase equivalents of unresolved identity. "
        "GPI-linked alkaline phosphatases lack demonstrated access here. "
        "Lump successive cuts with no intermediate escape. Assume 1/T "
        "at 1 U enzyme in dilute regime, below PTS efficiency near zero."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    release = cycle(rate=activity * enzyme * substrate,
                    per_cycle=[move(1, substrate, product), form(3, phosphate)], publish_extent=True)


active = cell.stock(cytosol, "active_dihydroneopterin_triphosphatase_equivalents", U)
product = cell.stock(cytosol, "7_8_dihydroneopterin", U)
parts: tuple[Component, ...] = (
    Access(pool=dhntp).named("cytosolic_dihydroneopterin_triphosphate_access"),
    PterinDephosphorylation(enzyme=active, substrate=dhntp, product=product, phosphate=phosphate_c),
    synthesis(active, 0 * U / T, source="Optional monocyte-derived cohort only."),
    degradation(active, 0.1 / T, source="Borrow PTS lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, product: 0 * U}
