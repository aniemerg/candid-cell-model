"""O95907 RHEA:29415. PMID 12657613 human donor retinal pigment
epithelium supports apical MCT1 and basolateral MCT3. Interpret the
existing MCT1 bath as subretinal fluid in this optional scenario.
Keep the basal side finite and distinct. Count functional surface
MCT3 with CD147 available and no parallel MCT4 message pulse.

Vary MCT3 during an apical lactate pulse. Compare MCT1 uptake and
LDH use of lactate. Each net lactate arriving basally carries one
exchangeable proton. A rising basal product can reverse the drive.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_ldh4 import lactate
from runs.contributions.l10_mct1 import h_in
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BasalExchange(Component):
    source = (
        "Borrow the MCT1 ordered binding denominator, equal volumes, "
        "1 U binding scales, and 2/T saturated turnover. Assume equal "
        "affinities on both faces. Proton pools are activity proxies."
    )
    active: Stock = reads_amount(U)
    li: Stock = reads_amount(U)
    lb: Stock = reads_amount(U)
    hi: Stock = reads_amount(U)
    hb: Stock = reads_amount(U)
    turnover = parameter(2 / T, nonnegative=True)
    _den = 1 * U * U + hi * (1 * U + li) + hb * (1 * U + lb)
    outward = cycle(rate=turnover * active * hi * li / _den,
                    per_cycle=[move(1, hi, hb), move(1, li, lb)], publish_extent=True)
    inward = cycle(rate=turnover * active * hb * lb / _den,
                   per_cycle=[move(1, hb, hi), move(1, lb, li)], publish_extent=True)


active = cell.stock(cytosol, "basolateral_mct3_cd147", U)
basal = cell.stock(cytosol, "rpe_basal_lactate", U)
protons = cell.stock(cytosol, "rpe_basal_exchangeable_protons", U)
route = BasalExchange(active=active, li=lactate, lb=basal, hi=h_in, hb=protons)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional mature RPE surface cohort."),
    degradation(active, 0.1 / T, source="Borrow MCT1 lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, basal: 0 * U, protons: 1 * U}
