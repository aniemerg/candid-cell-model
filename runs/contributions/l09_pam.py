"""Granule PAM completes an optional adrenomedullin pulse for AM2.

P19021 GO:0004598 rows 193256,193258 (IEA). PMID 34349173 reports
human serum PAM activity on ADM-Gly. Borrow substrate identity only.
Start after the upstream PHM reaction with hydroxylated intermediate,
so no further oxygen or reductant is charged. Assume secretion into
the same finite bath sampled by l03_am2. Sum precursor, mature granule,
external and occupied AM2 peptide. Each completion leaves one glyoxylate
inside the granule boundary. Compartment labels follow l02_qpct.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l03_am2 import ligand
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GranuleAmidation(Component):
    source = (
        "Assume metal-loaded PAM lyase sites in a permissive lumen. "
        "Borrow QPCT unit-substrate activity and two-T transit scale "
        "for low loading and constitutive release. No spontaneous scission."
    )
    enzyme: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    amide: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    secretion = parameter(0.5 / T, nonnegative=True)
    finish = cycle(
        rate=activity * enzyme * intermediate,
        per_cycle=[move(1, intermediate, amide), form(1, acid)],
        publish_extent=True,
    )
    release = flow(source=amide, target=bath, rate=secretion * amide)


active = cell.stock(cytosol, "granule_active_pam_pal", U)
precursor = cell.stock(cytosol, "granule_adm_hydroxyglycine", U)
mature = cell.stock(cytosol, "granule_amidated_adm", U)
glyoxylate = cell.stock(cytosol, "granule_glyoxylate", U)
reaction = GranuleAmidation(
    enzyme=active, intermediate=precursor, amide=mature, acid=glyoxylate, bath=ligand,
)
supply = synthesis(active, 0.1 * U / T, source="Assume steady delivery at 1 U PAL.")
loss = degradation(active, 0.1 / T, source="Borrow QPCT synthetic 10 T lifetime.")
parts: tuple[Component, ...] = (reaction, supply, loss)
# No ADM precursor pulse or its products in the reference scenario.
start: dict[Stock, Quantity] = {
    active: 1 * U, precursor: 0 * U, mature: 0 * U, glyoxylate: 0 * U,
}
