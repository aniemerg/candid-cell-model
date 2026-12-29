"""Q9P286, PMID 18465753. PAK5 phosphorylates RAF1 Ser338 and
stimulates kinase activity. Restrict to the cytosolic fraction of
S259-cleared RAF1 from l07_shoc2. Exclude the mitochondrial subset.
Assume permissive Ras recruitment and dimerization, since Ser338 alone
does not establish activation. Count dual MEK1 phosphorylation as in
the RAF cascade (Reactome R-HSA-5673001).
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l07_shoc2 import raf1
from runs.contributions.l10_dusp7 import mek1
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CytosolicRAF(Component):
    source = (
        "Use a short pulse of signaling-competent RAF1 and inactive MEK1. "
        "Assume 1/T activation hazards at unit kinase and ATP. Lump two "
        "MEK1 transfers into one encounter with ATP dependence set by one "
        "limiting step. Buffer protons and leave RAF reset outside the pulse."
    )
    pak: Stock = reads_amount(U)
    cleared: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    priming = parameter(1 / (U * U * T), nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    prime = cycle(rate=priming * pak * cleared * atp,
                  per_cycle=[move(1, cleared, active), move(1, atp, adp)], publish_extent=True)
    activate = cycle(rate=transfer * active * substrate * atp,
                     per_cycle=[move(1, substrate, product), move(2, atp, adp)], publish_extent=True)


pak = cell.stock(cytosol, "active_cytosolic_pak5", U)
active = cell.stock(cytosol, "raf1_s259_clear_ps338", U)
substrate = cell.stock(cytosol, "unphosphorylated_mek1", U)
reaction = CytosolicRAF(pak=pak, cleared=raf1, active=active, substrate=substrate,
                        product=mek1, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(pak, 0 * U / T, source="Optional cytosolic PAK5 pulse."),
    degradation(pak, 0.05 / T, source="Assume 20 T active residence."),
)
# Replace an equal initial MEK1 portion with substrate. l10_dusp7 keeps
# its active supply and loss. Count active here in the RAF1 balance.
start: dict[Stock, Quantity] = {pak: 0 * U, active: 0 * U, substrate: 0 * U}
