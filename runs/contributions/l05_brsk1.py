"""A cycling-cell pulse of short SADB can divert soluble tubulin.

R03 Q8TDC3 568351 (binding by similarity), PMID 19648910 (short
centrosomal SADB, gamma-tubulin Ser131 and centrosome duplication).
Use the recruitment interpretation in UniProt Q8TDC3. Assume additional
recruited gamma-tubulin supports extra cytoplasmic nucleation with other
ring partners and GTP buffered. The gain is hypothetical. Compare gain
zero versus positive with the same active kinase and soluble dimer pulse.
Follow IFT74 capture and polymer. Only alpha/beta dimers enter polymer.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l06_ift74 import polymer, soluble
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SadBTransfer(Component):
    source = (
        "Track one gamma-tubulin site per U. Lump phosphorylation and "
        "recruitment over a short pulse before reset. Set a 1/T reference "
        "hazard at unit kinase and ATP. Conserve free plus recruited gamma "
        "and transfer one ATP phosphate per site."
    )
    kinase: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    modify = cycle(rate=activity * kinase * free * atp,
                   per_cycle=[move(1, free, recruited), move(1, atp, adp)], publish_extent=True)


class AdditionalCapture(Component):
    source = (
        "Assume 1 U recruited templates add one l06_ift74 basal growth "
        "hazard (0.5/T). Existing polymer shrinkage also returns these dimers."
    )
    templates: Stock = reads_amount(U)
    dimers: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    gain = parameter(0.5 / (U * T), nonnegative=True)
    grow = flow(source=dimers, target=polymer, rate=gain * templates * dimers, publish_total=True)


active = cell.stock(cytosol, "centrosomal_short_brsk1", U)
gamma = cell.stock(cytosol, "recruitable_gamma_tubulin", U)
localized = cell.stock(cytosol, "centrosomal_gamma_tubulin_p131", U)
transfer = SadBTransfer(kinase=active, free=gamma, recruited=localized, atp=atp_c, adp=adp_c)
capture = AdditionalCapture(templates=localized, dimers=soluble, polymer=polymer)
supply = synthesis(active, 0 * U / T, source="No cycling-specific arrival unless supplied.")
loss = degradation(active, 0.1 / T, source="Assume kinase lifetime 10 T, longer than recruitment.")
# The recruitable gamma-tubulin pool has several drawers and had no
# policy: the transfer here, the centrosomal rings of l12_nedd1 and
# l12_nedd1_plk, and the spindle rings of l12b_fam29a_nedd1 all take
# from it, so the missing policy is added here with the declaration.
parts: tuple[Component, ...] = (
    transfer, capture, supply, loss,
    Access(pool=gamma).named("recruitable_gamma_tubulin_access"),
)
start: dict[Stock, Quantity] = {active: 0 * U, gamma: 1 * U, localized: 0 * U}
