"""A pulse of accessible zinc and the cost of restoring lysosomal acid load.

R03 CPX-8465 stoichiometry O14863(1) Q6XR72(1), GO:0005765 and Description.
PMID 26728129 (endolysosomal sorting in cultured cells) supports interaction
of ZnT10 with ZnT4. Zinc flux by this specific heterodimer is a hypothesis.
Borrow 2 H+ per Zn2+ from the ZnT2 vesicle model (doi:10.1371/journal.pcbi.1006882,
Fig 4 and human breast epithelial cell work). Track exchangeable equivalents,
not free concentrations, membrane potential or pH. Assume forward net flux
for this small cohort and buffered counterions, with no other zinc inputs.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ZincAntiport(Component):
    source = (
        "CPX-8465. Approximate low-load flux as linear in each available pool. "
        "Assume 1 T initial zinc depletion time at 1 U carrier and 2 U lumen H+."
    )
    carrier: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    stored: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    exchange = cycle(
        rate=activity * carrier * mobile * acid,
        per_cycle=[move(1, mobile, stored), move(2, acid, displaced)],
        publish_extent=True,
    )


class ProtonRecovery(Component):
    source = (
        "Borrow ideal 10 H+ per 3 ATP coupling from mammalian brain V-ATPase "
        "structure (PMC7324285). Assume a dedicated lysosomal reserve responding "
        "only to displaced H+, separate from l10_exchange basal demand. At 1 U "
        "ATP and pump, request recovery of the displaced pool per T before ATP "
        "allocation. Phosphate and water implicit."
    )
    pump: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * U * T), nonnegative=True)
    restore = cycle(
        rate=activity * pump * atp * displaced,
        per_cycle=[move(10, displaced, acid), move(3, atp, adp)],
        publish_extent=True,
    )


lysosome = cell.subject("lysosome", "compartment")
mobile = cell.stock(cytosol, "exchangeable_zinc", U)
stored = cell.stock(lysosome, "imported_zinc", U)
acid = cell.stock(lysosome, "exchangeable_protons", U)
displaced = cell.stock(cytosol, "displaced_lysosomal_protons", U)
carrier = cell.stock(lysosome, "active_znt4_znt10", U)
reserve = cell.stock(lysosome, "reserve_v_atpase", U)
antiport = ZincAntiport(carrier=carrier, mobile=mobile, stored=stored, acid=acid, displaced=displaced)
recovery = ProtonRecovery(pump=reserve, acid=acid, displaced=displaced, atp=atp_c, adp=adp_c)

# Synthetic balanced supply over the pulse. Assume 10 T mean lifetime,
# long relative to ion exchange. Supply includes assembly and delivery.
parts: tuple[Component, ...] = (
    antiport, recovery,
    # The exchangeable pool is drawn by this antiport, by matrix import
    # in l03_slc30a9 and now by carbonic anhydrase metalation in
    # l08_ca_zinc, and had no allocation. The owner publishes one.
    Access(pool=mobile).named("exchangeable_zinc_access"),
    *(synthesis(s, 0.1 * U / T, source="Assume replacement at 1 U active complex.")
      for s in (carrier, reserve)),
    *(degradation(s, 0.1 / T, source="Assume slow retirement over 10 T.")
      for s in (carrier, reserve)),
)
# Reference cell starts with a small illustrative pulse and no prior exchange.
start: dict[Stock, Quantity] = {
    carrier: 1 * U, reserve: 1 * U, mobile: 0.25 * U, stored: 0 * U,
    acid: 2 * U, displaced: 0 * U,
}
