"""Q96AE4 and PMID 12819782. PMID 27197155 identifies SMURF2
as the ligase partnering with nuclear AIMP2. Model the reported
wild-type binding and degradation route on a supplied nuclear
phospho-Ser156 AIMP2 cohort. Exclude AIMP2 still serving as a
cytosolic synthetase scaffold. Assume rapid substrate recognition
and one effective chain donor per disposal commitment. Preserve
AIMP2 and SMURF2 through transfer. No quantitative MYC effect assigned.

At matched TRA2A and FUBP1 compare available nuclear donor and
proteasome occupancy with and without phospho-AIMP2. Count FUBP1
as free, tagged, engaged or disposed equivalents. Only tagged
FUBP1 competes for proteasome capture.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l09_ube4b as disposal
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_spop import Tagging
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


smurf, adaptor, competent, free, tagged, engaged, products = (
    cell.stock(nucleus, name, U) for name in (
        "active_smurf2", "aimp2_ps156", "aimp2_ps156_smurf2", "available_fubp1",
        "tagged_fubp1", "proteasome_fubp1", "fubp1_peptides",
    )
)
parts: tuple[Component, ...] = (
    synthesis(smurf, 0 * U / T, source="Optional nuclear SMURF2 pulse."),
    degradation(smurf, 0.1 / T, source="Borrow 10 T free UBE4B lifetime."),
    synthesis(free, 0 * U / T, source="Optional nuclear FUBP1 pulse, loss only via tagging."),
    Access(pool=smurf).named("smurf2_access"),
    # Assume unit capture and 2 T residence. Borrow 1 T unit-pool
    # tagging and shared delivery and processing parameters from TRA2A.
    CapPartner(cap=adaptor, partner=smurf, occupied=competent, association=1 / (U * T)).named("aimp2_smurf2"),
    Tagging(ligase=competent, donor=disposal.nuclear_donor, client=free, tagged=tagged).named("tag_fubp1"),
    disposal.Delivery(extracted=tagged, available=disposal.nuclear_slots, occupied=engaged).named("deliver_fubp1"),
    disposal.Process(bound=engaged, free=disposal.nuclear_slots, products=products).named("process_fubp1"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (smurf, adaptor, competent, free, tagged, engaged, products)}
