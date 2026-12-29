"""R-HSA-2468039. Human ESCO1 dependence on RAD21-associated
PDS5 for SMC3 acetylation and stable sororin association (PII
S0960982215005916). Select a pooled PDS5A/B unit per supplied
arm SMC1A:SMC3:RAD21:STAG2 set. Assume PDS5 remains after first
acetylation in this short S-phase window. Basal unmarked contact
can reverse. No exclusive enzyme specificity inferred by region.

At matched active ESCO1 and ESCO2 vary PDS5 for centromeric
sororin retention and acetyl-CoA available to SAGA. Track PDS5
once in each contacted, monoacetylated, diacetylated and retained
arm ring. Add both retained populations to free sororin for the
total. As in l04_esco2 use one CoA per transferred acetyl group.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l04_esco2 as cent
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class ArmAcetylation(cent.CentromereAcetylation):
    source = "Match 0.3/(U² T) per free lysine and 1/(U T) sororin capture for direct comparison."


active, ring, pds, ready, single, double, held = states = tuple(cell.stock(nucleus, k, U) for k in (
    "active_arm_esco1", "arm_cohesin_no_pds5", "free_pds5", "arm_cohesin_pds5",
    "arm_smc3_pds5_one_ac", "arm_smc3_pds5_two_ac", "arm_smc3_pds5_two_ac_sororin",
))
parts: tuple[Component, ...] = (
    synthesis(active, 0 * U / T, source="Optional active ESCO1 supply."),
    degradation(active, 0.1 / T, source="Match illustrative ESCO2 10 T lifetime."),
    # Borrow 1 T unit association and 2 T reversible residence before transfer.
    CapPartner(cap=ring, partner=pds, occupied=ready, association=1 / (U * T)).named("arm_pds5"),
    Access(pool=ready).named("arm_pds5_access"),
    Access(pool=cent.sororin).named("sororin_access"),
    ArmAcetylation(writer=active, donor=cent.acetyl_coa, spent=cent.coa, bare=ready, single=single,
                   double=double, sororin=cent.sororin, retained=held),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
