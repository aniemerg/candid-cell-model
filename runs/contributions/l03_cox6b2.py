"""Q6YFQ2 PMID 12874793. Optional human testicular COX6B2
cohort. Use the same IMS-facing VIb position as COX6B1. No
change to oxygen turnover per assembled monomer inferred.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l03_cox6b1 as somatic
from runs.contributions.l03_uqcrq import membrane_pulse
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


ims = cell.stock(matrix, "ims_cox6b2_final_thiol_pair", U)
folded = cell.stock(matrix, "ims_folded_cox6b2", U)
# Stop outer passage at IMS. Borrow the VIb-1 final disulfide
# approximation, including one reduced CHCHD4. Human VIb-2
# oxidative folding kinetics and specific oxidant are unknown.
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start = membrane_pulse("cox6b2", ims)
parts += (
    somatic.ImsCox6bFolding(oxidant=somatic.oxidized, spent=somatic.reduced,
                           chain=ims, folded=folded).named("cox6b2_folding"),
    Access(pool=somatic.ready3).named("cox6b_isoform_access"),
    somatic.FinalSubunit(precursor=somatic.ready3, subunit=folded,
                         product=somatic.with_6b).named("cox6b2_join"),
)
# Replace VIb-1 by VIb-2 message at fixed CO3. Compare late IV
# with TIM9 demand for CHCHD4. Each completed join incorporates
# one VIb isoform and retains HIGD2A until COXFA4 exchange.
# Neglect VIb-2 turnover over this short assembly pulse.
start.update({ims: 0 * U, folded: 0 * U})
