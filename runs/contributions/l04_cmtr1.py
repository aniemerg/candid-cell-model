"""Place cap-1 formation before the existing PCIF1 and export branch.

Q8N1G2 GO:0004483 IDA 537235–6, nuclear IDA 537246. Human hMTr1
biochemistry (PMID 20713356) supports first-ribose methylation.
The existing Am-first and m6Am-first species already carry this mark.
For this comparison supply an optional nuclear A-first cap-0 cohort
and merge its product into l04_pcif1.am. Ordinary bulk ACTB and ALDH2
lack explicit cap-state labels and are not charged for this reaction.

Borrow only the one-donor transfer equation from l04_prmt5 and set the
starting enzyme to 1 U. At 4 U SAM this gives a synthetic 1/T rate
matching the nominal PCIF1 reaction. Capping before this step is outside
the cohort. No ATP is required for this methyl transfer, protons buffered.
Unconverted pulse material is retained for the observation interval.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions import l04_pcif1 as caps, l04_prmt5 as transfer, l07_kmt2a as donor
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class CapOneFormation(transfer.SmTransfer):
    source = "Q8N1G2. One SAM becomes SAH for each capped A converted to capped Am."


active = cell.stock(nucleus, "active_cmtr1", U)
cap0 = cell.stock(nucleus, "cap_zero_first_a", U)
writer = CapOneFormation(
    enzyme=active, donor=donor.sam, spent=donor.sah, substrate=cap0, product=caps.am,
)
parts: tuple[Component, ...] = (
    writer,
    synthesis(active, 0.1 * U / T, source="Assume balanced synthesis and nuclear arrival."),
    degradation(active, 0.1 / T, source="Assume 10 T mean lifetime as for PCIF1."),
)
start: dict[Stock, Quantity] = {active: 1 * U, cap0: 0 * U}


# CMTR1 (UniProt Q8N1G2, RHEA:67020) supplies the nucleus pool read by CapOneFormation.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "CMTR1", active, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
