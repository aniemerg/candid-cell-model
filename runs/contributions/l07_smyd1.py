"""Optional muscle nuclear SMYD1 competes for the HSP90α dimer.

Q8NB12 RHEA:60260 and Tan et al. PMC1531647 Fig 1B. Transfer only
the direction of HSP90α enhancement from recombinant zebrafish SmyD1.
Resolve the chaperone-associated contribution with SMYD2's exchange
assumptions. Omit uncertain basal activity and any sarcomeric role.

At fixed SMYD2 and limiting HSP90 compare 0 and 0.5 U free SMYD1.
Count each bound dimer once across competing clients. A gain in SMYD1
turnover can displace SMYD2 activity rather than add proportionally to
K4me3 available to KDM5C. Each completed K4 costs three SAM and yields
three SAH. Protect bound enzyme until release and buffer protons.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import protein_turnover as pt
from runs.contributions.l07_kmt2a import me0, me1, me2, sam, sah
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_phf8 import me3
from runs.contributions.l07_smyd2 import AssistedMethylation, SMYD2Association
from runs.contributions.l12_fkbp8 import empty
from runs.nuclear_inventory import cell, nucleus


class MuscleAssociation(SMYD2Association):
    source = "PMC1531647. Assume one dimer per SMYD1, 1/(U T) capture and 2 T residence."


class MuscleK4(AssistedMethylation):
    source = "Q8NB12. Assume SMYD2 0.5/T capacity, equal 1 U half-scales and distributive steps."


free = cell.stock(nucleus, "free_nuclear_smyd1", U)
active = cell.stock(nucleus, "smyd1_hsp90aa1_dimer", U)
start: dict[Stock, Quantity] = {free: 0 * U, active: 0 * U}
parts: tuple[Component, ...] = (
    MuscleAssociation(scaffold=empty, partner=free, assembled=active),
    MuscleK4(enzyme=active, zero=me0, mono=me1, di=me2, tri=me3, donor=sam, spent=sah),
    RemodelerAccess(pool=free).named("smyd1_access"),
    pt.synthesis(free, 0 * U / T, source="Optional nuclear muscle SMYD1 cohort."),
    pt.degradation(free, 0.05 / T, source="Borrow free SMYD2 20 T lifetime."),
)
