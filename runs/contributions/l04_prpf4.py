"""O43172, O43395 and PMID 9404889. Resolve the PRPF3:PRPF4
pair as exchangeable before PPIH capture or direct incorporation
in a U4 particle. Assume competent nuclear partners and one of
each per pair, without resolving phosphorylation or oligomers.

At matched PRPF3, PPIH and U4 core pulses vary PRPF4 and follow
SART3-loaded U6 use. Count each factor free, paired, in the PPIH
trimer and in cumulative U4 completion by either branch. No further
subunit exchange on the short downstream recycling timescale.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_u4_snu13 import partners
from runs.contributions.l05_cap import CapPartner
from runs.nuclear_inventory import cell, nucleus


three = cell.stock(nucleus, "available_prpf3", U)
four = cell.stock(nucleus, "available_prpf4", U)
parts: tuple[Component, ...] = (
    # Borrow PPIH capture at 1 U in 1 T and 4 T mean residence.
    CapPartner(cap=three, partner=four, occupied=partners,
               association=1 / (U * T), dissociation=0.25 / T).named("prpf3_prpf4_pair"),
)
start: dict[Stock, Quantity] = {three: 0 * U, four: 0 * U}
