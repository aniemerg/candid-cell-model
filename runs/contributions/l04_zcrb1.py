"""Q8TBF4. PMID 15146077, affinity-selected human 18S
U11/U12 particles contain 31K. Resolve one ZCRB1 per supplied
di-particle awaiting 31K, without assigning the protein to
isolated U11 or implying a required assembly order. Replace part
of the complete recognition input with incomplete particles.
Assume stable retention through minor splicing and recycling.
Count ZCRB1 in free, competent and substrate-engaged di-particles.
At matched U11/U12 compare ZRSR2 use and shared U5 occupancy
as free 31K varies. The complete input includes its resident 31K.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_u12 import MinorParticlePairing, recognition
from runs.nuclear_inventory import cell, nucleus


class RecognitionCompletion(MinorParticlePairing):
    source = "Borrow U11/U12 encounter at 10/(U T) for half assembly in 1 T at 0.1 U each."


partial = cell.stock(nucleus, "minor_di_particle_before_zcrb1", U)
free = cell.stock(nucleus, "free_zcrb1", U)
parts: tuple[Component, ...] = (
    RecognitionCompletion(u11=partial, u12=free, paired=recognition),
)
start: dict[Stock, Quantity] = {partial: 0 * U, free: 0 * U}
