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
from runs.contributions.l01_u12 import recognition
from runs.contributions.l02_snrnp35 import MinorCompletion, partial as before35
from runs.nuclear_inventory import cell, nucleus


class RecognitionCompletion(MinorCompletion):
    source = "Borrow U11/U12 encounter at 10/(U T) for half assembly in 1 T at 0.1 U each."


partial = cell.stock(nucleus, "minor_di_particle_before_zcrb1", U)
free = cell.stock(nucleus, "free_zcrb1", U)
# Q9BV90, PMID 15146077. Unlike 31K, 25K was identified in
# U11-enriched material. Resolve incorporation on an incomplete
# 12S cohort before 35K as an assumed order. Count one 25K from
# the 35K substrate through U11/U12 recycling. Compare 35K use
# and minor A formation at fixed U12 and varying 25K. Both new
# factors are supplied as closed pulses on this assembly interval.
before25 = cell.stock(nucleus, "minor_u11_before_25k_35k", U)
snrnp25 = cell.stock(nucleus, "free_snrnp25", U)
# Q9UDW3, PMID 15146077. Resolve one 20K per di-particle
# in a cohort lacking both 20K and 31K. Treat the order as an
# approximation rather than a measured dependence. Hold 20K
# through recycling. Follow remaining free 31K and ZRSR2 usage
# at matched incomplete input and different ZMAT5 supplies.
before20 = cell.stock(nucleus, "minor_di_before_20k_31k", U)
zmat5 = cell.stock(nucleus, "free_zmat5", U)
parts: tuple[Component, ...] = (
    RecognitionCompletion(partial=before20, factor=zmat5, complete=partial).named("minor_20k"),
    RecognitionCompletion(partial=partial, factor=free, complete=recognition).named("minor_31k"),
    RecognitionCompletion(partial=before25, factor=snrnp25, complete=before35).named("minor_25k"),
)
start: dict[Stock, Quantity] = {partial: 0 * U, free: 0 * U}

start.update({before25: 0 * U, snrnp25: 0 * U})

start.update({before20: 0 * U, zmat5: 0 * U})
