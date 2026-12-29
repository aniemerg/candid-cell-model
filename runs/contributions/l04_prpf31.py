"""PMID 11867543. Human HeLa extracts support PRPF31-dependent
tri-snRNP formation from U4/U6 and U5. Model a reversible vacancy
on the paired U4 SNU13 platform. Assume SART3 remains until a
competent pair joins U5. Neither spontaneous nor TSSC4-assisted
joining consumes a vacant pair. Dissociation is hypothetical,
without requiring obligatory PRPF31 recycling after each round.

Vary vacant versus complete starting pairs at matched U4, U6 and
SART3 totals. Follow U5 available to minor splicing and PRPF31
available to new U4. Count one PRPF31 on all competent pairs,
including those reached from preloaded U4. Vacant retains all
other U4 components. Only free PRPF31 is renewed.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_u4_snu13 import prpf31
from runs.contributions.l04_u46 import pair
from runs.contributions.l05_cap import CapPartner
from runs.nuclear_inventory import cell, nucleus


class PairRepair(CapPartner):
    source = "Borrow U4 platform 1/(U T) capture and PRPF6 10 T isolated particle residence."


vacant = cell.stock(nucleus, "sart3_u4_u6_without_prpf31", U)
parts: tuple[Component, ...] = (
    PairRepair(cap=vacant, partner=prpf31, occupied=pair, association=1 / (U * T), dissociation=0.1 / T),
)
start: dict[Stock, Quantity] = {vacant: 0 * U}
