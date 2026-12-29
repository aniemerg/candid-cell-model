"""O94906, PMIDs 10788320 and 20118938. Model the PRPF6-bearing
U5 subset available for tri-snRNP formation. Supply a distinct nuclear
precursor with all other partners present. Assume PRPF6 can depart
from isolated U5 but is retained on either tri-particle. Reuse the
PRP4K branch of l04_u46 for modification during B assembly and
assume phosphate removal before U5 recovery. Do not count a second
free PRPF6 on arrival of mature U5 from the RPAP3 pathway.

Compare 0 and 1 U supplemental PRPF6 at matched precursor and
minor U4atac/U6atac for major U4/U6 utilization. Count one protein
per complete U5 from free to committed states in both pathways.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_u46 import u5
from runs.contributions.l05_cap import CapPartner
from runs.nuclear_inventory import cell, nucleus


class U5Bridge(CapPartner):
    source = "Borrow major tri-particle capture at 2/(U T) and assume 10 T free-particle residence."


prpf6 = cell.stock(nucleus, "free_prpf6", U)
precursor = cell.stock(nucleus, "u5_without_prpf6", U)
parts: tuple[Component, ...] = (
    U5Bridge(cap=precursor, partner=prpf6, occupied=u5, dissociation=0.1 / T),
)
start: dict[Stock, Quantity] = {prpf6: 0 * U, precursor: 0 * U}
