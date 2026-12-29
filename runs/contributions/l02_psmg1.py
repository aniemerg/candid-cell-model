"""O95456 PMID 16251969. Human PAC1:PAC2 supports alpha ring assembly.

Keep l09_psmg3 pairing, support recruitment and release intact. Its
0.05 U/T synthesis for each free monomer otherwise accumulates even
with no ring inputs. Apply loss only while unpaired. At 0.5 U free
of each, pair formation and dissociation balance at 0.25 U/T and
each monomer loss matches supply. No destruction of ring-bound pairs.
"""
from cellmodel import Component, Quantity, Stock, T
from runs.contributions.l09_psmg3 import pac1, pac2
from runs.protein_turnover import degradation


parts: tuple[Component, ...] = (
    degradation(pac1, 0.1 / T, source="Assume free PAC1 lifetime of 10 T as for PAC3."),
    degradation(pac2, 0.1 / T, source="Assume matched free PAC2 loss before pairing."),
)
# With limited PAC2 compare support for ordinary PSMA7 ring pairs and
# standard cytosolic rings. Count two bound pairs per paired precursor.
start: dict[Stock, Quantity] = {}
