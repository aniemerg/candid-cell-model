"""Q6N069 row 486106 contributes_to, auxiliary NAA16. PMID 19480662
identified NAA10-NAA16 complexes in HEK293 cells and measured NatA-type
acetylation in vitro. Count the assembled complex as catalyst. Free NAA16
has no separate transfer activity here.

Compare added complexes with fixed NAA10-NAA15 and client message. To
compare auxiliary partners at equal NAA10 instead, reallocate both starting
complexes and supply rates together. No exchange of committed subunits.
Use l03_naa11.AlternativeNatA for the same accessible N termini, donor
midpoint 0.5 U and 2/(U T) low-client coefficient as l05_nata. Equal
activity is an assumption. Every extent accounts for one acetyl-CoA,
one released CoA and one ribosome moving to the shared modified state.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l05_nata as n
from runs.contributions.l03_naa11 import AlternativeNatA
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


active = cell.stock(cytosol, "active_naa10_naa16", U)
reaction = AlternativeNatA(enzyme=active, donor=n.acetyl_coa, coa=n.coa,
                           engaged=n.engaged, modified=n.modified).named("naa10_naa16")
supply = synthesis(active, 0 * U / T, source="Optional pulse without sustained assembly.")
loss = degradation(active, 0.1 / T, source="Borrow reference NatA 10 T mean lifetime.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U}
