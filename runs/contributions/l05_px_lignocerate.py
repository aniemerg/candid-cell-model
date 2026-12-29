"""MAR02508 RHEA:40788. Follow the equation's C24:0 chain
from C26 shortening despite the palmitoyl label. Select ACOT8
O14734, extrapolating broad mouse PTE-2 activity (PMID 11673457)
to this long substrate. PMC3162428 supports very-long-chain
activation by human FATP2a. Assume access to its peroxisomal
fraction for free acid retained locally.

At equal ABCD1 input vary local ATP and compare ACOX1 supply
and acetyl delivery to CRAT. Each loop returns the C24 ester,
recycles CoA and costs ATP to AMP plus PPi. Keep this C24 and
its acid separate from ER and extracellular lignocerate.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_c24_to_c14 import c24
from runs.contributions import l06_px_fatp2 as ligase
from runs.contributions.l12_acot8 import ThioesterHydrolysis, active, peroxisome, coa
from runs.nuclear_inventory import cell


class C24Hydrolysis(ThioesterHydrolysis):
    source = "Borrow C20 1/(U T) clearance, 1 U CoA feedback and 2/T ester access. Buffer water and H+."


class C24Ligation(ligase.MicrosomalLigation):
    source = "Assume peroxisomal FATP2a dilute 0.25/(U³ T) coefficient as for pristanate."


acid = cell.stock(peroxisome, "lignocerate", U)
parts: tuple[Component, ...] = (
    C24Hydrolysis(enzyme=active, substrate=c24, acid=acid, coa=coa),
    C24Ligation(active=ligase.active, acid=acid, coenzyme=coa, ester=c24, atp=ligase.atp,
                amp=ligase.local_amp, ppi=ligase.ppi),
)
start: dict[Stock, Quantity] = {acid: 0 * U}
