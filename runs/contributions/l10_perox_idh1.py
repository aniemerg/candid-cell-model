"""MAR00712. Compare a finite peroxisomal isocitrate pulse with an
AKG + CO2 pulse under reduced conditions. Forward flux supplies PHYH
with AKG and PECR with NADPH. Reverse flux competes for both. Each
turn preserves six carbon units and the local NADP(H) sum.

PMID 10521434 identifies human PICD in cytosol and peroxisomes.
Reuse l10_idh1 with recombinant apparent Km 76 and 112 micromolar
(isocitrate and NADP+), assuming the same 100 micromolar/U conversion
in this compartment and Mg replete. Retain the illustrative reverse
weight, not a measured matrix equilibrium. Use independent imported
dimer input because PMID 35579278 hepatocyte totals do not resolve
imported fraction. No inferred transmembrane isocitrate exchange.
"""
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_decr2 import nadp, nadph, peroxisome
from runs.contributions.l06_phyh import keto, carbon
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_idh1 import CytosolicIsocitrateOxidation
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


active = cell.stock(peroxisome, "active_idh1_dimer", U)
isocitrate = cell.stock(peroxisome, "isocitrate", U)
route = CytosolicIsocitrateOxidation(
    dimer=active, substrate=isocitrate, oxidized=nadp, reduced=nadph, product=keto, carbon=carbon,
).named("peroxisomal_idh1")
# IDH1 forms a 2-chain enzyme. Mature IDH1 counts particles.
# Scale the nominal particle supply by its number of chains.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
idh1_assembly = homomer(
    "IDH1", peroxisome, active, ((1, 1, 2),),
    particles=True, association=0.5 / (U * T),
    dissociation=0.025 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB O75874 (IDH1), RHEA:19629. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    route, Access(pool=keto).named("peroxisomal_akg_access"),
    synthesis(idh1_assembly.chain, 2 * (0 * U / T), source="Optional mature imported IDH1 dimers."),
    degradation(active, 0.1 / T, source="Borrow 10 T cytosolic IDH1 mean lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, isocitrate: 0 * U}
parts = (*parts, *idh1_assembly.parts)
start.update(idh1_assembly.start)
