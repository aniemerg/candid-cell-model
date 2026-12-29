"""Human-GEM MAR06763 and RHEA:72256. Retain l07_comt's
SAM-first human membrane enzyme and l11_th dopamine supply.
Complete the methylation-first arm of PMC5067323 Fig 1 through
homovanillin to the same homovanillate as l05_dopac. PMID 2087001
supports MAOA involvement indirectly in rat brain. Assume the
isoform assignment in this optional human cohort and borrow the
dilute dopamine and aromatic aldehyde proxies in l05_dopac.

At matched dopamine input vary COMT supply and compare the lag
in NADH and peroxide delivery via each arm. Each completed ring
costs one SAM, one NAD and one oxygen including MAOA reoxidation,
returning SAH, NADH, ammonium and peroxide. Include bound reduced
FAD for delayed peroxide. Buffer protons and water.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l05_dopac as d
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


aldehyde = cell.stock(cytosol, "4_hydroxy_3_methoxyphenylacetaldehyde", U)
parts: tuple[Component, ...] = (
    d.DopamineDeamination(resting=d.mao.resting, reduced=d.mao.reduced,
                          dopamine=d.comt.product, aldehyde=aldehyde,
                          ammonium=d.mao.ammonium).named("methoxytyramine_oxidation"),
    d.DopaldehydeOxidation(enzyme=d.active, aldehyde=aldehyde, acid=d.hva,
                           nad=d.nad, nadh=d.nadh, km=0.55 * U).named("homovanillin_oxidation"),
)
start: dict[Stock, Quantity] = {aldehyde: 0 * U}
