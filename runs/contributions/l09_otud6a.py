"""Q7L8S5. PMID 23827681 linkage panel on purified OTU enzymes.
Use free dimers only. No inference that K29 on an intact HECTD1
substrate is accessible. Compare UBA1 and UBA6 charging after equal
inputs of dimer-bound ubiquitin. Two monomers per free or held chain,
one enzyme per occupied state. Buffer water.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_stambpl1 import K63Recovery
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba6 import ubiquitin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class OtudRecovery(K63Recovery):
    source = (
        "Reuse only the AMSH-LP encounter, escape and cleavage law "
        "for this cysteine protease. Assume equal 1/(U T), 0.5/T "
        "and 1/T rates for K27, K29 and K33 pending calibration."
    )


active = cell.stock(cytosol, "active_otud6a", U)
sites = (27, 29, 33)
chains = {i: cell.stock(cytosol, f"free_k{i}_diub", U) for i in sites}
held = {i: cell.stock(cytosol, f"otud6a_k{i}_diub", U) for i in sites}
parts: tuple[Component, ...] = (
    *(part for i in sites for part in (
        OtudRecovery(enzyme=active, chain=chains[i], bound=held[i], monomer=ubiquitin).named(f"otud6a_k{i}"),
        Access(pool=held[i]).named(f"otud6a_k{i}_access"),
    )),
    Access(pool=active).named("otud6a_access"),
    synthesis(active, 0.1 * U / T, source="Assume unit active supply at balance as for AMSH-LP."),
    degradation(active, 0.1 / T, source="Borrow 10 T idle lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, **{s: 0 * U for s in (*chains.values(), *held.values())}}
