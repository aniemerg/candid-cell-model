"""Conditional collecting duct pulse coupled to the SLC12A9 cohort.

Q9UBD6 RHEA:28747 supplies outward nitrogen bookkeeping. Human RhCG
trimer and NH3 permeation in proteoliposomes (PMID 20457942) motivate
a neutral route at fixed pH. Count excess NHx equivalents released by
the shared intracellular routes. Compare the SLC4A11-sensitive leak at
equal initial salt and differing apical RHCG. Sum cytosolic and luminal
equivalents against release, including concurrent deamination.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_slc12a9 import released
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RhcgExit(Component):
    source = (
        "PMID 14761968 apparent NH4+ Km 116 and 137 micromolar at pH "
        "8.13 and 8.23. No transfer of those assay constants to an acidic "
        "luminal sink. Assume dilute outward transport, buffered protons "
        "on both sides, rapid trapping and 1 T clearance at unit surface "
        "trimer. Effective permeability absorbs speciation and pore count."
    )
    trimer: Stock = reads_amount(U)
    accessible: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    export = flow(source=accessible, target=lumen, rate=activity * trimer * accessible,
                  publish_total=True)


trimer = cell.stock(cytosol, "apical_rhcg_trimer", U)
lumen = cell.stock(cytosol, "renal_lumen_nhx", U)
route = RhcgExit(trimer=trimer, accessible=released, lumen=lumen)
supply = synthesis(trimer, 0 * U / T, source="Conditional apical assembly pulse.")
loss = degradation(trimer, 0.1 / T, source="Borrow RHBG 10 T surface lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {trimer: 0 * U, lumen: 0 * U}
