"""Optional hepatic tetrameric GNMT pulse, Q14749 RHEA:19937.

PMID 14651980. The comparative kinetics table in PMC2873104 gives
the human 25 C values 0.28 mM SAM and 12.2 mM glycine, with another
human glycine estimate 6.3 mM. Prefer that table's mM interpretation
over the conflicting 12.2 micromolar UniProt entry. At the l05_glytrna
10 micromolar/U scale use 1220 U for glycine (alternative 1.22 U) and
28.1 U for 281 micromolar SAM. This is a sensitivity assumption.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_shmt1 import glycine
from runs.contributions.l07_kmt2a import sam, sah
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlycineMethylation(Component):
    source = (
        "Assume independent apparent saturations, buffered proton and "
        "rapid nucleocytosolic SAM/SAH exchange as in l08_hdc. Ignore "
        "folate inhibition and cooperativity in this limited comparison. "
        "Assume saturated activity 1/T per accessible site in tetramers."
    )
    sites: Stock = reads_amount(U)
    gly: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    kg = parameter(1220 * U, within=(0.001, 10000))
    km = parameter(28.1 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    transfer = cycle(rate=turnover * sites * gly / (kg + gly) * donor / (km + donor),
                     per_cycle=[move(1, gly, product), move(1, donor, spent)], publish_extent=True)


sites = cell.stock(cytosol, "tetrameric_gnmt_sites", U)
product = cell.stock(cytosol, "sarcosine", U)
route = GlycineMethylation(sites=sites, gly=glycine, product=product, donor=sam, spent=sah)
supply = synthesis(sites, 0 * U / T, source="Optional hepatic site pulse.")
loss = degradation(sites, 0.05 / T, source="Assume 20 T mean site lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
# Compare GARS1 charging at equal positive glycine and variable GNMT.
# One sarcosine accounts for one glycine and one SAM-to-SAH conversion.
start: dict[Stock, Quantity] = {sites: 0 * U, product: 0 * U}
