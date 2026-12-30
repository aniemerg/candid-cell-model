"""R-HSA-9936998. Human MTPAP dimer (PMID 21292163), short
oligoadenylated tails retained with defective extension (PMID 25008111).
Use representative 15 and 50 adenylates per transcript as assumed
endpoints, not measured MT-CO3 lengths. The stop codon is already
complete. Count admission to the existing long-tail template cohort
only, without claiming short RNA cannot be translated biologically.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_rars2 import ppi
from runs.contributions.l03_trmt61b import co3
from runs.contributions.l10_exchange import atp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TailExtension(Component):
    source = (
        "Lump 35 ATP additions, releasing one diphosphate each. Use "
        "a linear ATP response for a dilute short-tail pulse. At 1 U "
        "enzyme and 3 U ATP assume one T to finish a tail, with RNA "
        "binding partners permissive. No RNA decay during this pulse."
    )
    enzyme: Stock = reads_amount(U)
    short: Stock = reads_amount(U)
    long: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    activity = parameter(1 / (3 * U * U * T), nonnegative=True)
    extend = cycle(
        rate=activity * enzyme * short * atp,
        per_cycle=[spend(1, short), spend(35, atp), form(1, long), form(35, ppi)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_mtpap_dimer", U)
short = cell.stock(matrix, "short_tail_mt_co3", U)
extension = TailExtension(enzyme=active, short=short, long=co3[0], atp=atp_m, ppi=ppi).named("mtpap_tailextension")
# MTPAP forms a 2-chain enzyme. Mature MTPAP counts particles.
# Scale the nominal particle supply by its number of chains.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
mtpap_assembly = homomer(
    "MTPAP", matrix, active, ((1, 1, 2),),
    particles=True, association=0.5 / (U * T),
    dissociation=0.025 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB Q9NVV4 (MTPAP), RHEA:11332. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    extension,
    synthesis(mtpap_assembly.chain, 2 * (0.05 * U / T), source="Assume balanced import and dimer assembly."),
    degradation(active, 0.05 / T, source="Borrow TRMT61B mean life of 20 T."),
)
# At 0.01 U short RNA compare with inactive polymerase. The 0.35 U
# maximal ATP debit also limits competing users. Count all four CO3
# methylation states plus short RNA for transcript conservation.
start: dict[Stock, Quantity] = {active: 1 * U, short: 0 * U}
parts = (*parts, *mtpap_assembly.parts)
start.update(mtpap_assembly.start)
