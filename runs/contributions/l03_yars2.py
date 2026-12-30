"""Q9Y2Z4 RHEA:10220 PMIDs 15779907 and 17997975.
Use mature matrix tRNA Tyr and sites of imported active YARS2.
NCBI Gene 7284 TUFM supports GTP-dependent aminoacyl-tRNA
delivery. Stop at ternary complex formation before hydrolysis.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.bridge_supply import assemble_supply
from runs.contributions.l03_rars2 import amp, ppi
from runs.contributions.l10_exchange import atp_m
from runs.contributions.l12_mocs1 import gtp
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TyrosineLoading(Component):
    source = (
        "Borrow RARS2 dilute charging coefficient. Buffer protons "
        "and Mg. Select a finite nucleotide-free TUFM cohort, "
        "assuming rapid GTP binding during capture with a one T "
        "mean wait at unit factor and GTP."
    )
    sites: Stock = reads_amount(U)
    tyr: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * U * U * T), nonnegative=True)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    charge = cycle(
        rate=activity * sites * tyr * free * atp,
        per_cycle=[move(1, free, charged), spend(1, tyr), move(1, atp, amp), form(1, ppi)],
        publish_extent=True,
    )
    capture = cycle(
        rate=binding * factor * gtp * charged,
        per_cycle=[spend(1, factor), spend(1, gtp), move(1, charged, held)], publish_extent=True,
    )


active, tyr, free, charged, factor, held = (
    cell.stock(matrix, name, U) for name in (
        "active_yars2", "tyrosine", "trna_tyr", "tyr_trna_tyr", "apo_tufm", "tufm_gtp_tyr_trna",
    )
)
route = TyrosineLoading(sites=active, tyr=tyr, free=free, charged=charged, atp=atp_m,
                        amp=amp, ppi=ppi, factor=factor, gtp=gtp, held=held)
# PMID 35579278 EV2 Tab3 row 10277 median primary hepatocyte
# estimate 229000 copies/cell, ploidy and active fraction unresolved.
# Use illustrative abundance. PMID 29449567 Data 2 row 5438
# mean of 100.788 and 116.647 h for active enzyme at 10 min/T.
loss = 0.693147 / (108.7175 * 6 * T)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, loss * (1 * U), source="Balance unit active YARS2 delivery."),
    degradation(active, loss, source="Hepatocyte half-life proxy above."),
)
# At equal Tyr input vary YARS2 and compare GTP left for GTPBP6.
# Each ternary holds one GTP, one charged tRNA and one factor.
start: dict[Stock, Quantity] = {
    active: 1 * U, tyr: 0 * U, free: 1 * U, charged: 0 * U, factor: 1 * U, held: 0 * U,
}


# Human YARS2, UniProtKB 2026_04 Q9Y2Z4. Use shared matrix delivery for a reviewed human
# transit-peptide annotation. TOM, TIM23-PAM and MPP passage are assumed.
# UniProtKB Q9Y2Z4, RHEA:10220, reviewed subunit annotation, PMID 15779907, PMID 17997975.
# Count 2 mature chain equivalents per completed particle. The original mature start is
# preassembled. Steps, rates and the relative yield are assumed.
yars2_assembly, expression_birth = assemble_supply(
    parts, "YARS2", active, matrix, ((1, 1, 2),),
    route="matrix", existing_message=True, shared=False,
    association=1 / (U * T), dissociation=0.05 / T,
    occupancy=0 / U, loss=0.025 / T,
    source="YARS2 precursor loss is illustrative. UniProtKB Q9Y2Z4 supports the assembly.",
)
parts = expression_birth.parts
start.update(expression_birth.start)
