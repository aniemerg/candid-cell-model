"""P49590 RHEA:17313 PMID 21464306. PMC9508852 supports human
mitochondrial histidine tRNA G-1 and its importance to charging.
Use distinct imported THG1L activity with matrix substrates. Treat
unmodified RNA as unavailable to HARS2 in this limiting comparison.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.bridge_supply import assemble_supply
from runs.contributions import l03_aars2 as model
from runs.contributions.l03_cars2 import product as acceptor
from runs.contributions.l03_pdpr import mg
from runs.contributions.l06_thg1l import HisGuanylation
from runs.contributions.l12_mocs1 import gtp
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixHisMaturation(HisGuanylation):
    source = (
        "PMC9508852. Borrow l06_thg1l unit midpoints and 1/T turnover. "
        "Count productive addition only. Exclude extra GTPase cycles."
    )


class HistidineCharging(model.AlanineCharging):
    source = "P49590. Borrow 0.1/(U³ T) matrix AARS2 activation and charging law."


class HisExtension(model.AlaExtension):
    source = "Borrow matrix CARS2 tracer elongation kinetics with implicit GTP."


active, writer, precursor, free, charged, his, product = (
    cell.stock(matrix, name, U) for name in (
        "active_hars2", "imported_thg1l", "mt_his_before_g_minus_one", "trna_his",
        "his_trna_his", "histidine", "his_extended_peptide",
    )
)
maturation = MatrixHisMaturation(active=writer, precursor=precursor, mature=free,
                                atp=model.atp_m, gtp=gtp, mg=mg, amp=model.amp, ppi=model.ppi)
charging = HistidineCharging(enzyme=active, amino=his, free=free, loaded=charged,
                             atp=model.atp_m, amp=model.amp, ppi=model.ppi)
extension = HisExtension(ribosomes=model.small, donor=charged, free=free,
                         acceptor=acceptor, product=product)
# Mathieson PMID 29449567 Data 2 row 1947 nondividing human hepatocytes,
# mean of 72.136 and 67.552 h at local AARS2 mapping 10 min/T.
loss = 0.693147 / (69.844 * 6 * T)
parts: tuple[Component, ...] = (
    maturation, charging, extension,
    synthesis(active, loss * (1 * U), source="Balance unit imported HARS2."),
    degradation(active, loss, source="Hepatocyte HARS2 turnover proxy above."),
    synthesis(writer, 0.025 * U / T, source="Borrow cytosolic THG1L delivery scale."),
    degradation(writer, 0.05 / T, source="Borrow cytosolic THG1L 20 T lifetime."),
)
# At equal histidine vary matrix Mg. Precursor + free + charged
# remains fixed. Each maturation consumes one guanylate and two
# diphosphates are released before charging produces another.
start: dict[Stock, Quantity] = {
    active: 1 * U, writer: 0.5 * U, precursor: 0 * U, free: 0 * U,
    charged: 0 * U, his: 0 * U, product: 0 * U,
}


# Human HARS2, UniProtKB 2026_04 P49590. Use shared matrix delivery for a reviewed human
# transit-peptide annotation. TOM, TIM23-PAM and MPP passage are assumed.
# UniProtKB P49590, RHEA:17313, reviewed subunit annotation, PMID 21464306.
# Count 2 mature chain equivalents per completed particle. The original mature start is
# preassembled. Steps, rates and the relative yield are assumed.
hars2_assembly, expression_birth = assemble_supply(
    parts, "HARS2", active, matrix, ((1, 1, 2),),
    route="matrix", existing_message=True, shared=False,
    association=0.5 / (U * T), dissociation=0.05 / T,
    occupancy=0 / U, loss=0.025 / T,
    source="HARS2 precursor loss is illustrative. UniProtKB P49590 supports the assembly.",
)
parts = expression_birth.parts
start.update(expression_birth.start)
