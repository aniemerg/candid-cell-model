"""Reactome R-HSA-6787566, input set R-HSA-6787562 specifies Ser(UGA).

Reuse the two-site PUS1 model with its low occupancy assumption and
same active matrix enzyme. Treat both marks as an entry condition only
for this added cohort. The recycling free pool may be supplied separately.
Other modifications are implicit. The illustrative demand uses the
peptide released by the Lys step, with no assumed natural codon order.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_pus1 as lys
from runs.contributions.l03_ears2 import GluElongation
from runs.contributions.l03_mrps10 import small
from runs.contributions.l03_rars2 import amp, ppi
from runs.contributions.l10_exchange import atp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SerCharging(Component):
    source = (
        "Human mitochondrial SARS2, UniProt Q9NP81, EC 6.1.1.11. "
        "One ATP to AMP and pyrophosphate per serine transferred. "
        "Borrow the dilute matrix RARS2 scale of 0.1/T at unit pools."
    )
    enzyme: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * U * U * T), nonnegative=True)
    charge = cycle(
        rate=activity * enzyme * amino * free * atp,
        per_cycle=[spend(1, amino), spend(1, free), spend(1, atp),
                   form(1, charged), form(1, amp), form(1, ppi)], publish_extent=True,
    )


class SerExtension(GluElongation):
    source = "Borrow matrix elongation scale and buffered GTP after the Lys step."


active, serine, precursor, single, free, charged, extended = (
    cell.stock(matrix, name, U) for name in (
        "active_sars2", "serine", "ser_ucn_before_pus1", "ser_ucn_one_psi",
        "free_ser_ucn_trna", "charged_ser_ucn_trna", "ser_extended_peptide",
    )
)
processing = lys.LysIsomerization(
    enzyme=lys.active, precursor=precursor, single=single, mature=free,
).named("pus1_ser_ucn")
charging = SerCharging(enzyme=active, amino=serine, free=free, charged=charged,
                       atp=atp_m, amp=amp, ppi=ppi)
extension = SerExtension(ribosomes=small, donor=charged, free=free,
                         acceptor=lys.extended, product=extended)
parts: tuple[Component, ...] = (
    processing, charging, extension,
    synthesis(active, 0.05 * U / T, source="Balanced import in competent SARS2 units."),
    degradation(active, 0.05 / T, source="Borrow matrix KARS1 mean life of 20 T."),
)
# One tRNA per intermediate through charging and release.
start: dict[Stock, Quantity] = {
    active: 1 * U, serine: 0 * U, precursor: 0 * U, single: 0 * U,
    free: 0 * U, charged: 0 * U, extended: 0 * U,
}
