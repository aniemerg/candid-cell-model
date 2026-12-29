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
from cellmodel import Flow, control, flow, proportional, reads_flow, share
from runs.contributions.l01_niaufx import ala
from runs.contributions.l07_shmt2 import serine, entry, sfxn1, cytosolic
from runs.contributions.l11_lat2 import alanine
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


active, precursor, single, free, charged, extended = (
    cell.stock(matrix, name, U) for name in (
        "active_sars2", "ser_ucn_before_pus1", "ser_ucn_one_psi",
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


class SideroflexinCompetition(Component):
    source = (
        "Q9H9B4, PMID 30442778 reconstituted SFXN1. Apparent Km 170 "
        "and 371 micromolar for serine and alanine. At the SHMT2 "
        "convention of 1 mM/U, use 0.170 and 0.371 U. Preserve the "
        "inward-pulse assumption and common turnover. Rescale the "
        "existing serine flow from its original 1 U midpoint. Share "
        "matrix serine between SHMT2 and SARS2 up to 4/T, just above "
        "the dilute SHMT2 slope at unit enzyme."
    )
    carrier: Stock = reads_amount(U)
    ser: Stock = reads_amount(U)
    cyt_ala: Stock = reads_amount(U)
    matrix_ala: Stock = reads_amount(U)
    matrix_ser: Stock = reads_amount(U)
    uptake: Flow = reads_flow(U / T)
    limit = parameter(4 / T, nonnegative=True)
    access = share(matrix_ser, capacity=limit * matrix_ser, grant=proportional)
    _s = ser / (0.170 * U)
    _a = cyt_ala / (0.371 * U)
    _occupancy = 1 + _s + _a
    correction = control(
        target=uptake, replace=uptake.baseline * (1 * U + ser) / (0.170 * U * _occupancy),
    )
    transport = flow(source=cyt_ala, target=matrix_ala,
                     rate=entry.capacity * carrier * _a / _occupancy, publish_total=True)


transport = SideroflexinCompetition(carrier=sfxn1, ser=cytosolic, cyt_ala=alanine, matrix_ala=ala,
                                    matrix_ser=serine, uptake=entry.enter)
parts: tuple[Component, ...] = (
    transport, processing, charging, extension,
    synthesis(active, 0.05 * U / T, source="Balanced import in competent SARS2 units."),
    degradation(active, 0.05 / T, source="Borrow matrix KARS1 mean life of 20 T."),
)
# One tRNA per intermediate through charging and release.
start: dict[Stock, Quantity] = {
    active: 1 * U, precursor: 0 * U, single: 0 * U,
    free: 0 * U, charged: 0 * U, extended: 0 * U,
}
