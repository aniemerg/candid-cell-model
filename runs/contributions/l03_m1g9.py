"""R-HSA-6787591. PMC3526285 demonstrates human mitochondrial
tRNA Ile G9 methylation by TRMT10C–SDR5C1. Reuse the Lys-route
partners and donor. PMC9976931 summarizes weaker charging of a
fully unmodified transcript than native RNA. Five marks differ.
Vary the isolated G9 contribution as a hypothesis, retaining
charging on both forms and counting only the first loading pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs import expression_sources
from runs.contributions.l03_trmt10c import PurineNine, paired, unmarked, ile as bare
from runs.contributions.l03_mettl8 import sam, sah
from runs.contributions.l03_rars2 import amp, ppi
from runs.contributions.l10_exchange import atp_m
from runs.contributions.l03_yars2 import factor
from runs.contributions.l12_mocs1 import gtp
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class IleCharging(Component):
    source = (
        "Borrow matrix RARS2 dilute coefficient for marked RNA. Assume "
        "half that activity before marking and compare with equal rates. "
        "At unit inputs allow both demands on Ile and both fates of "
        "unmarked RNA. No inference about tRNA turnover."
    )
    enzyme: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    loaded_bare: Stock = reads_amount(U)
    loaded_marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    early = parameter(0.05 / (U * U * U * T), nonnegative=True)
    late = parameter(0.1 / (U * U * U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    rna = share(bare, capacity=limit * bare, grant=proportional)
    substrate = share(amino, capacity=limit * amino, grant=proportional)
    before = cycle(
        rate=early * enzyme * amino * bare * atp,
        per_cycle=[spend(1, amino), spend(1, bare), spend(1, atp),
                   form(1, loaded_bare), form(1, amp), form(1, ppi)],
        publish_extent=True,
    )
    after = cycle(
        rate=late * enzyme * amino * marked * atp,
        per_cycle=[spend(1, amino), spend(1, marked), spend(1, atp),
                   form(1, loaded_marked), form(1, amp), form(1, ppi)],
        publish_extent=True,
    )


iars2, amino, marked, first, second = (
    cell.stock(matrix, name, U) for name in (
        "active_iars2", "isoleucine", "mt_ile_m1g9",
        "ile_trna_before_m1g9", "ile_trna_m1g9",
    )
)
writer = PurineNine(enzyme=paired, donor=sam, product=sah,
                    competitor=unmarked, unmarked=bare, folded=marked).named("ile_trmt10c")
charging = IleCharging(enzyme=iars2, amino=amino, bare=bare, marked=marked,
                       loaded_bare=first, loaded_marked=second, atp=atp_m, amp=amp, ppi=ppi)

class IleCapture(Component):
    source = (
        "Q9NSE4 RHEA:11060 for upstream IARS2. Borrow YARS2 ternary "
        "capture with TUFM (Gene 7284), one GTP retained. Compare "
        "equal affinity of charged forms independent of G9 status."
    )
    charged: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=k * charged * carrier * nucleotide,
                 per_cycle=[spend(1, charged), spend(1, carrier), spend(1, nucleotide),
                            form(1, held)], publish_extent=True)


early_complex = cell.stock(matrix, "tufm_gtp_ile_before_m1g9", U)
late_complex = cell.stock(matrix, "tufm_gtp_ile_m1g9", U)
# Niu PMID 35579278 EV2 Tab3 row 9426 median 402000 copies per
# primary hepatocyte n=3, ploidy and active fraction unknown.
# Keep synthetic U. Mathieson PMID 29449567 Data 2 row 2117,
# nondividing hepatocyte mean 118.31 and 123.31 h at local 10 min/T.
loss = 0.693147 / (120.81 * 6 * T)
parts: tuple[Component, ...] = (
    writer, charging,
    IleCapture(charged=first, carrier=factor, nucleotide=gtp, held=early_complex).named("ile_before_g9"),
    IleCapture(charged=second, carrier=factor, nucleotide=gtp, held=late_complex).named("ile_after_g9"),
    synthesis(iars2, loss * (1 * U), source="Balance a unit active IARS2 pool."),
    degradation(iars2, loss, source="Use hepatocyte half-life proxy above."),
)
# With unit Ile and bare RNA vary writer activity. Sum both free and
# charged forms including ternaries for RNA. Charged plus held counts
# AMP made here. Vary IARS2 and compare TUFM left for VARS2.
start: dict[Stock, Quantity] = {
    early_complex: 0 * U, late_complex: 0 * U,
    iars2: 1 * U, amino: 0 * U, marked: 0 * U, first: 0 * U, second: 0 * U,
}


# IARS2 (UniProt Q9NSE4, RHEA:11060) supplies the matrix pool read by IleCharging.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and matrix location. Assume
# shared TOM, TIM23-PAM and MPP delivery to the matrix. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "IARS2", iars2, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
