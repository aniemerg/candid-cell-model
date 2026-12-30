"""Follow intron-bearing tRNA-Leu through NSUN2, TSEN, RTCB and LARS1.

Reactome R-HSA-6782388 and human NSUN2 study doi:10.1038/s41586-026-10582-9
support two targets on pre-tRNA-Leu(CAA). Track C34 while the intron is
present, followed here by C48. Order is an illustrative subset. TSEN can
intercept the precursor at either stage. Subsequent steps pool the marks
without assuming an advantage in charging. Measure fully marked cleavage
separately. Each excision releases one intron and one matched exon pair.

At fixed precursor and leucine pulses vary NSUN2 activity. Compare
SAM demand, the fraction cut after both marks and RTCB delivery versus
Tyr exon ligation. Count one SAH per mark and one
leucine withdrawal per charged product.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l05_tsen as tsen, l07_rtcb as rtcb
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l05_archease import ActivatedLigation, loaded
from runs.contributions.l06_pat1 import ProlineCharging
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l11_lat2 import leucine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs import expression_sources
from runs.protein_turnover import degradation, synthesis


class LeucineProcessing(Component):
    source = (
        "Use 1/T per accessible site at unit NSUN2 and 4 U SAM as for "
        "METTL1. Borrow TSEN unit-input 1/T cleavage for all forms."
    )
    enzyme: Stock = reads_amount(U)
    cutter: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    c34: Stock = reads_amount(U)
    both: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pairs: Stock = reads_amount(U)
    intron: Stock = reads_amount(U)
    methylation = parameter(0.25 / (U * U * T), nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    _mark = methylation * enzyme * donor
    _cut = cleavage * cutter
    first = cycle(rate=_mark * bare, per_cycle=[move(1, bare, c34), move(1, donor, spent)], publish_extent=True)
    second = cycle(rate=_mark * c34, per_cycle=[move(1, c34, both), move(1, donor, spent)], publish_extent=True)
    early = cycle(rate=_cut * bare, per_cycle=[move(1, bare, pairs), form(1, intron)], publish_extent=True)
    partial = cycle(rate=_cut * c34, per_cycle=[move(1, c34, pairs), form(1, intron)], publish_extent=True)
    full = cycle(rate=_cut * both, per_cycle=[move(1, both, pairs), form(1, intron)], publish_extent=True)


class LeucineCharging(ProlineCharging):
    source = "Human LARS1 EC 6.1.1.4. Borrow EPRS1 unit-input 1/T rate and ATP-to-AMP accounting."


active, bare, c34, both, pairs, intron, joined = (
    cell.stock(nucleus, name, U) for name in (
        "active_nsun2", "pre_leu_trna", "pre_leu_trna_m5c34", "pre_leu_trna_m5c34_48",
        "leu_exon_pairs", "leu_trna_intron", "ligated_leu_trna",
    )
)
lars = cell.stock(cytosol, "active_lars1", U)
empty = cell.stock(cytosol, "free_trna_leu", U)
charged = cell.stock(cytosol, "charged_trna_leu", U)
processing = LeucineProcessing(enzyme=active, cutter=tsen.active, bare=bare, c34=c34, both=both,
                              donor=sam, spent=sah, pairs=pairs, intron=intron)
ligation = ActivatedLigation(enzyme=rtcb.active, loaded=loaded, pairs=pairs, joined=joined,
                             exported=empty, spent=rtcb.gmp).named("leu_rtcb")
charging = LeucineCharging(ligase=lars, free=leucine, empty=empty, charged=charged,
                           atp=atp_c, released=amp, phosphate=ppi)
# LARS1 (UniProt Q9P2J5, RHEA:11688) supplies the cytosol pool read by LeucineCharging.
# Delay cytosolic competence by one effective folding step. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "LARS1", lars, 0.025 * U / T,
    source='Borrow EPRS1 steady supply for 0.5 U.',
    route="folding", existing_message=True,
)
parts: tuple[Component, ...] = (
    processing, ligation, charging,
    synthesis(active, 0.1 * U / T, source="Assume steady nuclear supply at 1 U."),
    degradation(active, 0.1 / T, source="Borrow TSEN 10 T lifetime."),
    *expression_birth.parts,
    degradation(lars, 0.05 / T, source="Borrow EPRS1 20 T lifetime."),
)
start: dict[Stock, Quantity] = {
    active: 1 * U, bare: 0 * U, c34: 0 * U, both: 0 * U, pairs: 0 * U,
    intron: 0 * U, joined: 0 * U, lars: 0.5 * U, empty: 0 * U, charged: 0 * U,
}
start.update(expression_birth.start)
