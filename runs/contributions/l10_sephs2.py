"""For a finite intracellular reduced selenium cohort compare
SEPSECS access at fixed ATP and varying SEPHS2. Count one selenium
equivalent delivered per turn. ATP's three phosphates end in AMP,
soluble Pi and selenophosphate. Water and protons buffered.
"""
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l05_eefsec import donor
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SeleniumActivation(Component):
    source = (
        "Q99611 RHEA:18737 PMID 15534230. Use only mature SEPHS2 "
        "for synthesis (PMID 29715549), lumping the ADP intermediate. "
        "Assume unit-stock transfer over 1 T. Niu PMID 35579278 EV2 "
        "Tab3 hepatocyte median 456000 total copies/cell does not "
        "establish competent fraction, ploidy or copies per U."
    )
    enzyme: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=activity * enzyme * available * atp,
                     per_cycle=[move(1, available, activated), move(1, atp, amp), form(1, pi)],
                     publish_extent=True)


active = cell.stock(cytosol, "active_sephs2", U)
available = cell.stock(cytosol, "endogenous_reduced_selenium", U)
route = SeleniumActivation(enzyme=active, available=available, activated=donor,
                           atp=atp_c, amp=amp, pi=phosphate_c)
# SEPHS2 forms a 2-chain enzyme. Mature SEPHS2 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
sephs2_assembly = homomer(
    "SEPHS2", cytosol, active, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB Q99611 (SEPHS2), RHEA:18737, oligomer inferred by similarity. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    route,
    synthesis(sephs2_assembly.chain, 0 * U / T, source="Preexisting enzyme only. Omit its own Sec-dependent renewal."),
    degradation(active, 0.05 / T, source="Assume 20 T persistence over finite donor pulse."),
)
start: dict[Stock, Quantity] = {active: 1 * U, available: 0 * U}
parts = (*parts, *sephs2_assembly.parts)
start.update(sephs2_assembly.start)
