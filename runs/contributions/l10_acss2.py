"""At fixed ACOT12, compare NAA80 transfer with and without a finite
cytosolic ACSS2 cohort. ACY1 and ACOT12 supply acetate. Each turn of
the ACOT12/ACSS2 loop restores the acetyl donor and spends ATP to AMP
and PPi. Keep this cohort separate from nuclear ACSS2. No trafficking
or second gene supply is assumed during the pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, form, parameter, reads_amount, spend
from runs.contributions.l01_naa80 import coa, donor
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l06_acy1 import acetate
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class CytosolicAcetateActivation(Component):
    source = (
        "Q9NR19, Human-GEM MAR04097, RHEA:23177. Purified recombinant "
        "human cytosolic monomer PMID 10843999. Assume independent "
        "saturation at 1 U half scales with buffered Mg and protons. "
        "Set 2.4/T for 0.3 U/T at unit inputs, matching ACOT12 at "
        "balanced ATP and ADP. No concentration calibration."
    )
    monomer: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    turnover = parameter(2.4 / T, nonnegative=True)
    ligate = cycle(
        rate=turnover * monomer * acid / (acid + 1 * U)
             * free / (free + 1 * U) * atp / (atp + 1 * U),
        per_cycle=[spend(1, acid), move(1, free, acetyl), move(1, atp, amp), form(1, ppi)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "cytosolic_active_acss2", U)
reaction = CytosolicAcetateActivation(
    monomer=active, acid=acetate, free=coa, acetyl=donor, atp=atp_c, amp=amp, ppi=ppi,
)
parts: tuple[Component, ...] = (
    reaction,
    degradation(active, 0.1 / T, source="Borrow l05_acss2 illustrative 10 T lifetime for initial cytosolic fraction."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
