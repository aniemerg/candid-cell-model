"""Q9H6R3 RHEA:20373, Human-GEM MAR03796. PMID 28003429
reports Km 0.19 mM for propionate with purified recombinant rat
ACSS3. Borrow as apparent first-step scale for human matrix sites
at illustrative 1 mM/U propionate. Assume rapid PPi removal by
PPA2 makes adenylation effectively forward. Buffer H+ and Mg.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l03_pdk4 import coa
from runs.contributions.l03_rars2 import amp, ppi
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_m
from runs.contributions.l10_propionyl import propionyl
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PropionateActivation(Component):
    source = (
        "Assume ATP and CoA half responses at 1 U. Two serial 4/T "
        "steps preserve the old 2/T maximal throughput at saturating "
        "inputs without products. Assume equal limiting forward and "
        "reverse transfer rates and unit AMP and acyl half responses."
    )
    enzyme: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    acyl: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    turnover = parameter(4 / T, nonnegative=True)
    half = parameter(0.19 * U, within=(0.001, 1000))
    reverse = parameter(4 / T, nonnegative=True)
    adenylate = cycle(
        rate=turnover * enzyme * acid / (half + acid) * atp / (1 * U + atp),
        per_cycle=[spend(1, acid), move(1, enzyme, bound), spend(1, atp), form(1, ppi)],
        publish_extent=True,
    )
    activate = cycle(rate=turnover * bound * free / (1 * U + free),
                     per_cycle=[move(1, bound, enzyme), move(1, free, acyl), form(1, amp)],
                     publish_extent=True)
    recover = cycle(rate=reverse * enzyme * amp / (1 * U + amp) * acyl / (1 * U + acyl),
                    per_cycle=[move(1, enzyme, bound), move(1, acyl, free), spend(1, amp)],
                    publish_extent=True)


active = cell.stock(matrix, "active_acss3", U)
bound = cell.stock(matrix, "acss3_propionyl_amp", U)
acid = cell.stock(matrix, "propionate", U)
# Mathieson PMID 29449567 Data 2 row 6694, nondividing human
# hepatocytes 111.1 and 123.14 h. Assume 10 min/T as for CPT2.
loss = 0.693147 / (117.12 * 6 * T)
parts: tuple[Component, ...] = (
    PropionateActivation(enzyme=active, bound=bound, acid=acid, free=coa, acyl=propionyl,
                         atp=atp_m, amp=amp, ppi=ppi),
    Access(pool=active).named("matrix_free_acss3_access"),
    synthesis(active, loss * (1 * U), source="Balance unit free enzyme at rest."),
    degradation(active, loss, source="Hepatocyte proxy for free sites. Protect bound enzyme."),
)
# At low CoA count one C3, one adenylate and one ACSS3 site per
# bound intermediate. Only net transfer yields AMP and PCC substrate.
start: dict[Stock, Quantity] = {active: 1 * U, bound: 0 * U, acid: 0 * U}


# ACSS3 (UniProt Q9H6R3, RHEA:20373) supplies the matrix pool read by PropionateActivation.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and matrix location. Assume
# shared TOM, TIM23-PAM and MPP delivery to the matrix. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "ACSS3", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
