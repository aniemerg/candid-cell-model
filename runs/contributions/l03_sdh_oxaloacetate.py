"""CPX-561 human respiratory complex II. What holds assembled enzyme idle.

Complex Portal CPX-561 (ECO:0000353, human table line 187): one each
of SDHA P31040, SDHB P21912, SDHC Q99643 and SDHD O14521 with FAD,
three iron-sulfur clusters and heme b. Human structure PMID 37098072.
The cell already limits assembly by each cofactor: FAD on SDHA in
l03_sdha, iron-sulfur on SDHB in l02_hscb and l06_samd4a, heme on the
SDHC:SDHD anchor in l03_sdhd. l03_sdhb turns succinate and Q into
fumarate and QH2 with the assembled pool. This module adds no
assembly step.

A further limit on the active assembled fraction: oxaloacetate binds
the SDHA dicarboxylate site and blocks turnover. PMID 27287543
(Stepanova 2016, mouse heart and brain membranes): Kd about 1e-8 M,
with roughly 70 percent of heart and 44 percent of brain complex II
found oxaloacetate-bound after isolation. PMID 30385511 (Fink 2018,
isolated muscle mitochondria on succinate): respiration falls as
oxaloacetate accumulates and recovers when pyruvate clears it to
citrate. Borrowed from rodent tissue for the human enzyme.

So matrix oxaloacetate, shared with MDH2, citrate synthase and
aspartate transaminase, now sets how much assembled complex II can
work. Each arrested complex also holds one oxaloacetate away from
those users. Forward and reverse turnover and TRAP1 binding see only
the free complex. Arrested complexes are not retired here. Release
within about one T returns them to l03_sdhb loss.
Mathieson PMID 29449567 half-lives (SDHB 206 to 207 h, SDHA 156 to
163 h) are already applied to the assembled complex in l03_sdhb.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_pdk4 import oxaloacetate
from runs.contributions.l03_sdhb import active
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class OxaloacetateArrest(Component):
    source = (
        "One oxaloacetate per complex. Assumed rates. The measured Kd "
        "near 1e-8 M has no mapping to U, where l03_sdha takes 100 "
        "micromolar per U for dicarboxylates. Encode tight binding "
        "by rank only: association 10/(U T) and a mean 1 T bound, so "
        "half the complex is arrested at 0.1 U free oxaloacetate. "
        "The 1 T residence stands for the minutes-scale reactivation "
        "at 10 min per T. Competition by succinate at the same site "
        "is not resolved. Complex and ligand are both conserved."
    )
    enzyme: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    arrested: Stock = reads_amount(U)
    on = parameter(10 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=on * enzyme * ligand,
                 per_cycle=[move(1, enzyme, arrested), spend(1, ligand)], publish_extent=True)
    release = cycle(rate=off * arrested,
                    per_cycle=[move(1, arrested, enzyme), form(1, ligand)])


arrested = cell.stock(matrix, "oxaloacetate_bound_complex_ii", U)
parts: tuple[Component, ...] = (
    OxaloacetateArrest(enzyme=active, ligand=oxaloacetate,
                       arrested=arrested).named("l03b_sdh_oxaloacetate_arrest"),
)
# Assembled complex II and matrix oxaloacetate keep their owners'
# policies. Illustrative: at fixed assembled complex raise matrix
# oxaloacetate, or withhold acetyl-CoA from citrate synthase, and
# compare fumarate and QH2. Total complex is active plus arrested
# plus the TRAP1-held states.
start: dict[Stock, Quantity] = {arrested: 0 * U}
