"""Human-GEM MAR03847 O75600 RHEA:20739. Model PLP-loaded sites
of matrix GCAT. UniProt notes human TDH is a pseudogene. Do not
supply the 2S amino ketoacid from threonine. Instead compare
condensation from glycine and acetyl-CoA with cleavage and decay.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_aadat import glycine
from runs.contributions.l03_pdk4 import acetyl_coa, coa
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_idh3 import co2
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AminoKetoacid(Component):
    source = (
        "Use symmetric dilute rates at the GPT2 reference scale. "
        "No equilibrium calibration. PMID 8439306 in vitro half-lives "
        "8.6 min at pH 5.9 and 140 min at pH 11.1, pKa 8.15. "
        "Approximate limits by those endpoints, weight first-order "
        "rates at assumed pH 7.8 and use local 10 min/T. Buffer H+."
    )
    enzyme: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    amine: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    k = parameter(0.5 / (U * U * T), nonnegative=True)
    decay = parameter(0.693147 * 10 * (1 / 8.6 + 0.447 / 140) / (1.447 * T), nonnegative=True)
    cleave = cycle(rate=k * enzyme * keto * free,
                   per_cycle=[move(1, free, acetyl), move(1, keto, amino)], publish_extent=True)
    condense = cycle(rate=k * enzyme * acetyl * amino,
                     per_cycle=[move(1, acetyl, free), move(1, amino, keto)], publish_extent=True)
    escape = cycle(rate=decay * keto,
                   per_cycle=[spend(1, keto), form(1, amine), form(1, gas)], publish_extent=True)


active = cell.stock(matrix, "active_plp_gcat", U)
keto = cell.stock(matrix, "2s_amino_3_oxobutanoate", U)
amine = cell.stock(matrix, "aminoacetone", U)
# Mathieson PMID 29449567 Data 2 row 6999, nondividing human
# hepatocytes 158.805 and 160.445 h. Use mean for active sites.
loss = 0.693147 / (159.625 * 6 * T)
parts: tuple[Component, ...] = (
    AminoKetoacid(enzyme=active, keto=keto, amino=glycine, free=coa, acetyl=acetyl_coa,
                  amine=amine, gas=co2),
    Access(pool=keto).named("gcat_ketoacid_access"),
    synthesis(active, 0 * U / T, source="Optional matrix GCAT pulse."),
    degradation(active, loss, source="Hepatocyte proxy with 10 min/T."),
)
# Compare citrate formation under fixed glycine and acetyl-CoA.
# Two C2 groups yield C4 or C3 plus CO2 while total CoA is retained.
start: dict[Stock, Quantity] = {active: 0 * U, keto: 0 * U, amine: 0 * U}
