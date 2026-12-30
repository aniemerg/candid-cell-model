"""Release intact ubiquitin before the energy-consuming E1 step.

P15374 GO:0004843 (EXP 178965). PMID 25369561 reports substrate
stability dependence with human UCH-L3 and defined ubiquitin fusions.
Restrict this tracer to accessible short peptide adducts carrying one
ubiquitin each. PMC4353193 distinguishes such cleavage from editing
homopolymeric chains. No assumed recovery from every proteasome product.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_uba6 import ubiquitin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Deconjugation(Component):
    source = (
        "P15374 GO:0005829 and EC 3.4.19.12. Assume buffered water "
        "and dilute adducts. Choose 1 T mean cleavage time at 1 U enzyme "
        "to resolve release on the same timescale as UBA6 charging."
    )
    enzyme: Stock = reads_amount(U)
    adduct: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    efficiency = parameter(1 / (U * T), nonnegative=True)
    release = cycle(
        rate=efficiency * enzyme * adduct,
        per_cycle=[spend(1, adduct), form(1, peptide), form(1, free)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_uchl3", U)
adduct = cell.stock(cytosol, "short_ubiquitin_adducts", U)
peptide = cell.stock(cytosol, "uchl3_released_peptides", U)
hydrolase = Deconjugation(enzyme=active, adduct=adduct, peptide=peptide, free=ubiquitin)
supply = synthesis(active, 0.1 * U / T, source="Assume balanced replacement at 1 U.")
loss = degradation(active, 0.1 / T, source="Borrow the 10 T effective UBA6 lifetime.")
parts: tuple[Component, ...] = (hydrolase, supply, loss)
# An optional adduct pulse feeds free ubiquitin, loaded UBA6 and charged USE1.
start: dict[Stock, Quantity] = {active: 1 * U, adduct: 0 * U, peptide: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_uchl3 = measured_lifetime("UCHL3", active)
parts = life_uchl3.renew(parts)
start.update(life_uchl3.start)
