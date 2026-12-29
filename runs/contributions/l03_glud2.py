"""MAR03802. Add reductive amination to existing GLUD1 and
the optional neural GLUD2 pulse. PMID 22658952 reports purified
human GDH2 basal activity 3–8% of maximum. Select 5%. Compare
equal active sites by replacing a fraction of GLUD1 with GLUD2.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l10_glud1 as g
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


def amination(basal_rate, enhancement, include_oxidation=False):
    class ReductiveAmination(Component):
        source = (
            "Borrow forward ADP activation for both directions to "
            "avoid an ADP-dependent equilibrium shift. Assume equal "
            "requests at unit reactants. Buffer H+, water and the "
            "NH3 fraction of matrix ammonium. Dilute pulse only."
        )
        enzyme: Stock = reads_amount(U)
        amino: Stock = reads_amount(U)
        keto: Stock = reads_amount(U)
        nitrogen: Stock = reads_amount(U)
        oxidized: Stock = reads_amount(U)
        reduced: Stock = reads_amount(U)
        adp: Stock = reads_amount(U)
        basal = parameter(basal_rate, nonnegative=True)
        gain = parameter(enhancement, nonnegative=True)
        half = parameter(1 * U, within=(0.001, 1000))
        _rate = basal * enzyme * (1 + gain * adp / (half + adp))
        recover = cycle(rate=_rate * keto * reduced * nitrogen / (1 * U),
                        per_cycle=[move(1, keto, amino), move(1, reduced, oxidized), spend(1, nitrogen)],
                        publish_extent=True)
        if include_oxidation:
            oxidize = cycle(rate=_rate * amino * oxidized,
                            per_cycle=[move(1, amino, keto), move(1, oxidized, reduced), form(1, nitrogen)],
                            publish_extent=True)
    return ReductiveAmination


class NeuralGlutamateOxidation(amination(0.025 / (U * U * T), 19, include_oxidation=True)):
    source = (
        "Apply 5% basal fraction to both NAD-linked directions "
        "with matched GLUD1 maximum 0.5/(U² T) and ADP midpoint "
        "1 U. Hold leucine and GTP implicit. Buffer water and H+."
    )



active = cell.stock(matrix, "active_glud2_sites", U)
inputs = dict(amino=g.glutamate, keto=g.alpha_ketoglutarate, nitrogen=g.ammonium,
              oxidized=g.nad, reduced=g.nadh, adp=g.adp_m)
route = NeuralGlutamateOxidation(enzyme=active, **inputs)
parts: tuple[Component, ...] = (
    route,
    amination(0.25 / (U * U * T), 1)(enzyme=g.active, **inputs).named("glud1_amination"),
    Access(pool=g.ammonium).named("matrix_ammonium_access"),
    # Retirement here and leucine activation in l03_glud2_leucine both draw.
    Access(pool=active).named("l03_glud2_site_access"),
    synthesis(active, 0 * U / T, source="Optional neural cohort."),
    degradation(active, 0.05 / T, source="Borrow GLUD1 mean lifetime of 20 T."),
)
# Each net reductive event withholds one N from CPS1, one NADH
# from complex I and restores one glutamate for EARS2.
start: dict[Stock, Quantity] = {active: 0 * U}
