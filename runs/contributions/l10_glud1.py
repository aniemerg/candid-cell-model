"""Matrix oxidative deamination links glutamate allocation to NADH supply.

R03 P00367 GO:0005759 TAS 96540–5 and GO:0004352 IDA 96500–1.
Restrict this pulse to the NAD+ reaction, RHEA:15133. NADP+ also has
support (EXP 96507) but is excluded by design. Ignore reductive amination
during this initial forward interval. Buffer water and H+. One amino group
yields one ammonium and one five-carbon skeleton passes to 2-oxoglutarate.
Compare EARS2 charging and complex I turnover at the same glutamate input.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_nit2 import ammonium
from runs.contributions.l03_ears2 import glutamate
from runs.contributions.l03_oxidation import nad, nadh
from runs.contributions.l10_exchange import adp_m
from runs.contributions.l10_idh3 import alpha_ketoglutarate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixGlutamateOxidation(Component):
    source = (
        "Borrow saturable ADP activation from beta-cell GDH1 model "
        "doi:10.1152/japplphysiol.01077.2017. Use an illustrative midpoint "
        "of 1 U, without mapping its ~200 micromolar estimate onto this "
        "cell. Assume twofold maximal enhancement and 4 T basal wait with "
        "unit enzyme and NAD+. GTP gating is in l10_glud1_gtp and "
        "leucine opening in l03_glud1_leucine."
    )
    enzyme: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    basal = parameter(0.25 / (U * U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    gain = parameter(1, nonnegative=True)
    oxidize = cycle(
        rate=basal * enzyme * amino * oxidized * (1 + gain * adp / (half + adp)),
        per_cycle=[move(1, amino, keto), move(1, oxidized, reduced), form(1, nitrogen)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_glud1", U)
reaction = MatrixGlutamateOxidation(
    enzyme=active, amino=glutamate, keto=alpha_ketoglutarate, nitrogen=ammonium,
    oxidized=nad, reduced=nadh, adp=adp_m,
)
# l10_glud1_gtp keeps a second unit GTP-closed at rest and retires it at
# the same rate. Supply both so that 1 U stays open at the default state.
# Measured: non-dividing primary human hepatocyte GLUD1 half-lives 389.893
# and 407.752 h (Mathieson et al., PMID 29449567, row 1809, gene-level).
# Mean on a 10 min per T clock, replacing an assumed 20 T lifetime. Every
# modified or closed GLUD1 form uses the same value.
retirement = 0.693147 / (398.8225 * 6 * T)
supply = synthesis(active, retirement * (2 * U), source="Assume balanced synthesis, import and assembly of 1 U open and 1 U GTP-closed.")
loss = degradation(active, retirement, source="Measured hepatocyte half-life, PMID 29449567 row 1809.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U}
