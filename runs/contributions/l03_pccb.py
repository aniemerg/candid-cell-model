"""Follow imported PCCB into the existing matrix carboxylase pool.

R03 P05166 row 126882 (IDA), CPX-6169 roster and Complex properties.
PMID 20725044 used a bacterial chimera crystal structure and human PCC
cryo-EM (15 angstrom). The architecture supports a beta hexamer core.
Treat core formation followed by alpha recruitment as a hypothetical
order. Each active U is one holoenzyme, retaining the existing effective
rate per assembled complex. Count alpha as already biotinylated.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l10_propionyl import pcc
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PCCAssembly(Component):
    source = (
        "Pooled assembly at continuous amounts. Approximate dimerization "
        "and dimer clustering as successive first-order transfers of chain "
        "equivalents, then lump six alpha captures into one completion. "
        "Each stage has a synthetic 1 T mean wait at the 6 U alpha reference."
    )
    beta: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    pairing = parameter(1 / T, nonnegative=True)
    clustering = parameter(1 / T, nonnegative=True)
    binding = parameter(1 / (6 * U * T), nonnegative=True)
    pair = cycle(rate=pairing * beta * 0.5, per_cycle=[spend(2, beta), form(1, dimer)])
    cluster = cycle(rate=clustering * dimer * (1 / 3), per_cycle=[spend(3, dimer), form(1, core)])
    complete = cycle(
        rate=binding * core * alpha,
        per_cycle=[spend(1, core), spend(6, alpha), form(1, active)],
        publish_extent=True,
    )


beta = cell.stock(matrix, "free_pccb", U)
dimer = cell.stock(matrix, "pccb_dimer", U)
core = cell.stock(matrix, "pccb_hexamer", U)
alpha = cell.stock(matrix, "biotinylated_pcca", U)
assembly = PCCAssembly(beta=beta, dimer=dimer, core=core, alpha=alpha, active=pcc)
supply = synthesis(beta, 0 * U / T, source="Closed PCCB pulse. Optional continued delivery.")
loss = degradation(beta, 0.05 / T, source="Assume 20 T free lifetime and stable assemblies.")
parts: tuple[Component, ...] = (assembly, supply, loss)
# For a replacement cohort withhold the existing PCC start and compare
# 3 versus 6 U free beta under the same propionyl pulse. Beta accounting
# weights free, dimer, core and active by 1, 2, 6 and 6, respectively.
start: dict[Stock, Quantity] = {beta: 0 * U, dimer: 0 * U, core: 0 * U, alpha: 6 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_pccb = measured_lifetime("PCCB", beta)
parts = life_pccb.renew(parts)
start.update(life_pccb.start)
