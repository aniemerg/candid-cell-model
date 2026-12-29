"""Proline-derived carbon joins the matrix glutamate pool used by EARS2.

P30038 GO:0003842 and GO:0004029. Human ALDH4A1 UniProt P30038
Function and EC 1.2.1.88 support net oxidation of glutamate gamma-
semialdehyde. Treat P5C and the open aldehyde as one rapidly equilibrating
pool. The effective coefficient includes the open fraction. Restrict to
NAD+, with water and protons buffered. No independent glutamate pool
for acetylation. The two matrix charging routes see the same product.

R-HSA-70674 ALDH4A1 dimer, with R-HSA-6784402. PMID 3944130, enzyme
purified from human liver: a dimer of about 70 kDa subunits. P5C and
hydroxy-P5C oxidation both use the assembled enzyme, so the active
unit is now built from two imported chains instead of being supplied
whole. Chain supply then limits both oxidations and the glutamate
and NADH they give. No monomer activity is assumed. Mathieson
PMID 29449567 Data 2 row 184, 192.409 and 234.845 h in hepatocytes,
is not applied. The assumed 10 T clock is kept so the default is
unchanged. Implemented, not executed.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l03_ears2 import glutamate
from runs.contributions.l09_turnover import Access
from runs.contributions.l03_oxidation import nad, nadh


class P5COxidation(Component):
    source = (
        "P30038. Assume a dilute pulse with 0.5/T fractional oxidation "
        "at unit active enzyme and NAD+, comparable to matrix NAD use."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    oxidize = cycle(
        rate=activity * enzyme * precursor * oxidized,
        per_cycle=[spend(1, precursor), spend(1, oxidized), form(1, product), form(1, reduced)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_aldh4a1", U)
p5c = cell.stock(matrix, "p5c_and_glutamate_semialdehyde", U)
oxidation = P5COxidation(enzyme=active, precursor=p5c, oxidized=nad, reduced=nadh, product=glutamate)
class Dimerization(Component):
    source = (
        "Assumed. Two chains per dimer, second order in free chain at "
        "1/(U T), stable once formed. No measured association rate."
    )
    chain: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    joining = parameter(1 / (U * T), nonnegative=True)
    pair = cycle(rate=joining * chain * chain,
                 per_cycle=[spend(2, chain), form(1, dimer)], publish_extent=True)


# Rest point, arithmetic in U and T. Dimer loss 0.1/T at 1 U needs
# 0.1 U/T of dimers, so free chain rests at its square root,
# 0.316228 U. Supply is two per dimer plus the free loss:
# 0.2 + 0.0316228 = 0.2316228 U/T. Replaces the direct supply of
# active enzyme. Absorbs translation, import and processing.
# No Translation makes ALDH4A1.
chain = cell.stock(matrix, "free_aldh4a1_chain", U)
assembly = Dimerization(chain=chain, dimer=active).named("l03b_aldh4a1_dimer_assembly")
supply = synthesis(chain, 0.2316228 * U / T, source="Balance 1 U dimers and free chain loss.")
loss = degradation(active, 0.1 / T, source="Assume a 10 T lifetime, longer than substrate use.")
parts: tuple[Component, ...] = (
    supply, loss, oxidation, assembly,
    Access(pool=chain).named("l03b_free_aldh4a1_chain_access"),
    degradation(chain, 0.1 / T, source="Assumed 10 T mean life of an unassembled chain."),
)
# Pulse the precursor explicitly to isolate competition for matrix NAD+.
start: dict[Stock, Quantity] = {active: 1 * U, p5c: 0 * U, chain: 0.316228 * U}
