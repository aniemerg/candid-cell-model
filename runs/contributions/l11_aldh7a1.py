"""Matrix ALDH7A1 links lysine degradation, aldehyde supply and NADH.

Vary matrix nonanal at fixed AASS lysine input. Compare aminoadipate
and respiratory NADH availability. Each oxidized chain remains in its
own acid pool and reduces one NAD. Buffer water and protons.
"""
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_aass import allysine
from runs.contributions.l03_oxidation import nad, nadh
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class MatrixAntiquitin(Component):
    source = (
        "P49419 RHEA:69759. PMID 20207735 Table 1, purified human "
        "ALDH7A1 with NAD+. Nonanal and aminoadipic semialdehyde "
        "respectively had Km 28.5 and 169 micromolar and Vmax 364.9 "
        "and 276.2 nmol NADH/min/mg. Apply l03_aass local assumption "
        "100 micromolar/U, giving 0.285 and 1.69 U. Borrow Vmax ratio "
        "only, scaling nonanal to 1/T per site at saturating aldehyde "
        "and unit NAD. Assume competing accessible matrix substrates, "
        "linear cofactor dependence and all allysine in open form."
    )
    enzyme: Stock = reads_amount(U)
    allysine: Stock = reads_amount(U)
    nonanal: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    aminoacid: Stock = reads_amount(U)
    nonanoate: Stock = reads_amount(U)
    turnover = parameter(1 / (U * T), nonnegative=True)
    _c9 = nonanal / (0.285 * U)
    _c6 = allysine / (1.69 * U)
    _rate = turnover * enzyme * nad / (1 + _c9 + _c6)
    oxidize = cycle(rate=_rate * _c9,
                    per_cycle=[move(1, nonanal, nonanoate), move(1, nad, nadh)], publish_extent=True)
    salvage = cycle(rate=_rate * (276.2 / 364.9) * _c6,
                    per_cycle=[move(1, allysine, aminoacid), move(1, nad, nadh)], publish_extent=True)


enzyme = cell.stock(matrix, "active_aldh7a1", U)
nonanal = cell.stock(matrix, "nonanal", U)
nonanoate = cell.stock(matrix, "nonanoate", U)
aminoacid = cell.stock(matrix, "alpha_aminoadipate", U)
route = MatrixAntiquitin(enzyme=enzyme, allysine=allysine, nonanal=nonanal, nad=nad,
                        nadh=nadh, aminoacid=aminoacid, nonanoate=nonanoate)
# ALDH7A1 forms a 4-chain enzyme. Mature ALDH7A1 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
aldh7a1_assembly = homomer(
    "ALDH7A1", matrix, enzyme, ((1, 1, 2), (2, 2, 4)),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=1 / U, loss=0.025 / T,
    source=("UniProtKB P49419 (ALDH7A1), RHEA:12308. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
supply = synthesis(aldh7a1_assembly.chain, 0.05 * U / T, source="Assume balanced matrix import at unit enzyme.")
loss = degradation(enzyme, 0.05 / T, source="Borrow AASS 20 T lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {enzyme: 1 * U, nonanal: 0 * U, nonanoate: 0 * U, aminoacid: 0 * U}
parts = (*parts, *aldh7a1_assembly.parts)
start.update(aldh7a1_assembly.start)
