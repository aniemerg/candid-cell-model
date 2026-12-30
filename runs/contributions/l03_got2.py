"""Reversible transamination between shared matrix C4 and C5 pools.

R03 P00505 row 97496 (IDA), RHEA:21824. NIST Thermodynamics of
Enzyme-Catalyzed Reactions Part 6, EC 2.6.1.1, 98TEW/KIS
https://www.nist.gov/system/files/documents/srd/jpcrd564.pdf
reports aqueous K' = [oxaloacetate][glutamate]/([aspartate][2OG])
of 0.143 at 298.15 K, pH 7.13, ionic strength 0.164 mol/kg. Borrow
the dimensionless ratio in one volume, ignoring matrix activity corrections.
It constrains opposing rate requests before shared allocation caps.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l03_ears2 import glutamate
from runs.contributions.l03_pdk4 import oxaloacetate
from runs.contributions.l10_idh3 import alpha_ketoglutarate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixAspartateTransfer(Component):
    source = (
        "Assume active PLP-loaded GOT2, linear response to each substrate "
        "at low availability, with synthetic 1/T aspartate production "
        "per unit oxaloacetate at unit glutamate and enzyme."
    )
    enzyme: Stock = reads_amount(U)
    asp: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    oaa: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    make_glu = cycle(
        rate=0.143 * activity * enzyme * asp * keto,
        per_cycle=[spend(1, asp), spend(1, keto), form(1, oaa), form(1, glu)],
        publish_extent=True,
    )
    make_asp = cycle(
        rate=activity * enzyme * oaa * glu,
        per_cycle=[spend(1, oaa), spend(1, glu), form(1, asp), form(1, keto)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_got2", U)
aspartate = cell.stock(matrix, "aspartate", U)
exchange = MatrixAspartateTransfer(enzyme=active, asp=aspartate, keto=alpha_ketoglutarate,
                                   oaa=oxaloacetate, glu=glutamate)
supply = synthesis(active, 0.05 * U / T, source="Assume balanced GOT2 delivery at 1 U.")
loss = degradation(active, 0.05 / T, source="Assume a slow 20 T effective lifetime.")
parts: tuple[Component, ...] = (exchange, supply, loss)
# Track new aspartate from a glutamate pulse. Net make_asp minus make_glu
# withdraws one oxaloacetate per aspartate from citrate synthase supply.
start: dict[Stock, Quantity] = {active: 1 * U, aspartate: 0 * U}


# GOT2 (UniProt P00505, RHEA:21824) supplies the matrix pool read by
# MatrixAspartateTransfer.
# Combine matrix entry and maturation into one effective transit. Direct one chain to the
# free pool before assembly of 2 copies. Only the assembled pool supplies activity.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "GOT2", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
