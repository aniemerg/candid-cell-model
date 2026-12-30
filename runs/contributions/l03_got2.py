"""Reversible transamination between shared matrix C4 and C5 pools.

R03 P00505 row 97496 (IDA), RHEA:21824. NIST Thermodynamics of
Enzyme-Catalyzed Reactions Part 6, EC 2.6.1.1, 98TEW/KIS
https://www.nist.gov/system/files/documents/srd/jpcrd564.pdf
reports aqueous K' = [oxaloacetate][glutamate]/([aspartate][2OG])
of 0.143 at 298.15 K, pH 7.13, ionic strength 0.164 mol/kg. Borrow
the dimensionless ratio in one volume, ignoring matrix activity corrections.
It constrains opposing rate requests before shared allocation caps.
"""

from runs.oligomerization import homomer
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
# GOT2 forms a 2-chain enzyme. Mature GOT2 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
got2_assembly = homomer(
    "GOT2", matrix, active, ((1, 1, 2),),
    particles=False, association=0.5 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB P00505 (GOT2), RHEA:21824. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
supply = synthesis(got2_assembly.chain, 0.05 * U / T, source="Assume balanced GOT2 delivery at 1 U.")
loss = degradation(active, 0.05 / T, source="Assume a slow 20 T effective lifetime.")
parts: tuple[Component, ...] = (exchange, supply, loss)
# Track new aspartate from a glutamate pulse. Net make_asp minus make_glu
# withdraws one oxaloacetate per aspartate from citrate synthase supply.
start: dict[Stock, Quantity] = {active: 1 * U, aspartate: 0 * U}


# GOT2 delivery ends at free chains. Assembly controls catalytic competence.
expression_birth = expression_sources.replace_supply(
    parts, "GOT2", got2_assembly.chain, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
parts = (*parts, *got2_assembly.parts)
start.update(got2_assembly.start)
