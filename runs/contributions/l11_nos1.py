"""Calcium-dependent neuronal NO synthesis feeds the cytoglobin cycle.

Follow NO plus nitrate and cytosolic citrulline versus arginine use,
including subsequent argininosuccinate formation if supplied. Compare
the same calcium pulse with and without mature NOS1 dimers.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l02_cygb import nitric_oxide
from runs.contributions.l03_orc1 import citrulline
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l06_arg1 import arginine
from runs.contributions.l10_maoa import oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NeuronalSynthase(Component):
    source = (
        "P29475 RHEA:19897 PMID 35772285. PMID 15251453 CaM-dependent "
        "activation. Assume mature coupled dimers with saturating BH4, "
        "heme, flavins and available calmodulin. Approximate fast CaM "
        "activation by half response at unit free calcium. Assume dilute "
        "cosubstrates with one NO per dimer/T at unit pools and full "
        "activation, matching cytoglobin redox scale. Water and H+ buffered."
    )
    enzyme: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    arg: Stock = reads_amount(U)
    cit: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    o2: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    activity = parameter(0.5 / (U * U * U * T), nonnegative=True)
    produce = cycle(
        rate=activity * enzyme * arg * reduced * o2 * ca / (half + ca),
        per_cycle=[move(2, arg, cit), move(3, reduced, oxidized), spend(4, o2), form(2, product)],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "coupled_nos1_dimer", U)
parts: tuple[Component, ...] = (
    NeuronalSynthase(enzyme=enzyme, ca=calcium, arg=arginine, cit=citrulline,
                      reduced=nadph, oxidized=nadp, o2=oxygen, product=nitric_oxide),
    synthesis(enzyme, 0 * U / T, source="Conditional neuronal enzyme pulse."),
    degradation(enzyme, 0.1 / T, source="Assume 10 T mean lifetime of mature dimers."),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U}
