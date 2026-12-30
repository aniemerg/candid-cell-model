"""Follow a cytosolic NADP+ pulse through the oxidative pentose branch.

O95336 GO:0017057 and GO:0009051. NMR study PMID 11457850 distinguishes
the initial delta lactone, spontaneous delta hydrolysis and a rearranged
gamma pool trapped over this interval. Borrow topology only. UniProt
human P11413 and P52209 supply G6PD and PGD net stoichiometry. Count
two NADPH per complete passage. Water and protons buffered. Supply
oxidized cofactor in l05_txnrd1 and follow l10_agl glucose trapping.

MAR08971. PMID 11311853 human placental G6PD Km 40 µM G6P and
20 µM NADP+, competitive NADPH Ki 17.1 µM. Assume 100 µM/U and
factorized saturation, neglecting coenzyme inhibition at high NADP+.
Thioredoxin and glutathione recycling can relieve feedback while
regenerating NADP+. Active G6PD includes its structural cofactor.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l05_txnrd1 import nadp, nadph
from runs.contributions.l10_agl import g6p
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OxidativePentoses(Component):
    source = (
        "Illustrative one T enzyme steps at unit inputs. Spontaneous hydrolysis "
        "and rearrangement each slower by one order of magnitude. Proportional "
        "competition for up to two cofactor or lactone pools per T."
    )
    first: Stock = reads_amount(U)
    hydrolase: Stock = reads_amount(U)
    last: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    delta: Stock = reads_amount(U)
    gamma: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    pentose: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    # Match original 1/T at unit G6P and NADP+ without NADPH.
    initiate = parameter(1.68 / T, nonnegative=True)
    sugar_km = parameter(0.4 * U, within=(0.001, 1000))
    nadp_km = parameter(0.2 * U, within=(0.001, 1000))
    nadph_ki = parameter(0.171 * U, within=(0.001, 1000))
    opening = parameter(1 / (U * T), nonnegative=True)
    spontaneous = parameter(0.1 / T, nonnegative=True)
    migration = parameter(0.1 / T, nonnegative=True)
    finish = parameter(1 / (U * U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    cofactor = share(donor, capacity=limit * donor, grant=proportional)
    branches = share(delta, capacity=limit * delta, grant=proportional)
    oxidize = cycle(
        rate=initiate * first * sugar / (sugar_km + sugar)
        * donor / (donor + nadp_km * (1 + product / nadph_ki)),
        per_cycle=[spend(1, sugar), spend(1, donor), form(1, delta), form(1, product)],
        publish_extent=True,
    )
    hydrolyze = flow(source=delta, target=acid, rate=(spontaneous + opening * hydrolase) * delta)
    rearrange = flow(source=delta, target=gamma, rate=migration * delta)
    decarboxylate = cycle(
        rate=finish * last * acid * donor,
        per_cycle=[spend(1, acid), spend(1, donor), form(1, product), form(1, pentose), form(1, gas)],
        publish_extent=True,
    )


g6pd, pgls, pgd, delta, gamma, gluconate, ribulose = (
    cell.stock(cytosol, name, U) for name in (
        "active_g6pd", "active_pgls", "active_pgd", "delta_6_phosphogluconolactone",
        "gamma_6_phosphogluconolactone", "phosphogluconate_6", "ribulose_5_phosphate",
    )
)
path = OxidativePentoses(first=g6pd, hydrolase=pgls, last=pgd, sugar=g6p, delta=delta,
                         gamma=gamma, acid=gluconate, pentose=ribulose, gas=gas,
                         donor=nadp, product=nadph)
parts: tuple[Component, ...] = (
    path,
    *(part for enzyme in (g6pd, pgls, pgd) for part in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced active supply."),
        degradation(enzyme, 0.1 / T, source="Assume 10 T lifetime."),
    )),
)
# Product-free pulse with equal illustrative enzyme amounts.
start: dict[Stock, Quantity] = {
    g6pd: 1 * U, pgls: 1 * U, pgd: 1 * U, delta: 0 * U, gamma: 0 * U,
    gluconate: 0 * U, ribulose: 0 * U,
}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_g6pd = measured_lifetime("G6PD", g6pd)
parts = life_g6pd.renew(parts)
start.update(life_g6pd.start)
