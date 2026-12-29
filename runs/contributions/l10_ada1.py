"""MAR04481 RHEA:24409. Compare AMP formation and PNP substrate
after CD73 release with ENT1 exchange held available. One purine
riboside remains per turnover and one nitrogen joins cytosolic
ammonium. Keep extracellular ADA2 and its ammonium separate.
Buffer protons and water.

MAR04694 RHEA:28191. With competing 2'-deoxyadenosine compare
ADK recovery and PNP supply of hypoxanthine for HPRT1. A deoxy
purine retains its own sugar until phosphorolysis releases dR1P
to DERA via PGM2 or directly to TYMP.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from cellmodel import move
from runs.contributions.l08_ent1 import cyt
from runs.contributions.l09_ada2 import inside, base
from runs.contributions.l01_pnp import GuanosineExchange, active as pnp
from runs.contributions.l10_tymp import sugar
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_upb1 import ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class IntracellularAdenosineDeamination(Component):
    source = (
        "Human holo ADA1 PMC8725166. Borrow P00813 adenosine Km "
        "37 µM at pH 5.5, 25 C as a provisional scale only. Assume "
        "1 mM/U as for ENT1, 1/T turnover of zinc-loaded sites "
        "and equal affinity and turnover for 2'-deoxyadenosine as "
        "a proxy. Human erythrocyte adenosine Km 30 µM (PMID 10102) "
        "is comparable. Do not infer deoxy specificity from 3' analogs."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    deoxy: Stock = reads_amount(U)
    inosine_d: Stock = reads_amount(U)
    km = parameter(0.037 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    _scale = turnover * enzyme / (km + substrate + deoxy)
    deaminate = cycle(rate=_scale * substrate,
                      per_cycle=[move(1, substrate, product), form(1, nitrogen)], publish_extent=True)
    deoxy_cut = cycle(rate=_scale * deoxy,
                      per_cycle=[move(1, deoxy, inosine_d), form(1, nitrogen)], publish_extent=True)


class DeoxyinosineExchange(GuanosineExchange):
    source = (
        "Human PNP P00491, 2'-deoxyinosine phosphorolysis. Borrow "
        "l10_pnp_dg dilute 1 and 2 per U² per T for cleavage and "
        "reformation. No direct adenine release from deoxyadenosine."
    )


active = cell.stock(cytosol, "active_ada1", U)
da = cell.stock(cytosol, "deoxyadenosine", U)
di = cell.stock(cytosol, "deoxyinosine", U)
reaction = IntracellularAdenosineDeamination(enzyme=active, substrate=cyt, product=inside,
                                            nitrogen=ammonium, deoxy=da, inosine_d=di)
parts: tuple[Component, ...] = (
    reaction,
    DeoxyinosineExchange(enzyme=pnp, nucleoside=di, pi=phosphate_c, base=base, ribose=sugar),
    synthesis(active, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, da: 0 * U, di: 0 * U}
