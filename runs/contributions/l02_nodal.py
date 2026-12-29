"""R-HSA-1181132 and PMID 11952836. Select an ACVR2A:ALK4
surface complex with membrane CRIPTO rather than CFC1. Require
one CRIPTO per type I chain as an illustrative paired unit.
Use available mature NODAL dimers. Assume ordered preassembly
and stable commitment after ligand capture. No effect of shed
coreceptor or monomeric precursor is assigned.

Vary CRIPTO at matched NODAL and WNT3A. Compare LRP6 availability
and SMAD2 double phosphorylation. Each precomplex holds one ALK4
pair and two CRIPTO, then one ACVR2A pair. From ligand capture
also count a single dimer. Activated complexes retain two marks.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l06_acvr1c import two
from runs.contributions.l06_cripto import free
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_mstn import AlkFourSignal, one, smad2, dual, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NodalPresentation(Component):
    source = "Borrow CRIPTO:LRP6 1 T unit recruitment and 2 T dwell. Use activin A capture scale."
    helper: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    poised: Stock = reads_amount(U)
    binding = parameter(1 / (U*U*T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    capture = parameter(1 / (U*T), nonnegative=True)
    prepare = cycle(rate=binding * kinase * helper * helper,
                    per_cycle=[move(1, kinase, pair), spend(2, helper)])
    abort = cycle(rate=escape * pair, per_cycle=[move(1, pair, kinase), form(2, helper)])
    engage = cycle(rate=capture * assembled * ligand,
                   per_cycle=[move(1, assembled, poised), spend(1, ligand)], publish_extent=True)


ligand, pair, assembled, poised, active = states = tuple(cell.stock(cytosol, name, U) for name in (
    "external_nodal_dimer", "cripto_alk4_pairs", "cripto_alk4_actriia",
    "nodal_cripto_alk4_actriia", "nodal_cripto_alk4_actriia_p",
))
parts: tuple[Component, ...] = (
    NodalPresentation(helper=free, kinase=one, pair=pair, assembled=assembled, ligand=ligand, poised=poised),
    SkaPairing(first=pair, second=two, pair=assembled).named("cripto_actriia_recruit"),
    AlkFourSignal(poised=poised, active=active, substrate=smad2, product=dual,
                  donor=atp_c, spent=adp_c).named("nodal_alk4_signal"),
    *(Access(pool=s).named("nodal_" + key) for s, key in (
        (free, "cripto_access"), (pair, "alk4_access"), (assembled, "complex_access"),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
