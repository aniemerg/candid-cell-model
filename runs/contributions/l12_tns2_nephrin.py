"""Q63HR2, PMID 28955049 and PMC5996060. In a podocyte pulse
resolve Y1114/Y1138 as separate available motif equivalents on
existing surface NPHS1, at most two per tail. These are distinct
from the three NCK motifs in l10_nephrin. Assume equivalent sites
and substitute its FYN for net local Src-family activity.

Compare PI3K partition between IRS1 and nephrin across TNS2 inputs.
TNS2 also resets IRS1 so do not prescribe a net PIP3 direction.
Count one motif in each state, one phosphate on each modified motif
and one kinase per docked site. No additional NPHS1 protein supply.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, form, parameter, reads_amount
from runs.contributions import l01_tns2 as irs
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nephrin import fyn
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NephrinPI3K(Component):
    source = (
        "Borrow IRS1 1 T unit marking and removal and p85 shielding. "
        "Assume membrane TNS2 reaches unbound slit-diaphragm motifs. "
        "Apply TEK lipid transfer to captured PI3K as for IRS1. "
        "Water buffered. No fit to insulin response."
    )
    kinase: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    write = parameter(1 / (U * U * T), nonnegative=True)
    erase = parameter(1 / (U * T), nonnegative=True)
    prime = cycle(rate=write * kinase * bare * atp,
                  per_cycle=[move(1, bare, marked), move(1, atp, adp)])
    reset = cycle(rate=erase * enzyme * marked, publish_extent=True,
                  per_cycle=[move(1, marked, bare), form(1, pi)])
    signal = cycle(rate=irs.path.conversion * docked * lipid * atp, publish_extent=True,
                   per_cycle=[move(1, lipid, product), move(1, atp, adp)])


bare, marked, docked = states = tuple(cell.stock(cytosol, name, U) for name in (
    "nephrin_pi3k_motif", "nephrin_pi3k_motif_py", "nephrin_py_pi3k",
))
parts: tuple[Component, ...] = (
    NephrinPI3K(kinase=fyn, enzyme=irs.active, bare=bare, marked=marked, docked=docked,
                lipid=irs.pip2, product=irs.pip3, atp=irs.atp_c, adp=irs.adp_c, pi=irs.phosphate_c),
    irs.EffectorBinding(site=marked, free=irs.free, bound=docked).named("nephrin_pi3k"),
    Access(pool=marked).named("nephrin_pi3k_motif_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
