"""P11172 GO:0004588 and RHEA:11596. UniProt P11172 describes
two domains on one human protein. Use the same active UMPS amount
for both steps and leave OMP free. UniProt P30085 supports CMPK1
phosphorylation of UMP. Follow only that substrate in this comparison.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l02_dolichol import ump
from runs.contributions.l02_glycan import udp
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l05_cad import orotate
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_nampt import prpp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PyrimidineCompletion(Component):
    source = (
        "Assume rapid nucleocytosolic PRPP exchange. Share with salvage "
        "at two pool turnovers per T. Forward operation with buffered Mg "
        "and protons. Assume 1 T at unit partners for each step to match "
        "the shared NDP kinase timescale. No physical seconds calibration."
    )
    synthase: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    ribose: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(ribose, capacity=ceiling * ribose, grant=proportional)
    addition = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(1 / (U * T), nonnegative=True)
    phosphorylation = parameter(1 / (U * U * T), nonnegative=True)
    attach = cycle(rate=addition * synthase * base * ribose,
                   per_cycle=[spend(1, base), spend(1, ribose), form(1, intermediate), form(1, released)])
    decarboxylate = cycle(rate=removal * synthase * intermediate,
                          per_cycle=[move(1, intermediate, mono), form(1, carbon)], publish_extent=True)
    charge = cycle(rate=phosphorylation * kinase * mono * atp,
                   per_cycle=[move(1, mono, di), move(1, atp, adp)], publish_extent=True)


umps = cell.stock(cytosol, "active_umps", U)
cmpk1 = cell.stock(cytosol, "active_cmpk1", U)
omp = cell.stock(cytosol, "orotidine_monophosphate", U)
completion = PyrimidineCompletion(synthase=umps, kinase=cmpk1, base=orotate, ribose=prpp,
                                  released=ppi, intermediate=omp, mono=ump, carbon=gas,
                                  di=udp, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (completion, *(
    p for e in (umps, cmpk1) for p in (
        synthesis(e, 0.1 * U / T, source="Assume steady supply at one U."),
        degradation(e, 0.1 / T, source="Borrow 10 T DHODH model lifetime."),
    )
))
start: dict[Stock, Quantity] = {umps: 1 * U, cmpk1: 1 * U, omp: 0 * U}
