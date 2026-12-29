"""Q9HC35. PMIDs 25740311 and 31409757 support native EML
trimers and reduced EML4 lattice affinity after mitotic NEK6/7
phosphorylation. Model two transfers at S144 and S146 on one
representative protomer as sufficient for dissociation. Treat the
low-affinity state as soluble during the pulse. Assume one protected
tubulin dimer equivalent per trimer. Hepatocyte copies and hours
do not specify the mitotic pool or model time.

Only after envelope breakdown allow the existing pore-associated
kinase cohort access to spindle EML4. Compare lattice available to
Kid and katanin. Count bound in polymer, three chains per EML4 unit
and two phosphates per marked trimer until the end of the pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l07_mis18 import renewal
from runs.contributions.l08_nup98 import nek
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SpindleExposure(Component):
    source = __doc__
    trimer: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    # Borrow Kid association and 2 T residence. Lump two transfers
    # at half the NUP98 kinase rate with buffered Mg.
    limit = parameter(2 / T, nonnegative=True)
    exits = share(bound, capacity=limit * bound, grant=proportional)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(0.5 / (U * U * T), nonnegative=True)
    capture = cycle(rate=bind * trimer * lattice,
                    per_cycle=[move(1, trimer, bound), spend(1, lattice)])
    release = cycle(rate=off * bound, per_cycle=[move(1, bound, trimer), form(1, lattice)])
    strip = cycle(rate=transfer * kinase * bound * atp * renewal.mitotic,
                  per_cycle=[move(1, bound, marked), form(1, lattice), move(2, atp, adp)],
                  publish_extent=True)


trimer = cell.stock(cytosol, "free_eml4_trimer", U)
bound = cell.stock(cytosol, "lattice_eml4_trimer", U)
marked = cell.stock(cytosol, "eml4_trimer_two_phosphates", U)
parts: tuple[Component, ...] = (
    SpindleExposure(trimer=trimer, lattice=polymer, bound=bound, kinase=nek,
                    marked=marked, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (trimer, bound, marked)}
