"""Q05209 and Q14161. PMID 16317044 identifies PKL as PTP-PEST
substrate and supports paxillin-dependent signaling. PMID 19776348
links PKL tyrosine phosphorylation to paxillin binding in stimulated
fibroblasts. Model the focal adhesion isoform, distinct from l11_git2
Golgi GIT2-short. Assume PTPN12 can access paxillin-bound PKL and
removing the last effective phosphotyrosine releases it. No exact site
or obligate ternary complex inferred. Water and protons buffered.

At fixed marked PKL pulse compare paxillin available for PARVA capture
as PTPN12 varies. Count one PKL and one paxillin per complex. The
loss of free plus bound marked PKL equals phosphate release.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_parva_pxn import pxn
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_ptpn12 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PklRelease(Component):
    source = __doc__
    phosphatase: Stock = reads_amount(U)
    paxillin: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    # Assume 1 T recruitment at unit inputs, 2 T mean residence.
    # Borrow mobile BCAR1 turnover for the accessible complex.
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(occupied, capacity=ceiling * occupied, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    bind = cycle(rate=association * marked * paxillin,
                 per_cycle=[move(1, marked, occupied), spend(1, paxillin)])
    leave = cycle(rate=release * occupied, per_cycle=[move(1, occupied, marked), form(1, paxillin)])
    erase = cycle(rate=activity * phosphatase * occupied, publish_extent=True,
                  per_cycle=[move(1, occupied, bare), form(1, paxillin), form(1, pi)])


marked, occupied, bare = (
    cell.stock(cytosol, name, U) for name in (
        "adhesion_pkl_py", "adhesion_pkl_py_paxillin", "adhesion_pkl_dephosphorylated",
    )
)
parts: tuple[Component, ...] = (
    PklRelease(phosphatase=active, paxillin=pxn, marked=marked, occupied=occupied, bare=bare, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (marked, occupied, bare)}
