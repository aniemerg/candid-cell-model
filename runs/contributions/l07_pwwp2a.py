"""PWWP2A redirects deacetylase capacity to K36-associated chromatin.

Q96N64 IDA 622939–41 identifies NuRD binding and H3K36me3 reading.
doi:10.1038/s41467-018-06235-9, nucleosome pull-down and mouse ESC
ChIP, motivates a distinct MTA-HDAC subcomplex excluding MBD2/3.
Assume reversible repartition from the existing NuRD cohort, buffering
the other subunits on release and return. The recruited state is not
intact NuRD. Its K9 targeting is motivated by the reported increase
in H3K9ac upon PWWP2A/B loss. Omit additional local K27 activity here.

Give 1 U K36me3 and 0.5 U SAGA donor. Compare 0 and 1 U available
PWWP2A via free NuRD, recruited DNMT3B, K9ac and K27ac. Docks are
shared recruitment opportunities. No K36 mark is spent or protected.
Each retained unit reserves a reader, a deacetylase and a dock.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import protein_turnover as pt
from runs.acetylation import Deacetylation
from runs.contributions import l07_kdm4a as k, l07_saga as s
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus, nurd


class PwwpCapture(Component):
    source = (
        "Q96N64. Lump partner exchange and localization using shared K36 "
        "reader kinetics at 1 U available NuRD. Closed PWWP2A cohort."
    )
    reader: Stock = reads_amount(U)
    source_complex: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    docks: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=assembly * reader * source_complex * signal * docks,
        per_cycle=[spend(1, reader), spend(1, source_complex), spend(1, docks), form(1, active)],
    )
    disperse = cycle(
        rate=release * active,
        per_cycle=[spend(1, active), form(1, reader), form(1, source_complex), form(1, docks)],
    )


class LocalK9Removal(Deacetylation):
    source = "PMC6143588. Borrow NuRD activity for K9. Water and acetate implicit."


reader = cell.stock(nucleus, "free_pwwp2a", U)
bound = cell.stock(nucleus, "pwwp2a_mta_hdac_recruited", U)
start: dict[Stock, Quantity] = {reader: 1 * U, bound: 0 * U}
capture = PwwpCapture(reader=reader, source_complex=nurd, signal=k.me3, docks=k.docks, active=bound)
erase = LocalK9Removal(catalyst=bound, substrate=s.k9_ac, recovered=s.k9_free)
parts: tuple[Component, ...] = (
    capture, erase, RemodelerAccess(pool=nurd).named("nurd_access"),
    pt.synthesis(nurd, 0.05 * U / T, source="Assume assembly balances initial loss."),
    pt.degradation(nurd, 0.05 / T, source="Assume 20 T lifetime in NuRD. Recruited units protected."),
)
