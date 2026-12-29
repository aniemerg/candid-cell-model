"""R-HSA-8952618. Select cytosolic SCF-FBXL14, DCUN1D2 and
N-acetyl UBE2M. Represent COMMDs:CCDC22 by available intact CCC
with passenger CCDC93. Compare Commander assembly and Pol I
disposal at fixed positioned donor. Count scaffold in every
intermediate, CCC in tethered through modified, DCUN1D2 in docked
and modified. NEDD8 stays on activated complexes through exchange.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_commd1 import ccc
from runs.contributions.l09_dcun1d2 import bound, factor, free
from runs.contributions.l09_polr1a import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CulOneRelay(Component):
    source = (
        "PMID 18805092 supports NEDD8-dependent activation. Use a "
        "supplemental assembled SKP1-CUL1-RBX1-FBXL14 cohort. Borrow "
        "1/(U T) capture and 0.5/T escape. Assume 1 T transfer, then "
        "2 T for partner release and nuclear delivery, transport work "
        "implicit. No added preactivated SCF."
    )
    scaffold: Stock = reads_amount(U)
    support: Stock = reads_amount(U)
    tethered: Stock = reads_amount(U)
    positioned: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / T, nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(rate=on * scaffold * support,
                     per_cycle=[move(1, scaffold, tethered), spend(1, support)])
    detach = cycle(rate=off * tethered,
                   per_cycle=[move(1, tethered, scaffold), form(1, support)])
    dock = cycle(rate=on * tethered * positioned,
                 per_cycle=[move(1, tethered, docked), spend(1, positioned)])
    activate = cycle(rate=transfer * docked,
                     per_cycle=[move(1, docked, modified), form(1, discharged)], publish_extent=True)
    deliver = cycle(rate=release * modified,
                    per_cycle=[move(1, modified, active), form(1, support), form(1, cofactor)])


scaffold, tethered, docked, modified = states = tuple(cell.stock(cytosol, name, U) for name in (
    "unmodified_scf_fbxl14", "ccc_scf_fbxl14", "ccc_scf_fbxl14_dcun1d2_loaded",
    "ccc_nedd8_scf_fbxl14_dcun1d2",
))
parts: tuple[Component, ...] = (
    CulOneRelay(scaffold=scaffold, support=ccc, tethered=tethered, positioned=bound,
                docked=docked, discharged=free, modified=modified, cofactor=factor, active=active),
    Access(pool=ccc).named("available_ccc_access"),
    Access(pool=tethered).named("ccc_scf_fbxl14_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
