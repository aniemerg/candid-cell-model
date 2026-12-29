"""R-HSA-5665982. Couple a PFN2 route to actin-sensitive MKL1 import.

PMID 12805219 (VASP) and PMC3500527 (EVL and PFN2). Select EVL as
in Reactome. One RhoA-GTP, DIAPH1 dimer and already terminal EVL
tetramer per effective complex. Reuse the l12_evl end and bound
terminal ACTB. Each elongation transfers another monomer into filament
and returns its profilin, assuming nucleotide buffered. The RhoA stays
GTP-loaded and inaccessible to GAP until dissociation.

PMID 12732141. Resolve competition via the free monomer pool, without
requiring a stable profilin-MKL1 ternary. One representative inhibitory
ACTB per MKL1. At equal cytosolic MKL1 vary RhoA-GTP and follow both
EVL extension routes, MKL1 nuclear arrival and SRF occupancy. Count
terminal ACTB in both end states, and inhibitory ACTB separately.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_pfn2 import bound, free
from runs.contributions.l02_arhgap18 import signal, dimers, filament
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l07_mkl1 import mkl1
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_evl import growing
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell


class DiaEnd(Component):
    source = (
        "Borrow MEMO1 ternary recruitment in 1 T at unit partners "
        "and 2 T residence. Assume PFN2 extension on the EVL scale "
        "1/(U T). Assume exposed MKL1 imports in 1 T without export."
    )
    rho: Stock = reads_amount(U)
    dia: Stock = reads_amount(U)
    end: Stock = reads_amount(U)
    joint: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    profilin: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    bind = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    extension = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    engage = cycle(rate=bind * rho * dia * end,
                   per_cycle=[move(1, end, joint), spend(1, rho), spend(1, dia)])
    escape = cycle(rate=off * joint,
                   per_cycle=[move(1, joint, end), form(1, rho), form(1, dia)])
    grow = cycle(rate=extension * joint * cargo, publish_extent=True,
                 per_cycle=[move(1, cargo, polymer), form(1, profilin)])
    enter = flow(source=exposed, target=nuclear, rate=transit * exposed, publish_total=True)


class ActinRetention(TransContact):
    source = "Assume reversible retention at 1/(U T) and 2 T residence."


exposed, retained, joint = states = tuple(cell.stock(cytosol, label, U) for label in (
    "cytosolic_mkl1", "actb_retained_mkl1", "rhoa_gtp_diaph1_evl_terminal_actb",
))
parts: tuple[Component, ...] = (
    DiaEnd(rho=signal, dia=dimers, end=growing, joint=joint, cargo=bound,
           profilin=free, polymer=filament, exposed=exposed, nuclear=mkl1),
    ActinRetention(receptor=exposed, sites=actb_protein, occupied=retained),
    Access(pool=exposed).named("cytosolic_mkl1_access"),
    Access(pool=growing).named("terminal_evl_access"),
    Access(pool=dimers).named("diaph1_dimer_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
