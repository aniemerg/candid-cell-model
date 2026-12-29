"""Separate MRIP-dependent phosphatase retention from NUAK2 transfer.

At matched MRIP compare light-chain reset with kinase transfer on or
off. Compare against no NUAK2 to isolate sequestration. Each held
assembly contains one PP1, MYPT1, MRIP and NUAK2. Count a separate
phosphate in marked complexes, distinct from ROCK2 Thr696.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_mypt1 import active
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class MyptRetention(Component):
    source = (
        "Q9H093. PMID 18023418 supports MYPT1 phosphorylation outside "
        "ROCK sites. PMID 21242312 supports kinase-independent regulation "
        "via MRIP. Borrow this mechanism for the MYPT1 reporter. Assume "
        "concerted capture, no light-chain access while bound, one "
        "representative mark and rapid phosphate removal upon release. "
        "Borrow MYPT1 1 T encounters at unit inputs and 2 T dwell. "
        "Keep release independent of phosphorylation."
    )
    kinase: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    kinase_access = share(kinase, capacity=ceiling * kinase, grant=proportional)
    bound_access = share(held, capacity=ceiling * held, grant=proportional)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    turnover = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * kinase * adaptor * phosphatase,
                 per_cycle=[spend(1, kinase), spend(1, adaptor), move(1, phosphatase, held)])
    mark = cycle(rate=turnover * held * atp,
                 per_cycle=[move(1, held, marked), move(1, atp, adp)], publish_extent=True)
    release = cycle(rate=off * held,
                    per_cycle=[form(1, kinase), form(1, adaptor), move(1, held, phosphatase)])
    reset = cycle(rate=off * marked,
                  per_cycle=[form(1, kinase), form(1, adaptor), move(1, marked, phosphatase), form(1, pi)])


kinase, mrip, held, marked = (
    cell.stock(cytosol, name, U) for name in (
        "active_nuak2", "free_mrip", "nuak2_mrip_mypt1_pp1", "nuak2_mrip_phospho_mypt1_pp1",
    )
)
route = MyptRetention(kinase=kinase, adaptor=mrip, phosphatase=active, held=held,
                      marked=marked, atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(kinase, 0 * U / T, source="Optional NUAK2 pulse."),
    degradation(kinase, 0.05 / T, source="Borrow free ROCK2 lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (kinase, mrip, held, marked)}
