"""Optional differentiating epidermis. Track the first covalent attachment.

R03 P22532 GO:0001533 and cytoplasm IDA row 206746. PMID 9722562
compares recombinant human SPR2-family protein crosslinking by epithelial
transglutaminases and favors TGM3. Extrapolate the family result to
SPRR2D without assigning a site. Count one available envelope acceptor
and one released ammonia per attachment, with protons buffered.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l12_upb1 import ammonium
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Cornification(Component):
    source = (
        "P22532. Treat binding of one exchangeable calcium equivalent "
        "to processed TGM3 as an effective activation event, additional "
        "structural ions implicit. Assume 1 T binding at 1 U calcium and "
        "1 T residence. Match unit-input attachment time to activation."
    )
    available: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    envelope: Stock = reads_amount(U)
    ammonia: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=binding * available * calcium,
                 per_cycle=[spend(1, available), spend(1, calcium), form(1, active)])
    detach = cycle(rate=release * active,
                   per_cycle=[spend(1, active), form(1, available), form(1, calcium)])
    attach = cycle(rate=activity * active * client * acceptor,
                   per_cycle=[spend(1, client), spend(1, acceptor), form(1, envelope), form(1, ammonia)],
                   publish_extent=True)


available = cell.stock(cytosol, "processed_tgm3", U)
active = cell.stock(cytosol, "calcium_bound_tgm3", U)
client = cell.stock(cytosol, "soluble_sprr2d", U)
acceptor = cell.stock(cytosol, "cornified_envelope_acceptors", U)
envelope = cell.stock(cytosol, "linked_sprr2d", U)
crosslink = Cornification(available=available, calcium=calcium, active=active, client=client,
                          acceptor=acceptor, envelope=envelope, ammonia=ammonium)
parts: tuple[Component, ...] = (
    crosslink, Access(pool=available).named("tgm3_access"),
    # SPRR2D cornification here and the envoplakin cross-link in l12b_evpl
    # both consume these envelope acceptor sites, which carried no allocation
    # policy. Add the one policy here, in the owner's file.
    Access(pool=acceptor).named("cornified_envelope_acceptor_access"),
    synthesis(available, 0 * U / T, source="Only the processed enzyme pulse is supplied."),
    degradation(available, 0.1 / T, source="Assume 10 T free lifetime and protection while bound."),
)
# Supply client, acceptor and processed TGM3 together in the optional
# context. Add active to calcium inventory and envelope to both inputs.
start: dict[Stock, Quantity] = {s: 0 * U for s in (available, active, client, acceptor, envelope)}
