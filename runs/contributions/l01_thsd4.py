"""Q6ZMP0 and P35555. At matched FURIN output vary secreted ADAMTSL6
(THSD4) and compare fibrillin-1 deposition, the alpha5 and amino
contact counts it exposes, and the soluble mature chains left for
LTBP1, ADAMTS10 and ADAMTSL4, which draw on the same chain.

A held complex contains one ADAMTSL6 and one mature chain. Unlike
the two returned accessory proteins, ADAMTSL6 stays on the fibril it
helped lay down and comes back to the soluble pool only slowly, so
each deposition ties up one ADAMTSL6 for a fibril residence time and
its supply can run short where ADAMTSL4 would recycle at once.

Demonstrated: direct binding to the amino-terminal half of
fibrillin-1, residence on fibrillin-1 microfibrils and more
fibrillin-1 fibrils with more ADAMTSL6 (PMID 19940141), and less
fibrillin-1 microfibril assembly at lower ADAMTSL6 dose (PMID
32855533, the entry's supporting work). Not modeled: the reported
dampening of TGF-beta release from microfibrils, which needs a rate
this file does not have. That is an unknown and not a zero.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l05_fbn1 import mature, sites, amino
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AminoHalfCapture(TransContact):
    source = (
        "PMID 19940141 (Tsutsui 2010, J Biol Chem 285:4870, "
        "recombinant ADAMTSL-6beta and fibrillin-1 fragments, solid "
        "phase and surface plasmon resonance) binding maps to the "
        "amino-terminal half of fibrillin-1. No affinity is taken "
        "from it. Assumed 1:1 capture of a soluble mature chain at "
        "the borrowed 1/(U T) matrix encounter with 2 T residence, "
        "matched to ADAMTS10 and ADAMTSL4 so the three differ only "
        "in what happens after deposition."
    )


class ResidentDeposition(Component):
    source = (
        "PMID 19940141: more fibrillin-1 fibrils in cultured cells "
        "and in mouse tissue with more ADAMTSL-6beta, reported as "
        "deposited fibrillin and not as a rate, and immunogold "
        "label of ADAMTSL-6 on fibrillin-1 microfibrils. Borrowed "
        "from l12_adamts10: 1/T on bound chains, twice the 0.5/T "
        "basal incorporation hazard. Assumed: the ADAMTSL6 stays "
        "on the laid-down chain and leaves at 0.05/T, a 20 T fibril "
        "residence equal to the free lifetime. Neither number is "
        "measured. Each deposited chain adds one alpha5 site and "
        "one amino contact, as in l05_fbn1."
    )
    held: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    resident: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    rate = parameter(1 / T, nonnegative=True)
    departure = parameter(0.05 / T, nonnegative=True)
    deposit = cycle(
        rate=rate * held,
        per_cycle=[move(1, held, exposed), form(1, amino), form(1, resident)],
        publish_extent=True,
    )
    leave = flow(source=resident, target=partner, rate=departure * resident)


# Owned here: secreted ADAMTSL6, its fibrillin-held form and the
# fibril-resident form. The mature chain, alpha5 sites and amino sites
# keep their owners and the one policy on the chain
# (soluble_mature_fbn1_access in l06_ltbp1). The resident form has one
# route out, so it carries no policy.
free = cell.stock(cytosol, "external_adamtsl6", U)
held = cell.stock(cytosol, "adamtsl6_mature_fbn1", U)
resident = cell.stock(cytosol, "microfibril_adamtsl6", U)
parts: tuple[Component, ...] = (
    AminoHalfCapture(receptor=free, sites=mature, occupied=held).named("l01_adamtsl6_fbn1_capture"),
    ResidentDeposition(held=held, exposed=sites, amino=amino, resident=resident,
                       partner=free).named("l01_adamtsl6_resident_deposition"),
    Access(pool=free).named("l01_adamtsl6_free_access"),
    Access(pool=held).named("l01_adamtsl6_held_access"),
    synthesis(free, 0 * U / T, source=(
        "Optional secretion, off by default as for ADAMTSL4. No Translation "
        "makes ADAMTSL6 yet. The amount is unknown and not zero."
    )),
    degradation(free, 0.05 / T, source=(
        "Borrow the free proADAMTS10 20 T lifetime. The only loss of "
        "ADAMTSL6. Held and fibril-resident forms are protected."
    )),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U, resident: 0 * U}
