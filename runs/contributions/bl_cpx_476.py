'Human Complex Portal CPX-476, complex-9606.tsv line 146. Nuclear exosome complex, DIS3-EXOSC10 variant. EXOSC10 Q01780 x1, EXOSC9 Q06265 x1, EXOSC2 Q13868 x1, EXOSC7 Q15024 x1, EXOSC6 Q5RKV6 x1, EXOSC8 Q96B26 x1, EXOSC4 Q9NPD3 x1, EXOSC5 Q9NQT4 x1, EXOSC3 Q9NQT5 x1, DIS3 Q9Y2L1 x1, EXOSC1 Q9Y3B2 x1, Mg2+ CHEBI:18420 x4 bound on DIS3+EXOSC10. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 23439679, 20531386, 17174896, 26726035, 23352926.'

# One DIS3 exosome recruits one Mg-loaded EXOSC10. One nine-chain core, two nucleases and four
# Mg ions remain together throughout substrate processing. No double counting of the
# nuclease-only route while occupied. The assignments of two Mg ions per nuclease and
# reversible loading before core recruitment are accounting assumptions based on the Complex
# Portal roster. Count both metals through RNA binding and enzyme recovery. A metal returns
# only on disassembly. Earlier preassembled enzymes keep their own supply, loss and clients.
# R-HSA-9934522 and PMC3923317 motivate turnover of an endogenous NEXT-tethered
# promoter-upstream RNA. Follow l04_next, returning ZC3H18, NEXT, CBC and SRRT alongside one
# digested body and a cap remnant. Helicase work is buffered. No extra transcription or tailing
# is assumed.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_next as delivery
from runs.contributions.bl_cpx_591 import loaded as loaded
from runs.contributions.bl_cpx_593 import complete as single
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell
from runs.nuclear_inventory import nucleus


class Contact(Component):
    source = 'Human Complex Portal CPX-476, complex-9606.tsv line 146. Nuclear exosome complex, DIS3-EXOSC10 variant. EXOSC10 Q01780 x1, EXOSC9 Q06265 x1, EXOSC2 Q13868 x1, EXOSC7 Q15024 x1, EXOSC6 Q5RKV6 x1, EXOSC8 Q96B26 x1, EXOSC4 Q9NPD3 x1, EXOSC5 Q9NQT4 x1, EXOSC3 Q9NQT5 x1, DIS3 Q9Y2L1 x1, EXOSC1 Q9Y3B2 x1, Mg2+ CHEBI:18420 x4 bound on DIS3+EXOSC10. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 23439679, 20531386, 17174896, 26726035, 23352926. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.5 / (U * T), nonnegative=True)
    off_rate = parameter(0.15 / T, nonnegative=True)
    bind = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, joined)], publish_extent=True,
    )
    split = cycle(
        rate=off_rate * joined,
        per_cycle=[spend(1, joined), form(1, left), form(1, right)], publish_extent=True,
    )


class Digestion(Component):
    source = 'R-HSA-9934522 and PMC3923317 motivate turnover of an endogenous NEXT-tethered promoter-upstream RNA. Follow l04_next, returning ZC3H18, NEXT, CBC and SRRT alongside one digested body and a cap remnant. Helicase work is buffered. No extra transcription or tailing is assumed.'
    substrate: Stock = reads_amount(U)
    body: Stock = reads_amount(U)
    cap: Stock = reads_amount(U)
    bridge: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    srrt: Stock = reads_amount(U)
    next_set: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    recruitment = parameter(0.4 / (U * T), nonnegative=True)
    turnover = parameter(0.35 / T, nonnegative=True)
    capture = cycle(rate=recruitment * enzyme * substrate,
                    per_cycle=[spend(1, substrate), spend(1, enzyme), form(1, occupied)], publish_extent=True)
    digest = cycle(rate=turnover * occupied, per_cycle=[
        spend(1, occupied), form(1, enzyme),
        form(1, body),
        form(1, cap),
        form(1, bridge),
        form(1, reader),
        form(1, srrt),
        form(1, next_set),
    ], publish_extent=True)


complete = cell.stock(nucleus, "cpx_476_complete", U)
engaged = cell.stock(nucleus, "cpx_476_rna", U)
parts: tuple[Component, ...] = (
    Access(pool=complete).named("cpx_476_complete_access"),
    Contact(left=single, right=loaded, joined=complete).named("cpx_476_complete_contact"),
    Digestion(
        substrate=delivery.tethered,
        body=delivery.digested,
        cap=delivery.remnant,
        bridge=delivery.bridge,
        reader=delivery.cap.free,
        srrt=delivery.cap.srrt,
        next_set=delivery.adaptor,
        enzyme=complete,
        occupied=engaged,
    ).named("cpx_476_digest"),
)
start: dict[Stock, Quantity] = {
    complete: 0 * U,
    engaged: 0 * U,
}
