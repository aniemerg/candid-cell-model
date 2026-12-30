'Human Complex Portal CPX-600, complex-9606.tsv line 195. Cytoplasmic exosome complex, DIS3L-EXOSC10 variant. EXOSC10 Q01780 x1, EXOSC9 Q06265 x1, EXOSC2 Q13868 x1, EXOSC7 Q15024 x1, EXOSC6 Q5RKV6 x1, DIS3L Q8TF46 x1, EXOSC8 Q96B26 x1, EXOSC4 Q9NPD3 x1, EXOSC5 Q9NQT4 x1, EXOSC3 Q9NQT5 x1, EXOSC1 Q9Y3B2 x1, Mg2+ CHEBI:18420 x4 bound on DIS3L+EXOSC10. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 23439679, 20531386, 17174896, 26726035, 23352926.'

# One DIS3L exosome recruits one Mg-loaded EXOSC10. One nine-chain core, two nucleases and four
# Mg ions remain together throughout substrate processing. No double counting of the
# nuclease-only route while occupied. The assignments of two Mg ions per nuclease and
# reversible loading before core recruitment are accounting assumptions based on the Complex
# Portal roster. Count both metals through RNA binding and enzyme recovery. A metal returns
# only on disassembly. Earlier preassembled enzymes keep their own supply, loss and clients.
# Assume a mobile EXOSC10 cohort can join cytosolic DIS3L by coupled export and return to the
# nucleus on separation. The cost and timing of transport remain unresolved. Follow only
# exposed ends in the inactive ACTB cohort as in the unassisted route of l04_dis3l. Assume one
# residual cap and one RNA body equivalent, with no additional tail residues, SKI use or direct
# access to active transcripts.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_dis3l as surveillance
from runs.contributions.bl_cpx_591 import loaded as loaded
from runs.contributions.bl_cpx_592 import complete as single
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Contact(Component):
    source = 'Human Complex Portal CPX-600, complex-9606.tsv line 195. Cytoplasmic exosome complex, DIS3L-EXOSC10 variant. EXOSC10 Q01780 x1, EXOSC9 Q06265 x1, EXOSC2 Q13868 x1, EXOSC7 Q15024 x1, EXOSC6 Q5RKV6 x1, DIS3L Q8TF46 x1, EXOSC8 Q96B26 x1, EXOSC4 Q9NPD3 x1, EXOSC5 Q9NQT4 x1, EXOSC3 Q9NQT5 x1, EXOSC1 Q9Y3B2 x1, Mg2+ CHEBI:18420 x4 bound on DIS3L+EXOSC10. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 23439679, 20531386, 17174896, 26726035, 23352926. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.45 / (U * T), nonnegative=True)
    off_rate = parameter(0.12 / T, nonnegative=True)
    bind = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, joined)], publish_extent=True,
    )
    split = cycle(
        rate=off_rate * joined,
        per_cycle=[spend(1, joined), form(1, left), form(1, right)], publish_extent=True,
    )


class Digestion(Component):
    source = 'Assume a mobile EXOSC10 cohort can join cytosolic DIS3L by coupled export and return to the nucleus on separation. The cost and timing of transport remain unresolved. Follow only exposed ends in the inactive ACTB cohort as in the unassisted route of l04_dis3l. Assume one residual cap and one RNA body equivalent, with no additional tail residues, SKI use or direct access to active transcripts.'
    substrate: Stock = reads_amount(U)
    body: Stock = reads_amount(U)
    cap: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    recruitment = parameter(0.32 / (U * T), nonnegative=True)
    turnover = parameter(0.18 / T, nonnegative=True)
    capture = cycle(rate=recruitment * enzyme * substrate,
                    per_cycle=[spend(1, substrate), spend(1, enzyme), form(1, occupied)], publish_extent=True)
    digest = cycle(rate=turnover * occupied, per_cycle=[
        spend(1, occupied), form(1, enzyme),
        form(1, body),
        form(1, cap),
    ], publish_extent=True)


complete = cell.stock(cytosol, "cpx_600_complete", U)
engaged = cell.stock(cytosol, "cpx_600_rna", U)
parts: tuple[Component, ...] = (
    Access(pool=complete).named("cpx_600_complete_access"),
    Contact(left=single, right=loaded, joined=complete).named("cpx_600_complete_contact"),
    Digestion(
        substrate=surveillance.tr.actb_inactive,
        body=surveillance.bodies,
        cap=surveillance.cyt.caps,
        enzyme=complete,
        occupied=engaged,
    ).named("cpx_600_digest"),
)
start: dict[Stock, Quantity] = {
    complete: 0 * U,
    engaged: 0 * U,
}
