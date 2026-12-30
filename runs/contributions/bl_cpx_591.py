'Human Complex Portal CPX-591, complex-9606.tsv line 192. Nucleolar exosome complex, EXOSC10 variant. EXOSC10 Q01780 x1, EXOSC9 Q06265 x1, EXOSC2 Q13868 x1, EXOSC7 Q15024 x1, EXOSC6 Q5RKV6 x1, EXOSC8 Q96B26 x1, EXOSC4 Q9NPD3 x1, EXOSC5 Q9NQT4 x1, EXOSC3 Q9NQT5 x1, EXOSC1 Q9Y3B2 x1, Mg2+ CHEBI:18420 x2 bound on EXOSC10. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 20531386, 26726035, 23910895, 17174896, 23352926.'

# Assume rapid nucleocytosolic magnesium equilibration. Couple recruitment of the cytosolic
# EXOSC1-9 precursor to nuclear entry with EXOSC10. Dissociation returns the unoccupied core to
# the cytosol. Transport time and cost remain unresolved. The assignments of two Mg ions per
# nuclease and reversible loading before core recruitment are accounting assumptions based on
# the Complex Portal roster. Count both metals through RNA binding and enzyme recovery. A metal
# returns only on disassembly. Earlier preassembled enzymes keep their own supply, loss and
# clients.
# PMID 27434818 and R-HSA-9935824 support turnover of nucleolar spacer fragments. A ZCCHC7 and
# PAPD5 tagged fragment already carries two AMP equivalents. Release both on digestion,
# counting the body once. No new tailing or intact pre-rRNA loss.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.
# Assume equal initial availability, supply and first-order free-chain loss for EXOSC10. Bound
# copies are protected from free-chain turnover.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_zcchc7 as spacer
from runs.contributions.bl_cpx_592 import scaffold as scaffold
from runs.contributions.l07_slc41a1 import mg_in as mg
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell
from runs.nuclear_inventory import nucleus
from runs.protein_turnover import degradation, synthesis


class Contact(Component):
    source = 'Human Complex Portal CPX-591, complex-9606.tsv line 192. Nucleolar exosome complex, EXOSC10 variant. EXOSC10 Q01780 x1, EXOSC9 Q06265 x1, EXOSC2 Q13868 x1, EXOSC7 Q15024 x1, EXOSC6 Q5RKV6 x1, EXOSC8 Q96B26 x1, EXOSC4 Q9NPD3 x1, EXOSC5 Q9NQT4 x1, EXOSC3 Q9NQT5 x1, EXOSC1 Q9Y3B2 x1, Mg2+ CHEBI:18420 x2 bound on EXOSC10. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 20531386, 26726035, 23910895, 17174896, 23352926. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.5 / (U * T), nonnegative=True)
    off_rate = parameter(0.2 / T, nonnegative=True)
    bind = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, joined)], publish_extent=True,
    )
    split = cycle(
        rate=off_rate * joined,
        per_cycle=[spend(1, joined), form(1, left), form(1, right)], publish_extent=True,
    )


class Digestion(Component):
    source = 'PMID 27434818 and R-HSA-9935824 support turnover of nucleolar spacer fragments. A ZCCHC7 and PAPD5 tagged fragment already carries two AMP equivalents. Release both on digestion, counting the body once. No new tailing or intact pre-rRNA loss.'
    substrate: Stock = reads_amount(U)
    body: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    recruitment = parameter(0.6 / (U * T), nonnegative=True)
    turnover = parameter(0.3 / T, nonnegative=True)
    capture = cycle(rate=recruitment * enzyme * substrate,
                    per_cycle=[spend(1, substrate), spend(1, enzyme), form(1, occupied)], publish_extent=True)
    digest = cycle(rate=turnover * occupied, per_cycle=[
        spend(1, occupied), form(1, enzyme),
        form(1, body),
        form(2, amp),
    ], publish_extent=True)


nuclease = cell.stock(nucleus, "free_exosc10", U)
mono = cell.stock(nucleus, "cpx_591_mono", U)
loaded = cell.stock(nucleus, "cpx_591_loaded", U)
complete = cell.stock(nucleus, "cpx_591_complete", U)
engaged = cell.stock(nucleus, "cpx_591_rna", U)
parts: tuple[Component, ...] = (
    Access(pool=nuclease).named("cpx_591_nuclease_access"),
    synthesis(nuclease, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(nuclease, 0.05 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=mono).named("cpx_591_mono_access"),
    Contact(left=nuclease, right=mg, joined=mono).named("cpx_591_mono_contact"),
    Access(pool=loaded).named("cpx_591_loaded_access"),
    Contact(left=mono, right=mg, joined=loaded).named("cpx_591_loaded_contact"),
    Access(pool=complete).named("cpx_591_complete_access"),
    Contact(left=scaffold, right=loaded, joined=complete,
            on_rate=0.4 / (U * T)).named("cpx_591_complete_contact"),
    Digestion(
        substrate=spacer.tagged,
        body=spacer.cleared,
        amp=spacer.products.amp,
        enzyme=complete,
        occupied=engaged,
    ).named("cpx_591_digest"),
)
start: dict[Stock, Quantity] = {
    nuclease: 1 * U,
    mono: 0 * U,
    loaded: 0 * U,
    complete: 0 * U,
    engaged: 0 * U,
}
