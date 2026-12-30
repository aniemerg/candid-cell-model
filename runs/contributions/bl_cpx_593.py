'Human Complex Portal CPX-593, complex-9606.tsv line 194. Exosome complex, DIS3 variant. EXOSC9 Q06265 x1, EXOSC2 Q13868 x1, EXOSC7 Q15024 x1, EXOSC6 Q5RKV6 x1, EXOSC8 Q96B26 x1, EXOSC4 Q9NPD3 x1, EXOSC5 Q9NQT4 x1, EXOSC3 Q9NQT5 x1, DIS3 Q9Y2L1 x1, EXOSC1 Q9Y3B2 x1, Mg2+ CHEBI:18420 x2 bound on DIS3. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 20531386, 17174896, 26726035, 23352926, 24525139.'

# Assume rapid nucleocytosolic magnesium equilibration. Couple recruitment of the cytosolic
# EXOSC1-9 precursor to nuclear entry with DIS3. Dissociation returns the unoccupied core to
# the cytosol. Transport time and cost remain unresolved. The assignments of two Mg ions per
# nuclease and reversible loading before core recruitment are accounting assumptions based on
# the Complex Portal roster. Count both metals through RNA binding and enzyme recovery. A metal
# returns only on disassembly. Earlier preassembled enzymes keep their own supply, loss and
# clients.
# PMC13542088 motivates DNTTIP2-dependent disposal of a subset of pre-rRNA spacer fragments.
# Use the same free DNTTIP2 and excised fragment as l06_dnttip2. Assume rapid MTR4 action with
# buffered helicase work. Release the adaptor and one cleared spacer on completion. A DIS3-only
# variant supporting this route is an assumption.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.
# Assume equal initial availability, supply and first-order free-chain loss for DIS3. Bound
# copies are protected from free-chain turnover.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_zcchc7 as spacer, l06_dnttip2 as recruitment
from runs.contributions.bl_cpx_592 import scaffold as scaffold
from runs.contributions.l07_slc41a1 import mg_in as mg
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell
from runs.nuclear_inventory import nucleus
from runs.protein_turnover import degradation, synthesis


class Contact(Component):
    source = 'Human Complex Portal CPX-593, complex-9606.tsv line 194. Exosome complex, DIS3 variant. EXOSC9 Q06265 x1, EXOSC2 Q13868 x1, EXOSC7 Q15024 x1, EXOSC6 Q5RKV6 x1, EXOSC8 Q96B26 x1, EXOSC4 Q9NPD3 x1, EXOSC5 Q9NQT4 x1, EXOSC3 Q9NQT5 x1, DIS3 Q9Y2L1 x1, EXOSC1 Q9Y3B2 x1, Mg2+ CHEBI:18420 x2 bound on DIS3. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 20531386, 17174896, 26726035, 23352926, 24525139. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.3 / (U * T), nonnegative=True)
    off_rate = parameter(0.08 / T, nonnegative=True)
    bind = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, joined)], publish_extent=True,
    )
    split = cycle(
        rate=off_rate * joined,
        per_cycle=[spend(1, joined), form(1, left), form(1, right)], publish_extent=True,
    )


class Digestion(Component):
    source = 'PMC13542088 motivates DNTTIP2-dependent disposal of a subset of pre-rRNA spacer fragments. Use the same free DNTTIP2 and excised fragment as l06_dnttip2. Assume rapid MTR4 action with buffered helicase work. Release the adaptor and one cleared spacer on completion. A DIS3-only variant supporting this route is an assumption.'
    substrate: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    body: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    recruitment = parameter(0.15 / (U * U * T), nonnegative=True)
    turnover = parameter(0.4 / T, nonnegative=True)
    capture = cycle(rate=recruitment * enzyme * substrate * adaptor,
                    per_cycle=[spend(1, substrate), spend(1, enzyme), spend(1, adaptor), form(1, occupied)], publish_extent=True)
    digest = cycle(rate=turnover * occupied, per_cycle=[
        spend(1, occupied), form(1, enzyme),
        form(1, body),
        form(1, adaptor),
    ], publish_extent=True)


nuclease = cell.stock(nucleus, "free_dis3", U)
mono = cell.stock(nucleus, "cpx_593_mono", U)
loaded = cell.stock(nucleus, "cpx_593_loaded", U)
complete = cell.stock(nucleus, "cpx_593_complete", U)
engaged = cell.stock(nucleus, "cpx_593_rna", U)
parts: tuple[Component, ...] = (
    Access(pool=nuclease).named("cpx_593_nuclease_access"),
    synthesis(nuclease, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(nuclease, 0.05 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=mono).named("cpx_593_mono_access"),
    Contact(left=nuclease, right=mg, joined=mono).named("cpx_593_mono_contact"),
    Access(pool=loaded).named("cpx_593_loaded_access"),
    Contact(left=mono, right=mg, joined=loaded).named("cpx_593_loaded_contact"),
    Access(pool=complete).named("cpx_593_complete_access"),
    Contact(left=scaffold, right=loaded, joined=complete,
            on_rate=0.2 / (U * T)).named("cpx_593_complete_contact"),
    Digestion(
        substrate=spacer.spacer,
        adaptor=recruitment.free,
        body=spacer.cleared,
        enzyme=complete,
        occupied=engaged,
    ).named("cpx_593_digest"),
)
start: dict[Stock, Quantity] = {
    nuclease: 1 * U,
    mono: 0 * U,
    loaded: 0 * U,
    complete: 0 * U,
    engaged: 0 * U,
}
