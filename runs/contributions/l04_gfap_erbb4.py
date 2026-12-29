"""The ERBB4 s80:TAB2:NCOR1 complex silences a GFAP promoter cohort.

Reactome R-HSA-1253321 (release 99): GFAP gene expression is
inhibited by ERBB4 s80:TAB2:NCOR1. Sardi et al. 2006 (Cell 127:185,
PMID 17018285), rodent neural precursors: neuregulin-stimulated,
presenilin-dependent cleavage releases the ERBB4 intracellular
domain, which joins TAB2 and the corepressor N-CoR, enters the
nucleus and represses astrocytic genes including GFAP, delaying
astrogenesis. Used for direction and order. No rate, stoichiometry
beyond 1:1:1 or occupancy is taken.

Already present. NRG1 and NRG3 shedding and gamma-secretase release
make the cytosolic s80 fragment, which also pairs with ESR1
(l07_erbb4_s80_esr1). TAB2 partitions between Beclin and TAK1
(l09_tab2). Nuclear NCOR1 serves PPARA, SETD5 and RUNX1T1
(l10_ppara). Assembly-ready GFAP is phosphorylated by ROCK2, builds
filaments and anchors plectin and synemin (l12_rock2, l12_gfap), but
arrived only as a supplied pulse. No GFAP gene existed.

Model, for an optional glial precursor context. Supply 0.001 U of
open GFAP promoter equivalents (zero by default). Open promoters
template GFAP message, which decays and is translated into the
assembly-ready pool. One s80, one TAB2 and one NCOR1 form a nuclear
complex in one step, nuclear entry included. One complex holds one
promoter silent until it leaves.

What changes. Neuregulin signaling now lowers GFAP message and, with
the delay of translation, the GFAP available to ROCK2, filament
growth, plectin and synemin. s80 is normally the scarce partner, so
ESR1 pairing and fragment loss compete with complex formation, and
each complex withholds one TAB2 from TAK1 and Beclin and one NCOR1
from its nuclear receptor sites. Sum open + silenced for the
promoter cohort.

Assumed. The cohort's basal output absorbs the unmodeled gliogenic
drive (CNTF, STAT3). Silencing is complete while held, an upper
bound. GFAP now has a maker, so free assembly-ready GFAP gets one
first-order loss, which it lacked. Filament and marked forms keep
none. No tested behavior is claimed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_erbb4_s80_esr1 import s80
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_tab2 import tab
from runs.contributions.l10_ppara import ncor
from runs.contributions.l12_rock2 import gfap
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class RepressorAssembly(Component):
    source = (
        "R-HSA-1253321, PMID 17018285. TAB2 bridges the fragment and "
        "N-CoR. One of each, joined in one step that includes nuclear "
        "entry. Assume 1/(U² T), the unit contact scale extended to a "
        "third partner, and a 2 T lifetime. Separation returns all three "
        "to their source pools."
    )
    fragment: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    corepressor: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(
        rate=association * fragment * adaptor * corepressor,
        per_cycle=[spend(1, fragment), spend(1, adaptor), spend(1, corepressor), form(1, complexed)],
        publish_extent=True,
    )
    separate = cycle(
        rate=release * complexed,
        per_cycle=[spend(1, complexed), form(1, fragment), form(1, adaptor), form(1, corepressor)],
    )


class GfapSilencing(PromoterBinding):
    source = (
        "PMID 17018285. One complex per promoter. Borrow the 1/(U T) "
        "accessible encounter and 2 T residence of other single sites."
    )


class GfapOutput(MNTTemplate):
    source = (
        "Assume open promoters take the small Pol II completion share of "
        "l04_mnt, with rapid processing and export. Silenced promoters "
        "give none."
    )


complexed, gene, silenced = nuclear_states = tuple(cell.stock(nucleus, key, U) for key in (
    "erbb4_s80_tab2_ncor1", "gfap_promoter_open", "gfap_promoter_s80_tab2_ncor1",
))
message, inactive, busy = cytosolic_states = tuple(cell.stock(cytosol, key, U) for key in (
    "gfap_mrna", "gfap_inactive_mrna", "gfap_ribosomes",
))
parts: tuple[Component, ...] = (
    RepressorAssembly(fragment=s80, adaptor=tab, corepressor=ncor,
                      complexed=complexed).named("l04_erbb4_s80_tab2_ncor1_assembly"),
    GfapSilencing(free=complexed, vacant=gene, bound=silenced, opened=ac.opened,
                  closed=ac.closed).named("l04_gfap_promoter_silencing"),
    GfapOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=gene, message=message).named("l04_gfap_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l04_gfap_decay"),
    # Translation is the one source of assembly-ready GFAP besides a supplied pulse.
    tr.Translation(message=message, free=tr.free, engaged=busy, product=gfap).named("l04_gfap_translation"),
    degradation(gfap, 0.05 / T, source=(
        "Assume a 20 T lifetime for free assembly-ready GFAP. GFAP is "
        "long-lived in astrocytes, on a scale of days. Hours are not "
        "mapped to T. Filament and ROCK-marked forms are exempt."
    )),
    # Separation and promoter binding both draw the complex, owned here.
    # The fragment, TAB2, NCOR1 and free GFAP keep their owners' policies.
    RemodelerAccess(pool=complexed).named("l04_erbb4_s80_tab2_ncor1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear_states, *cytosolic_states)}
