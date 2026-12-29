"""EGR2 with NAB2 and NuRD silences the ID2 promoter.

Reactome R-HSA-9613476 (release 99, nucleoplasm): EGR2:NAB2 and CHD4
bind the ID2 and ID4 promoter regions. Mager et al. 2008 (J Biol
Chem 283:18187, PMID 18456662), myelinating peripheral nerve: the
Egr2/NAB complex actively represses Id2 and Id4 and CHD4 is found at
those promoters. Srinivasan et al. 2006 (J Biol Chem 281:15129, PMID
16574654): NAB2 represses by contacting the CHD4 subunit of NuRD. Le
et al. 2005 (Nat Neurosci 8:932, PMID 16136673): NAB proteins are
required for myelination. Rodent nerve and cell data, transferred as
direction to a human Schwann-like state. No rate or occupancy.

Already present. l12_zbtb18 owns the ID2 promoter cohort, its
template, TAP export, translation, ID2 loss and the ID2:HEB pair
that lowers MYOG priming. RP58 blocks that promoter. Nuclear EGR2 is
translated behind SOX10 and OCT6 (l04_pou3f1). NAB2 is translated
behind EGR1 (l07_nab2). Preassembled NuRD, which contains CHD4, is
one nuclear pool (nuclear inventory, supplied in l07_pwwp2a).

Model. EGR2 occupies a vacant ID2 promoter. The occupied promoter
keeps templating the same nuclear ID2 RNA until one NAB2 and one
NuRD load together, which stops it until they leave. Held NuRD keeps
its H3K27 deacetylase activity on the shared pool.

What changes. With EGR2 and NAB2 present, ID2 RNA, message and
protein fall, so fewer HEB chains are held as ID2 pairs and the ID2
clock contact of l07_id2_clock sees less ID2. NAB2 usually arrives
last and sets the timing. Each silenced promoter withholds one EGR2
from MPZ and HOXB3, one NAB2 from the EGR1 and NAB2 gene masks and
one NuRD from PWWP2A, ZGPAT and MBD3 targeting, and excludes RP58.
Sum vacant + RP58-blocked + occupied + silenced for the promoter.

Assumed. EGR2 alone leaves output unchanged. NAB2 and NuRD arrive in
one joint step with no NAB2-only state, and silencing is complete,
both upper bounds. ID4 follows the same evidence but has no promoter
here and is unknown, not zero. The promoter cohort and EGR2 default
to zero, so the route is silent. No tested behavior is claimed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.acetylation import Deacetylation
from runs.contributions import l12_zbtb18 as locus, transcription as tx
from runs.contributions.l04_hoxb3 import egr2
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_nab2 import chain as nab2
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import acetylated, cell, nucleus, nurd, unmarked


class EgrTwoBinding(PromoterBinding):
    source = (
        "R-HSA-9613476, PMID 18456662. One EGR2 per promoter. Borrow the "
        "1/(U T) accessible encounter and 2 T residence RP58 has here."
    )


class OccupiedTemplate(locus.ID2Template):
    source = (
        "Assume EGR2 alone does not change ID2 output. Its sign without "
        "NAB is not established here. Same weight and nuclear RNA pool "
        "as the vacant promoter in l12_zbtb18."
    )


class CorepressorLoading(Component):
    source = (
        "PMID 16574654, PMID 18456662. One NAB2 and one NuRD per "
        "EGR2-occupied promoter, loaded together. Assume 1/(U² T), the "
        "NAB mask scale extended to the second partner, and 2 T "
        "residence. Leaving returns both and the occupied promoter."
    )
    occupied: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    remodeler: Stock = reads_amount(U)
    silenced: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    load = cycle(
        rate=association * occupied * adaptor * remodeler,
        per_cycle=[spend(1, occupied), spend(1, adaptor), spend(1, remodeler), form(1, silenced)],
        publish_extent=True,
    )
    unload = cycle(
        rate=release * silenced,
        per_cycle=[spend(1, silenced), form(1, occupied), form(1, adaptor), form(1, remodeler)],
    )


class HeldErasure(Deacetylation):
    source = (
        "CPX-922. Promoter-held NuRD keeps the free-form H3K27 activity "
        "on the shared pool, as targeted NuRD does in l07_mbd3."
    )


occupied, silenced = states = tuple(cell.stock(nucleus, key, U) for key in (
    "id2_promoter_egr2", "id2_promoter_egr2_nab2_nurd",
))
parts: tuple[Component, ...] = (
    EgrTwoBinding(free=egr2, vacant=locus.vacant, bound=occupied, opened=ac.opened,
                  closed=ac.closed).named("l04_id2_egr2_binding"),
    OccupiedTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                     available=occupied, message=locus.rna).named("l04_id2_egr2_template"),
    CorepressorLoading(occupied=occupied, adaptor=nab2, remodeler=nurd,
                       silenced=silenced).named("l04_id2_nab2_nurd_loading"),
    HeldErasure(catalyst=silenced, substrate=acetylated, recovered=unmarked).named("l04_id2_nurd_erase"),
    # EGR2 release and loading both draw the occupied promoter, owned
    # here. The vacant promoter takes its policy in l12_zbtb18. EGR2,
    # NAB2 and NuRD keep theirs with their owners.
    RemodelerAccess(pool=occupied).named("l04_id2_promoter_egr2_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
