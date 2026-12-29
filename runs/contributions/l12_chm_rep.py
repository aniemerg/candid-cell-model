"""REP presents an unprenylated Rab to Rab geranylgeranyltransferase, and
recycles once the lipid is on.

Source record, read as data. R-HSA-8870469 (Reactome human release 99,
"RAB geranylgeranylation"): CHM P24386 and CHML P26374 appear in the
catalyst group as input and output, with RAB11B Q15907, RAB12 Q6IQ22,
RAB13 P51153 and RAB14 P61106 likewise entering and leaving; event
references PMID:17411337, PMID:18532927, PMID:7991565, PMID:25341920. A
component that is both input and output of the same event is a carrier,
not a substrate: CHM/CHML (Rab escort protein, REP-1 and its paralogue
REP-2) binds the unprenylated Rab, holds it for the transferase, and comes
back out. That is the step coded here.

What limits the step, and how it reaches the next use of its product. The
module l12_rabggt_dimer, committed just before this one, assembles the
RABGGTA/RABGGTB heterodimer and prenylates a client pool it owns, and its
own notes record REP as the missing presenter standing between a free Rab
and that client. This module fills exactly that gap, so the client pool is
no longer supplied by assumption: it is filled only by REP capture here.
Free REP is therefore the limiting incoming partner. When REP is scarce,
free Rab accumulates unprenylated however much heterodimer is present, the
transferase idles, and the shared GGPP of l05_ggtase stays available to the
GGTase-I route to RhoA, the GGTase-III route to YKT6 and the MRAS chain.
When REP is plentiful the reverse holds. The carrier is not consumed: it
returns to the free pool after the lipid is on, which is why its recycling
below is gated on the prenylated product rather than running freely.

What changes over time. Four pools: free REP, REP occupied with a client,
free unprenylated Rab, and - through the import - the presented client of
l12_rabggt_dimer. REP is conserved across free and occupied; Rab is
conserved across free, presented and prenylated.

Units and provenance.

Measured, recorded and not converted: primary human hepatocyte total
copies per cell, estimated median of three (Niu et al., PMID:35579278, EV2
Tab3) - RAB11B 2.01e6 (row 5880), RAB12 7.45e4 (row 6441), RAB13 1.6e5
(row 4555). The spread across Rabs is more than twenty-fold, the figures
are whole-cell rather than cytosolic, the unprenylated fraction is
unresolved, and this cell has no copies-per-U conversion, so these support
modelling a substantial present Rab cohort rather than fixing its size;
the generic free Rab pool starts at the 1 U reference.

Measured, recorded and deliberately not used as a rate: non-dividing
primary human hepatocyte half-lives, two replicates (Mathieson et al.,
PMID:29449567, Data 2) - RAB11B 62.957 and 55.002 h (row 6115), RAB12
64.838 and 65.138 h (row 6116), RAB14 89.403 and 89.008 h (row 3802).
These are long and consistent, which is the usable conclusion: on any
mapping where one T is a step of signalling rather than days, Rab protein
loss is slow against presentation and transfer. The source note forbids
equating hours with T without a mapping, and no mapping exists here, so no
degradation coefficient is derived from them and the free Rab pool is
given no loss of its own rather than a converted one.

Assumed, and replaceable: the 1/(U T) two-body encounter this cell uses
throughout, for the capture; and the 1/T recycling hazard, the same
unit-input scale used for the cross-bridge detachment in
l12_myh11_crossbridge. REP supply and loss are effective, from
runs.protein_turnover as in runs.methylation, because neither CHM nor CHML
has a transcript in this cell; they absorb transcription, translation and
folding together. CHM and CHML are pooled into one carrier cohort: the
record places both in the same catalyst group and resolves no difference
between them, and the tissue distribution that does distinguish them is
not represented in this cell.

Not coded, and missing rather than zero. The hand-off of the prenylated
Rab from REP to GDI, which is what actually frees the carrier in cells, is
represented only as the product-gated first-order release below; there is
no GDI owner here to take delivery. The mono- versus di-prenylated
intermediates, the distinct affinities of REP for different Rabs, and any
Rab-specific identity beyond the shared cysteine pair are all absent.

Illustrative comparison, not a prediction. With the heterodimer assembled
in l12_rabggt_dimer, raise REP from zero and compare presented client,
prenylated Rab, free GGPP and membrane RhoA from l05_ggtase. Then hold REP
and raise RABGGTB instead, to see which of carrier and enzyme the route is
limited by at a given input. Implemented and parse-checked only: not
imported, compiled or exercised in any run.

PMIDs quoted above come from the source record and the packet's own
measurement notes; none was looked up again in this offline run.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend,
)
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_rabggt_dimer import client, product
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EscortCapture(Component):
    source = (
        "CHM/CHML enter and leave R-HSA-8870469 unchanged, so they are "
        "modelled as a carrier that is occupied and then returned, never "
        "consumed. Capture borrows this cell's 1/(U T) two-body encounter. "
        "Release is gated on prenylated product because in cells the "
        "carrier is freed only after the lipid is on and GDI takes the "
        "Rab; with no GDI owner here, that hand-off is absorbed into one "
        "1/T hazard. The gate's denominator cannot vanish."
    )
    carrier: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    presented: Stock = reads_amount(U)
    prenylated: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    recycling = parameter(1 / T, nonnegative=True)
    half_product = parameter(1 * U, nonnegative=True, within=(0.01, 100))
    # One carrier takes up one Rab and hands it to the transferase pool of
    # l12_rabggt_dimer, which is the only consumer of that pool.
    present = cycle(
        rate=association * carrier * substrate,
        per_cycle=[move(1, carrier, occupied), spend(1, substrate), form(1, presented)],
        publish_extent=True,
    )
    # The carrier comes back only once prenylated Rab exists to release.
    recycle = cycle(
        rate=recycling * occupied * prenylated / (prenylated + half_product),
        per_cycle=[move(1, occupied, carrier)],
        publish_extent=True,
    )


# Owned here: the carrier pools and the free unprenylated Rab cohort. The
# presented client and the prenylated product keep their declarations,
# starting amounts and any policy in l12_rabggt_dimer; GGPP and PPi keep
# theirs in l05_ggtase and l05_dtd1.
carrier, occupied, substrate = (cell.stock(cytosol, name, U) for name in (
    "free_rep_chm_chml", "rep_rab_complex", "free_unprenylated_rab",
))
parts: tuple[Component, ...] = (
    EscortCapture(carrier=carrier, occupied=occupied, substrate=substrate,
                  presented=client, prenylated=product).named("l12_chm_rep_presentation"),
    # The free carrier is spent by capture and by its own loss, so it needs
    # the one policy its owner carries. The free Rab pool is spent only by
    # capture and gets none.
    Access(pool=carrier).named("l12_free_rep_access"),
    synthesis(carrier, 0 * U / T, source="Optional REP supply, raised by the comparison."),
    degradation(carrier, 0.1 / T, source="Assumed 10 T carrier lifetime, as the transferase subunits."),
)
# Count one REP across free and occupied, and one Rab across free,
# presented and prenylated. Occupied carriers equal presented plus
# prenylated clients until release runs. The measured Rab half-lives above
# are recorded and intentionally give no loss term here.
start: dict[Stock, Quantity] = {carrier: 0 * U, occupied: 0 * U, substrate: 1 * U}
