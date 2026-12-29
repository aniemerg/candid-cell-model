"""RUNX1 occupies the SERPINB13 promoter and silences it.

Reactome R-HSA-8938053 (release 99, nucleoplasm): RUNX1:CBFB binds
the SERPINB13 gene promoter. Boyapati et al. 2011 (Biochem Biophys
Res Commun 411:115, PMID 21723253), human cells: RUNX1 binds the
SERPINB13 promoter in chromatin and represses it, mutating either
RUNX1 site raised promoter activity, and RUNX1 overexpression with
lower SERPINB13 raised cathepsin K activity. The abstract gives no
occupancy, fold change or rate.

Already present. l09_serpinb13 traps accessible cytosolic cathepsin L
with a free SERPINB13 pulse that had no source. Nuclear RUNX1
(l05_runx1_notch4, made by the translation of l06_runx1) binds only
the NOTCH4 cohort, with CBF beta assumed permissive there and here.

Model, for an optional keratinocyte-like context. Supply 0.001 U of
SERPINB13 promoter equivalents, zero by default. A vacant promoter
takes the small productive Pol II share of l04_mnt and writes
SERPINB13 message, which decays and is translated by shared
ribosomes into the existing free SERPINB13 stock. This translation
is the one source of that stock. RUNX1 binds the open promoter and
the occupied state writes nothing, an upper bound on repression.

What changes. More nuclear RUNX1 lowers vacant promoter, SERPINB13
message and free serpin, so more accessible cathepsin L escapes the
trap and cuts more GTP-loaded dynamin in l09_serpinb13. Each
occupied promoter withdraws one RUNX1 from the NOTCH4 sites, and the
message draws shared free ribosomes. Sum vacant + occupied for
promoters. Cumulative message is the published transcription total.

Assumed. One RUNX1 unit per promoter although two sites were
mutated, with the open-chromatin 1/(U T) encounter and 2 T residence
of l04_nkx28. Message decay and translation use the shared defaults.
Free SERPINB13 has no loss other than the trap and its nontrapping
cleavage, as before. Cathepsin K has no stock: unknown, not zero,
and cathepsin L stands for the measured protease direction.
Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l05_runx1_notch4 import factor as runx1
from runs.contributions.l09_serpinb13 import inhibitor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class RunxSilencing(PromoterBinding):
    source = (
        "R-HSA-8938053; PMID 21723253: RUNX1 binds the SERPINB13 "
        "promoter in chromatin. Borrow the open-dependent 1/(U T) "
        "encounter and 2 T residence. CBF beta assumed permissive."
    )


class VacantSerpinTemplate(MNTTemplate):
    source = (
        "PMID 21723253, direction only: loss of RUNX1 binding raises "
        "promoter activity. Vacant promoters take the l04_mnt Pol II "
        "completion share. RUNX1-occupied promoters write nothing."
    )


vacant, occupied = nuclear_states = tuple(cell.stock(nucleus, key, U) for key in (
    "serpinb13_promoter", "serpinb13_promoter_runx1",
))
message, inactive, engaged = cytosolic_states = tuple(cell.stock(cytosol, key, U) for key in (
    "serpinb13_mrna", "serpinb13_inactive_mrna", "serpinb13_ribosomes",
))
parts: tuple[Component, ...] = (
    RunxSilencing(free=runx1, vacant=vacant, bound=occupied, opened=ac.opened,
                  closed=ac.closed).named("l04_serpinb13_runx1_binding"),
    VacantSerpinTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                         available=vacant, message=message).named("l04_serpinb13_template"),
    tr.MessageDecay(message=message, inactive=inactive).named("l04_serpinb13_decay"),
    # Translation is the one source of free SERPINB13.
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=inhibitor).named("l04_serpinb13_translation"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear_states, *cytosolic_states)}
