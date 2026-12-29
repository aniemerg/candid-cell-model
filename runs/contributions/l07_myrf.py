"""Q9Y2G1. Oligodendrocyte MYRF processing feeds distal MBP translation.

doi:10.1371/journal.pgen.1003907 supports SOX10-dependent Myrf
transcription in mouse oligodendroglia. PMC3742440 and PMC3742443
support direct myelin gene regulation and release of an active
N-terminal trimer. Transfer to an optional human cohort with accessible
MBP regulatory sites. Model only the inducible MBP fraction.

At equal SOX10 vary available MYRF loci and follow HNRNPAB granules
and local MBP output. Count three chains per assembled precursor and
one nuclear trimer plus three ER C-terminal fragments per cleavage.
Autoprocessing consumes its own precursor, without a free protease.
Use 0.001 U per locus from residual Pol II weight in this context.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_hnrnpab import body
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l05_sox10 import free
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class MyrfProcessing(Component):
    source = (
        "Assume immediate ER insertion. At 1 U chain use 1/T chain "
        "commitment and a 1 T cleavage plus nuclear entry delay. "
        "Ignore partial cleavage and retain ER fragments over the pulse."
    )
    chain: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    association = parameter((1 / 3) / (U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    join = cycle(rate=association * chain * chain * chain,
                 per_cycle=[spend(3, chain), form(1, trimer)])
    cut = cycle(rate=release * trimer,
                per_cycle=[spend(1, trimer), form(1, active), form(3, retained)], publish_extent=True)


site, bound, active, mbp, occupied = nuclear = tuple(cell.stock(nucleus, key, U) for key in (
    "myrf_enhancer", "myrf_sox10", "myrf_n_trimer", "mbp_enhancer", "mbp_myrf",
))
message, inactive, busy, chain, trimer, retained = cyt = tuple(cell.stock(cytosol, "myrf_" + key, U)
    for key in ("mrna", "inactive", "ribosomes", "er_chain", "er_trimer", "er_c_fragment"))
parts: tuple[Component, ...] = (
    tr.MessageDecay(message=message, inactive=inactive).named("myrf_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=chain).named("translate_myrf"),
    MyrfProcessing(chain=chain, trimer=trimer, active=active, retained=retained),
    RemodelerAccess(pool=active).named("myrf_trimer_access"),
    degradation(active, 0.1 / T, source="Assume nuclear SOX10-like lifetime of 10 T."),
)
for label, factor, vacant, held, output in (
    ("myrf", free, site, bound, message), ("mbp", active, mbp, occupied, body),
):
    parts += (
        PromoterBinding(free=factor, vacant=vacant, bound=held, opened=ac.opened,
                        closed=ac.closed).named(label + "_glial_capture"),
        MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                    available=held, message=output).named(label + "_glial_output"),
    )
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cyt)}
