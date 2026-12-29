"""CPX-1076, PMIDs 11051545 and 15314026. Mammalian reporter
work supports the UNR:PABP interaction and CCR4-dependent shortening.
Assume one CSDE1, PABPC1, PAIP1 and SYNCRIP plus a dimer of AUF1
as in l04_auf1_fos. Exact counts unknown. Use a matched PAIP1 and
SYNCRIP input. Assume mutually exclusive access to the same FOS
cohort. Treat one committed start as passage through the determinant
and return factors at passage. Completion occurs on the existing
FOS ribosome route. Test CCR4a-containing nuclease, without assigning
a measured paralog preference. Use PABPC1 released by TBX3 turnover.

Compare matched inputs with and without UNR for AUF1 sequestration,
FOS translation and AMP return. Count one FOS in every intermediate.
The bridged state carries all five factors. Borrow 250 to 12 A tail
change from KSRP. Water buffered, one 238 AMP release per RNA.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_auf1_fos as cohort, l04_cnot8 as tail, l04_cnot6 as nuclease
from runs.contributions import l04_ksrp_fos as decay, translation as tr
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FosBridge(Component):
    source = "Assume unit-partner delays of 1 T for assembly, initiation and CCR4a shortening."
    bound: Stock = reads_amount(U)
    pabp: Stock = reads_amount(U)
    helpers: Stock = reads_amount(U)
    auf: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    unr: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    busy: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * U * U * T), nonnegative=True)
    loading = parameter(1 / (U * T), nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=capture * bound * pabp * helpers * auf * auf,
                    per_cycle=[move(1, bound, assembled), spend(1, pabp), spend(1, helpers), spend(2, auf)])
    traverse = cycle(rate=loading * assembled * free,
                     per_cycle=[move(1, assembled, exposed), move(1, free, busy), form(1, unr),
                                form(1, pabp), form(1, helpers), form(2, auf)], publish_extent=True)
    shorten = cycle(rate=activity * exposed * enzyme,
                    per_cycle=[move(1, exposed, inactive), form(238, amp)], publish_extent=True)


unr, bound, helpers, assembled, exposed = (
    cell.stock(cytosol, name, U) for name in (
        "free_csde1", "csde1_fos", "syncrip_paip1_sets", "bridged_fos_mcrd", "fos_after_mcrd",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=bound).named("csde1_fos_access"),
    # Match existing FOS RNA partner exchange of 2/(U T) and 0.5/T.
    CapPartner(cap=cohort.fos.message, partner=unr, occupied=bound).named("csde1_fos_capture"),
    FosBridge(bound=bound, pabp=tail.released, helpers=helpers, auf=cohort.auf.free,
              assembled=assembled, unr=unr, free=tr.free, busy=cohort.fos.engaged,
              exposed=exposed, enzyme=nuclease.complete, inactive=decay.inactive, amp=decay.products.amp),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (unr, bound, helpers, assembled, exposed)}
