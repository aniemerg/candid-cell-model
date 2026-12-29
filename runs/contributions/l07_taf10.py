"""Make both TAF10 copies in the TAF4 core route draw on one supply.

Q12962 doi:10.1038/ncomms7011 supports human TAF8-10 assembly.
doi:10.1038/s41594-023-01026-3 supports co-translational assembly
around TAF1 and proximity to TAF8. Treat the pair as a single module
eligible to join a nascent chain or be captured later. This represents
delivery of a matched set, without claiming a stable isolated trimer
or an obligatory direct interaction. Keep the alternative TAF2-first
pathway available for the same TAF8-10 cohort.

Replace preloaded l07_taf4_core.rest with TAF1 templates. Vary TAF10
at fixed TAF3 and TAF8, tracking TAF2 competition, assembled TFIID
and CCND1 promoter acetylation. Count one ribosome in either engaged
state, one TAF8-10 per loaded or committed chain, a second TAF10
after TAF3-10 capture. No active TAF1 until downstream release.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l04_taf8_10 import pair
from runs.contributions.l04_taf11_13 import TbpPlacement
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_taf4_core import rest
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class TafNascent(Component):
    source = (
        "Assume encounter over the exposed portion of translation at "
        "effective 1/(U T) as for TAF3-10 placement. Retain standard "
        "1/T completion in both states and permit runoff after RNA loss."
    )
    busy: Stock = reads_amount(U)
    module: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    sets: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    finish = parameter(1 / T, nonnegative=True)
    recruit = cycle(rate=k * busy * module, per_cycle=[move(1, busy, loaded), spend(1, module)])
    complete = cycle(rate=finish * loaded, per_cycle=[move(1, loaded, free), form(1, sets)], publish_extent=True)


message, inactive, busy, loaded, chain = states = tuple(cell.stock(cytosol, key, U) for key in (
    "taf1_message", "taf1_inactive", "taf1_ribosomes", "taf1_ribosomes_taf8_10", "taf1_unassembled",
))
parts: tuple[Component, ...] = (
    tr.MessageDecay(message=message, inactive=inactive).named("taf1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=chain).named("translate_taf1"),
    TafNascent(busy=busy, module=pair, loaded=loaded, sets=rest, free=tr.free),
    TbpPlacement(module=pair, partners=chain, product=rest).named("taf1_post_translation_capture"),
    RemodelerAccess(pool=busy).named("taf1_nascent_access"),
    RemodelerAccess(pool=chain).named("taf1_chain_access"),
    degradation(chain, 0.05 / T, source="Borrow TAF8 free lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
