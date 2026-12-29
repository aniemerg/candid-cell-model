"""R-HSA-9923018. CLOCK output feeds back through heme-loaded REV-ERBα.

PMID 18037887 supports one heme per receptor and heme-favored NCOR1
recruitment in mammalian cells. Yin and Lazar, Mol Endocrinol 19,
1452 (2005), Bmal1 promoter experiments, support two nearby receptor
sites. Resolve the productive repressor state only. Treat the ARNTL
promoter equivalent as one footprint spanning both sites. Assume one
NCOR1 per pair and sufficient endogenous HDAC3. No additional histone
reaction. Only unliganded receptor undergoes effective turnover.

With the same active CLOCK input, available heme can divert NCOR1
from PPARα while excluding RORA and RORγ1. Count a repressed footprint
once for ARNTL and NCOR1 and twice for heme and receptor.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l07_arntl as bm, l07_clock as c, transcription as tx, translation as tr
from runs.contributions.l03_gower import heme
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_ppara import ncor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Nr1d1Binding(bm.ROREBinding):
    source = "R-HSA-9923018. Borrow DBP E-box scales and assume sufficient coactivation."


class Nr1d1Message(bm.ArntlOutput):
    source = "Assume 0.001 U background Pol II weight as for DBP."


class RevHeme(BAF45Binding):
    source = "Assume rapid nuclear heme access, 1/(U T) binding and 2 T residence."


class RevSilencing(Component):
    source = "Lump paired occupancy and NCOR1 recruitment into 1 T at unit inputs, 2 T residence."
    holo: Stock = reads_amount(U)
    corepressor: Stock = reads_amount(U)
    promoter: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    k = parameter(1 / (U * U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=k * holo * holo * corepressor * promoter,
                    per_cycle=[spend(2, holo), spend(1, corepressor), spend(1, promoter), form(1, blocked)])
    leave = cycle(rate=off * blocked,
                  per_cycle=[form(2, holo), form(1, corepressor), form(1, promoter), spend(1, blocked)])


site = cell.stock(nucleus, "nr1d1_promoter", U)
active = cell.stock(nucleus, "nr1d1_clock_bmal1", U)
message = cell.stock(cytosol, "nr1d1_mrna", U)
inactive = cell.stock(cytosol, "inactive_nr1d1_mrna", U)
engaged = cell.stock(cytosol, "nr1d1_ribosomes", U)
receptor = cell.stock(nucleus, "rev_erb_alpha", U)
loaded = cell.stock(nucleus, "heme_rev_erb_alpha", U)
blocked = cell.stock(nucleus, "arntl_two_holo_nr1d1_ncor1", U)
parts: tuple[Component, ...] = (
    Nr1d1Binding(free=c.clock_bmal1, vacant=site, bound=active, opened=ac.opened, closed=ac.closed),
    Nr1d1Message(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                  available=active, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("nr1d1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=receptor).named("translate_nr1d1"),
    degradation(receptor, 0.25 / T, source="Rapid nuclear arrival, borrow 4 T DBP lifetime."),
    RemodelerAccess(pool=receptor).named("nr1d1_access"),
    RevHeme(scaffold=receptor, partner=heme, assembled=loaded),
    RemodelerAccess(pool=loaded).named("holo_nr1d1_access"),
    RevSilencing(holo=loaded, corepressor=ncor, promoter=bm.vacant, blocked=blocked),
)
start: dict[Stock, Quantity] = {
    site: 0.001 * U, active: 0 * U, message: 0 * U, inactive: 0 * U, engaged: 0 * U,
    receptor: 0 * U, loaded: 0 * U, blocked: 0 * U,
}
