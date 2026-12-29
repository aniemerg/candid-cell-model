"""PMID 23874216, human CSTF3 intron 3 alternative polyadenylation.
Use assembled CstF as the active feedback species. U1 commitment
protects the full-length fate. Short isoforms give no detected
CstF-77. Assume other introns permissive and later constitutive
cleavage machinery buffered. Resolve both tails using shared PAPOLA.
Compare U1 at matched precursor and CstF input for new cytosolic
CstF-77, subsequent hexamer assembly and FOS core CPA availability.

Count one RNA through either fate plus a downstream fragment per
intronic cut. Count one U1 on protected precursor and two CSTF3
per occupied CPA hexamer. Only translated free subunits turn over.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_adar2 as export, l04_cpsf6 as cpa, l04_cstf as cstf, translation as tr
from runs.contributions.l04_u1 import free_u1
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class IntronicSite(Component):
    source = (
        "Assume equal unit-input competition and 1 T processing as for FOS. "
        "Lump U1-dependent commitment, splicing and terminal cutting. "
        "Assume other cleavage cofactors, water and metals permissive."
    )
    pre: Stock = reads_amount(U)
    u1: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    cstf: Stock = reads_amount(U)
    cpsf: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    short: Stock = reads_amount(U)
    full: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    recognition = parameter(1 / (U * T), nonnegative=True)
    recruitment = parameter(1 / (U * U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    protect = cycle(rate=recognition * pre * u1,
                    per_cycle=[move(1, pre, protected), spend(1, u1)])
    finish = cycle(rate=turnover * protected, per_cycle=[move(1, protected, full), form(1, u1)])
    recruit = cycle(rate=recruitment * pre * cstf * cpsf,
                    per_cycle=[move(1, pre, bound), spend(1, cstf), spend(1, cpsf)])
    cut = cycle(rate=turnover * bound,
                per_cycle=[move(1, bound, short), form(1, fragment), form(1, cstf), form(1, cpsf)],
                publish_extent=True)


pre, protected, bound, short, full, fragment, primer_s, primer_f, truncated, mature, loaded = nuclear = tuple(
    cell.stock(nucleus, "cstf3_" + suffix, U) for suffix in (
        "pre_i3", "u1_i3", "cpa_i3", "cut_i3", "cut_terminal", "i3_fragment",
        "i3_a10", "terminal_a10", "short_a250", "full_a250", "tap",
    )
)
message, inactive, busy = cyt = tuple(
    cell.stock(cytosol, "cstf3_" + suffix, U) for suffix in ("message", "inactive", "ribosomes")
)
parts: tuple[Component, ...] = (
    Access(pool=pre).named("cstf3_site_access"),
    Access(pool=cstf.hexamer).named("cstf_hexamer_access"),
    Access(pool=cstf.three).named("cstf3_subunit_access"),
    IntronicSite(pre=pre, u1=free_u1, protected=protected, cstf=cstf.hexamer, cpsf=cpa.complete,
                 bound=bound, short=short, full=full, fragment=fragment),
    *(cpa.NuclearPolyadenylation(enzyme=cpa.papola, cut=cut, primed=primer, ready=ready,
                                binder=cpa.paxt.pabpn1, atp=cpa.energy.atp_c, ppi=cpa.products.ppi).named(name)
      for cut, primer, ready, name in ((short, primer_s, truncated, "cstf3_short_tail"),
                                       (full, primer_f, mature, "cstf3_full_tail"))),
    export.HostDelivery(nuclear=mature, receptor=export.tap.pair, loaded=loaded,
                        message=message).named("cstf3_export"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=cstf.three).named("cstf3_translation"),
    tr.MessageDecay(message=message, inactive=inactive).named("cstf3_message_decay"),
    degradation(cstf.three, 0.05 / T, source="Borrow 20 T TAF lifetime for unassembled subunit."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cyt)}
