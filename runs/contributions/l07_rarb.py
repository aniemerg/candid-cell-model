"""P10826. Translate RARB2 RNA before competition for RXRbeta.

PMID 12118004 distinguishes full-length and alternate translation
products. Select full-length RARbeta2 only. doi:10.1002/ijc.11153
supports RXRbeta occupancy of the RARB2 element in human cell lines.
Assume RARbeta2 as partner and feedback in a responsive cell. Borrow
the p300 requirement of the alpha pair. Use retinoate as a rapidly
exchanging ligand at dilute sites, without assigning the alpha pair
or its SUMO states to this newly translated pool.

Compare THRB pairing and subsequent RARB2 output with matched initial
RARB2 RNA and variable retinoate. Include both beta footprints in
promoter balance and the pair in both receptor totals. Each exported
RNA leaves the nuclear stock and supplies a reusable cytosolic message.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l04_rxra as rar, transcription as tx, translation as tr
from runs.contributions.l04_tacc1 import rxrb
from runs.contributions.l07_auts2 import p300
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_aldh1a3 import acid
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class BetaResponse(Component):
    source = (
        "Assume 1 T export and rapid receptor import. Borrow ALDH1A3 "
        "0.1 U midpoint and RARalpha p300 capture and release kinetics."
    )
    rna: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    half = parameter(0.1 * U, within=(0.001, 1000))
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    export = flow(source=rna, target=message, rate=transit * rna, publish_total=True)
    recruit = cycle(rate=on * bound * cofactor * ligand / (half + ligand),
                    per_cycle=[spend(1, bound), spend(1, cofactor), form(1, active)])
    leave = cycle(rate=off * active, per_cycle=[spend(1, active), form(1, bound), form(1, cofactor)])


class BetaPair(BAF45Binding):
    source = "Assume 1/(U T) pairing as for liganded THRB and 2 T residence."


chain, pair, bound, active = nuclear = tuple(cell.stock(nucleus, key, U) for key in (
    "free_rarbeta2", "rarbeta2_rxrb", "rarb2_beta_pair", "rarb2_beta_pair_p300",
))
message, busy, inactive = cyt = tuple(cell.stock(cytosol, "rarb2_" + key, U)
                                     for key in ("message", "ribosomes", "inactive"))
parts: tuple[Component, ...] = (
    BetaResponse(rna=rar.rna, message=message, bound=bound, ligand=acid, cofactor=p300, active=active),
    tr.MessageDecay(message=message, inactive=inactive).named("rarb2_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=chain).named("translate_rarb2"),
    degradation(chain, 0.1 / T, source="Assume 10 T free receptor lifetime."),
    BetaPair(scaffold=chain, partner=rxrb, assembled=pair),
    rar.ReceptorBinding(free=pair, vacant=rar.vacant, bound=bound, opened=ac.opened,
                        closed=ac.closed).named("rarb2_beta_capture"),
    rar.RARBTranscription(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                          available=active, message=rar.rna).named("rarb2_beta_output"),
    *(RemodelerAccess(pool=s).named(f"rarb2_access_{i}")
      for i, s in enumerate((chain, pair, rxrb, rar.vacant, bound))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cyt)}
