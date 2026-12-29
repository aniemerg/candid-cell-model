"""doi:10.1038/s41467-023-40254-5, human RBM39 autoregulation.
PMID 24795046 supports SF3B1 engagement. Model the increment in
poison exon inclusion by reserving a U2 particle with resident
SF3B1 and one RBM39 on its own precursor. Other contacts and the
baseline splice machinery are buffered. doi:10.1111/tra.12691 supports NXF1:NXT1
for bulk human mRNA. Assume equal access and one heterodimer per
template. Return it after transit with pore remodeling and reimport
lumped into delivery. Include both loaded forms in both receptor
totals. Compare NXT1 supply for delayed feedback and TAP available
to ACTB. Assume rapid first termination for NMD candidates as in l04_srsf4. Only skipped
templates produce functional RBM39, with rapid nuclear return.
Compare equal precursor pulses at low and high initial RBM39 for
later translation and UPF3B selection. Each commitment holds one
RNA, one U2 and one regulator until release. Count RNA once across
both fates, including inactive and surveillance descendants.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr, l10_upf3b as surveillance
from runs.contributions import l04_adar2 as export
from runs.contributions.l04_u2af import free_u2
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Rbm39Choice(Component):
    source = (
        "Borrow SRSF6 1/T basal choice with 10% inclusion. Assume "
        "1 T capture at unit partners and 1 T residence as for U2AF."
    )
    pre: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    candidate: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    processing = parameter(1 / T, nonnegative=True)
    skip = flow(source=pre, target=productive, rate=0.9 * processing * pre)
    basal = flow(source=pre, target=candidate, rate=0.1 * processing * pre)
    recruit = cycle(rate=capture * pre * regulator * particle,
                    per_cycle=[move(1, pre, held), spend(1, regulator), spend(1, particle)])
    include = cycle(rate=processing * held,
                    per_cycle=[move(1, held, candidate), form(1, regulator), form(1, particle)],
                    publish_extent=True)


pre = cell.stock(nucleus, "rbm39_precursor", U)
factor = cell.stock(nucleus, "available_rbm39", U)
held = cell.stock(nucleus, "rbm39_u2_poison_exon", U)
message, inactive, busy = (
    cell.stock(cytosol, "rbm39_" + key, U) for key in ("productive_message", "inactive", "ribosomes")
)
full, poison, full_loaded, poison_loaded = nuclear = tuple(
    cell.stock(nucleus, "rbm39_" + label, U)
    for label in ("full", "poison", "tap_full", "tap_poison")
)
parts: tuple[Component, ...] = (
    Access(pool=pre).named("rbm39_splice_access"),
    Access(pool=factor).named("rbm39_free_access"),
    Rbm39Choice(pre=pre, regulator=factor, particle=free_u2, held=held,
                candidate=poison, productive=full),
    *(export.HostDelivery(nuclear=source, receptor=export.tap.pair, loaded=loaded,
                          message=destination).named(name)
      for source, loaded, destination, name in (
          (full, full_loaded, message, "rbm39_full_export"),
          (poison, poison_loaded, surveillance.message, "rbm39_poison_export"),
      )),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=factor).named("rbm39_translation"),
    tr.MessageDecay(message=message, inactive=inactive).named("rbm39_decay"),
    degradation(factor, 0.1 / T, source="Borrow SRSF6 free lifetime 10 T. Supply by translation."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (pre, factor, held, message, inactive, busy, *nuclear)}

