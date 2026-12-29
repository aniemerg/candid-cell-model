"""R-HSA-9926482 and PMID 37770430. Count one sentinel K206
acetylation per MITF-M dimer. Both CREBBP and EP300 can write
this mark. Ignore second-site chemistry and deacetylation over
the pulse. Compare melanocyte PMEL delivery across acetyl donor
supplies, counting occupied enhancer sites in the dimer balance.

PMC1868174 supports human PMEL intronic enhancer activation.
Transfer reduced DNA residence to this site as a hypothesis, with
no inferred site-specific fold change. Follow a small footprint
(0.001 U as in CDH1) within background Pol II assignments.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.acetylation import crebbp
from runs.contributions import l07_k18 as transfer, transcription as tx, translation as tr
from runs.contributions.l07_auts2 import p300
from runs.contributions.l07_cdh1 import OccupiedCadherin
from runs.contributions.l08_pmel import processed
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class WriterBinding(Component):
    source = (
        "R-HSA-9926478, PMIDs 10673502 and 9223672. Resolve one "
        "coactivator per dimer, mutually exclusive. Compare SMAD and "
        "histone access at matched MITF supply. Count each complex in "
        "both protein balances. Assume 1 T binding at unit partner, "
        "1 T residence without donor and 0.3/T transfer at unit donor "
        "as for K18. Release coactivator upon transfer."
    )
    enzyme: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    activity = parameter(0.3 / (U * T), nonnegative=True)
    bind = cycle(rate=association * enzyme * acceptor,
                 per_cycle=[move(1, acceptor, bound), spend(1, enzyme)])
    release = cycle(rate=off * bound, per_cycle=[move(1, bound, acceptor), form(1, enzyme)])
    write = cycle(rate=activity * donor * bound,
                  per_cycle=[move(1, donor, coa), move(1, bound, marked), form(1, enzyme)], publish_extent=True)

class PmelBinding(Component):
    source = "Borrow SP1 kinetics, assume twofold faster escape after K206 acetylation."
    factor: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * factor * vacant, per_cycle=[move(1, factor, bound), spend(1, vacant)])
    release = cycle(rate=off * bound, per_cycle=[move(1, bound, factor), form(1, vacant)])


class PmelOutput(OccupiedCadherin):
    source = "Borrow CDH1 occupied weight for both forms. Lump maturation into export."


class PmelDelivery(Component):
    source = "Assume 1 T export and 2 T secretory processing including CD63 sorting."
    rna: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    delivery = parameter(0.5 / T, nonnegative=True)
    export = flow(source=rna, target=message, rate=transit * rna)
    mature = flow(source=precursor, target=product, rate=delivery * precursor, publish_total=True)


free, marked, vacant, bound, occupied, rna = (cell.stock(nucleus, name, U) for name in (
    "mitf_m_dimer", "mitf_m_k206ac", "pmel_enhancer", "pmel_mitf", "pmel_mitf_ac", "pmel_rna",
))
message, inactive, engaged, precursor = (cell.stock(cytosol, name, U) for name in (
    "pmel_mrna", "pmel_short_tail", "pmel_ribosomes", "new_pmel",
))
cbp_complex = cell.stock(nucleus, "crebbp_mitf_m", U)
ep_complex = cell.stock(nucleus, "ep300_mitf_m", U)
parts: tuple[Component, ...] = (
    *(WriterBinding(enzyme=e, acceptor=free, bound=complex_, marked=marked, donor=transfer.donor, coa=transfer.coa).named(label)
      for e, complex_, label in ((crebbp, cbp_complex, "cbp_mitf"), (p300, ep_complex, "p300_mitf"))),
    Access(pool=free).named("mitf_access"),
    Access(pool=vacant).named("pmel_site_access"),
    Access(pool=marked).named("mitf_k206ac_access"),
    synthesis(free, 0 * U / T, source="Optional nuclear dimer arrival."),
    *(rule for factor, site, rate, label in ((free, bound, 0.5, "mitf"), (marked, occupied, 1, "mitf_ac"))
      for rule in (
          PmelBinding(factor=factor, vacant=vacant, bound=site, off=rate / T).named(label + "_binding"),
          PmelOutput(bound=site, opened=ac.opened, closed=ac.closed, productive=ac.productive,
                     actb=tx.actb_available, aldh2=tx.aldh2_available, rna=rna).named(label + "_output"),
          degradation(factor, 0.1 / T, source="Borrow SP1 free lifetime."),
      )),
    PmelDelivery(rna=rna, message=message, precursor=precursor, product=processed),
    tr.MessageDecay(message=message, inactive=inactive).named("pmel_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_pmel"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (cbp_complex, ep_complex, free, marked, vacant, bound, occupied, rna,
                                                message, inactive, engaged, precursor)}
