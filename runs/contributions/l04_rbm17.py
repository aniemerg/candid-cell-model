"""PMID 17589525 and doi:10.1038/s41467-021-24879-y. Human
HNRNPH1 intron 7 (56 nt) is an SPF45-dependent short intron.
Model RBM17 recruitment of SF3B1 within U2 in place of U2AF.
Use an optional precursor with other introns already processed.
Assume U1 and downstream splice factors permissive. Lump later
splicing and 3' processing at release. One RNA reaches TAP per
completion. Return U2 with SF3B1 and count the excised intron.
Compare RBM17 at fixed precursor for available U2 and later
HNRNPH1:CELF1-dependent INSR exon skipping in a myoblast context.
Translation includes rapid nuclear delivery. Count ribosomes held
on this message and include INSR and HNRNPF complexes in HNRNPH1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_hnrnph1 as target, l04_srrm4 as neural, translation as tr
from runs.contributions.l04_u2af import free_u2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class ShortIntron(Component):
    source = (
        "Assume 1 T ternary capture at unit partners and 1 T overall "
        "processing as for U2AF recycling. ATP-dependent steps implicit."
    )
    factor: Stock = reads_amount(U)
    u2: Stock = reads_amount(U)
    pre: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    intron: Stock = reads_amount(U)
    recruitment = parameter(1 / (U * U * T), nonnegative=True)
    processing = parameter(1 / T, nonnegative=True)
    assemble = cycle(rate=recruitment * factor * u2 * pre,
                     per_cycle=[move(1, pre, held), spend(1, factor), spend(1, u2)])
    finish = cycle(rate=processing * held,
                   per_cycle=[move(1, held, joined), form(1, intron), form(1, factor), form(1, u2)],
                   publish_extent=True)


factor = cell.stock(nucleus, "available_rbm17", U)
pre, held, joined, intron, loaded = nuclear = tuple(
    cell.stock(nucleus, "hnrnph1_" + key, U)
    for key in ("pre_i7", "rbm17_u2", "joined", "excised_i7", "tap")
)
message, inactive, engaged = cyt = tuple(
    cell.stock(cytosol, "hnrnph1_" + key, U) for key in ("message", "inactive", "ribosomes")
)
parts: tuple[Component, ...] = (
    ShortIntron(factor=factor, u2=free_u2, pre=pre, held=held, joined=joined, intron=intron),
    neural.export.HostDelivery(nuclear=joined, receptor=neural.export.tap.pair, loaded=loaded,
                               message=message).named("hnrnph1_export"),
    tr.MessageDecay(message=message, inactive=inactive).named("hnrnph1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=target.hn).named("hnrnph1_translation"),
    degradation(target.hn, 0.05 / T, source="Assume 20 T free lifetime as for HuD, supplied by translation."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (factor, *nuclear, *cyt)}
