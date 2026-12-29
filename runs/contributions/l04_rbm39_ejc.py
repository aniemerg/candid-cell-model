"""PMID 23917022 supports MAGOHB participation in human NMD.
Test one persistent downstream junction on the RBM39 poison cohort.
Capture a MAGOHB:Y14 pair with staged EIF4A3 before export. Assume
one CASC3 joins after transit and first termination, with no second
reader debit. Remaining RNA uses the original unresolved route.
Compare MAGOHB at matched RBM39 precursor and CWC22 occupancy for
UPF3A/B use and free reader delivery. Count one new reader through
all loaded intermediates and downstream CASC3 and surveillance states.

PMID 19648179. Human CTIF supports CBC-dependent initiation and
NMD. Resolve one pioneer round on this branch only. Count one CBC
from deposition to termination and one ribosome and CTIF during
translation. Return CBC by rapid reimport. The short translation
product is excluded from competent RBM39. Compare CTIF pulses for
CASC3 transfer and ribosomes available to productive messages.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_rbm39 as cargo, l04_magohb as core, l04_casc3 as late
from runs.contributions.l09_srrt import free as cbc
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class RetainedPoisonJunction(Component):
    source = (
        "Assume 1 T deposition at unit inputs and late capture as for "
        "CASC3. Borrow 1 T loading and completion at unit factors from translation."
    )
    cap: Stock = reads_amount(U)
    ctif: Stock = reads_amount(U)
    ribosome: Stock = reads_amount(U)
    exported: Stock = reads_amount(U)
    translating: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    staged: Stock = reads_amount(U)
    poison: Stock = reads_amount(U)
    decorated: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    casc3: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    deposition = parameter(1 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    completion = parameter(1 / T, nonnegative=True)
    deposit = cycle(rate=deposition * poison * pair * staged * cap / (1 * U),
                    per_cycle=[move(1, poison, decorated), spend(1, pair), spend(1, staged), spend(1, cap)])
    initiate = cycle(rate=deposition * exported * ctif * ribosome,
                     per_cycle=[move(1, exported, translating), spend(1, ctif), spend(1, ribosome)])
    terminate = cycle(rate=completion * translating,
                      per_cycle=[move(1, translating, arrived), form(1, cap), form(1, ctif),
                                 form(1, ribosome), form(1, peptide)], publish_extent=True)
    stabilize = cycle(rate=capture * arrived * casc3,
                      per_cycle=[move(1, arrived, retained), spend(1, casc3)], publish_extent=True)


decorated = cell.stock(nucleus, "rbm39_poison_magohb", U)
loaded = cell.stock(nucleus, "tap_rbm39_poison_magohb", U)
arrived = cell.stock(cytosol, "rbm39_poison_magohb", U)
ctif, exported, translating, peptide = pulse = tuple(
    cell.stock(cytosol, name, U) for name in (
        "available_ctif", "rbm39_cbc_ejc", "rbm39_cbc_ejc_ctif_80s", "rbm39_pioneer_peptide",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=cargo.poison).named("rbm39_poison_access"),
    Access(pool=late.factor).named("casc3_arrival_access"),
    RetainedPoisonJunction(cap=cbc, ctif=ctif, ribosome=cargo.tr.free, exported=exported,
                           translating=translating, peptide=peptide, pair=core.pair, staged=core.staged, poison=cargo.poison, decorated=decorated,
                           arrived=arrived, casc3=late.factor, retained=late.retained),
    cargo.export.HostDelivery(nuclear=decorated, receptor=cargo.export.tap.pair,
                              loaded=loaded, message=exported).named("rbm39_ejc_export"),
)
start: dict[Stock, Quantity] = {decorated: 0 * U, loaded: 0 * U, arrived: 0 * U, **{s: 0 * U for s in pulse}}

