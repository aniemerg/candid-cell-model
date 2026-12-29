"""R-HSA-9925730, PMID 29856955 human NOTCH2NL variant study.

Select a short NOTCH2NLA transcript lacking the canonical signal
peptide. Represent release to the local extracellular space by a
delay, without assuming classical ER targeting. Co-association and
conditioned-medium reporter effects motivate a conditional local
NOTCH1 interaction. The point of action is uncertain. Test increased
S2 accessibility as a hypothesis only during existing ligand contact.
Use the same contact-dependent cleavage coefficient as l05_mir449,
so disabling contact removes both surface cleavage paths.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l05_mir449 as notch, translation as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NotchAssociation(Component):
    source = (
        "Assume 2 T release delay as for NOTCH1 delivery, one local "
        "partner per receptor and 1 T residence. Illustrative twofold "
        "S2 gain with ADAM10 retained. Assume the modulator dissociates "
        "upon cleavage. No inference of ligand-independent activation."
    )
    new: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    protease: Stock = reads_amount(U)
    stub: Stock = reads_amount(U)
    shed: Stock = reads_amount(U)
    export = parameter(0.5 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    gain = parameter(2, nonnegative=True)
    release = flow(source=new, target=outside, rate=export * new)
    bind = cycle(rate=binding * receptor * outside,
                 per_cycle=[move(1, receptor, held), spend(1, outside)])
    separate = cycle(rate=off * held, per_cycle=[move(1, held, receptor), form(1, outside)])
    cut = cycle(rate=gain * notch.processing.cleavage * protease * held,
                per_cycle=[move(1, held, stub), form(1, shed), form(1, outside)], publish_extent=True)


message, inactive, engaged, new, outside, held = (cell.stock(cytosol, "notch2nla_" + key, U)
    for key in ("message", "short_tail", "engaged", "short_product", "extracellular", "notch1_bound"))
parts: tuple[Component, ...] = (
    tr.MessageDecay(message=message, inactive=inactive).named("notch2nla_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=new).named("translate_notch2nla"),
    NotchAssociation(new=new, outside=outside, receptor=notch.surface, held=held,
                     protease=notch.adam10, stub=notch.stub, shed=notch.shed),
    Access(pool=held).named("notch2nla_notch1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, inactive, engaged, new, outside, held)}
