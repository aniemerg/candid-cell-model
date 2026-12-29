"""Optional neuronal AGRN precursor with secretory N terminus.
Compare NOVA-dependent partition at matched input, then vary transcript
supply and follow competing soluble cargo transit. Both isoforms retain
the same carrier costs. Stop at Golgi arrival before extracellular action.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l06_secretory import LuminalTransit, site, free
from runs.contributions import l11_copii as coat
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class AgrinPartition(Component):
    source = (
        "O00468 and PMID 19221030 mouse motor neuron NOVA1/2-dependent "
        "Z inclusion. Assume human competent neuronal precursor and pooled "
        "NOVA, 1 U half response, 1/T total maturation including export."
    )
    nova: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    plus: Stock = reads_amount(U)
    minus: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _fraction = nova / (1 * U + nova)
    include = flow(source=precursor, target=plus, rate=turnover * precursor * _fraction)
    skip = flow(source=precursor, target=minus, rate=turnover * precursor * (1 - _fraction))


class AgrinTransit(LuminalTransit):
    source = (
        "Assume canonical ER targeting of secreted agrin, implicit luminal "
        "glycan maturation and one effective COPII slot per chain. Borrow "
        "1/(U^2 T) initiation and 1/T completion from soluble cargo, with "
        "no obligatory skipped glycan site. Stable messages during pulse."
    )


nova = cell.stock(nucleus, "available_nova1_2", U)
precursor = cell.stock(nucleus, "secretory_agrn_precursor", U)
plus, minus = (
    tuple(cell.stock(cytosol, f"agrn_{iso}_{stage}", U)
          for stage in ("message", "translocating", "er", "coated", "outbound", "golgi"))
    for iso in ("zplus", "zminus")
)
parts: tuple[Component, ...] = (
    AgrinPartition(nova=nova, precursor=precursor, plus=plus[0], minus=minus[0]),
    *(part for label, states in (("zplus", plus), ("zminus", minus)) for part in (
        AgrinTransit(template=states[0], channel=site, ribosome=free, complex_=states[1],
                     lumen=states[2]).named("agrn_translation_" + label),
        coat.Budding(cargo=states[2], capacity=coat.free, loaded=states[3], outbound=states[4],
                     arrived=states[5]).named("agrn_export_" + label),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (nova, precursor, *plus, *minus)}
