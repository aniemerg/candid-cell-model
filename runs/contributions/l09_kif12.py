"""Q96FN5. PMID 39920308 hepatocyte and HepG2 evidence for
KIF12 association with ACC1 and enhanced COP1-dependent tagging.
Select one accessible biotinylated ACC1 site without carboxyl load.
Follow malonyl-CoA and biotin salvage. Preserve existing background
loss and HLCS loading. No motor-driven transport inferred for KIF12.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l05_acaca import active
from runs.contributions.l09_dda1 import cop1
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import Recognition, donor
from runs.contributions.l09_turnover import Access, free
from runs.contributions.l10_biocytin import biocytin
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CopMobilization(Component):
    source = (
        "Assume KIF12-dependent access at 1 U half response and 1/T maximal exchange, with "
        "effective cytosolic catalytic competence upon KIF12 capture. "
        "Keep nuclear DDA1 and c-Jun complexes separate."
    )
    nuclear: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    rate_constant = parameter(1 / T, nonnegative=True)
    adaptor: Stock = reads_amount(U)
    export = flow(source=nuclear, target=mobile, rate=rate_constant * nuclear * adaptor / (1 * U + adaptor))
    entry = flow(source=mobile, target=nuclear, rate=rate_constant * mobile)


class Bridge(InhibitorBinding):
    source = "One KIF12 per COP1, assume 1/(U T) association and 2 T residence."


class AccProcessing(Component):
    source = (
        "Borrow Process 0.75/T proteasome completion, assuming rapid "
        "terminal proteolysis. Return one biotinyl-lysine as in MAR07661. "
        "Remaining peptide set excludes that residue and retains the tag."
    )
    busy: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    products: Stock = reads_amount(U)
    vitamin: Stock = reads_amount(U)
    turnover = parameter(0.75 / T, nonnegative=True)
    process = cycle(rate=turnover * busy,
                    per_cycle=[move(1, busy, free), form(1, products), form(1, vitamin)],
                    publish_extent=True)


mobile, adaptor, ligase, held, tagged, busy, products = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "mobile_cop1", "available_kif12", "cop1_kif12", "cop1_kif12_acc1",
        "tagged_holo_acc1", "proteasome_holo_acc1", "acc1_without_biocytin_peptides",
    )
)
# Use FEM1A recognition and one precharged package per commitment.
parts: tuple[Component, ...] = (
    CopMobilization(nuclear=cop1, mobile=mobile, adaptor=adaptor),
    Bridge(inhibitor=adaptor, partner=mobile, bound=ligase).named("kif12_cop1"),
    Recognition(free=ligase, client=active, complexed=held, donor=donor, tagged=tagged).named("kif12_acc1"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_acc1"),
    AccProcessing(busy=busy, free=free, products=products, vitamin=biocytin),
    *(Access(pool=s).named("kif12_" + key + "_access") for s, key in (
        (cop1, "nuclear"), (mobile, "mobile"), (ligase, "ligase"), (held, "held"),
    )),
)
# Closed pulse of COP1 and KIF12, one each in ligase and held.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
