"""Q9Y289. RHEA:73379 and Reactome R-HSA-199206 assign two Na
per R-lipoate or R-pantothenate imported. Human SMVT in oocytes
(PMID 25971966) supports stereoselective uptake and inhibition by
pantothenate. Map the reported R-lipoate Km of 4 µM to 1 U by
assuming 4 µM/U in the apical bath. Do not apply a retinal biotin Km.

Follow delivered pantothenate through the shared PANK2 step. Free
cytosolic lipoate is distinct from covalently lipoylated proteins.
No assumption of direct mitochondrial cofactor salvage.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l06_pank2 import pantothenate
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MultivitaminEntry(Component):
    source = (
        "Assume competitive binding, equal 1/T turnover and a weaker "
        "5 U apparent midpoint for pantothenate, chosen for partial "
        "competition rather than inferred from single-dose inhibition. "
        "Use two Na occupancy factors with 3 U scale and inward drive."
    )
    carrier: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    vitamin: Stock = reads_amount(U)
    lipoate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    acid_half = parameter(1 * U, within=(0.001, 1000))
    vitamin_half = parameter(5 * U, within=(0.001, 1000))
    _a = acid / acid_half
    _v = vitamin / vitamin_half
    _na = no / (no + 3 * U)
    _available = turnover * carrier * _na * _na / (1 + _a + _v)
    transport_acid = cycle(rate=_available * _a,
                           per_cycle=[move(1, acid, lipoate), move(2, no, ni)], publish_extent=True)
    transport_b5 = cycle(rate=_available * _v,
                         per_cycle=[move(1, vitamin, product), move(2, no, ni)], publish_extent=True)


carrier, acid, vitamin, lipoate = (
    cell.stock(cytosol, name, U) for name in
    ("apical_slc5a6", "outside_r_lipoate", "outside_pantothenate", "free_r_lipoate")
)
route = MultivitaminEntry(carrier=carrier, no=sodium_out, ni=sodium_in,
                          acid=acid, vitamin=vitamin, lipoate=lipoate, product=pantothenate)
# Surface loss and the PDZD11 hold in l08b_pdzd11_smvt both draw the
# apical carrier. Its one allocation policy belongs here.
parts: tuple[Component, ...] = (
    route, Access(pool=carrier).named("apical_slc5a6_access"),
    synthesis(carrier, 0 * U / T, source="No insertion during the optional intestinal pulse."),
    degradation(carrier, 0.1 / T, source="Borrow SGLT1 surface residence of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (carrier, acid, vitamin, lipoate)}

parts = (*parts, *shared_draws(acid, vitamin))
