"""RE-8954513. Matrix N-acetylaspartate is made and then leaves for ASPA.

Reactome R-HSA-8954513, in aspartate and asparagine metabolism, carries
N-acetylaspartate from the mitochondrial matrix to the cytosol as a
black box event, citing PMID 27045997; the event was read from the
queue record and the paper was not. The curated source compartment is
the matrix because the synthase NAT8L works there.

This cell had the destination but not the source: l12_aspa hydrolyses
cytosolic N-acetylaspartate back to acetate and aspartate, feeding the
ACY1 acetate pool, with no producer, while matrix aspartate (l03_got2)
and matrix acetyl-CoA (l03_pdk4) had no acetylation of this kind.

Here matrix NAT8L transfers the acetyl group of acetyl-CoA to matrix
aspartate, releasing free CoA, and the product crosses to the cytosol
for ASPA. Both steps are explicit, so the crossing has something to
carry.

Another component sees the amino acid and the acetyl group leave the
matrix together. Aspartate used this way is aspartate not exported by
the aspartate-glutamate carriers of l03_slc25a12 and l03_slc25a13 or
transaminated by GOT2, and the acetyl group is acetyl-CoA not condensed
to citrate, while the CoA released returns to the matrix pool that PDC
and the thiolases use. In the cytosol the product raises ASPA turnover
and so the acetate pool, which the matrix acetate transfer of
l08_matrix_acetate and the ACSS1 route of l03_sirt3 both see.

Rates are assumed throughout: the synthase has no kinetic constant in
this cell's units and the crossing has no named transporter, so the
passage borrows the sterol handoff scale of l06_terminal_sterol.
Matrix aspartate rests at zero until GOT2 or the carriers supply it, so
the default cell is unchanged. One aspartate and one acetyl group per
product, with the CoA returned. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l03_got2 import aspartate
from runs.contributions.l03_pdk4 import acetyl_coa, coa
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_aspa import naa as cytosolic
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AspartateAcetylation(Component):
    source = (
        "Q8N9F0 NAT8L is the matrix synthase behind the curated source "
        "compartment of R-HSA-8954513; no rate is used from either. "
        "Assumed 0.5/(U U T) at unit enzyme, aspartate and acetyl-CoA, "
        "the dilute transfer scale used for the other matrix acetyl "
        "transfers here, with protons buffered and the enzyme retained."
    )
    enzyme: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    acetylate = cycle(
        rate=activity * enzyme * amino * donor,
        per_cycle=[spend(1, amino), move(1, donor, free), form(1, product)],
        publish_extent=True,
    )


class ProductExport(Component):
    source = (
        "R-HSA-8954513 is a black box event with no transporter named. "
        "Assumed net export at 1/T, the handoff scale of "
        "l06_terminal_sterol, with no carrier counted, no cost and no "
        "return, under cytosolic hydrolysis by ASPA."
    )
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    passage = parameter(1 / T, nonnegative=True)
    leave = flow(source=inside, target=outside, rate=passage * inside, publish_total=True)


active = cell.stock(matrix, "active_nat8l", U)
inside = cell.stock(matrix, "n_acetylaspartate", U)
parts: tuple[Component, ...] = (
    AspartateAcetylation(enzyme=active, amino=aspartate, donor=acetyl_coa, free=coa,
                         product=inside).named("l03b_nat8l_aspartate_acetylation"),
    ProductExport(inside=inside, outside=cytosolic).named("l03b_n_acetylaspartate_export"),
    Access(pool=inside).named("l03b_matrix_n_acetylaspartate_access"),
    synthesis(active, 0.05 * U / T, source="Assume matrix delivery balancing loss at one unit of enzyme."),
    degradation(active, 0.05 / T, source="Borrow the 20 T lifetime used for the other matrix transferases here."),
)
# Matrix aspartate, acetyl-CoA, free CoA and the cytosolic product keep
# their owners' policies in l03_got2, l03_pdk4 and l12_aspa.
# Illustrative: supply matrix aspartate and compare citrate formation,
# ASPA turnover and the cytosolic acetate pool as NAT8L varies.
start: dict[Stock, Quantity] = {active: 1 * U, inside: 0 * U}
