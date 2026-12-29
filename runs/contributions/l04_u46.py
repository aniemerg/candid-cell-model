"""Supply nuclear tri-snRNPs from finite recyclable particles.

R03 CPX-26418 Description and roster (ECO:0005547, inferred). Count
one U4 and one U6 particle per pair, with Q8WWY3 implicit in competent
material. Human p110 recycling assays and association data (PMID 12032085)
place SART3 on U6 and U4/U6 but outside the tri-snRNP. Release this
transient chaperone upon U5 entry. Model pre-existing closed cohorts
over 4 T, omitting particle synthesis and turnover. Unit stocks start
unassociated to expose the delay. All rates are assumed, chosen to give
order-one transitions per T at unit availability on the RNA maturation
timescale. No measured intracellular abundances or seconds implied.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_u2af as af
from runs.nuclear_inventory import cell, nucleus


class Pairing(Component):
    source = "CPX-26418, PMID 12032085. Track the SART3-assisted recycling route only."
    chaperone: Stock = reads_amount(U)
    u6: Stock = reads_amount(U)
    carried: Stock = reads_amount(U)
    u4: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    association = parameter(2 / (U * T), nonnegative=True)
    annealing = parameter(2 / (U * T), nonnegative=True)
    capture = cycle(
        rate=association * chaperone * u6,
        per_cycle=[spend(1, chaperone), spend(1, u6), form(1, carried)],
    )
    anneal = cycle(
        rate=annealing * carried * u4,
        per_cycle=[spend(1, carried), spend(1, u4), form(1, pair)],
    )


class TriParticle(Component):
    source = "CPX-26418 Description. Assume concerted U5 entry and SART3 return."
    chaperone: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    u5: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    loading = parameter(2 / (U * T), nonnegative=True)
    join = cycle(
        rate=loading * pair * u5,
        per_cycle=[spend(1, pair), spend(1, u5), form(1, chaperone), form(1, tri)],
        publish_extent=True,
    )


class SpliceDemand(Component):
    source = (
        "CPX-26418 Description. Existing U2 engagements proxy demand from "
        "both loci. Lump recruitment through disassembly into one return. "
        "Count particle uses, with no additional RNA processing or ATP debit."
    )
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    u4: Stock = reads_amount(U)
    u5: Stock = reads_amount(U)
    u6: Stock = reads_amount(U)
    turnover = parameter(1 / (U * T), nonnegative=True)
    use = cycle(
        rate=turnover * tri * (actb + aldh2),
        per_cycle=[spend(1, tri), form(1, u4), form(1, u5), form(1, u6)],
        publish_extent=True,
    )


sart3 = cell.stock(nucleus, "sart3_free", U)
u4 = cell.stock(nucleus, "u4_snrnp", U)
u5 = cell.stock(nucleus, "u5_snrnp", U)
u6 = cell.stock(nucleus, "u6_snrnp", U)
carried = cell.stock(nucleus, "sart3_u6", U)
pair = cell.stock(nucleus, "sart3_u4_u6", U)
tri = cell.stock(nucleus, "u4_u6_u5", U)
pairing = Pairing(chaperone=sart3, u6=u6, carried=carried, u4=u4, pair=pair)
assembly = TriParticle(chaperone=sart3, pair=pair, u5=u5, tri=tri)
demand = SpliceDemand(actb=af.actb_u2, aldh2=af.aldh2_u2, tri=tri, u4=u4, u5=u5, u6=u6)
parts: tuple[Component, ...] = (pairing, assembly, demand)
start: dict[Stock, Quantity] = {
    sart3: 1 * U, u4: 1 * U, u5: 1 * U, u6: 1 * U,
    carried: 0 * U, pair: 0 * U, tri: 0 * U,
}
