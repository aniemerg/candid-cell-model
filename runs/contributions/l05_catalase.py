"""Peroxisomal acyl-CoA oxidation and two peroxide sinks.

R03 CPX-4742 roster P04040(4), GO:0005777 and Complex properties.
One U active catalase counts fully loaded tetramers. Assume heme and
bound NADPH remain associated during dismutation. Omit inactive states,
peroxidatic turnover and enzyme damage. PMC9086853, human 293 cell
sulfenylation across compartments, motivates peroxide escape. Assume
equal effective volumes and reversible exchange of the tracked cohort.
U and T are arbitrary. No conversion to concentrations or oxidative stress.

Each oxidized acyl-CoA produces one peroxide. Compare its partition among
the two pools, twice catalase extent and PRDX1 extent. The latter also
draws on the thioredoxin that supports ADP reduction.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount,
    share, spend,
)
from runs.contributions import l05_txnrd1 as txn
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PeroxisomalOxidation(Component):
    source = (
        "UniProt Q15067 ACOX1 and CPX-4742. Pool two sequential catalase "
        "half-reactions into a first-order peroxide sink. With 1 U active "
        "tetramer, assume 1/T clearance competing with 0.5/T escape. "
        "PEX2 oxidation in l09_pex2_redox is a small third draw."
    )
    oxidase: Stock = reads_amount(U)
    catalase: Stock = reads_amount(U)
    acyl: Stock = reads_amount(U)
    enoyl: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    production = parameter(1 / (U * U * T), nonnegative=True)
    clearance = parameter(1 / (U * T), nonnegative=True)
    exchange = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(5 / T, nonnegative=True)
    draws = share(peroxide, capacity=ceiling * peroxide, grant=proportional)
    oxidize = cycle(
        rate=production * oxidase * acyl * oxygen,
        per_cycle=[spend(1, acyl), spend(1, oxygen), form(1, enoyl), form(1, peroxide)],
        publish_extent=True,
    )
    dismutate = cycle(
        rate=0.5 * clearance * catalase * peroxide,
        per_cycle=[spend(2, peroxide), form(1, oxygen)],
        publish_extent=True,
    )
    escape = flow(source=peroxide, target=outside, rate=exchange * peroxide)
    return_flux = flow(source=outside, target=peroxide, rate=exchange * outside)


class CytosolicPeroxideReduction(Component):
    source = (
        "UniProt Q06830 PRDX1, PMC8982624 human cell cytosolic peroxide "
        "scavenging. Pool peroxidation and recycling into one transfer from "
        "reduced thioredoxin. Both sinks leave water implicit. Assume 1/T "
        "removal at unit cosubstrate and enzyme with proportional allocation "
        "above two turnovers per T."
    )
    enzyme: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    # reduced shares the allocation published by l05_txnrd1.
    access = share(peroxide, capacity=limit * peroxide, grant=proportional)
    remove = cycle(
        rate=activity * enzyme * reduced * peroxide,
        per_cycle=[spend(1, peroxide), spend(1, reduced), form(1, oxidized)],
        publish_extent=True,
    )


peroxisome = cell.subject("peroxisome", "compartment")
acyl = cell.stock(peroxisome, "acyl_coa", U)
enoyl = cell.stock(peroxisome, "trans_2_enoyl_coa", U)
oxygen = cell.stock(peroxisome, "oxygen", U)
peroxide = cell.stock(peroxisome, "hydrogen_peroxide", U)
cytosolic = cell.stock(cytosol, "hydrogen_peroxide", U)
acox1 = cell.stock(peroxisome, "active_acox1", U)
tetramer = cell.stock(peroxisome, "active_catalase_tetramer", U)
prdx1 = cell.stock(cytosol, "active_prdx1", U)
local = PeroxisomalOxidation(
    oxidase=acox1, catalase=tetramer, acyl=acyl, enoyl=enoyl,
    oxygen=oxygen, peroxide=peroxide, outside=cytosolic,
)
sink = CytosolicPeroxideReduction(
    enzyme=prdx1, peroxide=cytosolic, reduced=txn.reduced, oxidized=txn.oxidized,
)
parts: tuple[Component, ...] = (local, sink, *(
    process for protein in (acox1, tetramer, prdx1) for process in (
        synthesis(protein, 0.1 * U / T, source="Assume balanced supply including targeting."),
        degradation(protein, 0.1 / T, source="Assume slow enzyme retirement over 10 T."),
    )
))
# Add acyl-CoA explicitly. The peroxide pools count newly generated material.
start: dict[Stock, Quantity] = {
    acyl: 0 * U, enoyl: 0 * U, oxygen: 1 * U, peroxide: 0 * U, cytosolic: 0 * U,
    acox1: 1 * U, tetramer: 1 * U, prdx1: 1 * U,
}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_acox1 = measured_lifetime("ACOX1", acox1)
parts = life_acox1.renew(parts)
start.update(life_acox1.start)
