"""PMID 34970964 human SSNA1 in vitro lattice decoration and
resistance to spastin severing. Compare new ends at fixed TTLL13
and ATP with varying SSNA1. Count vacant + coated + ends/2 against
initial junctions and incoming elongated tails. Preserve the tail
in each coated unit. No change in total polymer on decoration.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l09_spast import junctions, reaction, active, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LatticeShield(Component):
    source = (
        "One available SSNA1 patch per susceptible junction absorbs "
        "cooperative binding. Assume full temporary protection with "
        "1 T capture at unit patch and 4 T residence. Preserve full "
        "baseline spastin demand plus one capture opportunity per T. "
        "Do not infer binding specificity for glutamylated tubulin."
    )
    patch: Stock = reads_amount(U)
    susceptible: Stock = reads_amount(U)
    coated: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    limit = parameter(1 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    access = share(susceptible, capacity=(limit + reaction.activity * enzyme * atp) * susceptible,
                   grant=proportional)
    bind = cycle(rate=capture * patch * susceptible,
                 per_cycle=[move(1, susceptible, coated), spend(1, patch)], publish_extent=True)
    release = cycle(rate=off * coated, per_cycle=[move(1, coated, susceptible), form(1, patch)])


patch = cell.stock(cytosol, "ssna1_patch_equivalents", U)
coated = cell.stock(cytosol, "ssna1_protected_junctions", U)
parts: tuple[Component, ...] = (
    LatticeShield(patch=patch, susceptible=junctions, coated=coated, enzyme=active, atp=atp_c),
)
start: dict[Stock, Quantity] = {patch: 0 * U, coated: 0 * U}
